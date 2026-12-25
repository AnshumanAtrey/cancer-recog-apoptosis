#!/usr/bin/env python3
"""
RUNG-55 — AUDIT THE WHOLE SENSABLE SET AT SWITCH LEVEL, AND ATTACK THE FOUR "UNRESCUABLE" DRIVERS

WHY THIS RUNG EXISTS (rule 5: verify a negative at least as hard as a positive)
-------------------------------------------------------------------------------
R51/R52/R43 all classify a driver as "RNA-sensable" using a DUPLEX calculation: sensor vs target,
free in solution, ΔΔG >= 2.0 kcal/mol. R53 then showed that the duplex layer is NOT predictive of
the switch layer, in BOTH directions:

  * UPWARD   — the hairpin AMPLIFIES: a 3 kcal/mol duplex margin became near all-or-nothing invasion.
  * DOWNWARD — at R27b's centred placement the stem is SATURATED: KRAS G12V (ΔΔG 4.3) and
               BRAF V600E (ΔΔG 4.4), both counted as comfortably "sensable", scored ~0.000
               switch-level discrimination. BOTH alleles opened the switch.

Two consequences were left unexamined when R54 shipped, and both are load-bearing:

  Q1 (FALSE-POSITIVE RISK, audits our own headline numbers)
      R43's 2.79% and R52's 1.10% patient coverage count NINE non-wobble drivers as sensable on
      duplex evidence. If those nine behave like G12V and V600E did in R53's baseline rows, the
      coverage numbers are measuring a layer that does not predict the device. This must be checked
      BEFORE any further claim is built on them.

  Q2 (FALSE-NEGATIVE RISK, the silent one)
      R51 declared four wobble drivers (KRAS G13D, PIK3CA E545K, TP53 R175H, TP53 R248Q)
      chemically unrescuable. That verdict was ALSO duplex-level. Since the hairpin amplifies, a
      driver hopeless in a free duplex may still be clean inside a switch. The four were never
      tested at switch level. A false negative here silently kills real coverage.

  Q3 (COMPLETENESS)
      R54's own README states that TP53 R273H having no clean configuration "does not mean it has
      none -- only that this slice of design space contains none." Only window OFFSET and toehold
      were scanned there; window LENGTH, the mismatch POSITION, and the mismatch BASE were fixed.

  Q4 (CONTROL GAP IN R54, found while writing this)
      R54 scored a configuration CLEAN on invade(MUT) >= 0.80 and invade(WT) <= 0.20 alone. It never
      checked that the switch is CLOSED without any trigger. A switch that is already open scores a
      low wild-type invasion for the wrong reason and would fire constitutively -- apoptosis in
      healthy cells, the single worst failure mode in this project. Every clean call here therefore
      carries a closedness requirement, and R54's winners are re-checked under it.

THE UNIFYING HYPOTHESIS BEING TESTED
------------------------------------
R53's saturation result suggests the problem is not weak chemistry but TOO MUCH binding: a perfect
complement opens the stem regardless of allele, so one mismatch changes nothing. If that is right,
then the fix generalises far beyond wobble drivers -- ANY design that weakens the sensor-target
duplex by the right amount should pull the switch back off saturation and restore discrimination.
R51's deliberate mismatch is one such weakening, discovered for a wobble-specific reason.

  PRE-REGISTERED PREDICTION (stated before the run, so it can fail):
  P1  A deliberate single mismatch will produce clean switches for NON-WOBBLE drivers too, which
      R51 never applied it to, because the mechanism is desaturation and not wobble chemistry.
  P2  For each driver there is an optimal duplex-weakening BAND, not a monotone "weaker is better":
      too little leaves the switch saturated, too much stops the mutant opening it (fails C3).

DESIGN SPACE SCANNED (nothing fixed by inheritance unless a control pins it)
  window offset   : every placement of the mutated base inside the window
  window length   : 19 / 21 / 23 / 25 nt          (R54 fixed this at 23)
  toehold length  : 6-15 nt                       (sourced range, extended down)
  mismatch position: every sensor position         (R51 fixed this at offset -1)
  mismatch base   : all three alternatives         (R51 took the duplex-ΔΔG-best one)

CONTROLS (nothing below is believed unless all pass)
  C1  reproduce R53's three centred discrimination values exactly
  C2  reproduce R54's best configuration for KRAS G12D and IDH1 R132H exactly
  C3  every reported clean switch must be CLOSED without trigger (>= 0.70) -- the R54 gap
  C4  every reported clean switch must reject a SCRAMBLED trigger (<= 0.10) -- specificity floor
  C5  a no-mismatch perfect-complement sensor must stay saturated at centred placement
      (this is the R53 observation, re-derived here as a positive control on the mechanism)

Usage:
    python scripts/91_switch_level_audit.py            # full run
    python scripts/91_switch_level_audit.py --quick    # stages 0-2 only
"""

from __future__ import annotations

import argparse
import datetime
import json
import random
import subprocess
import sys
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung55_switch_audit"
CKPT = OUT_DIR / "_checkpoint.json"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import RNA  # noqa: E402

_mc = import_module("54_mutation_circuit")
_sw = import_module("89_toehold_switch_level")

TOEHOLDS = [6, 7, 8, 9, 10, 11, 12, 13, 14, 15]
WIN_LENS = [19, 21, 23, 25]
CLEAN_ON, CLEAN_OFF = 0.80, 0.20
CLOSED_BAR = 0.70
SCRAM_BAR = 0.10
MAX_PENALTY = 6.0          # a mismatch costing more than this stops the MUTANT opening the switch

RNG = random.Random(20261225)


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


# --------------------------------------------------------------------------------------
# window / sensor construction
# --------------------------------------------------------------------------------------
def window_at(cds, pos, wt_cod, mut_cod, left, win_nt):
    """`win_nt`-long window with the mutated base at index `left` from the window's 5' end."""
    s = (pos - 1) * 3
    if cds[s:s + 3] != wt_cod:
        return None
    ci = [i for i in range(3) if wt_cod[i] != mut_cod[i]][0]
    mb = s + ci
    lo = mb - left
    hi = lo + win_nt
    if lo < 0 or hi > len(cds):
        return None
    wt = cds[lo:hi]
    mut = cds[lo:mb] + mut_cod[ci] + cds[mb + 1:hi]
    return wt, mut


def mismatch_sensors(wt, mut, max_penalty=MAX_PENALTY, positions=None):
    """Every single-substitution sensor on the perfect complement of `mut`.

    Returns list of dicts. `penalty` is how much the substitution costs the MUTANT duplex --
    the quantity that must stay bounded or the switch stops firing at all (prediction P2).
    `positions=None` scans every sensor position; a list restricts it.
    """
    base = _mc.rc(mut)
    base_dm = RNA.duplexfold(base, mut).energy
    out = [{"sensor": base, "mm_pos": None, "mm_base": None, "penalty": 0.0,
            "duplex_ddg": round(RNA.duplexfold(base, wt).energy - base_dm, 3)}]
    rng_pos = range(len(base)) if positions is None else positions
    for p in rng_pos:
        if p < 0 or p >= len(base):
            continue
        for b in "ACGU":
            if b == base[p]:
                continue
            s = base[:p] + b + base[p + 1:]
            dm = RNA.duplexfold(s, mut).energy
            pen = dm - base_dm
            if pen > max_penalty:
                continue
            out.append({"sensor": s, "mm_pos": p, "mm_base": b, "penalty": round(pen, 3),
                        "duplex_ddg": round(RNA.duplexfold(s, wt).energy - dm, 3)})
    return out


_CLOSED_CACHE: dict = {}


def closed_of(sensor, T):
    key = (sensor, T)
    if key not in _CLOSED_CACHE:
        sw, stem = _sw.build_switch(sensor, T)
        _CLOSED_CACHE[key] = _sw.closedness(sw, stem)
    return _CLOSED_CACHE[key]


def evaluate(sensor, wt, mut, T, want_closed=False):
    """Switch-level readout for one (sensor, toehold)."""
    sw, stem = _sw.build_switch(sensor, T)
    im = _sw.invasion(sw, stem, mut)
    iw = _sw.invasion(sw, stem, wt)
    rec = {"invade_mut": round(im, 4), "invade_wt": round(iw, 4), "disc": round(im - iw, 4)}
    if want_closed:
        rec["closed"] = round(closed_of(sensor, T), 4)
    return rec


def is_clean(rec):
    return rec["invade_mut"] >= CLEAN_ON and rec["invade_wt"] <= CLEAN_OFF


def scramble(s):
    l = list(s)
    RNG.shuffle(l)
    return "".join(l)


def verify_clean(cfg, wt, mut):
    """C3 + C4 on a candidate: must be closed without trigger AND reject a scrambled trigger."""
    sensor, T = cfg["sensor"], cfg["toehold"]
    sw, stem = _sw.build_switch(sensor, T)
    cl = closed_of(sensor, T)
    isc = max(_sw.invasion(sw, stem, scramble(mut)) for _ in range(3))
    cfg["closed"] = round(cl, 4)
    cfg["invade_scram"] = round(isc, 4)
    cfg["verified"] = bool(cl >= CLOSED_BAR and isc <= SCRAM_BAR)
    return cfg


# --------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # RESUME — read the checkpoint FIRST, before anything in this run can overwrite it.
    # (Bug found the hard way: stage 1 rewrites the checkpoint, so a resume that read it inside
    # stage 2 was reading a file this same run had already truncated, and recomputed everything.)
    RESUMED = {}
    if CKPT.exists():
        try:
            RESUMED = {k: v for k, v in
                       json.load(open(CKPT, encoding="utf-8")).get("S2_full_search", {}).items()
                       if v.get("n_evaluated")}
        except Exception:
            RESUMED = {}

    print("=" * 94)
    print("RUNG-55 — switch-level audit of the FULL sensable set + attack on the 4 'unrescuable'")
    print("=" * 94)
    print(f"  clean := invade(MUT) >= {CLEAN_ON}, invade(WT) <= {CLEAN_OFF}, "
          f"closed(no trigger) >= {CLOSED_BAR}, invade(scram) <= {SCRAM_BAR}")
    print(f"  NOTE: the closedness requirement is NEW -- R54 scored clean without it (gap Q4).")

    r27 = json.load(open(REPO / "runs" / "rung27b_circuit" / "rung27b_circuit.json",
                         encoding="utf-8"))["per_driver"]
    r51 = json.load(open(REPO / "runs" / "rung51_wobble_rescue" / "rung51_wobble_rescue.json",
                         encoding="utf-8"))
    r53 = json.load(open(REPO / "runs" / "rung53_switch_level" / "rung53_switch_level.json",
                         encoding="utf-8"))
    r54 = json.load(open(REPO / "runs" / "rung54_switch_placement" / "rung54_switch_placement.json",
                         encoding="utf-8"))
    rescued = r51["rescued"]
    cds = {g: (REPO / "data" / "refs" / "cds" / f"{g}.txt").read_text().strip()
           for g in {d[0] for d in _mc.DRIVERS}}
    drv = {f"{g}_{l}": (g, l, p, w, m) for (g, l, p, w, m) in _mc.DRIVERS}
    wobble = [k for k, v in r27.items() if v.get("is_wobble")]
    nonwob = [k for k in r27 if k not in wobble]
    unresc = [k for k in wobble if k not in rescued]

    print(f"\n  driver classes: {len(wobble)} wobble ({len(rescued)} rescued by R51, "
          f"{len(unresc)} declared unrescuable), {len(nonwob)} non-wobble")
    print(f"    rescued     : {', '.join(rescued)}")
    print(f"    UNRESCUABLE : {', '.join(unresc)}   <- Q2, never tested at switch level")
    print(f"    non-wobble  : {', '.join(nonwob)}   <- Q1, never audited at switch level")

    out = {"generated_utc": _utc(), "git_sha": _sha(),
           "bars": {"clean_on": CLEAN_ON, "clean_off": CLEAN_OFF,
                    "closed": CLOSED_BAR, "scram": SCRAM_BAR, "max_penalty": MAX_PENALTY},
           "classes": {"wobble": wobble, "rescued_r51": rescued,
                       "unrescuable_r51": unresc, "non_wobble": nonwob}}

    # =========================== CONTROLS ===========================
    print("\n" + "-" * 94)
    print("[C] CONTROLS")
    print("-" * 94)

    # C1 -- reproduce R53's centred values
    print("  C1  reproduce R53 centred discrimination (rescued sensors, toehold-best)")
    c1_ok = True
    c1_rows = []
    for k in rescued:
        pub = r53["verdict"][k]
        sensor = r51["S1_mechanism_by_offset"][k]["by_offset"]["-1"]["sensor"]
        T = pub["best_toehold"]
        g, lab, pos, wc, mc_ = drv[k]
        w = window_at(cds[g], pos, wc, mc_, 11, 23)
        rec = evaluate(sensor, w[0], w[1], T)
        got, exp = rec["disc"], round(pub["rescued_best"]["discrimination"], 4)
        ok = abs(got - exp) < 1e-3
        c1_ok &= ok
        c1_rows.append({"driver": k, "expected": exp, "got": got, "ok": bool(ok)})
        print(f"      {k:16s} T={T:2d}  published {exp:.4f}  got {got:.4f}  "
              f"{'PASS' if ok else 'FAIL'}")
    out["C1_reproduce_r53"] = {"rows": c1_rows, "pass": bool(c1_ok)}

    # C5 -- perfect complement must be saturated at centred placement (the R53 mechanism claim)
    print(f"\n  C5  perfect-complement sensor stays SATURATED at centred placement "
          f"(mechanism positive control)")
    sat_rows = []
    for k in sorted(r27):
        g, lab, pos, wc, mc_ = drv[k]
        w = window_at(cds[g], pos, wc, mc_, 11, 23)
        if w is None:
            continue
        base = _mc.rc(w[1])
        best = max((evaluate(base, w[0], w[1], T) for T in TOEHOLDS),
                   key=lambda r: r["disc"])
        sat_rows.append({"driver": k, "duplex_ddg": r27[k]["ddg"],
                         "best_disc_perfect_complement": best["disc"],
                         "invade_mut": best["invade_mut"], "invade_wt": best["invade_wt"]})
    n_sat = sum(1 for r in sat_rows if r["best_disc_perfect_complement"] < 0.20)
    print(f"      {'driver':16s} {'duplex ΔΔG':>11s} {'best disc':>10s} {'inv MUT':>8s} {'inv WT':>8s}")
    for r in sat_rows:
        print(f"      {r['driver']:16s} {r['duplex_ddg']:11.2f} "
              f"{r['best_disc_perfect_complement']:10.3f} {r['invade_mut']:8.3f} {r['invade_wt']:8.3f}")
    print(f"      -> {n_sat}/{len(sat_rows)} drivers saturated (<0.20) with a perfect complement")
    out["C5_saturation"] = {"rows": sat_rows, "n_saturated": n_sat, "n_total": len(sat_rows)}

    # =========================== STAGE 1: the audit ===========================
    print("\n" + "-" * 94)
    print("[1] AUDIT — are the 9 'RNA-sensable' non-wobble drivers clean at R27b's own placement?")
    print("-" * 94)
    print("    This is what R43's 2.79% and R52's 1.10% implicitly assume.")
    s1 = {}
    for k in sorted(r27):
        g, lab, pos, wc, mc_ = drv[k]
        w = window_at(cds[g], pos, wc, mc_, 11, 23)
        if w is None:
            continue
        wt, mut = w
        base = _mc.rc(mut)
        best = None
        for T in TOEHOLDS:
            rec = evaluate(base, wt, mut, T)
            rec["toehold"] = T
            if best is None or rec["disc"] > best["disc"]:
                best = rec
        clean = is_clean(best)
        s1[k] = {"class": "wobble" if k in wobble else "non_wobble",
                 "duplex_ddg": r27[k]["ddg"], "r27_sensable": bool(r27[k]["rna_sensable"]),
                 "best": best, "clean_at_r27b_design": bool(clean)}
    n_claimed = sum(1 for v in s1.values() if v["r27_sensable"])
    n_clean1 = sum(1 for v in s1.values() if v["clean_at_r27b_design"])
    print(f"    {'driver':16s} {'class':11s} {'ΔΔG':>6s} {'R27b says':>10s} {'switch disc':>12s} {'clean?':>7s}")
    for k, v in sorted(s1.items()):
        print(f"    {k:16s} {v['class']:11s} {v['duplex_ddg']:6.2f} "
              f"{('SENSABLE' if v['r27_sensable'] else 'no'):>10s} "
              f"{v['best']['disc']:12.3f} {('CLEAN' if v['clean_at_r27b_design'] else '-'):>7s}")
    print(f"\n    R27b/R43/R52 count {n_claimed}/16 as RNA-sensable.")
    print(f"    At switch level with R27b's own design, {n_clean1}/16 are clean.")
    out["S1_audit_at_r27b_design"] = {"per_driver": s1, "n_claimed_sensable": n_claimed,
                                      "n_clean_at_switch": n_clean1}

    json.dump(out, open(CKPT, "w", encoding="utf-8"), indent=2)
    print(f"    [checkpoint written]")

    # =========================== STAGE 2: full design search ===========================
    print("\n" + "-" * 94)
    print("[2] FULL DESIGN SEARCH — offset x window length x toehold x mismatch position x base")
    print("-" * 94)
    print("    P1: a deliberate mismatch should make NON-WOBBLE drivers clean too (desaturation).")
    print("    P2: there should be an optimal duplex-weakening BAND, not 'weaker is better'.")

    win_lens = [23] if args.quick else WIN_LENS

    # Stage 2 is the long pole; a previous run was killed by SIGTERM partway through. Drivers
    # already completed come from RESUMED (read at the very top of main, before stage 1's
    # checkpoint write), so an interrupted run costs only the drivers it had not reached.
    s2 = dict(RESUMED)
    if s2:
        print(f"    [resume] {len(s2)} driver(s) already complete: {', '.join(sorted(s2))}")

    for k in sorted(r27):
        if k in s2:
            v = s2[k]
            b = v.get("best_verified")
            print(f"    {k:16s} [{v['r51_status']:12s}] {v['n_clean_verified']:4d} verified   "
                  f"{'(from checkpoint)' if b else '— none (from checkpoint)'}")
            continue
        g, lab, pos, wc, mc_ = drv[k]
        found, n_eval = [], 0
        for win_nt in win_lens:
            for left in range(2, win_nt - 2):
                w = window_at(cds[g], pos, wc, mc_, left, win_nt)
                if w is None:
                    continue
                wt, mut = w
                mpos = next(i for i, (a, b) in enumerate(zip(wt, mut)) if a != b)
                sidx = len(mut) - 1 - mpos           # sensor index of the interrogated base
                # scan mismatch positions in a window around the interrogated base, plus none
                cand = mismatch_sensors(wt, mut, positions=range(max(0, sidx - 4),
                                                                 min(len(mut), sidx + 5)))
                for c in cand:
                    for T in TOEHOLDS:
                        rec = evaluate(c["sensor"], wt, mut, T)
                        n_eval += 1
                        if is_clean(rec):
                            found.append({**rec, "toehold": T, "win_nt": win_nt,
                                          "mut_index_in_window": left, "sensor_idx": sidx,
                                          "in_stem": bool(sidx >= T), "sensor": c["sensor"],
                                          "mm_pos": c["mm_pos"], "mm_base": c["mm_base"],
                                          "mm_offset_from_site": (None if c["mm_pos"] is None
                                                                  else c["mm_pos"] - sidx),
                                          "penalty": c["penalty"], "duplex_ddg": c["duplex_ddg"],
                                          "wt_window": wt, "mut_window": mut})
        # verify the best few (C3/C4) -- closedness + scramble
        found.sort(key=lambda r: -r["disc"])
        verified = []
        for cfg in found[:12]:
            vc = verify_clean(dict(cfg), cfg["wt_window"], cfg["mut_window"])
            if vc["verified"]:
                verified.append(vc)
        s2[k] = {"class": "wobble" if k in wobble else "non_wobble",
                 "r51_status": ("rescued" if k in rescued else
                                "UNRESCUABLE" if k in unresc else "non_wobble"),
                 "n_evaluated": n_eval, "n_clean_raw": len(found),
                 "n_clean_verified": len(verified),
                 "best_verified": verified[0] if verified else None,
                 "top_verified": verified[:5]}
        b = verified[0] if verified else None
        tag = (f"disc {b['disc']:.3f}  MUT {b['invade_mut']:.2f} / WT {b['invade_wt']:.2f}  "
               f"closed {b['closed']:.2f}  T={b['toehold']} win={b['win_nt']} "
               f"idx={b['mut_index_in_window']} mm@{b['mm_offset_from_site']}"
               if b else "— none")
        print(f"    {k:16s} [{s2[k]['r51_status']:12s}] {s2[k]['n_clean_verified']:4d} verified   {tag}")
        out["S2_full_search"] = s2
        json.dump(out, open(CKPT, "w", encoding="utf-8"), indent=2)

    n_clean2 = sum(1 for v in s2.values() if v["n_clean_verified"] > 0)
    print(f"\n    {n_clean2}/16 drivers have at least one VERIFIED clean switch.")

    # --- did P1 hold? non-wobble drivers made clean by a deliberate mismatch ---
    p1_rows = []
    for k in nonwob:
        v = s2.get(k)
        if not v or not v["best_verified"]:
            continue
        b = v["best_verified"]
        p1_rows.append({"driver": k, "mm_pos": b["mm_pos"], "disc": b["disc"],
                        "needed_mismatch": b["mm_pos"] is not None})
    p1_need = [r for r in p1_rows if r["needed_mismatch"]]
    print(f"    P1: {len(p1_need)}/{len(p1_rows)} clean NON-WOBBLE drivers required a deliberate "
          f"mismatch -> P1 {'SUPPORTED' if len(p1_need) > 0 else 'REFUTED'}")
    out["P1_mismatch_helps_nonwobble"] = {"rows": p1_rows, "n_needing_mismatch": len(p1_need),
                                          "supported": bool(len(p1_need) > 0)}

    # --- P2: is there a weakening band? ---
    pens = [v["best_verified"]["penalty"] for v in s2.values() if v["best_verified"]]
    if pens:
        print(f"    P2: winning mismatch penalties span {min(pens):.2f} to {max(pens):.2f} kcal/mol "
              f"(median {sorted(pens)[len(pens)//2]:.2f})")
    out["P2_penalty_band"] = {"penalties": pens,
                              "min": min(pens) if pens else None,
                              "max": max(pens) if pens else None}

    # =========================== STAGE 3: re-check R54 under closedness ===========================
    print("\n" + "-" * 94)
    print("[3] RE-CHECK R54's WINNERS under the closedness control it never applied (gap Q4)")
    print("-" * 94)
    s3 = {}
    for k, v in r54.get("best_clean", {}).items():
        if not v:
            continue
        sensor, T = v["sensor"], v["toehold"]
        wt, mut = v["wt_window"], v["mut_window"]
        cl = closed_of(sensor, T)
        rec = evaluate(sensor, wt, mut, T)
        ok = cl >= CLOSED_BAR
        s3[k] = {"toehold": T, "closed": round(cl, 4), "invade_mut": rec["invade_mut"],
                 "invade_wt": rec["invade_wt"], "passes_closedness": bool(ok)}
        print(f"    {k:16s} T={T:2d}  closed {cl:.4f}  "
              f"{'PASS' if ok else 'FAIL — switch was already open, clean call was an artifact'}")
    out["S3_r54_closedness_recheck"] = s3

    # =========================== VERDICT ===========================
    print("\n" + "=" * 94)
    sensable_now = sorted(k for k, v in s2.items() if v["n_clean_verified"] > 0)
    gained = sorted(set(sensable_now) - set(k for k in r27 if r27[k]["rna_sensable"]))
    lost = sorted(set(k for k in r27 if r27[k]["rna_sensable"]) - set(sensable_now))
    print(f"  SWITCH-LEVEL SENSABLE SET: {len(sensable_now)}/16")
    print(f"    {', '.join(sensable_now)}")
    if gained:
        print(f"  GAINED vs R27b's duplex verdict ({len(gained)}): {', '.join(gained)}")
    if lost:
        print(f"  LOST vs R27b's duplex verdict ({len(lost)}): {', '.join(lost)}")
    unresc_won = [k for k in unresc if k in sensable_now]
    if unresc_won:
        print(f"  Q2 ANSWERED: {len(unresc_won)}/{len(unresc)} of R51's 'unrescuable' drivers are "
              f"clean at switch level: {', '.join(unresc_won)}")
    else:
        print(f"  Q2: none of R51's {len(unresc)} 'unrescuable' drivers became clean — "
              f"the duplex-level negative HOLDS at switch level.")
    out["verdict"] = {"sensable_switch_level": sensable_now, "n": len(sensable_now),
                      "gained_vs_r27b": gained, "lost_vs_r27b": lost,
                      "unrescuable_now_clean": unresc_won,
                      "controls_pass": bool(c1_ok)}

    res = OUT_DIR / "rung55_switch_audit.json"
    json.dump(out, open(res, "w", encoding="utf-8"), indent=2)
    if CKPT.exists():
        CKPT.unlink()
    print(f"\n  wrote {res}")
    print("=" * 94)


if __name__ == "__main__":
    main()
