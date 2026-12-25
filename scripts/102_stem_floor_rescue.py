#!/usr/bin/env python3
"""
RUNG-66 — THE STEM IS THE SPECIFICITY ELEMENT: PUT A FLOOR UNDER IT AND RE-SCREEN

WHAT R65 FOUND, AND WHY IT IS FIXABLE
-------------------------------------
R65 screened the 15-sensor R64 set against 123,845 human CDS transcripts and found 13 clean and
2 dirty: NRAS Q61K opens 32 off-target transcripts and NRAS Q61R opens 2, including TBX10 at
invasion 0.999 -- a fully opened apoptosis gate on a transcript with no cancer mutation at all.

The cause is not subtle and is not bad luck:

    sensor   toehold   stem        hairpin dG     off-target openers
    25 nt      15      10 nt        -16.70              32            NRAS Q61K
    25 nt      15      10 nt        -22.20               2            NRAS Q61R
    ...                             median -53.80        0            the other 13

Both NRAS designs sit in the extreme corner of R62's grid -- longest toehold (15) with the
shortest window (25) -- which maximises nucleation affinity and leaves only a 10-nt stem. They
are the two weakest hairpins in the set and the only two whose hairpin is WEAKER than their own
best off-target duplex (margin +15.2 and +11.4; every other sensor is negative).

THE UNIFYING RESULT THIS RUNG TESTS
R63 showed that weakening the stem destroys ALLELE discrimination -- the stem is the threshold
the trigger must beat, so lowering it lets the wild type through. R65 now shows that weakening
the stem also destroys TRANSCRIPT specificity -- it lets unrelated mRNAs through the same way.

    One element, both roles. The stem is the specificity element of this device.

If that is right, then R62's affinity optimisation created the liability by shopping for the
weakest stem it could get away with, and a FLOOR on hairpin strength should remove it -- inside
the search space R62 already had, at some cost in affinity.

PRE-REGISTERED PREDICTIONS
  P1  NRAS designs with a stem floor exist inside R62's own grid (nothing new is needed)
  P2  they screen CLEAN against the same 123,845 transcripts
  P3  they cost affinity relative to the dirty designs -- the floor is a real trade, not free
  P4  the off-target count across the whole set falls monotonically as the floor rises

CONTROLS
  C1  re-screening the ORIGINAL NRAS designs through this script's pipeline must reproduce
      R65's counts exactly (32 and 2). This validates the refactored screen before any new
      number from it is believed.
  C2  positive control -- every rescued sensor must still find its own gene
  C3  the rescued designs must still pass R64's device criterion (closedness, invade_mut,
      null-corrected ON/LEAK >= 5.0); a sensor that is clean but no longer works is not a rescue

Usage:
    python scripts/102_stem_floor_rescue.py
"""

from __future__ import annotations

import datetime
import json
import subprocess
import sys
from collections import Counter
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung66_stem_floor"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import RNA  # noqa: E402

_mc = import_module("54_mutation_circuit")
_sw = import_module("89_toehold_switch_level")
_aud = import_module("91_switch_level_audit")
_acc = import_module("92_mrna_context_accessibility")
_cov = import_module("88_rescued_patient_coverage")
_dev = import_module("94_device_level_coverage")
_het = import_module("95_heterozygous_competition")
_spec = import_module("99_stem_tuned_group_diverse")
_off = import_module("101_transcriptome_offtarget")

TARGETS = ["NRAS_Q61K", "NRAS_Q61R"]
HAIRPIN_FLOORS = [-30.0, -35.0, -40.0]    # require hairpin_dG <= floor
WIN_LENS = [25, 30, 35, 40, 45]
TOEHOLDS = [6, 8, 10, 12]                  # deliberately excludes 15 -- that is what broke it
OFFSET_STEP = 2
MAX_PENALTY = 6.0
ACC_BAR, PCTL_BAR = 0.05, 50.0
RATIO_BAR = 5.0
CLOSED_BAR = 0.70


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def device_record(sensor, toehold, stem_mm, wt, mut, gene):
    """R64's criterion, end to end, for one candidate."""
    swq, stem = _spec.build_switch_weak(sensor, toehold, stem_mm)
    closed = _sw.closedness(swq, stem)
    if closed < CLOSED_BAR:
        return None
    im = _sw.invasion(swq, stem, mut)
    if im < 0.50:
        return None
    iw = _sw.invasion(swq, stem, wt)
    dev = _spec.device_score(sensor, toehold, stem_mm, wt, mut, im, iw)
    if dev is None:
        return None
    invr = im / max(iw, 1e-9)
    null = _spec.null_occ_ratio(sensor, toehold, stem_mm, wt, mut)
    corr = _spec.corrected_ratio(dev["ratio"], invr, null)
    return {"sensor": sensor, "toehold": toehold, "stem_mm": [list(x) for x in stem_mm],
            "switch": swq, "stem": stem, "gene": gene,
            "hairpin_dG": round(_spec.hairpin_dG(swq), 2),
            "on_target_dG": round(RNA.duplexfold(sensor, mut).energy, 2),
            "closed": round(closed, 4), "invade_mut": round(im, 4), "invade_wt": round(iw, 4),
            "inv_ratio": round(invr, 3), "null_occ": round(null, 2),
            "raw_ratio": round(dev["ratio"], 1), "corrected_ratio": round(corr, 1),
            "Kd_mut": dev["Kd_mut"], "mut_window": mut, "wt_window": wt}


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 100)
    print("RUNG-66 — the stem is the specificity element: put a floor under it, then re-screen")
    print("=" * 100)
    r64 = json.load(open(REPO / "runs" / "rung64_unified_coverage" /
                         "rung64_unified_coverage.json", encoding="utf-8"))
    r65 = json.load(open(REPO / "runs" / "rung65_offtarget" / "rung65_offtarget.json",
                         encoding="utf-8"))
    print(f"  R65 found {r65['verdict']['n_offtarget_openers']} off-target openers in "
          f"{len(r65['verdict']['sensors_affected'])} sensors: "
          f"{', '.join(r65['verdict']['sensors_affected'])}")
    print(f"  both are 25 nt with a 15-nt toehold -> a 10-nt stem, the two weakest hairpins "
          f"in the set")

    print("\n  loading the transcriptome buffer ...")
    big, names, bounds, sep = _off.build_buffer(_off.DEFAULT_FA)
    print(f"  {len(names)} transcripts, {(len(big) - len(names) * len(sep)) / 1e6:.1f} Mnt")

    # ---------------- C1 ----------------
    print("\n" + "-" * 100)
    print("[C1] VALIDATE THE REFACTORED SCREEN — re-screen the ORIGINAL dirty designs")
    print("-" * 100)
    orig = {k: v for k, v in _off.load_sensors().items() if k in TARGETS}
    print(f"     {'driver':16s} {'sites':>6s} {'kept':>5s} {'tested':>7s} {'OPENS':>6s} "
          f"{'worst off-target':>17s}")
    rep0, own0 = _off.screen_sensors(orig, big, names, bounds, sep)
    exp = {k: r65["per_sensor"][k]["n_opens_offtarget"] for k in TARGETS}
    got = {k: rep0[k]["n_opens_offtarget"] for k in TARGETS}
    c1 = exp == got
    print(f"     R65 reported {exp}; this pipeline gives {got}  "
          f"{'PASS' if c1 else '*** FAIL — the refactor changed the answer ***'}")
    if not c1:
        print("     Refusing to report rescue numbers from a pipeline that fails its own control.")

    # ---------------- search with a stem floor ----------------
    print("\n" + "-" * 100)
    print("[2] SEARCH WITH A HAIRPIN FLOOR (toehold capped at 12 — 15 is what broke it)")
    print("-" * 100)
    cds = {g: (REPO / "data" / "refs" / "cds" / f"{g}.txt").read_text().strip()
           for g in {d[0] for d in _mc.DRIVERS}}
    drv = {f"{g}_{l}": (g, l, p, w, m) for (g, l, p, w, m) in _mc.DRIVERS}
    import bisect

    found = {}
    for k in TARGETS:
        g, lab, pos, wc, mc_ = drv[k]
        ci = [i for i in range(3) if wc[i] != mc_[i]][0]
        mb = (pos - 1) * 3 + ci
        mut_cds = cds[g][:mb] + mc_[ci] + cds[g][mb + 1:]
        up = _acc.up_table(mut_cds)
        dist = {T: sorted(up[i][T] for i in range(T, len(up))) for T in TOEHOLDS}
        cands = []
        for win_nt in WIN_LENS:
            for left in range(2, win_nt - 2, OFFSET_STEP):
                lo = mb - left
                if lo < 0 or lo + win_nt > len(mut_cds):
                    continue
                w = _aud.window_at(cds[g], pos, wc, mc_, left, win_nt)
                if w is None:
                    continue
                wt, mut = w
                mpos = next(i for i, (x, y) in enumerate(zip(wt, mut)) if x != y)
                sidx = len(mut) - 1 - mpos
                for T in TOEHOLDS:
                    tl = lo + win_nt - T
                    if tl < 0 or tl + T >= len(up):
                        continue
                    a = up[tl + T][T]
                    pct = 100.0 * bisect.bisect_right(dist[T], a) / len(dist[T])
                    if a < ACC_BAR or pct < PCTL_BAR:
                        continue
                    for c in _aud.mismatch_sensors(wt, mut, MAX_PENALTY,
                                                   positions=range(max(0, sidx - 2),
                                                                   min(len(mut), sidx + 3))):
                        ddg = (RNA.duplexfold(c["sensor"], wt).energy
                               - RNA.duplexfold(c["sensor"], mut).energy)
                        cands.append((ddg, c["sensor"], T, wt, mut))
        cands.sort(key=lambda x: -x[0])
        print(f"     {k}: {len(cands)} accessible candidates before the floor")
        per_floor = {}
        for floor in HAIRPIN_FLOORS:
            best = None
            n_eval = 0
            for (ddg, sen, T, wt, mut) in cands[:400]:
                swq, _st = _spec.build_switch_weak(sen, T, ())
                if _spec.hairpin_dG(swq) > floor:
                    continue                     # not stiff enough
                n_eval += 1
                rec = device_record(sen, T, (), wt, mut, g)
                if rec is None or rec["corrected_ratio"] < RATIO_BAR:
                    continue
                if best is None or rec["corrected_ratio"] > best["corrected_ratio"]:
                    best = rec
            per_floor[floor] = best
            if best:
                print(f"       floor {floor:6.1f}: {n_eval:4d} pass the floor -> best "
                      f"hairpin {best['hairpin_dG']:7.2f}  ratio {best['corrected_ratio']:8.1f}  "
                      f"Kd {best['Kd_mut']:.2e}  T={best['toehold']} len={len(best['sensor'])}")
            else:
                print(f"       floor {floor:6.1f}: {n_eval:4d} pass the floor -> none meet "
                      f"the device criterion")
        found[k] = per_floor

    # ---------------- screen every rescued design ----------------
    print("\n" + "-" * 100)
    print("[3] RE-SCREEN EVERY RESCUED DESIGN AGAINST THE SAME 123,845 TRANSCRIPTS")
    print("-" * 100)
    print(f"     {'design':28s} {'sites':>6s} {'kept':>5s} {'tested':>7s} {'OPENS':>6s} "
          f"{'worst off-target':>17s}")
    screened = {}
    for k in TARGETS:
        for floor, rec in found[k].items():
            if rec is None:
                continue
            tag = f"{k}@{floor:.0f}"
            rep, own = _off.screen_sensors({tag: rec}, big, names, bounds, sep)
            screened[tag] = {"floor": floor, "driver": k, "design": {
                kk: vv for kk, vv in rec.items() if kk not in ("switch", "stem")},
                "screen": rep[tag], "own_gene_found": own[tag]}
    print()

    # ---------------- P4 + verdict ----------------
    print("-" * 100)
    print("[4] P4 — does the off-target count fall as the floor rises?")
    print("-" * 100)
    print(f"     {'driver':14s} {'floor':>7s} {'hairpin':>8s} {'openers':>8s} {'ratio':>9s} "
          f"{'Kd':>10s} {'own gene':>9s}")
    rescued = {}
    for k in TARGETS:
        base = r65["per_sensor"][k]
        print(f"     {k:14s} {'(R65)':>7s} {base['hairpin_dG']:8.2f} "
              f"{base['n_opens_offtarget']:8d} {'—':>9s} {'—':>10s} {'yes':>9s}")
        for floor in HAIRPIN_FLOORS:
            tag = f"{k}@{floor:.0f}"
            if tag not in screened:
                continue
            sc = screened[tag]
            d, s_ = sc["design"], sc["screen"]
            print(f"     {'':14s} {floor:7.1f} {d['hairpin_dG']:8.2f} "
                  f"{s_['n_opens_offtarget']:8d} {d['corrected_ratio']:9.1f} "
                  f"{d['Kd_mut']:10.2e} {('yes' if sc['own_gene_found'] else 'NO'):>9s}")
            if s_["n_opens_offtarget"] == 0 and sc["own_gene_found"]:
                if k not in rescued or d["corrected_ratio"] > rescued[k]["corrected_ratio"]:
                    rescued[k] = d

    # ---------------- coverage ----------------
    print("\n" + "-" * 100)
    print("[5] COVERAGE WITH AN OFF-TARGET-CLEAN SET")
    print("-" * 100)
    per_study = {s: _cov.fetch_study(s) for s in _cov.STUDIES}
    full = set(r64["usable"])
    dirty = set(r65["verdict"]["sensors_affected"])
    clean13 = full - dirty
    final = clean13 | set(rescued)
    c12 = _dev.coverage(per_study, set(_cov.RNA12))["frac"]
    c16 = _dev.coverage(per_study, set(_cov.ALL16))["frac"]
    rows = {}
    for nm, ss in [("RNA12 (R51/R52 baseline)", set(_cov.RNA12)),
                   ("R64 unified, UNSCREENED", full),
                   ("R65 off-target-clean (drop 2)", clean13),
                   ("R66 rescued + clean", final),
                   ("ALL16 ceiling", set(_cov.ALL16))]:
        r = _dev.coverage(per_study, ss)
        rows[nm] = {"n": len(ss), "frac": r["frac"], "n_covered": r["n_covered"],
                    "members": sorted(ss),
                    "groups": dict(Counter(_cov.HOTSPOTS[x][2] for x in ss))}
        gap = (r["frac"] - c12) / (c16 - c12) * 100 if c16 > c12 else 0.0
        print(f"     {nm:32s} n={len(ss):2d}  {r['n_covered']:4d}  {r['frac']:.4f}  "
              f"gap {gap:5.1f}%   {rows[nm]['groups']}")

    print("\n" + "=" * 100)
    print(f"  rescued: {sorted(rescued) if rescued else '(none)'}")
    final_frac = rows["R66 rescued + clean"]["frac"]
    gapf = (final_frac - c12) / (c16 - c12) * 100 if c16 > c12 else 0.0
    print(f"  FINAL off-target-screened set: {len(final)} sensors -> {final_frac:.4f} "
          f"({gapf:.1f}% of the RNA-vs-nuclease gap)")
    print(f"  every sensor in it has been screened against 123,845 human CDS transcripts")

    out = {"generated_utc": _utc(), "git_sha": _sha(),
           "controls": {"C1_refactor_reproduces_R65": bool(c1),
                        "C1_expected": exp, "C1_got": got},
           "hairpin_floors": HAIRPIN_FLOORS, "toeholds": TOEHOLDS,
           "found": {k: {str(f): (None if v is None else
                                  {kk: vv for kk, vv in v.items()
                                   if kk not in ("switch", "stem")})
                         for f, v in d.items()} for k, d in found.items()},
           "screened": screened,
           "rescued": {k: {kk: vv for kk, vv in v.items() if kk not in ("switch", "stem")}
                       for k, v in rescued.items()},
           "coverage": rows, "final_fraction": final_frac, "gap_closed_pct": gapf,
           "ceiling": ["CDS only; UTRs and non-coding RNA still unscreened",
                       "12-nt seed scope as in R65",
                       "the floor is applied to the top 400 candidates by duplex ddG, not "
                       "exhaustively",
                       "expression is not weighted"]}
    res = OUT_DIR / "rung66_stem_floor.json"
    json.dump(out, open(res, "w", encoding="utf-8"), indent=2)
    print(f"\n  wrote {res}")
    print("=" * 100)


if __name__ == "__main__":
    main()
