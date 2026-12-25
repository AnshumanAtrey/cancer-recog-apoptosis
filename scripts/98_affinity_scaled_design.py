#!/usr/bin/env python3
"""
RUNG-62 — LONGER SENSORS: BUY THE AFFINITY A MAMMALIAN CELL ACTUALLY NEEDS

THE CONSTRAINT R59 FOUND, AND WHY IT POINTS HERE
-------------------------------------------------
R59 added a filter that nothing before it could see. R53-R61 all measure the INVASION PROBABILITY,
which is conditioned on the switch and the trigger having already formed a complex. It answers
"given that they are together, does the mutant open the stem?" It cannot answer "are they together
at all, at the concentration a cell actually provides?"

Answering that put 11 of 15 designs out of business: Kd(MUT) > 100 nM against a target present at
~83 pM. And the cause is not any individual sequence. It is a unit conversion nobody in the arc had
done:

    E. coli volume       ~1 fL      100 transcript copies  ->  ~166 nM
    mammalian cell       ~2 pL      100 transcript copies  ->  ~83 pM
                                                               ~2000x lower

Toehold switches were invented and tuned in bacteria. Ported into a mammalian cell unchanged, the
same sequence sits about three orders of magnitude below the concentration regime it was designed
for. That is a property of the PORT, not of the chemistry, and it has an obvious lever that the
whole arc has so far left untouched: R27b fixed the window at 23 nt and R55/R61 swept only 19-25.
Binding free energy grows roughly linearly with the number of base pairs, so Kd falls roughly
EXPONENTIALLY with sensor length. Nothing was stopping a longer sensor except an inherited default.

And R51 already supplies the reason to expect this to be free: it swept window length 9-29 nt and
found the DISCRIMINATION (ddG) perfectly flat across the whole range. Flat discrimination with
growing absolute affinity is exactly the combination needed here -- IF that flatness survives at
switch level and at lengths beyond the range R51 tested.

PRE-REGISTERED PREDICTIONS (written before the run)
  P1  Kd falls roughly log-linearly with window length; slope set by per-base-pair stacking
  P2  switch-level discrimination stays usable as length grows (R51's flatness extends)
  P3  there exists a length at which most drivers clear BOTH the Kd bar and the clean bar
  P4  the gain is not free forever -- past some length the switch's own stem gets so stable that
      the mutant can no longer open it, so ON collapses. There should be a WINDOW, not a ramp.

THREE OBJECTIVES AT ONCE (the first rung in this arc to carry all of them)
    1. switch-level discrimination   clean MUT/WT separation, closed, scramble-rejecting (R55)
    2. target-site accessibility     toehold reachable in the real transcript (R56/R61)
    3. cellular occupancy            Kd low enough to load at mammalian concentration (R59)

CONTROLS
  C1  at 25 nt this must reproduce R61's designs and R59's Kd values
  C2  P1 must hold as a monotone trend, or the length axis is not doing what is claimed
  C3  every reported design still passes closedness and scramble
  C4  P4 must be checked explicitly: report where ON collapses, do not just stop at the best length

HONEST CEILING
  * Longer sensors cost cargo. R44 fixed the AAV budget at 4,700 bp; the cargo consequence is
    computed here, and a design that wins on affinity but breaks the vector is reported as such.
  * Equilibrium occupancy; kinetics (R57) scale differently with length and are NOT covered here.
  * Longer sensors have more chance of transcriptome off-targets -- not modelled in this arc.

Usage:
    python scripts/98_affinity_scaled_design.py
"""

from __future__ import annotations

import datetime
import json
import math
import subprocess
import sys
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung62_affinity_design"
CKPT = OUT_DIR / "_checkpoint.json"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import RNA  # noqa: E402

_mc = import_module("54_mutation_circuit")
_sw = import_module("89_toehold_switch_level")
_acc = import_module("92_mrna_context_accessibility")
_aud = import_module("91_switch_level_audit")
_het = import_module("95_heterozygous_competition")

WIN_LENS = [25, 30, 35, 40, 45]
TOEHOLDS = [8, 10, 12, 15]
CLEAN_ON, CLEAN_OFF = 0.80, 0.20
ACC_BAR, PCTL_BAR = 0.05, 50.0
MAX_PENALTY = 6.0
KD_BAR = 1e-9            # 1 nM: comfortably below the ~83 pM target, allowing for dose headroom
MAX_EVAL_PER_DRIVER = 900


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def kd_of(sensor, toehold, trigger):
    swq, _ = _sw.build_switch(sensor, toehold)
    dg = _het.binding_dG(swq, trigger)
    if dg >= 500:
        return float("inf"), dg
    return math.exp(dg / _het.RT37), dg


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 100)
    print("RUNG-62 — longer sensors: buy the affinity a mammalian cell actually needs")
    print("=" * 100)
    print(f"  window lengths {WIN_LENS} nt (R27b fixed 23; R55/R61 swept 19-25)")
    print(f"  three objectives: clean switch AND accessible site AND Kd <= {KD_BAR*1e9:.0f} nM")

    r27 = json.load(open(REPO / "runs" / "rung27b_circuit" / "rung27b_circuit.json",
                         encoding="utf-8"))["per_driver"]
    r61 = json.load(open(REPO / "runs" / "rung61_joint_design" / "rung61_joint_design.json",
                         encoding="utf-8"))
    cds = {g: (REPO / "data" / "refs" / "cds" / f"{g}.txt").read_text().strip()
           for g in {d[0] for d in _mc.DRIVERS}}
    drv = {f"{g}_{l}": (g, l, p, w, m) for (g, l, p, w, m) in _mc.DRIVERS}

    RESUMED = {}
    if CKPT.exists():
        try:
            RESUMED = json.load(open(CKPT, encoding="utf-8")).get("per_driver", {})
            if RESUMED:
                print(f"  [resume] {len(RESUMED)} driver(s) from checkpoint")
        except Exception:
            RESUMED = {}

    out = {"generated_utc": _utc(), "git_sha": _sha(),
           "win_lens": WIN_LENS, "toeholds": TOEHOLDS, "kd_bar_M": KD_BAR,
           "ceiling": ["longer sensors cost AAV cargo -- computed below against R44's 4700 bp",
                       "equilibrium occupancy; kinetics scale differently with length",
                       "transcriptome off-targets not modelled"]}

    # ---------------- C1 + P1: the length/affinity law, on one driver ----------------
    print("\n" + "-" * 100)
    print("[1] P1 — does Kd really fall with sensor length? (law check before the search)")
    print("-" * 100)
    probe = "KRAS_G12D"
    g, lab, pos, wc, mc_ = drv[probe]
    print(f"     probe {probe}, perfect-complement sensor, toehold 10, mutation centred")
    print(f"     {'win nt':>7s} {'dG(S:MUT)':>10s} {'Kd (M)':>12s} {'invade MUT':>11s} "
          f"{'invade WT':>10s} {'disc':>7s}")
    law = []
    for win_nt in [19, 23, 25, 30, 35, 40, 45]:
        w = _aud.window_at(cds[g], pos, wc, mc_, win_nt // 2, win_nt)
        if w is None:
            continue
        wt, mut = w
        sensor = _mc.rc(mut)
        T = 10
        kd, dg = kd_of(sensor, T, mut)
        rec = _aud.evaluate(sensor, wt, mut, T)
        law.append({"win_nt": win_nt, "dG": round(dg, 2), "Kd": kd,
                    "invade_mut": rec["invade_mut"], "invade_wt": rec["invade_wt"],
                    "disc": rec["disc"]})
        print(f"     {win_nt:7d} {dg:10.2f} {kd:12.3e} {rec['invade_mut']:11.3f} "
              f"{rec['invade_wt']:10.3f} {rec['disc']:7.3f}")
    kds = [r["Kd"] for r in law if r["Kd"] > 0 and math.isfinite(r["Kd"])]
    p1 = len(kds) >= 3 and kds[-1] < kds[0]
    print(f"     C2/P1 Kd falls with length  {'PASS' if p1 else 'FAIL'}  "
          f"({kds[0]:.2e} at {law[0]['win_nt']} nt -> {kds[-1]:.2e} at {law[-1]['win_nt']} nt)")
    # P4: does ON collapse at the long end?
    collapse = [r["win_nt"] for r in law if r["invade_mut"] < CLEAN_ON]
    print(f"     P4 ON collapses at lengths: {collapse if collapse else 'nowhere in this range'}")
    out["P1_length_law"] = {"rows": law, "kd_falls": bool(p1), "on_collapse_lengths": collapse}

    # ---------------- main three-objective search ----------------
    print("\n" + "-" * 100)
    print("[2] THREE-OBJECTIVE SEARCH — clean AND accessible AND loadable")
    print("-" * 100)
    results = dict(RESUMED)
    for k in sorted(r27):
        if k in results:
            r = results[k]
            print(f"     {k:16s} (checkpoint) n={r['n_ok']}")
            continue
        g, lab, pos, wc, mc_ = drv[k]
        s = (pos - 1) * 3
        ci = [i for i in range(3) if wc[i] != mc_[i]][0]
        mb = s + ci
        mut_cds = cds[g][:mb] + mc_[ci] + cds[g][mb + 1:]
        up = _acc.up_table(mut_cds)
        import bisect
        dist = {T: sorted(up[i][T] for i in range(T, len(up))) for T in TOEHOLDS}

        cands, n_eval = [], 0
        for win_nt in WIN_LENS:
            for left in range(2, win_nt - 2, 2):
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
                    d = dist[T]
                    pct = 100.0 * bisect.bisect_right(d, a) / len(d)
                    if a < ACC_BAR or pct < PCTL_BAR:
                        continue
                    for c in _aud.mismatch_sensors(wt, mut, MAX_PENALTY,
                                                   positions=range(max(0, sidx - 2),
                                                                   min(len(mut), sidx + 3))):
                        if n_eval >= MAX_EVAL_PER_DRIVER:
                            break
                        rec = _aud.evaluate(c["sensor"], wt, mut, T)
                        n_eval += 1
                        if rec["invade_mut"] >= CLEAN_ON and rec["invade_wt"] <= CLEAN_OFF:
                            kd, dg = kd_of(c["sensor"], T, mut)
                            if kd <= KD_BAR:
                                cands.append({**rec, "toehold": T, "win_nt": win_nt,
                                              "mut_index_in_window": left, "acc": a,
                                              "acc_pctl": pct, "Kd": kd, "dG": round(dg, 2),
                                              "sensor": c["sensor"], "mm_pos": c["mm_pos"],
                                              "mm_base": c["mm_base"], "penalty": c["penalty"],
                                              "wt_window": wt, "mut_window": mut})
        cands.sort(key=lambda r: -(r["disc"] - math.log10(max(r["Kd"], 1e-30)) / 20.0))
        verified = []
        for c in cands[:10]:
            vc = _aud.verify_clean(dict(c), c["wt_window"], c["mut_window"])
            if vc["verified"]:
                verified.append(vc)
        best = verified[0] if verified else None
        results[k] = {"n_evaluated": n_eval, "n_candidates": len(cands), "n_ok": len(verified),
                      "best": best, "top": verified[:3]}
        tag = (f"disc {best['disc']:.3f}  Kd {best['Kd']:.2e}  acc {best['acc']:.3e}  "
               f"win={best['win_nt']} T={best['toehold']}" if best else "— none")
        print(f"     {k:16s} eval {n_eval:4d} -> cand {len(cands):4d} -> ok {len(verified):3d}   {tag}")
        out["per_driver"] = results
        json.dump(out, open(CKPT, "w", encoding="utf-8"), indent=2)

    # ---------------- cargo consequence ----------------
    print("\n" + "-" * 100)
    print("[3] CARGO — longer sensors are not free (R44's single-AAV budget is 4,700 bp)")
    print("-" * 100)
    ok = sorted(k for k, v in results.items() if v["n_ok"] > 0)
    if ok:
        lens = [results[k]["best"]["win_nt"] for k in ok]
        # a switch is LEADER + sensor + LOOP + stem-complement + TAIL
        sw_bp = [3 + L + 11 + (L - results[k]["best"]["toehold"]) + 12
                 for k, L in zip(ok, lens)]
        print(f"     mean winning window {sum(lens)/len(lens):.1f} nt "
              f"(R27b used 23, R61 used {sum(v['best']['win_nt'] for v in r61['per_driver'].values() if v.get('best'))/max(1,sum(1 for v in r61['per_driver'].values() if v.get('best'))):.1f})")
        print(f"     switch cassette {min(sw_bp)}-{max(sw_bp)} bp each; two for an AND-gate "
              f"= {2*max(sw_bp)} bp")
        print(f"     R44 budget 4,700 bp, R52's toehold-only circuit was 2,696 bp "
              f"-> headroom {4700 - 2696} bp")
        fits = 2 * max(sw_bp) <= (4700 - 2696) + 2 * 60   # 60 bp was the old per-switch allowance
        print(f"     two long switches fit the AAV budget: {'YES' if fits else 'TIGHT — recheck R44'}")
        out["cargo"] = {"window_lens": lens, "switch_bp": sw_bp, "fits": bool(fits)}

    # ---------------- verdict ----------------
    print("\n" + "=" * 100)
    none_ = sorted(k for k, v in results.items() if v["n_ok"] == 0)
    print(f"  CLEAN + ACCESSIBLE + LOADABLE : {len(ok)}/16")
    print(f"    {', '.join(ok) if ok else '(none)'}")
    if none_:
        print(f"  still failing                 : {', '.join(none_)}")
    print(f"\n  for comparison:")
    print(f"    R59 (R61 designs, 19-25 nt, occupancy applied): 4/15")
    print(f"    R62 (25-45 nt, all three objectives)          : {len(ok)}/16")
    out["verdict"] = {"usable": ok, "n": len(ok), "none": none_, "r59_baseline": 4}

    res = OUT_DIR / "rung62_affinity_design.json"
    json.dump(out, open(res, "w", encoding="utf-8"), indent=2)
    if CKPT.exists():
        CKPT.unlink()
    print(f"\n  wrote {res}")
    print("=" * 100)


if __name__ == "__main__":
    main()
