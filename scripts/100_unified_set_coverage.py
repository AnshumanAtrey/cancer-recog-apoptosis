#!/usr/bin/env python3
"""
RUNG-64 — ONE CRITERION FOR ALL 16, THEN THE COVERAGE THAT FOLLOWS

WHY THIS RUNG EXISTS
--------------------
R63 recovered five group-diverse sensors, but it judged them on a NULL-CORRECTED occupancy
metric, while R62's eight passed a hard Kd <= 1 nM bar with invasion-level discrimination. Those
are two different questions, and a sensor set assembled from both would be a like-for-like error:
the coverage number would mix sensors that met incomparable standards.

So this rung re-scores EVERY driver on R63's criterion -- the one with a measured null -- and only
then computes coverage. Where a driver has designs from more than one rung, the best scoring
design under the single criterion wins.

THE CRITERION, STATED ONCE
  closedness >= 0.70                 structural safety: a switch open with no trigger fires
                                     constitutively, which is apoptosis in a healthy cell
  invade_mut >= 0.50                 it must actually open on the mutant
  corrected ON/LEAK >= 5.0           null-corrected device metric under heterozygous competition
                                     at the best switch dose (R59's three-species model)

WHAT THE NULL CORRECTION IS FOR, RESTATED SO THIS RUNG STANDS ALONE
The occupancy term compares binding to two DIFFERENT sequences, so part of it is a property of
the windows rather than of the design. Scrambled sensors scored a median 68x on TP53 R273H where
a sound metric must give ~1 -- the WT window of a G>A driver carries an extra G, folds on itself
more, and pays a larger opening penalty against ANY sensor. That is an artifact of an EXCISED
window; the real transcript's accessibility is already measured by R56/R61. Every ratio here is
divided by its own measured null.

HONEST CEILING -- READ BEFORE QUOTING THE NUMBER
  * The surviving designs discriminate at the LOADING step, not the invasion step (invasion ratio
    ~1.0 for all of them). That is a weaker safety posture than R55/R61's designs, which stay
    SHUT on the wild type: here the switch opens on whatever it binds, and is protected only by
    binding the mutant far more often. Stated plainly rather than buried.
  * Equilibrium occupancy throughout; R57's kinetic analysis has not been re-run on these.
  * The null is a median over 8 scrambles per design, not an exhaustive null distribution.
  * Patient data, AND-gate rule and mutual-exclusivity groups are unchanged from R43/R52/R58, so
    the delta is attributable to the sensor set alone.

Usage:
    python scripts/100_unified_set_coverage.py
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
OUT_DIR = REPO / "runs" / "rung64_unified_coverage"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

_cov = import_module("88_rescued_patient_coverage")
_het = import_module("95_heterozygous_competition")
_sw = import_module("89_toehold_switch_level")
_spec = import_module("99_stem_tuned_group_diverse")
_dev = import_module("94_device_level_coverage")   # reuse R58's coverage machinery verbatim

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


def score_design(d):
    """Apply R63's criterion to one design dict. Returns the corrected record or None."""
    sen, T = d["sensor"], d["toehold"]
    sm = tuple(tuple(x) for x in d.get("stem_mm", []))
    wt, mut = d["wt_window"], d["mut_window"]
    swq, stem = _spec.build_switch_weak(sen, T, sm)
    closed = _sw.closedness(swq, stem)
    if closed < CLOSED_BAR:
        return None
    im = _sw.invasion(swq, stem, mut)
    iw = _sw.invasion(swq, stem, wt)
    if im < 0.50:
        return None
    dev = _spec.device_score(sen, T, sm, wt, mut, im, iw)
    if dev is None:
        return None
    invr = im / max(iw, 1e-9)
    null = _spec.null_occ_ratio(sen, T, sm, wt, mut)
    corr = _spec.corrected_ratio(dev["ratio"], invr, null)
    return {"sensor": sen, "toehold": T, "stem_mm": [list(x) for x in sm],
            "win_nt": d.get("win_nt"), "closed": round(closed, 4),
            "invade_mut": round(im, 4), "invade_wt": round(iw, 4),
            "inv_ratio": round(invr, 3), "null_occ": round(null, 2),
            "raw_ratio": round(dev["ratio"], 1), "corrected_ratio": round(corr, 1),
            "Kd_mut": dev["Kd_mut"], "dose": dev["dose"], "n_open": round(dev["n_open"], 1)}


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 100)
    print("RUNG-64 — re-score every driver on ONE criterion, then take the coverage")
    print("=" * 100)
    print(f"  criterion: closed >= {CLOSED_BAR}, invade_mut >= 0.50, "
          f"NULL-CORRECTED ON/LEAK >= {RATIO_BAR} under heterozygous competition")

    r62 = json.load(open(REPO / "runs" / "rung62_affinity_design" / "rung62_affinity_design.json",
                         encoding="utf-8"))
    r63 = json.load(open(REPO / "runs" / "rung63_stem_tuned" / "rung63_stem_tuned.json",
                         encoding="utf-8"))
    r61 = json.load(open(REPO / "runs" / "rung61_joint_design" / "rung61_joint_design.json",
                         encoding="utf-8"))

    # gather every candidate design we have, by driver, from every rung that produced one
    cand = {}
    for k, v in r62.get("per_driver", {}).items():
        b = v.get("best")
        if b and b.get("sensor"):
            cand.setdefault(k, []).append(("R62", b))
    for k, v in r63.get("C6_null_corrected", {}).items():
        b = v.get("best_corrected")
        if b and b.get("sensor"):
            cand.setdefault(k, []).append(("R63", b))
    for k, v in r61.get("per_driver", {}).items():
        b = v.get("best")
        if b and b.get("sensor"):
            cand.setdefault(k, []).append(("R61", b))

    print("\n" + "-" * 100)
    print("[1] RE-SCORING EVERY CANDIDATE ON THE SINGLE CRITERION")
    print("-" * 100)
    print(f"     {'driver':16s} {'src':>4s} {'closed':>7s} {'invR':>6s} {'null':>7s} "
          f"{'raw':>10s} {'CORRECTED':>10s} {'Kd':>10s}")
    best = {}
    for k in sorted(cand):
        for src, d in cand[k]:
            try:
                rec = score_design(d)
            except Exception as e:
                print(f"     {k:16s} {src:>4s}  error: {e}")
                continue
            if rec is None:
                print(f"     {k:16s} {src:>4s}  rejected (closedness or invade_mut)")
                continue
            rec["source"] = src
            print(f"     {k:16s} {src:>4s} {rec['closed']:7.3f} {rec['inv_ratio']:6.2f} "
                  f"{rec['null_occ']:7.2f} {rec['raw_ratio']:10.1f} "
                  f"{rec['corrected_ratio']:10.1f} {rec['Kd_mut']:10.2e}")
            if k not in best or rec["corrected_ratio"] > best[k]["corrected_ratio"]:
                best[k] = rec

    usable = sorted(k for k, v in best.items() if v["corrected_ratio"] >= RATIO_BAR)
    print(f"\n     usable on the single criterion: {len(usable)}/16")
    print(f"     {', '.join(usable)}")
    by_group = Counter(_cov.HOTSPOTS[k][2] for k in usable)
    print(f"     groups: {dict(by_group)}")

    # ================= controls =================
    print("\n" + "-" * 100)
    print("[C] CONTROLS")
    print("-" * 100)
    per_study = {}
    for study in _cov.STUDIES:
        per_study[study] = _cov.fetch_study(study)
    n_tot = sum(n for n, _ in per_study.values())
    c1 = n_tot == 14712
    print(f"     C1 patient count reproduces R43/R52/R58 ({n_tot})  {'PASS' if c1 else 'FAIL'}")
    cov9 = _dev.coverage(per_study, set(_cov.RNA9))["frac"]
    cov12 = _dev.coverage(per_study, set(_cov.RNA12))["frac"]
    cov16 = _dev.coverage(per_study, set(_cov.ALL16))["frac"]
    c2 = (abs(cov9 - 0.0046) < 5e-4 and abs(cov12 - 0.0110) < 5e-4
          and abs(cov16 - 0.0279) < 5e-4)
    print(f"     C2 RNA9 {cov9:.4f} / RNA12 {cov12:.4f} / ALL16 {cov16:.4f} vs published "
          f"0.0046 / 0.0110 / 0.0279  {'PASS' if c2 else 'FAIL'}")
    cov_u = _dev.coverage(per_study, set(usable))["frac"]
    c3 = cov_u <= cov16 + 1e-9
    print(f"     C3 unified set does not exceed the 16-sensor ceiling  {'PASS' if c3 else 'FAIL'}")
    ras_only = [k for k in _cov.ALL16 if _cov.HOTSPOTS[k][2] == "RTK_RAS_RAF"]
    cov_ras = _dev.coverage(per_study, set(ras_only))["frac"]
    print(f"     C4 all {len(ras_only)} RTK_RAS_RAF sensors alone cover {cov_ras:.4f} — one group")
    print(f"        can never satisfy an across-group AND gate, whatever its sensor count")

    # ================= coverage =================
    print("\n" + "-" * 100)
    print("[2] COVERAGE ON THE SAME 14,712 PATIENTS")
    print("-" * 100)
    r58 = json.load(open(REPO / "runs" / "rung58_device_coverage" / "rung58_device_coverage.json",
                         encoding="utf-8"))
    sets = {
        "RNA9 (R27b duplex)": list(_cov.RNA9),
        "RNA12 (R51/R52)": list(_cov.RNA12),
        "LOADABLE (R62 only)": sorted(r62["verdict"]["usable"]),
        "UNIFIED (R64, one criterion)": usable,
        "ALL16 (nuclease ceiling)": list(_cov.ALL16),
    }
    rows = {}
    print(f"     {'set':32s} {'n':>3s} {'covered':>8s} {'fraction':>9s} {'vs RNA12':>9s}")
    for name, ss in sets.items():
        r = _dev.coverage(per_study, set(ss))
        rows[name] = {"n": len(ss), "fraction": r["frac"], "n_covered": r["n_covered"],
                      "members": ss, "by_study": r["by_study"]}
        print(f"     {name:32s} {len(ss):3d} {r['n_covered']:8d} {r['frac']:9.4f} "
              f"{r['frac'] / cov12 if cov12 else 0:8.2f}x")
    cov_unified = rows["UNIFIED (R64, one criterion)"]["fraction"]
    gap_closed = (cov_unified - cov12) / (cov16 - cov12) if cov16 > cov12 else 0.0

    print(f"\n     per study (RNA12 -> UNIFIED):")
    base = rows["RNA12 (R51/R52)"]["by_study"]
    uni = rows["UNIFIED (R64, one criterion)"]["by_study"]
    for sid in uni:
        a, b = base[sid]["frac"], uni[sid]["frac"]
        if b > 1e-9 or a > 1e-9:
            mark = f"   +{(b - a) * 100:.2f} pts" if b > a + 1e-9 else ""
            print(f"       {sid:30s} n={uni[sid]['n']:5d}  {a:.4f} -> {b:.4f}{mark}")

    print("\n" + "=" * 100)
    print(f"  UNIFIED SET: {len(usable)} sensors across {len(by_group)} groups -> "
          f"coverage {cov_unified:.4f}")
    print(f"  vs R52's published 0.0110; 16-sensor ceiling {cov16:.4f}")
    print(f"  fraction of the RNA-vs-nuclease gap closed: {gap_closed * 100:.1f}%")
    print(f"  (R58: the R61 set reached 0.0241; the R62 set fell to 0.0027 for lack of")
    print(f"   group diversity — this set is scored on ONE criterion throughout)")

    out = {"generated_utc": _utc(), "git_sha": _sha(), "criterion":
           {"closed_bar": CLOSED_BAR, "invade_mut_bar": 0.50, "corrected_ratio_bar": RATIO_BAR},
           "per_driver_best": best, "usable": usable, "groups": dict(by_group),
           "coverage": {k: v["fraction"] for k, v in rows.items()},
           "sets": rows,
           "gap_closed_fraction": gap_closed,
           "controls": {"C1_n_patients": n_tot, "cov_rna12": cov12, "cov_all16": cov16, "C1": bool(c1), "C2": bool(c2), "C3": bool(c3),
                        "C4_ras_only_coverage": cov_ras},
           "ceiling": ["surviving designs discriminate at the LOADING step, not the invasion "
                       "step (inv ratio ~1.0) — weaker safety posture than R55/R61",
                       "equilibrium occupancy; R57 kinetics not re-run on these designs",
                       "null is a median over 8 scrambles per design",
                       "patient data / AND rule / mutex groups unchanged from R43/R52/R58"]}
    res = OUT_DIR / "rung64_unified_coverage.json"
    json.dump(out, open(res, "w", encoding="utf-8"), indent=2)
    print(f"\n  wrote {res}")
    print("=" * 100)


if __name__ == "__main__":
    main()
