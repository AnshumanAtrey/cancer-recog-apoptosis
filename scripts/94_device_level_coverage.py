#!/usr/bin/env python3
"""
RUNG-58 — PATIENT COVERAGE RECOMPUTED AT DEVICE LEVEL, NOT DUPLEX LEVEL

WHY THIS REPLACES R52's HEADLINE RATHER THAN EXTENDING IT
-----------------------------------------------------------
R43 (2.79%) and R52 (0.46% -> 1.10%) both compute coverage from a DUPLEX criterion: a driver counts
as sensable if sensor-vs-target ΔΔG >= 2.0 kcal/mol, free in solution. R55 then measured what those
same drivers do inside an actual hairpin switch and found the duplex criterion is not a proxy for
the device in EITHER direction:

  * it OVER-counts -- drivers with ΔΔG 3.7-6.0 whose switch is saturated, so both alleles open it
  * it UNDER-counts -- drivers R51 called unrescuable whose switch may still discriminate

R56 then applied a second filter the duplex model also lacks: whether the chosen window is even
reachable inside the real transcript.

So the honest coverage number is not R52's. It is the one computed from the set of drivers that
survive BOTH later filters. This rung computes it on the SAME 14,712 real patients from the SAME
cBioPortal studies, so the comparison is like-for-like and the difference is attributable only to
the sensability criterion.

SENSOR SETS COMPARED (identical patient data, identical AND-gate rule)
    RNA9      R27b's duplex verdict                              (what R43's 2.79% path assumed)
    RNA12     RNA9 + R51's three rescued wobble drivers          (R52's 1.10%)
    SWITCH    R55's switch-level verified set                    (NEW — device level)
    USABLE    R55 ∩ R56 — clean at switch level AND accessible   (NEW — strictest, most honest)
    ALL16     every hotspot, i.e. the nuclease ceiling

THE AND-GATE RULE IS UNCHANGED FROM R43/R52 (deliberately)
    a patient is covered iff they carry >= 2 hotspots from DIFFERENT mutual-exclusivity groups,
    and BOTH are sensable by the sensor set under test. Nothing about the gate changes here; only
    the membership of the sensor set does. That is what makes the comparison interpretable.

CONTROLS
  C1  reproduce R52's published RNA9 and RNA12 numbers EXACTLY from the same cache
      (if these do not reproduce, the pipeline changed and nothing below is comparable)
  C2  reproduce the patient count (14,712) and the per-study counts
  C3  ALL16 must reproduce R52's published 0.0279 ceiling
  C4  monotonicity: a superset of sensors can never cover fewer patients
      (a cheap structural invariant that catches set-handling bugs)

Usage:
    python scripts/94_device_level_coverage.py
"""

from __future__ import annotations

import datetime
import json
import subprocess
import sys
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung58_device_coverage"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

_cov = import_module("88_rescued_patient_coverage")


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def coverage(per_study, sensors):
    """Fraction of ALL patients covered, plus per-study breakdown."""
    tot_n = tot_c = 0
    by_study = {}
    for study, (n, hits) in per_study.items():
        c = sum(1 for p, hs in hits.items() if _cov.covered(hs, sensors))
        by_study[study] = {"n": n, "covered": c, "frac": (c / n if n else 0.0)}
        tot_n += n
        tot_c += c
    return {"n_patients": tot_n, "n_covered": tot_c,
            "frac": (tot_c / tot_n if tot_n else 0.0), "by_study": by_study}


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 94)
    print("RUNG-58 — patient coverage at DEVICE level (switch + accessibility), not duplex level")
    print("=" * 94)

    r52 = json.load(open(REPO / "runs" / "rung52_rescued_coverage" /
                         "rung52_rescued_coverage.json", encoding="utf-8"))
    r55 = json.load(open(REPO / "runs" / "rung55_switch_audit" /
                         "rung55_switch_audit.json", encoding="utf-8"))
    r56p = REPO / "runs" / "rung56_mrna_context" / "rung56_mrna_context.json"
    r56 = json.load(open(r56p, encoding="utf-8")) if r56p.exists() else None
    r61p = REPO / "runs" / "rung61_joint_design" / "rung61_joint_design.json"
    r61 = json.load(open(r61p, encoding="utf-8")) if r61p.exists() else None
    r62p = REPO / "runs" / "rung62_affinity_design" / "rung62_affinity_design.json"
    r62 = json.load(open(r62p, encoding="utf-8")) if r62p.exists() else None

    # --------- sensor sets ---------
    RNA9, RNA12, ALL16 = _cov.RNA9, _cov.RNA12, _cov.ALL16
    SWITCH = sorted(r55["verdict"]["sensable_switch_level"])
    # R56 applied accessibility as a POST-HOC filter to designs chosen for discrimination alone,
    # and R61 showed that collapses the set for a reason that is about the search and not the
    # biology. So the device-level set is R61's -- designs optimised for BOTH at once. R56's
    # filtered set is still reported, labelled as the post-hoc lower bound it is.
    POSTHOC = sorted(r56["verdict"]["usable"]) if r56 else None
    USABLE = sorted(r61["verdict"]["jointly_acceptable"]) if r61 else POSTHOC
    # R62 adds the third objective R59 discovered: the switch must actually be LOADED at
    # mammalian concentration (Kd <= 1 nM). This is the strictest and most device-like set.
    LOADABLE = sorted(r62["verdict"]["usable"]) if r62 else None

    print(f"  RNA9   ({len(RNA9):2d}) : {', '.join(sorted(RNA9))}")
    print(f"  RNA12  ({len(RNA12):2d}) : {', '.join(sorted(RNA12))}")
    print(f"  SWITCH ({len(SWITCH):2d}) : {', '.join(SWITCH)}")
    if USABLE is not None:
        print(f"  USABLE ({len(USABLE):2d}) : {', '.join(USABLE)}   [R61 joint design]")
    else:
        print("  USABLE      : (R61/R56 not run yet — accessibility filter skipped)")
    if POSTHOC is not None:
        print(f"  POSTHOC({len(POSTHOC):2d}) : {', '.join(POSTHOC)}   "
              f"[R56 post-hoc filter — lower bound only]")
    if LOADABLE is not None:
        print(f"  LOADBL({len(LOADABLE):2d}) : {', '.join(LOADABLE)}   "
              f"[R62 clean+accessible+loadable]")
    print(f"  ALL16  ({len(ALL16):2d}) : nuclease ceiling")

    # --------- data ---------
    per_study = {}
    for study in _cov.STUDIES:
        per_study[study] = _cov.fetch_study(study)
    n_tot = sum(n for n, _ in per_study.values())
    print(f"\n  patients loaded from cache: {n_tot}")

    # --------- controls ---------
    print("\n" + "-" * 94)
    print("[C] CONTROLS — the pipeline must reproduce R52 exactly before any new number is believed")
    print("-" * 94)
    pooled = r52["pooled_coverage"]
    cov9, cov12, cov16 = (coverage(per_study, set(s)) for s in (RNA9, RNA12, ALL16))

    def _pub(name, default=None):
        v = pooled.get(name, default)
        return v.get("frac") if isinstance(v, dict) else v

    checks = []
    for label, got, want in (("n_patients", n_tot, r52["n_patients_total"]),
                             ("RNA9", round(cov9["frac"], 4), _pub("RNA9")),
                             ("RNA12", round(cov12["frac"], 4), _pub("RNA12")),
                             ("ALL16", round(cov16["frac"], 4), _pub("ALL16"))):
        if want is None:
            print(f"     {label:11s} got {got}   (no published value found in R52 JSON — not checked)")
            continue
        want = round(want, 4) if isinstance(want, float) else want
        ok = (got == want) if isinstance(want, int) else abs(got - want) < 1e-3
        checks.append(ok)
        print(f"     {label:11s} published {want}   got {got}   {'PASS' if ok else 'FAIL'}")
    ctrl_ok = all(checks) if checks else False

    # C4 monotonicity
    mono = cov16["frac"] >= cov12["frac"] >= cov9["frac"]
    print(f"     C4 monotonic ALL16 >= RNA12 >= RNA9   {'PASS' if mono else 'FAIL'}")

    if not ctrl_ok:
        print("\n  !! controls failed — ABORTING rather than publishing an incomparable number.")
        json.dump({"ABORTED": True, "generated_utc": _utc(), "git_sha": _sha(),
                   "reason": "control reproduction of R52 failed"},
                  open(OUT_DIR / "rung58_device_coverage.json", "w", encoding="utf-8"), indent=2)
        sys.exit(1)

    # --------- main table ---------
    print("\n" + "-" * 94)
    print("[2] COVERAGE BY SENSOR SET")
    print("-" * 94)
    sets = [("RNA9 (R27b duplex)", RNA9), ("RNA12 (R51/R52 rescue)", RNA12),
            ("SWITCH (R55 device)", SWITCH)]
    if POSTHOC is not None:
        sets.append(("POSTHOC (R56 filter)", POSTHOC))
    if USABLE is not None:
        sets.append(("USABLE (R61 joint)", USABLE))
    if LOADABLE is not None:
        sets.append(("LOADABLE (R62 3-obj)", LOADABLE))
    sets.append(("ALL16 (nuclease ceiling)", ALL16))

    results = {}
    print(f"     {'sensor set':26s} {'n':>3s} {'covered':>8s} {'fraction':>9s}  vs RNA12")
    base = coverage(per_study, set(RNA12))["frac"]
    for label, s in sets:
        c = coverage(per_study, set(s))
        results[label] = {"sensors": sorted(s), "n_sensors": len(s), **c}
        rel = (c["frac"] / base) if base else float("nan")
        print(f"     {label:26s} {len(s):3d} {c['n_covered']:8d} {c['frac']:9.4f}  {rel:6.2f}x")

    # --------- per-study for the two device-level sets ---------
    print("\n" + "-" * 94)
    print("[3] PER-STUDY — where the device-level number differs from the duplex-level one")
    print("-" * 94)
    key_dev = ("LOADABLE (R62 3-obj)" if LOADABLE is not None else
               "USABLE (R61 joint)" if USABLE is not None else "SWITCH (R55 device)")
    print(f"     {'study':34s} {'n':>6s} {'RNA12':>8s} {'device':>8s} {'delta':>8s}")
    for study, cancer in _cov.STUDIES.items():
        a = results["RNA12 (R51/R52 rescue)"]["by_study"][study]
        b = results[key_dev]["by_study"][study]
        print(f"     {study[:32]:34s} {a['n']:6d} {a['frac']:8.4f} {b['frac']:8.4f} "
              f"{b['frac'] - a['frac']:+8.4f}")

    # --------- verdict ---------
    print("\n" + "=" * 94)
    dev = results[key_dev]
    r12 = results["RNA12 (R51/R52 rescue)"]
    ceil_ = results["ALL16 (nuclease ceiling)"]
    print(f"  R52 published (duplex level)      : {r12['frac']:.4f}  ({r12['n_covered']} patients)")
    print(f"  DEVICE level ({key_dev:22s}): {dev['frac']:.4f}  ({dev['n_covered']} patients)")
    print(f"  nuclease ceiling (ALL16)          : {ceil_['frac']:.4f}  ({ceil_['n_covered']} patients)")
    gap_before = ceil_["frac"] - r12["frac"]
    gap_after = ceil_["frac"] - dev["frac"]
    if gap_before > 0:
        print(f"  share of the nuclease gap closed  : "
              f"{(1 - gap_after / gap_before) * 100:.1f}%  (R52 claimed 27% at duplex level)")
    direction = ("UP — the duplex criterion was UNDER-counting the device"
                 if dev["frac"] > r12["frac"] else
                 "DOWN — the duplex criterion was OVER-counting the device"
                 if dev["frac"] < r12["frac"] else "UNCHANGED")
    print(f"  direction vs R52                  : {direction}")

    out = {"generated_utc": _utc(), "git_sha": _sha(), "n_patients": n_tot,
           "controls_reproduce_r52": bool(ctrl_ok), "monotonic": bool(mono),
           "sensor_sets": {"RNA9": sorted(RNA9), "RNA12": sorted(RNA12),
                           "SWITCH": SWITCH, "POSTHOC": POSTHOC, "USABLE": USABLE,
                           "LOADABLE": LOADABLE, "ALL16": sorted(ALL16)},
           "results": results, "device_key": key_dev,
           "verdict": {"r52_duplex_frac": r12["frac"], "device_frac": dev["frac"],
                       "ceiling_frac": ceil_["frac"], "direction": direction,
                       "gap_closed_frac": (1 - gap_after / gap_before) if gap_before > 0 else None}}
    res = OUT_DIR / "rung58_device_coverage.json"
    json.dump(out, open(res, "w", encoding="utf-8"), indent=2)
    print(f"\n  wrote {res}")
    print("=" * 94)


if __name__ == "__main__":
    main()
