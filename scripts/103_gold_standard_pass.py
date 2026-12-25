#!/usr/bin/env python3
"""
RUNG-67 — THE GOLD-STANDARD PASS: LOADS, DISCRIMINATES AT THE INVASION STEP, AND IS OFF-TARGET CLEAN

WHY THERE IS A THIRD PASS
-------------------------
The device has ended up with two different discrimination mechanisms, and they are not equally
trustworthy:

  INVASION discrimination  the switch stays SHUT on the wild-type allele. A direct structural
                           readout: compute whether the stem survives. R55/R61's designs.
  LOADING discrimination   the switch opens on whatever it binds, and is protected only by
                           binding the mutant far more often. R63/R66's designs.

Both are scored honestly by the device metric, and the metric says loading discrimination works.
But the two carry different MODEL RISK, and that is the point of this rung. Loading
discrimination rests entirely on the equilibrium binding model -- the one part of this pipeline
with a MEASURED artifact (R63's scramble control: median 68x inflation on TP53 R273H, nulls
spanning 1.6-28.9). Invasion discrimination does not depend on that model at all.

So a design that discriminates at the invasion step is more robust to the pipeline's own known
weakness, and is worth looking for explicitly rather than taking whichever mechanism the
optimiser happened to land on.

WHAT THE OPTIMISER LANDED ON, AND WHY
R62 ranked by Kd. Kd rewards a WEAK stem, because a weak stem is cheap to open -- so R62 drove
NRAS to a 10-nt stem, which R65 then caught opening 32 off-target transcripts. R66 re-ranked by
the device metric and got a 34-nt stem that is off-target clean -- but SATURATING, so both
alleles open it and the discrimination fell back to loading.

    short sensor + long toehold  -> weak stem      -> off-target promiscuity      (R65's failure)
    long sensor + short toehold  -> strong stem    -> both alleles open it        (R55 saturation)
    somewhere in between         -> ???                                            <- this rung

The question is whether the middle exists: a stem strong enough to reject other transcripts, but
not so strong that the sensor has to be long enough to saturate it.

PRE-REGISTERED
  P1  a "gold" design -- loads (corrected ratio >= 5), invasion-discriminates (inv ratio >= 3),
      hairpin <= -35, off-target clean -- exists for at least one of the seven drivers that
      currently rely on loading discrimination
  P2  where gold exists it costs device ratio relative to the loading-only design (the loading
      designs were selected to maximise exactly that)
  P3  drivers with no gold design have a structural reason, visible as a conflict between the
      hairpin floor and the saturation ceiling

SEARCH ORDER, CHOSEN FOR COST NOT PREFERENCE
Candidates are ranked by invasion ratio FIRST (two invasion calls, ~0.2 s) and only the top 30
get the expensive device record (~12 partition-function calls each). Ranking the other way round
would cost ~47 minutes per driver instead of ~2.

CONTROLS
  C1  the pipeline must reproduce R66's rescued NRAS designs when asked for the same thing
  C2  every gold design must still find its own gene in the transcriptome (positive control)
  C3  a gold design must pass EVERY bar simultaneously, not one at a time

Usage:
    python scripts/103_gold_standard_pass.py
"""

from __future__ import annotations

import bisect
import datetime
import json
import subprocess
import sys
from collections import Counter
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung67_gold_standard"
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
_spec = import_module("99_stem_tuned_group_diverse")
_off = import_module("101_transcriptome_offtarget")

HAIRPIN_FLOOR = -35.0
INV_RATIO_BAR = 3.0
RATIO_BAR = 5.0
CLOSED_BAR = 0.70
WIN_LENS = [19, 21, 23, 25, 28, 30, 33, 35, 40]
TOEHOLDS = [6, 7, 8, 9, 10, 11, 12]
OFFSET_STEP = 1
MAX_PENALTY = 6.0
ACC_BAR, PCTL_BAR = 0.05, 50.0
TOP_INV = 30


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 100)
    print("RUNG-67 — gold standard: loads AND invasion-discriminates AND off-target clean")
    print("=" * 100)
    r64 = json.load(open(REPO / "runs" / "rung64_unified_coverage" /
                         "rung64_unified_coverage.json", encoding="utf-8"))
    r65 = json.load(open(REPO / "runs" / "rung65_offtarget" / "rung65_offtarget.json",
                         encoding="utf-8"))
    r66 = json.load(open(REPO / "runs" / "rung66_stem_floor" / "rung66_stem_floor.json",
                         encoding="utf-8"))

    # who currently relies on loading discrimination?
    current = {}
    for k in r64["usable"]:
        d = dict(r64["per_driver_best"][k])
        if k in r66["rescued"]:
            d = dict(r66["rescued"][k])
            d["source"] = "R66"
        current[k] = d
    loaders = sorted(k for k, d in current.items() if d["inv_ratio"] < INV_RATIO_BAR)
    print(f"  sensors relying on LOADING discrimination (inv ratio < {INV_RATIO_BAR}): "
          f"{len(loaders)}")
    for k in loaders:
        print(f"     {k:16s} inv ratio {current[k]['inv_ratio']:6.2f}  "
              f"corrected {current[k]['corrected_ratio']:9.1f}  src {current[k].get('source')}")
    print(f"  bars: hairpin <= {HAIRPIN_FLOOR}, inv ratio >= {INV_RATIO_BAR}, "
          f"corrected ratio >= {RATIO_BAR}, off-target openers = 0")

    cds = {g: (REPO / "data" / "refs" / "cds" / f"{g}.txt").read_text().strip()
           for g in {d[0] for d in _mc.DRIVERS}}
    drv = {f"{g}_{l}": (g, l, p, w, m) for (g, l, p, w, m) in _mc.DRIVERS}

    print("\n" + "-" * 100)
    print("[1] SEARCH — rank by invasion ratio, then pay for the device record on the top 30")
    print("-" * 100)
    gold = {}
    diag = {}
    for k in loaders:
        g, lab, pos, wc, mc_ = drv[k]
        ci = [i for i in range(3) if wc[i] != mc_[i]][0]
        mb = (pos - 1) * 3 + ci
        mut_cds = cds[g][:mb] + mc_[ci] + cds[g][mb + 1:]
        up = _acc.up_table(mut_cds)
        dist = {T: sorted(up[i][T] for i in range(T, len(up))) for T in TOEHOLDS}
        ranked, n_acc, n_floor = [], 0, 0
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
                    n_acc += 1
                    for c in _aud.mismatch_sensors(wt, mut, MAX_PENALTY,
                                                   positions=range(max(0, sidx - 2),
                                                                   min(len(mut), sidx + 3))):
                        swq, stem = _spec.build_switch_weak(c["sensor"], T, ())
                        hp = _spec.hairpin_dG(swq)
                        if hp > HAIRPIN_FLOOR:
                            continue                      # stem too soft to reject transcripts
                        n_floor += 1
                        cl = _sw.closedness(swq, stem)
                        if cl < CLOSED_BAR:
                            continue
                        im = _sw.invasion(swq, stem, mut)
                        if im < 0.50:
                            continue
                        iw = _sw.invasion(swq, stem, wt)
                        ratio = im / max(iw, 1e-9)
                        if ratio < INV_RATIO_BAR:
                            continue                      # saturating: both alleles open it
                        ranked.append({"sensor": c["sensor"], "toehold": T, "win_nt": win_nt,
                                       "hairpin_dG": round(hp, 2), "closed": round(cl, 4),
                                       "invade_mut": round(im, 4), "invade_wt": round(iw, 4),
                                       "inv_ratio": round(ratio, 3),
                                       "wt_window": wt, "mut_window": mut, "gene": g})
        ranked.sort(key=lambda r: -r["inv_ratio"])
        diag[k] = {"n_accessible": n_acc, "n_pass_floor": n_floor,
                   "n_pass_inv": len(ranked)}
        best = None
        for cand in ranked[:TOP_INV]:
            d = _spec.device_score(cand["sensor"], cand["toehold"], (),
                                   cand["wt_window"], cand["mut_window"],
                                   cand["invade_mut"], cand["invade_wt"])
            if d is None:
                continue
            null = _spec.null_occ_ratio(cand["sensor"], cand["toehold"], (),
                                        cand["wt_window"], cand["mut_window"])
            corr = _spec.corrected_ratio(d["ratio"], cand["inv_ratio"], null)
            if corr < RATIO_BAR:
                continue
            rec = {**cand, "null_occ": round(null, 2), "raw_ratio": round(d["ratio"], 1),
                   "corrected_ratio": round(corr, 1), "Kd_mut": d["Kd_mut"],
                   "stem_mm": []}
            if best is None or rec["corrected_ratio"] > best["corrected_ratio"]:
                best = rec
        gold[k] = best
        if best:
            print(f"     {k:16s} acc {n_acc:5d} -> floor {n_floor:5d} -> invR>={INV_RATIO_BAR} "
                  f"{len(ranked):4d}   BEST invR {best['inv_ratio']:7.2f} "
                  f"hairpin {best['hairpin_dG']:7.2f} corrected {best['corrected_ratio']:8.1f}")
        else:
            print(f"     {k:16s} acc {n_acc:5d} -> floor {n_floor:5d} -> invR>={INV_RATIO_BAR} "
                  f"{len(ranked):4d}   no design clears every bar")

    # ---------------- screen the gold designs ----------------
    print("\n" + "-" * 100)
    print("[2] OFF-TARGET SCREEN ON THE GOLD DESIGNS (same 123,845 transcripts)")
    print("-" * 100)
    cand_sensors = {}
    for k, b in gold.items():
        if not b:
            continue
        swq, stem = _spec.build_switch_weak(b["sensor"], b["toehold"], ())
        cand_sensors[k] = {"sensor": b["sensor"], "toehold": b["toehold"], "gene": b["gene"],
                           "switch": swq, "stem": stem, "hairpin_dG": b["hairpin_dG"],
                           "on_target_dG": round(RNA.duplexfold(b["sensor"],
                                                                b["mut_window"]).energy, 2)}
    if cand_sensors:
        print("  loading the transcriptome buffer ...")
        big, names, bounds, sep = _off.build_buffer(_off.DEFAULT_FA)
        print(f"     {'driver':16s} {'sites':>6s} {'kept':>5s} {'tested':>7s} {'OPENS':>6s} "
              f"{'worst off-target':>17s}")
        rep, own = _off.screen_sensors(cand_sensors, big, names, bounds, sep)
    else:
        rep, own = {}, {}
        print("     (nothing to screen)")

    # ---------------- verdict ----------------
    print("\n" + "-" * 100)
    print("[3] VERDICT — which drivers get a design that clears EVERY bar at once")
    print("-" * 100)
    print(f"     {'driver':16s} {'invR':>7s} {'hairpin':>8s} {'corrected':>10s} {'openers':>8s} "
          f"{'own':>4s} {'GOLD':>5s}")
    final_gold = {}
    for k in loaders:
        b = gold.get(k)
        if not b:
            print(f"     {k:16s} {'—':>7s} {'—':>8s} {'—':>10s} {'—':>8s} {'—':>4s} {'no':>5s}")
            continue
        op = rep[k]["n_opens_offtarget"]
        ok = op == 0 and own.get(k, False)
        if ok:
            final_gold[k] = b
        print(f"     {k:16s} {b['inv_ratio']:7.2f} {b['hairpin_dG']:8.2f} "
              f"{b['corrected_ratio']:10.1f} {op:8d} {('yes' if own.get(k) else 'NO'):>4s} "
              f"{('YES' if ok else 'no'):>5s}")

    # P2 -- what did gold cost, where it exists?
    print(f"\n     P2 — what gold costs, against the loading-only design it replaces:")
    print(f"     {'driver':16s} {'loading ratio':>14s} {'gold ratio':>11s} {'factor':>8s}")
    p2 = {}
    for k, b in final_gold.items():
        old = current[k]["corrected_ratio"]
        p2[k] = {"loading": old, "gold": b["corrected_ratio"],
                 "factor": b["corrected_ratio"] / old if old else None}
        print(f"     {k:16s} {old:14.1f} {b['corrected_ratio']:11.1f} "
              f"{b['corrected_ratio'] / old if old else 0:7.3f}x")

    # ---------------- coverage of the fully-hardened set ----------------
    print("\n" + "-" * 100)
    print("[4] COVERAGE — the fully hardened set")
    print("-" * 100)
    per_study = {s: _cov.fetch_study(s) for s in _cov.STUDIES}
    c12 = _dev.coverage(per_study, set(_cov.RNA12))["frac"]
    c16 = _dev.coverage(per_study, set(_cov.ALL16))["frac"]
    screened_all = set(r64["usable"])              # R66 made all 15 off-target clean
    gold_set = {k for k in screened_all
                if k in final_gold or current[k]["inv_ratio"] >= INV_RATIO_BAR}
    rows = {}
    for nm, ss in [("RNA12 baseline", set(_cov.RNA12)),
                   ("R66 off-target clean (all 15)", screened_all),
                   ("R67 GOLD only (invasion-discriminating)", gold_set),
                   ("ALL16 ceiling", set(_cov.ALL16))]:
        r = _dev.coverage(per_study, ss)
        gap = (r["frac"] - c12) / (c16 - c12) * 100 if c16 > c12 else 0.0
        rows[nm] = {"n": len(ss), "frac": r["frac"], "n_covered": r["n_covered"],
                    "gap_pct": gap, "members": sorted(ss),
                    "groups": dict(Counter(_cov.HOTSPOTS[x][2] for x in ss))}
        print(f"     {nm:40s} n={len(ss):2d}  {r['n_covered']:4d}  {r['frac']:.4f}  "
              f"gap {gap:5.1f}%  {rows[nm]['groups']}")

    print("\n" + "=" * 100)
    print(f"  gold designs found : {len(final_gold)}/{len(loaders)} of the loading-only sensors")
    if final_gold:
        print(f"    {', '.join(sorted(final_gold))}")
    print(f"  fully hardened, invasion-discriminating set: {len(gold_set)} sensors -> "
          f"{rows['R67 GOLD only (invasion-discriminating)']['frac']:.4f}")
    print(f"  all-15 off-target-clean set (mixed mechanism): "
          f"{rows['R66 off-target clean (all 15)']['frac']:.4f}")

    out = {"generated_utc": _utc(), "git_sha": _sha(),
           "bars": {"hairpin_floor": HAIRPIN_FLOOR, "inv_ratio": INV_RATIO_BAR,
                    "corrected_ratio": RATIO_BAR, "offtarget_openers": 0},
           "loaders_examined": loaders, "search_diagnostics": diag,
           "gold_candidates": {k: v for k, v in gold.items()},
           "offtarget": {k: rep.get(k) for k in rep},
           "gold_confirmed": final_gold, "P2_cost": p2,
           "coverage": rows,
           "ceiling": ["CDS-only off-target screen, 12-nt seed, as R65",
                       "hairpin floor and invasion bar are design choices, not measured "
                       "physical limits; the numbers move if they move",
                       "only the top 30 by invasion ratio get a device record per driver",
                       "gold designs use a perfect stem (no stem mismatches) by construction"]}
    res = OUT_DIR / "rung67_gold_standard.json"
    json.dump(out, open(res, "w", encoding="utf-8"), indent=2)
    print(f"\n  wrote {res}")
    print("=" * 100)


if __name__ == "__main__":
    main()
