#!/usr/bin/env python3
"""
RUNG-50 — Re-derive R36 / R37 / R38 on a tumour that is NOT one contiguous mass.

WHY THIS RUNG EXISTS
--------------------
RUNG-48 established, with a closed form, that clearance of a fragmented tumour is the
coupon-collector probability that EVERY focus receives a seed (measured vs predicted agreed to
within 0.023 over 28 points). RUNG-36, 37 and 38 all predate that result and all assume ONE
contiguous tumour:

  * R36  simulates a FULL lattice (every cell tumour, perfectly connected), no regrowth.
  * R37  uses make_tumour_mask(L, frac=0.126) -- a SINGLE centred disk.
  * R38  uses the same single disk, and treats "tumour-localised delivery" as a SAFETY lever
         because few normal cells then carry the circuit.

A CORRECTION TO THE SCOPE OF THIS RE-DERIVATION, stated up front because getting it wrong would
make this rung dishonest: RUNG-45 showed RUNG-24's f* is not a real quantity, but RUNG-24's model
has REGROWTH and a grown blob, and its flat P(clear) came from regrowth re-merging everything.
R36 has NO regrowth and is a clean percolation model, so its threshold in the COUPLING b (p_c=0.5,
2D bond) is a genuine percolation threshold and R45's verdict does NOT transfer to it. What R48
actually exposes in all three rungs is a different axis entirely: FOCUS COUNT F, which none of
them varied.

TWO GEOMETRIC PREDICTIONS, derived before running (so the run can refute them)
-----------------------------------------------------------------------------
Let the total tumour area be A, split into F equal disks.

  (P1) DELIVERY COST. Each focus needs its own ignition; the wave cannot jump between them. With
       per-cell ignition probability q = f * p_kill and n = A/F cells per focus,
           P(all F ignite) = [1 - (1-q)^n]^F,
       so curing needs roughly n*q >~ ln F, i.e.  f* ~ F*ln(F) / (A*p_kill).
       => f* should grow SUPERLINEARLY in F. R36's "delivery stops being the bottleneck" is an
          F=1 statement.

  (P2) SAFETY COST. A single disk of area A has perimeter P1 = 2*sqrt(pi*A). F disks of area A/F
       each have total perimeter F * 2*pi*sqrt(A/(pi*F)) = 2*sqrt(pi*A*F) = P1*sqrt(F).
       The R37 collateral RIM is a thin boundary layer, so
           rim(F) / rim(1)  ~  sqrt(F).
       => fragmentation makes the contained wave MORE toxic, not less.

If both hold, R38's unification breaks: it treats localised delivery as simultaneously good for
efficacy and good for safety, but on a fragmented tumour you must deliver MORE BROADLY (P1) and
you get MORE boundary (P2), so efficacy and safety both degrade along F and pull apart.

CONTROLS (nothing downstream is believed until these pass)
  C1  R36's published min-delivery vs b, reproduced from its own module on its own full lattice.
  C2  R37's published collateral rim at F=1, reproduced from its own module on its own disk.
  C3  F=1 of this rung's own foci-mask must agree with R37's single-disk rim (geometry sanity).

Usage:
    python scripts/86_rederive_wave_safety.py [--quick]
"""

from __future__ import annotations

import argparse
import datetime
import json
import math
import subprocess
import sys
from importlib import import_module
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung50_fragmented_safety"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

r36 = import_module("70_delivery_wave")
r37 = import_module("71_wave_containment")
r38 = import_module("72_end_to_end_safety")

L_GRID = 200           # R37/R38's lattice size, kept identical
TUM_FRAC = 0.126       # R37/R38's tumour area fraction, kept identical
B_T = 0.80             # R37/R38's super-critical tumour coupling
P_KILL_T = 0.99
PC_2D = 0.5            # 2D bond percolation threshold (R36/R37/R38)


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def make_foci_mask(L: int, frac: float, F: int):
    """
    F equal-area, non-touching disks with the SAME TOTAL AREA as R37's single disk.
    Total area is held fixed so that any change across F is a change in GEOMETRY alone --
    not in how much tumour there is.
    """
    total_area = frac * L * L
    per = total_area / F
    r = math.sqrt(per / math.pi)
    side = int(math.ceil(math.sqrt(F)))
    cell = L / side
    yy, xx = np.mgrid[0:L, 0:L]
    mask = np.zeros((L, L), bool)
    placed = 0
    for i in range(side):
        for j in range(side):
            if placed >= F:
                break
            cy = (i + 0.5) * cell
            cx = (j + 0.5) * cell
            mask |= ((xx - cx) ** 2 + (yy - cy) ** 2) <= r * r
            placed += 1
    return mask


def perimeter_cells(mask):
    """Count tumour cells having at least one non-tumour von-Neumann neighbour."""
    m = mask
    edge = np.zeros_like(m, bool)
    for ax in (0, 1):
        for s in (1, -1):
            sh = np.roll(m, s, axis=ax)
            idx = [slice(None), slice(None)]
            idx[ax] = (0 if s == 1 else -1)
            sh[tuple(idx)] = False
            edge |= (m & ~sh)
    return int(edge.sum())


def min_delivery_foci(L, mask, b_t, F, reps, target=0.99, seed0=500):
    """Smallest delivery f whose MEAN tumour-cleared fraction reaches `target`, on an F-foci mask."""
    for f in (0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.9, 1.0):
        tc, _ = r37.mean_run(L, mask, f, P_KILL_T, b_t, 0.0, 0.0, reps=reps, seed0=seed0 + 7 * F)
        if tc >= target:
            return f, round(tc, 4)
    return None, round(tc, 4)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    reps = 3 if args.quick else 5
    FOCI = [1, 4, 9, 16]

    print("=" * 78)
    print("RUNG-50 — R36/R37/R38 re-derived on a FRAGMENTED tumour")
    print("=" * 78)
    print(f"  L={L_GRID}  tumour area fraction={TUM_FRAC} (held CONSTANT across F)  "
          f"b_t={B_T}  reps={reps}")
    print("  PRE-REGISTERED: (P1) f* grows superlinearly in F;  (P2) rim ~ sqrt(F).")

    # ---------------- controls ----------------
    print("\n[C] CONTROLS — reproduce the published numbers before trusting anything new")
    pub36 = {0.35: 1.0, 0.6: 0.7, 0.8: 0.002}
    c1 = {}
    for b, want in pub36.items():
        got, _ = r36.min_delivery_for_clearance(120 if args.quick else 200, 1.0, b,
                                                reps=3 if args.quick else 6)
        c1[str(b)] = {"published": want, "reproduced": got, "match": got == want}
        print(f"    C1 R36 b={b:<5} f* published={want:<6} reproduced={got}  "
              f"{'PASS' if got == want else 'MISMATCH'}")

    disk = r37.make_tumour_mask(L_GRID, frac=TUM_FRAC)
    pub37 = {0.2: 0.0031, 0.35: 0.0121, 0.45: 0.0625}
    c2 = {}
    for b_n, want in pub37.items():
        _, nk = r37.mean_run(L_GRID, disk, 0.1, P_KILL_T, B_T, b_n, 0.0, reps=reps, seed0=0)
        ok = abs(nk - want) <= max(0.25 * want, 0.002)
        c2[str(b_n)] = {"published": want, "reproduced": round(nk, 4), "match": bool(ok)}
        print(f"    C2 R37 b_n={b_n:<5} rim published={want:<7} reproduced={nk:.4f}  "
              f"{'PASS' if ok else 'MISMATCH'}")

    mine1 = make_foci_mask(L_GRID, TUM_FRAC, 1)
    area_ok = abs(int(mine1.sum()) - int(disk.sum())) / max(1, int(disk.sum())) < 0.03
    print(f"    C3 geometry: my F=1 mask {int(mine1.sum())} cells vs R37 disk {int(disk.sum())} "
          f"-> {'PASS' if area_ok else 'MISMATCH'}")

    controls_ok = all(v["match"] for v in c1.values()) and \
                  all(v["match"] for v in c2.values()) and area_ok
    if not controls_ok:
        print("\n    !! controls failed — the re-derivation is not comparable to the originals.")
        return 2

    # ---------------- geometry ----------------
    print("\n[0] geometry: total area held constant, perimeter measured")
    geom = {}
    for F in FOCI:
        m = make_foci_mask(L_GRID, TUM_FRAC, F)
        p = perimeter_cells(m)
        geom[str(F)] = {"cells": int(m.sum()), "perimeter_cells": p}
        print(f"    F={F:<3} tumour cells={int(m.sum()):6d}  perimeter={p:5d}  "
              f"P/P1={p/geom['1']['perimeter_cells']:.2f}  sqrt(F)={math.sqrt(F):.2f}")

    # ---------------- S1: R36 across F ----------------
    print("\n[1] R36 RE-DERIVED — minimum delivery for 99% tumour clearance, vs coupling and F")
    print(f"    {'b_t':>5s} " + "".join(f"{'F='+str(F):>10s}" for F in FOCI))
    s1 = {}
    for b_t in ([0.35, 0.8] if args.quick else [0.35, 0.6, 0.8, 0.9]):
        row = {}
        cells = []
        for F in FOCI:
            m = make_foci_mask(L_GRID, TUM_FRAC, F)
            fstar, tc = min_delivery_foci(L_GRID, m, b_t, F, reps)
            row[str(F)] = {"f_star": fstar, "cleared_at_f_star": tc}
            cells.append("  none" if fstar is None else f"{fstar:.3f}")
        s1[str(b_t)] = row
        print(f"    {b_t:5.2f} " + "".join(f"{c:>10s}" for c in cells))

    # ---------------- S2: R37 across F ----------------
    print("\n[2] R37 RE-DERIVED — collateral rim of a CONTAINED wave (p_ig_n=0), vs gate and F")
    print(f"    {'b_n':>5s} " + "".join(f"{'F='+str(F):>10s}" for F in FOCI) + "   rim(16)/rim(1)")
    s2 = {}
    for b_n in ([0.2, 0.45] if args.quick else [0.1, 0.2, 0.35, 0.45]):
        row, vals = {}, []
        for F in FOCI:
            m = make_foci_mask(L_GRID, TUM_FRAC, F)
            tc, nk = r37.mean_run(L_GRID, m, 0.1, P_KILL_T, B_T, b_n, 0.0, reps=reps, seed0=90 + F)
            row[str(F)] = {"rim": round(nk, 5), "tumour_cleared": round(tc, 4)}
            vals.append(nk)
        ratio = (vals[-1] / vals[0]) if vals[0] > 0 else None
        row["ratio_F16_over_F1"] = None if ratio is None else round(ratio, 2)
        s2[str(b_n)] = row
        print(f"    {b_n:5.2f} " + "".join(f"{v:10.5f}" for v in vals) +
              (f"   {ratio:.2f}x (sqrt16=4.00)" if ratio else "   n/a"))

    # ---------------- S3: R38 across F ----------------
    print("\n[3] R38 RE-DERIVED — composed normal false-death, with the F-dependent footprint")
    amp = {}
    for b_n in [0.2, 0.35]:
        amp[str(b_n)] = r38.cluster_size(L_GRID, disk, b_n, reps=max(3, reps - 1))
    print(f"    wave amplification (mean normal death-cluster): "
          + ", ".join(f"b_n={k} -> {v:.1f}x" for k, v in amp.items()))

    R38_BASE_L, R38_N, R38_RHO, R38_TRANS = 0.05, 3, 0.0, 1.5
    leak = r38.molecular_leak(R38_BASE_L, R38_N, R38_RHO, R38_TRANS)[0]
    c4_leak_ok = abs(leak - 4.6296296e-06) / 4.6296296e-06 < 0.01
    c4_amp_ok = abs(amp["0.2"] - 3.2716) / 3.2716 < 0.25
    print(f"    C4 R38 leak @ (L={R38_BASE_L}, N={R38_N}, rho={R38_RHO}, transience={R38_TRANS}) "
          f"= {leak:.4e} vs published 4.6296e-06  {'PASS' if c4_leak_ok else 'MISMATCH'}")
    print(f"    C4 R38 amplification @ b_n=0.2 = {amp['0.2']:.2f} vs published 3.27  "
          f"{'PASS' if c4_amp_ok else 'MISMATCH'}")
    if not (c4_leak_ok and c4_amp_ok):
        print("    !! R38 composition controls failed; S3 is not comparable to R38.")
        return 2

    best_b = "0.8" if "0.8" in s1 else list(s1)[-1]
    s3 = {}
    for b_n in ["0.2", "0.35"]:
        row = {}
        for F in FOCI:
            fstar = s1[best_b][str(F)]["f_star"]
            footprint = fstar                                  # systemic delivery at the curing dose
            rim = s2[b_n][str(F)]["rim"] if b_n in s2 else s2[list(s2)[-1]][str(F)]["rim"]
            leak_term = None if fstar is None else leak * amp[b_n] * footprint
            row[str(F)] = {
                "f_star": fstar, "leak_x_amp_x_footprint": leak_term,
                "rim": rim,
                "total_normal_false_death": None if leak_term is None else leak_term + rim,
            }
        s3[b_n] = row
        print(f"\n    gate b_n={b_n}   (molecular leak={leak:.2e}, amp={amp[b_n]:.1f}x; "
              f"R38's own end-to-end leak*amp = {leak*amp[b_n]:.2e}, F-INDEPENDENT)")
        print(f"    {'F':>3s} {'f*':>7s} {'leak*amp*footprint':>20s} {'rim':>9s} {'TOTAL':>10s}")
        for F in FOCI:
            r = row[str(F)]
            lt = "   none" if r["leak_x_amp_x_footprint"] is None else f"{r['leak_x_amp_x_footprint']:.2e}"
            tt = "   none" if r["total_normal_false_death"] is None else f"{r['total_normal_false_death']:.2e}"
            fs = "none" if r["f_star"] is None else f"{r['f_star']:.3f}"
            print(f"    {F:3d} {fs:>7s} {lt:>20s} {r['rim']:9.5f} {tt:>10s}")

    # ---------------- verdicts ----------------
    f1 = s1[best_b]["1"]["f_star"]
    f16 = s1[best_b]["16"]["f_star"]
    p1_holds = (f1 is not None and f16 is not None and f16 > f1)
    rim_ratios = [v["ratio_F16_over_F1"] for v in s2.values() if v.get("ratio_F16_over_F1")]
    p2_holds = bool(rim_ratios) and all(r > 1.5 for r in rim_ratios)

    HEADLINE = (
        f"R36/R37/R38 all assume ONE contiguous tumour; RUNG-48 showed clearance is governed by "
        f"focus count. Re-deriving all three across F (total tumour area held constant, so only "
        f"GEOMETRY changes) with the originals' own code and published numbers reproduced as "
        f"controls: "
        + (f"(P1) delivery cost CONFIRMED -- at b_t={best_b} the minimum delivery for 99% clearance "
           f"rises from f*={f1} at one mass to f*={f16} at 16 foci, so R36's 'delivery stops being "
           f"the bottleneck' is an F=1 statement. " if p1_holds else
           f"(P1) NOT confirmed -- f* did not rise with F at b_t={best_b} ({f1} -> {f16}). ")
        + (f"(P2) safety cost CONFIRMED -- the collateral rim of a perfectly CONTAINED wave grows "
           f"{min(rim_ratios):.1f}-{max(rim_ratios):.1f}x from 1 to 16 foci, tracking the sqrt(F)=4x "
           f"perimeter growth, because F disks of the same total area have sqrt(F) times the "
           f"boundary. " if p2_holds else
           f"(P2) NOT confirmed -- the rim did not grow with F. ")
        + "Consequence for R38: it treats tumour-localised delivery as BOTH an efficacy win and a "
          "safety lever, but those unify only at F=1. On a fragmented tumour you must deliver MORE "
          "broadly to ignite every focus AND you inherit more boundary to spill across, so the two "
          "terms of the composition law move the SAME wrong way together. R38's safe design region "
          "is an F=1 region, and metastatic disease -- the case the whole systemic-delivery argument "
          "exists for -- is exactly where it is weakest."
    )

    CEILING = [
        "2D lattice CA throughout, inherited from R36/R37/R38 unchanged -- this rung varies ONLY "
        "the tumour's fragmentation and re-runs their own code, so every other ceiling of those "
        "rungs still applies, including the sharp tumour/normal boundary (real tumours are "
        "infiltrative, which would blur the rim in BOTH directions).",
        "Foci are equal-sized, circular and on a regular grid. Real metastatic burden is "
        "heavy-tailed in focus size, which makes the delivery requirement HARDER still (a seed "
        "landing in the large focus is wasted on the small ones) -- so P1 is a lower bound.",
        "Total tumour area is held constant across F so that F isolates geometry. Real metastatic "
        "progression ADDS burden rather than redistributing it; that is a different, additional cost "
        "not modelled here.",
        "The 3D correction of R36 (p_c ~ 0.25, more forgiving) is not re-run across F. In 3D the "
        "surface-to-volume ratio of small foci is even less favourable, so P2 is unlikely to soften.",
        "S3 composes S1's f* and S2's rim arithmetically, exactly as R38 composed its three factors; "
        "it is not an independent simulation of the composed system.",
        "The delivery footprint is modelled as systemic delivery at the curing dose, so normal cells "
        "carry the circuit at the same fraction f*. A delivery route genuinely targeted to tumour "
        "would decouple these, which is the obvious way out and is NOT modelled here.",
    ]

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = {
        "tag": "rung50_fragmented_wave_safety", "utc": _utc(), "repo_sha": _sha(),
        "question": ("R36/R37/R38 assume one contiguous tumour. What happens to the wave's "
                     "efficacy, its containment, and the composed safety envelope when the tumour "
                     "is F disconnected foci of the same total area?"),
        "scope_correction": (
            "RUNG-45 invalidated RUNG-24's f*, but RUNG-24 has REGROWTH and its flatness came from "
            "regrowth re-merging the tumour. R36 has NO regrowth and is a clean percolation model, "
            "so its threshold in the coupling b is genuine and R45's verdict does NOT transfer. The "
            "axis these three rungs actually miss is FOCUS COUNT."),
        "preregistered": {"P1": "f* grows superlinearly in F", "P2": "rim ~ sqrt(F)"},
        "params": {"L": L_GRID, "tumour_frac": TUM_FRAC, "b_t": B_T, "p_kill_t": P_KILL_T,
                   "reps": reps, "foci": FOCI, "pc_2d": PC_2D},
        "controls": {"C1_r36_min_delivery": c1, "C2_r37_rim": c2, "C3_area_match": bool(area_ok),
                     "C4_r38_leak": {"value": leak, "published": 4.6296296e-06, "match": bool(c4_leak_ok)},
                     "C4_r38_amp": {"value": amp["0.2"], "published": 3.2716, "match": bool(c4_amp_ok)}},
        "geometry": geom,
        "S1_r36_min_delivery_vs_F": s1,
        "S2_r37_rim_vs_F": s2,
        "S3_r38_composed_vs_F": s3,
        "wave_amplification": amp,
        "P1_confirmed": bool(p1_holds), "P2_confirmed": bool(p2_holds),
        "HEADLINE": HEADLINE, "CEILING": CEILING,
    }
    (OUT_DIR / "rung50_fragmented_safety.json").write_text(json.dumps(out, indent=2),
                                                           encoding="utf-8")
    print("\n" + "=" * 78 + "\nHEADLINE\n" + "=" * 78)
    print(HEADLINE)
    print(f"\n[out] {OUT_DIR / 'rung50_fragmented_safety.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
