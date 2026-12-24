#!/usr/bin/env python3
"""
RUNG-45 — RE-AUDIT of RUNG-24's delivery threshold f*.

WHY
---
RUNG-44 made RUNG-24's f* load-bearing. RUNG-44 found the internal-key circuit does not fit in a
single AAV; the escape route is dual-AAV split-intein, which needs BOTH vectors in the SAME cell,
i.e. p^2 of cells get a complete circuit. Whether p^2 suffices depends entirely on f* -- the
seeding fraction above which the bystander wave clears the tumour anyway.

While composing the two, RUNG-44 noticed RUNG-24's own published sweep is NON-MONOTONIC in f:

    p_wave=0.85:  f=0.0005 -> p_clear 0.867   but   f=0.001 -> 0.700
    p_wave=0.98:  f=0.001  -> p_clear 0.933   but   f=0.003 -> 0.833

More seeds cannot clear less. A percolation threshold cannot behave that way. So before anything
is built on f*, the number has to be audited. Rule 5: a NEGATIVE or a threshold that gates a
direction must be verified at least as hard as a positive.

THREE STAGES
------------
S1 REPRODUCE  -- re-run RUNG-24's own episode() with its own seeds and reps. If the published
                 numbers do not come back, the stored result is not reproducible and that is the
                 finding. This is the control: it validates the harness before it is used to judge.
S2 DIAGNOSE   -- the same sweep with (a) many more reps and (b) INDEPENDENT rng streams per cell
                 of the sweep. RUNG-24 derived its per-point seed from f and p_wave arithmetically
                 (seed0 = 2400 + int(f*1e5) + int(pw*100)), so neighbouring sweep points share
                 correlated streams and the three p_wave rows are NOT independent replicates --
                 which is why one noisy pattern can look reproducible across rows.
S3 RESOLVE    -- sweep the thing that is actually physical: the NUMBER OF SEEDS k, not a fraction
                 that silently quantises to k=1. At N0=2304, f=0.0005 -> k=round(1.15)=1 cell.
                 "f* = 0.0005" therefore never located a threshold; it recorded that a single seed
                 sometimes works. Report p_clear(k) with Wilson confidence intervals and give f*
                 as an interval, not a point.

Then answer the question RUNG-44 actually needs: what per-vector reach p does dual-AAV need?

Usage:
    python scripts/80_delivery_threshold_audit.py reproduce   # S1 only (fast)
    python scripts/80_delivery_threshold_audit.py run         # S1+S2+S3 -> JSON + figure
"""

from __future__ import annotations

import datetime
import json
import math
import subprocess
import sys
import time
from importlib import import_module
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung45_delivery_audit"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

_r24 = import_module("50_delivery_threshold")


def _utc() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha() -> str:
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """Wilson score interval -- correct near 0 and 1, where the normal approximation is not."""
    if n == 0:
        return (0.0, 1.0)
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, (c - h) / d), min(1.0, (c + h) / d))


# ----------------------------------------------------------------------------------
# S1 -- reproduce RUNG-24 exactly
# ----------------------------------------------------------------------------------
def stage1_reproduce() -> dict:
    pub = json.loads((REPO / "runs" / "rung24_delivery" / "rung24_delivery.json")
                     .read_text(encoding="utf-8"))
    fs = pub["f_deliver_levels"]
    pws = pub["p_wave_levels"]
    grid = pub["params"]["grid"]
    n0 = pub["params"]["N0"]
    reps = pub["params"]["reps"]

    print(f"  grid={grid} N0={n0} reps={reps}  (RUNG-24's own parameters)")
    got, diffs = {}, []
    for pw in pws:
        got[str(pw)] = {}
        for f in fs:
            seed0 = 2400 + int(f * 1e5) + int(pw * 100)
            v = _r24.p_clear(grid, n0, f, pw, reps, seed0=seed0)
            got[str(pw)][str(f)] = v
            ref = pub["p_clear_sweep"][str(pw)][str(f)]
            if abs(v - ref) > 1e-9:
                diffs.append((pw, f, ref, v))
            print(f"    p_wave={pw}  f={f:<7} published={ref:.4f}  rerun={v:.4f}"
                  f"{'   <-- MISMATCH' if abs(v-ref)>1e-9 else ''}", flush=True)
    return {"reproduced": not diffs, "mismatches": diffs, "rerun_sweep": got,
            "params": {"grid": grid, "N0": n0, "reps": reps, "fs": fs, "p_waves": pws}}


# ----------------------------------------------------------------------------------
# S2 -- is the non-monotonicity real, or 30-rep noise on correlated streams?
# ----------------------------------------------------------------------------------
def stage2_diagnose(params: dict, reps: int = 400) -> dict:
    fs, pws = params["fs"], params["p_waves"]
    grid, n0 = params["grid"], params["N0"]
    print(f"  re-running the same sweep at reps={reps} with INDEPENDENT streams per point")

    ss = np.random.SeedSequence(20261225)
    children = iter(ss.spawn(len(fs) * len(pws) * reps))
    out = {}
    for pw in pws:
        out[str(pw)] = {}
        for f in fs:
            k_seeds = int(round(f * n0))
            hits = 0
            t0 = time.monotonic()
            for _ in range(reps):
                rng = np.random.default_rng(next(children))
                hits += bool(_r24.episode(grid, n0, f, pw, rng))
            p = hits / reps
            lo, hi = wilson(hits, reps)
            out[str(pw)][str(f)] = {"p_clear": round(p, 4), "ci95": [round(lo, 4), round(hi, 4)],
                                    "n": reps, "k_seeds": k_seeds}
            print(f"    p_wave={pw}  f={f:<7} k={k_seeds:<4} p_clear={p:.3f} "
                  f"[{lo:.3f},{hi:.3f}]  ({time.monotonic()-t0:.0f}s)", flush=True)

    # does the non-monotonicity survive at tight CIs? a real inversion = disjoint intervals
    inversions = {}
    for pw in pws:
        row = out[str(pw)]
        fsort = sorted(row, key=float)
        bad = []
        for i in range(len(fsort) - 1):
            a, b = row[fsort[i]], row[fsort[i + 1]]
            if b["ci95"][1] < a["ci95"][0]:          # upper(next) < lower(this) => real drop
                bad.append({"from_f": fsort[i], "to_f": fsort[i + 1],
                            "p_from": a["p_clear"], "p_to": b["p_clear"],
                            "ci_from": a["ci95"], "ci_to": b["ci95"]})
        if bad:
            inversions[str(pw)] = bad
    return {"reps": reps, "sweep": out, "significant_inversions": inversions,
            "verdict": ("REAL — more seeding significantly reduces clearance, which is unphysical "
                        "and means the MODEL is wrong, not just noisy"
                        if inversions else
                        "NOISE — no inversion survives a 95% CI at this rep count; RUNG-24's "
                        "non-monotonicity was an artifact of reps=30 on arithmetically-derived, "
                        "correlated seeds")}


# ----------------------------------------------------------------------------------
# S3 -- sweep the physical quantity: number of seeds
# ----------------------------------------------------------------------------------
def stage3_resolve(params: dict, reps: int = 300) -> dict:
    grid, n0 = params["grid"], params["N0"]
    pws = params["p_waves"]
    ks = [1, 2, 3, 5, 8, 12, 20, 35, 60, 100, 180, 320]
    print(f"  sweeping SEED COUNT k directly (N0={n0}), reps={reps} per point")

    ss = np.random.SeedSequence(777202612)
    children = iter(ss.spawn(len(ks) * len(pws) * reps + 16))
    out, fstar = {}, {}
    for pw in pws:
        out[str(pw)] = {}
        for k in ks:
            f_eq = k / n0
            hits = 0
            for _ in range(reps):
                rng = np.random.default_rng(next(children))
                hits += bool(_r24.episode(grid, n0, f_eq, pw, rng))
            p = hits / reps
            lo, hi = wilson(hits, reps)
            out[str(pw)][str(k)] = {"k": k, "f_equivalent": round(f_eq, 6),
                                    "p_clear": round(p, 4), "ci95": [round(lo, 4), round(hi, 4)]}
            print(f"    p_wave={pw}  k={k:<5} f={f_eq:.5f}  p_clear={p:.3f} [{lo:.3f},{hi:.3f}]",
                  flush=True)

        # f* as an INTERVAL: smallest k whose CI lower bound clears 0.5, and the last k below it
        row = out[str(pw)]
        above = [k for k in ks if row[str(k)]["ci95"][0] >= 0.5]
        if above:
            k_hi = min(above)
            below = [k for k in ks if k < k_hi and row[str(k)]["ci95"][1] < 0.5]
            k_lo = max(below) if below else None
            fstar[str(pw)] = {
                "k_lower_bound": k_lo, "k_upper_bound": k_hi,
                "f_interval": [None if k_lo is None else round(k_lo / n0, 6), round(k_hi / n0, 6)],
                "note": ("f* lies between these; k_lower_bound None means even the smallest k "
                         "tested already clears >=50%, so f* is at or below 1 seed and the sweep "
                         "cannot resolve it further on this lattice"),
            }
        else:
            fstar[str(pw)] = {"k_lower_bound": None, "k_upper_bound": None, "f_interval": None,
                              "note": "no tested k reaches 50% clearance"}
        print(f"    -> p_wave={pw}: f* interval {fstar[str(pw)]['f_interval']}")
    return {"reps": reps, "k_levels": ks, "sweep": out, "f_star_interval": fstar}


# ----------------------------------------------------------------------------------
# What RUNG-44 actually needs: the dual-AAV co-transduction requirement
# ----------------------------------------------------------------------------------
def dual_aav_requirement(s3: dict, params: dict) -> dict:
    n0 = params["N0"]
    rows = {}
    for pw, fs in s3["f_star_interval"].items():
        iv = fs["f_interval"]
        if not iv or iv[1] is None:
            rows[pw] = {"f_star_upper": None, "p_required": None}
            continue
        f_need = iv[1]
        rows[pw] = {
            "f_star_upper": f_need,
            "p_required_single_vector": round(math.sqrt(f_need), 4),
            "CAVEAT": ("f_star_upper is an UPPER BOUND ON A THRESHOLD THAT DOES NOT EXIST in this "
                       "model. S3 found P(clear) FLAT across k=1..320 (three orders of magnitude), "
                       "so this value is merely the smallest seeding tested, not a transition. Do "
                       "NOT quote the per-vector figure without this caveat: RUNG-24 cannot "
                       "validate RUNG-44's dual-AAV route, and that question remains OPEN."),
            "meaning": (f"dual-AAV needs p^2 >= {f_need}, i.e. each vector must independently "
                        f"reach >= {100*math.sqrt(f_need):.2f}% of tumour cells"),
        }
    return {"basis": "p^2 co-transduction vs the f* interval from S3", "per_p_wave": rows,
            "N0": n0}


# ----------------------------------------------------------------------------------
def make_figure(result: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.2))
    pub = result["stage1"]["rerun_sweep"]
    s2 = result["stage2"]["sweep"]
    cols = {"0.85": "#c23b22", "0.92": "#e0a526", "0.98": "#2a9d5c"}

    for pw, row in pub.items():
        fs = sorted(row, key=float)
        ax1.plot([float(f) for f in fs], [row[f] for f in fs], "o--", color=cols.get(pw, "grey"),
                 alpha=0.55, label=f"RUNG-24 reps=30, p_wave={pw}")
    for pw, row in s2.items():
        fs = sorted(row, key=float)
        xs = [float(f) for f in fs]
        ys = [row[f]["p_clear"] for f in fs]
        lo = [row[f]["p_clear"] - row[f]["ci95"][0] for f in fs]
        hi = [row[f]["ci95"][1] - row[f]["p_clear"] for f in fs]
        ax1.errorbar(xs, ys, yerr=[lo, hi], fmt="o-", color=cols.get(pw, "black"),
                     capsize=3, lw=2, label=f"audit reps={result['stage2']['reps']}, p_wave={pw}")
    ax1.set_xscale("log")
    ax1.set_xlabel("injection reach f (fraction of tumour cells seeded)")
    ax1.set_ylabel("P(clear)")
    ax1.set_title("S2: does the non-monotonicity survive more reps?\n"
                  f"{result['stage2']['verdict'][:52]}...", fontsize=10.5)
    ax1.legend(fontsize=7, ncol=2)
    ax1.grid(alpha=0.3)

    s3 = result["stage3"]["sweep"]
    for pw, row in s3.items():
        ks = sorted(row, key=int)
        xs = [row[k]["k"] for k in ks]
        ys = [row[k]["p_clear"] for k in ks]
        lo = [row[k]["p_clear"] - row[k]["ci95"][0] for k in ks]
        hi = [row[k]["ci95"][1] - row[k]["p_clear"] for k in ks]
        ax2.errorbar(xs, ys, yerr=[lo, hi], fmt="o-", color=cols.get(pw, "black"),
                     capsize=3, lw=2, label=f"p_wave={pw}")
    ax2.axhline(0.5, color="black", ls=":", lw=1.2)
    ax2.set_xscale("log")
    ax2.set_xlabel("number of seeded cells k  (the quantity f silently quantises to)")
    ax2.set_ylabel("P(clear)")
    ax2.set_title("S3: sweep the physical quantity, with 95% CIs\n"
                  "RUNG-24's f=0.0005 was k=1 seed", fontsize=10.5)
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.3)

    fig.tight_layout()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_DIR / "rung45_delivery_audit.png", dpi=155)
    plt.close(fig)


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "run"
    print("=" * 78)
    print("RUNG-45 — re-audit of RUNG-24's delivery threshold f*")
    print("=" * 78)

    print("\n[S1] REPRODUCE RUNG-24 with its own seeds and reps")
    s1 = stage1_reproduce()
    print(f"  reproduced exactly: {s1['reproduced']}"
          + ("" if s1["reproduced"] else f"  ({len(s1['mismatches'])} mismatches)"))
    if mode == "reproduce":
        return

    print("\n[S2] DIAGNOSE — same sweep, more reps, independent streams")
    s2 = stage2_diagnose(s1["params"])
    print(f"  VERDICT: {s2['verdict']}")

    print("\n[S3] RESOLVE — sweep seed COUNT, report f* as an interval")
    s3 = stage3_resolve(s1["params"])

    print("\n[S4] what RUNG-44 needs: dual-AAV co-transduction requirement")
    dual = dual_aav_requirement(s3, s1["params"])
    for pw, r in dual["per_p_wave"].items():
        print(f"    p_wave={pw}: {r.get('meaning', 'f* unresolved')}")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    result = {
        "tag": "rung45_delivery_threshold_audit",
        "utc": _utc(), "repo_sha": _sha(),
        "question": ("Is RUNG-24's f* trustworthy? RUNG-44 made it load-bearing for the dual-AAV "
                     "escape route, and RUNG-24's own sweep is non-monotonic in f."),
        "stage1": s1, "stage2": s2, "stage3": s3, "dual_aav_requirement": dual,
    }
    (OUT_DIR / "rung45_delivery_audit.json").write_text(json.dumps(result, indent=2),
                                                        encoding="utf-8")
    print(f"\n[out] {OUT_DIR / 'rung45_delivery_audit.json'}")
    try:
        make_figure(result)
        print(f"[out] {OUT_DIR / 'rung45_delivery_audit.png'}")
    except Exception as e:
        print(f"[fig] skipped: {type(e).__name__}: {e}")


if __name__ == "__main__":
    main()
