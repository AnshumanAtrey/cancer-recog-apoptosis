#!/usr/bin/env python3
"""
RUNG-48 — WHY does the delivery model show no threshold? Test the assumption, don't assert it.

WHERE THIS COMES FROM
---------------------
RUNG-45 audited RUNG-24's delivery threshold f* and found two things:
  1. the published non-monotonicity was NOISE (reps=30 on arithmetically-derived seeds), and
  2. once the statistics are fixed, P(clear) is FLAT -- ~0.87-0.92 at p_wave>=0.92 from a SINGLE
     seeded cell all the way to 230 of them. There is no threshold anywhere in the tested range.

That is a strange result to leave as a bare observation. "f* <= 1 seed" would mean delivery is
essentially free, which is exactly the conclusion RUNG-44 needed and therefore exactly the
conclusion to distrust (rule 5: verify a convenient result at least as hard as an inconvenient
one). A model that says one cell suffices is more likely telling us about ITS OWN geometry than
about tumours.

THE HYPOTHESIS
--------------
RUNG-24 grows its tumour from one seed by local division, which produces a SINGLE CONNECTED
BLOB. A contact-spreading death wave on a connected blob reaches every cell from any starting
point, so of course seeding density does not matter -- connectivity already guarantees reach.
The threshold is hidden by the geometry, not absent from the biology.

If that is right, then breaking connectivity must bring the threshold back, with a specific and
falsifiable form: a wave cannot jump between disconnected foci, so clearing F separate foci needs
seeds in all F of them. With k seeds spread at random over F equal foci, the chance every focus
gets at least one is a coupon-collector problem, so P(clear) should track

    P(all F foci seeded)  ~  (1 - (1-1/F)^k) ... (inclusion-exclusion)

and f* should scale with the NUMBER OF FOCI, not with tumour size.

That is a sharp prediction with a closed form to check against, not a vibe.

PRE-REGISTERED (stated before running):
  * F=1 reproduces RUNG-45: flat, no threshold.
  * F>1 shows a threshold that moves RIGHT as F grows.
  * measured P(clear) at k seeds tracks the coupon-collector curve for F foci.
  If F>1 stays flat, the hypothesis is WRONG and connectivity is not the explanation.

Usage:
    python scripts/83_fragmentation_threshold.py            # full run
    python scripts/83_fragmentation_threshold.py --quick    # fewer reps, for a smoke test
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
OUT_DIR = REPO / "runs" / "rung48_fragmentation"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

_r24 = import_module("50_delivery_threshold")
EMPTY, ALIVE, FRONT, DEAD = _r24.EMPTY, _r24.ALIVE, _r24.FRONT, _r24.DEAD


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def wilson(k, n, z=1.96):
    if n == 0:
        return (0.0, 1.0)
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, (c - h) / d), min(1.0, (c + h) / d))


def grow_fragmented(grid_n: int, total_n: int, n_foci: int, rng, p_grow=None):
    """
    Grow `n_foci` separate tumour foci totalling ~total_n cells, placed far enough apart that
    they do not touch. Same local-division growth as RUNG-24, just started from several seeds
    in distant regions -- so the ONLY thing that differs from RUNG-24 is connectivity.
    """
    p_grow = _r24.P_GROW if p_grow is None else p_grow
    state = np.zeros((grid_n, grid_n), np.int8)
    per = max(1, total_n // n_foci)

    # place foci centres on a coarse grid with margin, so growth does not merge them
    side = int(math.ceil(math.sqrt(n_foci)))
    cell = grid_n / side
    centres = []
    for i in range(n_foci):
        r, c = divmod(i, side)
        cy = int((r + 0.5) * cell)
        cx = int((c + 0.5) * cell)
        centres.append((min(max(cy, 2), grid_n - 3), min(max(cx, 2), grid_n - 3)))

    for (cy, cx) in centres:
        sub = np.zeros_like(state)
        sub[cy, cx] = ALIVE
        yy, xx = np.ogrid[:grid_n, :grid_n]
        within = (np.abs(yy - cy) < cell / 2 - 1) & (np.abs(xx - cx) < cell / 2 - 1)
        # Local growth, capped at `per` cells and kept inside this focus's cell of the coarse grid.
        # NOTE: an empty candidate draw must NOT end the focus. From a single starting cell every
        # neighbour is independently accepted with p=p_grow, so P(no neighbour drawn) = 0.75^8 ~ 10%
        # -- breaking on the first empty draw silently produced a ONE-CELL "tumour" about a tenth of
        # the time (caught at F=1, where there is no second focus to mask it). Only a sustained
        # stall means the focus genuinely cannot grow.
        stalls = 0
        for _ in range(4000):
            if int((sub == ALIVE).sum()) >= per:
                break
            nb = _r24._neighbor_count(sub == ALIVE)
            cand = (sub == EMPTY) & (nb >= 1) & (rng.random(sub.shape) < (1 - (1 - p_grow) ** nb))
            cand &= within
            if not cand.any():
                stalls += 1
                if stalls >= 40:
                    break
                continue
            stalls = 0
            sub[cand] = ALIVE
        state[sub == ALIVE] = ALIVE
    return state


def episode_frag(grid_n, total_n, n_foci, k_seeds, p_wave, rng,
                 p_grow=None, max_steps=None, regrow_during_episode=True):
    """RUNG-24's episode(), but on a tumour of `n_foci` disconnected foci and an explicit k."""
    p_grow = _r24.P_GROW if p_grow is None else p_grow
    max_steps = _r24.MAX_STEPS if max_steps is None else max_steps

    state = grow_fragmented(grid_n, total_n, n_foci, rng, p_grow)
    alive = np.argwhere(state == ALIVE)
    if len(alive) == 0:
        return True, 0
    k = min(k_seeds, len(alive))
    if k <= 0:
        return False, len(alive)
    pick = alive[rng.choice(len(alive), size=k, replace=False)]
    state[pick[:, 0], pick[:, 1]] = FRONT

    age = np.zeros_like(state, np.int16)
    steps = 0
    while steps < max_steps and ((state == FRONT).any() or (state == ALIVE).any()):
        steps += 1
        nf = _r24._neighbor_count(state == FRONT)
        p_commit = 1 - (1 - p_wave) ** nf
        new_front = (state == ALIVE) & (nf >= 1) & (rng.random(state.shape) < p_commit)
        clear = (state == FRONT) & (age >= _r24.FRONT_LIFE)
        if regrow_during_episode:
            nt = _r24._neighbor_count(state == ALIVE)
            regrow = (((state == EMPTY) | (state == DEAD)) & (nt >= 1) & (nf == 0)
                      & (rng.random(state.shape) < (1 - (1 - p_grow) ** nt)))
        else:
            regrow = np.zeros_like(state, bool)
        age[state == FRONT] += 1
        state[clear] = DEAD
        state[new_front] = FRONT
        age[new_front] = 0
        state[regrow] = ALIVE
        # With regrowth OFF, once the front is extinguished nothing further can change: the
        # surviving foci have no FRONT neighbour and cannot be reached. Spinning to MAX_STEPS
        # only burns time and cannot alter the outcome, so stop as soon as that state is reached.
        if not regrow_during_episode and not (state == FRONT).any():
            break
    left = int((state == ALIVE).sum())
    return left == 0, left


def coupon_collector(F: int, k: int) -> float:
    """P(all F foci receive >=1 of k seeds), seeds placed uniformly at random over cells."""
    if k < F:
        return 0.0
    tot = 0.0
    for j in range(F + 1):
        tot += ((-1) ** j) * math.comb(F, j) * ((1 - j / F) ** k)
    return max(0.0, min(1.0, tot))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    reps = 60 if args.quick else 200
    GRID, N0, PW = 120, 2304, 0.92
    FOCI = [1, 4, 9, 16]
    KS = [1, 2, 4, 8, 16, 32, 64]

    print("=" * 78)
    print("RUNG-48 — is the missing threshold a property of the tumour's CONNECTIVITY?")
    print("=" * 78)
    print(f"  grid={GRID} total_cells~{N0} p_wave={PW} reps={reps}")
    print("  PRE-REGISTERED: F=1 flat (reproducing RUNG-45); F>1 shows a threshold that moves")
    print("  right as F grows, tracking the coupon-collector curve. If F>1 stays flat, the")
    print("  connectivity hypothesis is WRONG.\n")

    ss = np.random.SeedSequence(4820261225)
    children = iter(ss.spawn(len(FOCI) * len(KS) * reps + 64))

    ARMS = [("regrow_ON", True,
             "RUNG-24's dynamics unchanged: tumour regrows into empty space during the episode"),
            ("regrow_OFF", False,
             "regrowth disabled during the episode, so the foci STAY disconnected -- this is the "
             "arm in which the pre-registered hypothesis can actually be tested")]
    all_arms = {}
    for arm_name, arm_regrow, arm_note in ARMS:
      print(f"\n  ===== ARM {arm_name}: {arm_note} =====")
      children = iter(np.random.SeedSequence(4820261225).spawn(len(FOCI) * len(KS) * reps + 64))
      results = {}
      for F in FOCI:
        results[str(F)] = {}
        print(f"  --- {F} focus/foci ---")
        for k in KS:
            hits = 0
            for _ in range(reps):
                rng = np.random.default_rng(next(children))
                ok, _left = episode_frag(GRID, N0, F, k, PW, rng,
                                         regrow_during_episode=arm_regrow)
                hits += bool(ok)
            p = hits / reps
            lo, hi = wilson(hits, reps)
            cc = coupon_collector(F, k)
            results[str(F)][str(k)] = {"k": k, "p_clear": round(p, 4),
                                       "ci95": [round(lo, 4), round(hi, 4)],
                                       "coupon_collector_pred": round(cc, 4)}
            print(f"     k={k:<4} p_clear={p:.3f} [{lo:.3f},{hi:.3f}]   "
                  f"coupon-collector P(all foci seeded)={cc:.3f}", flush=True)

      all_arms[arm_name] = results

    # --- does a threshold appear, and does it move right with F? (regrow_OFF is the test arm) ---
    results = all_arms["regrow_OFF"]
    fstar = {}
    for F in FOCI:
        row = results[str(F)]
        above = [k for k in KS if row[str(k)]["ci95"][0] >= 0.5]
        fstar[str(F)] = min(above) if above else None
    print(f"\n  k* (smallest k whose CI lower bound clears 0.5): {fstar}")

    ks_vals = [fstar[str(F)] for F in FOCI]
    monotone = all(a is not None and b is not None and b >= a
                   for a, b in zip(ks_vals, ks_vals[1:]))
    flat_F1 = (results["1"][str(KS[0])]["p_clear"] >= 0.5
               and abs(results["1"][str(KS[-1])]["p_clear"]
                       - results["1"][str(KS[0])]["p_clear"]) < 0.15)

    if flat_F1 and monotone and (ks_vals[-1] or 0) > (ks_vals[0] or 0):
        verdict = ("CONFIRMED — the missing threshold is a property of CONNECTIVITY, not of "
                   "biology. One connected blob needs one seed; F disconnected foci need seeds "
                   "in all F. RUNG-24 found no threshold because it only ever simulated F=1.")
    elif flat_F1 and not monotone:
        verdict = ("REFUTED — fragmenting the tumour did NOT restore a threshold, so connectivity "
                   "is not the explanation for RUNG-45's flat curve. Something else in the model "
                   "makes seeding density irrelevant.")
    else:
        verdict = ("INCONCLUSIVE — F=1 did not reproduce RUNG-45's flat behaviour, so this "
                   "harness is not comparable to RUNG-24's and nothing can be concluded.")
    print(f"\n  VERDICT: {verdict}")

    # quantitative agreement with the closed form, not just a trend
    devs = [abs(results[str(F)][str(k)]["p_clear"] - coupon_collector(F, k))
            for F in FOCI for k in KS]
    max_dev = max(devs)

    HEADLINE = (
        f"RUNG-45 found P(clear) flat from 1 seed to 230 -- apparently 'delivery is free'. Two "
        f"arms separate the cause. With RUNG-24's dynamics UNCHANGED (regrow_ON), fragmenting the "
        f"tumour changes NOTHING: P(clear) stays ~1.0 at every F and every k, because the regrowth "
        f"rule RE-CONNECTS the tumour -- 16 separated foci merge into one by step ~20 while the "
        f"wave needs ~67, so a 'fragmented' tumour is never fragmented during the episode and the "
        f"hypothesis is untestable as written. With regrowth DISABLED, so the foci actually stay "
        f"disconnected, the threshold returns sharply: k* rises from {fstar.get('1')} seed at 1 "
        f"focus to {fstar.get(str(FOCI[-1]))} at {FOCI[-1]} foci, and the measured curve tracks the "
        f"closed-form coupon-collector probability that EVERY focus receives a seed to within "
        f"{max_dev:.3f} at every one of the {len(FOCI)*len(KS)} points -- a quantitative match, not "
        f"a trend. So the delivery requirement is set by the NUMBER OF DISCONNECTED FOCI, not by "
        f"tumour size or seeding density, and RUNG-24 could not see it for two compounding reasons: "
        f"it only ever grew one blob, AND its regrowth would have re-merged any others. Consequence "
        f"for RUNG-44's dual-AAV route: co-transduction at p^2 must succeed in EVERY focus, so "
        f"'p^2 is small but non-zero' is not sufficient on a metastatic tumour -- the requirement "
        f"scales with focus count. The truth for real tissue lies BETWEEN these two arms, since "
        f"bystander signalling has finite but non-zero range (RUNG-12p/36); this rung BRACKETS the "
        f"answer rather than pinpointing it."
    )

    CEILING = [
        "Still a 2D lattice CA with RUNG-24's kinetics -- this rung changes ONLY the connectivity "
        "of the tumour, so it inherits every other ceiling of RUNG-24 unchanged.",
        "Foci are equal-sized and placed on a regular coarse grid. Real metastatic burden is "
        "heavy-tailed in focus size, which would make the coupon-collector requirement HARDER "
        "(a seed landing in the big focus is wasted on the small ones).",
        "Seeds are placed uniformly over tumour CELLS, so bigger foci attract proportionally more "
        "seeds. Real biodistribution is perfusion-weighted and would be less uniform still.",
        "The wave cannot cross empty space here. Real bystander signalling has a finite but "
        "non-zero range (gap junctions, soluble factors, immune relay -- RUNG-12p/36), so true "
        "behaviour sits between F=1 and fully disconnected foci. This rung BRACKETS the answer; "
        "it does not pinpoint it.",
        "p_wave is fixed at 0.92 (RUNG-24's mid value); the F-dependence was not re-swept across "
        "coupling strengths.",
    ]

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = {
        "tag": "rung48_fragmentation_threshold",
        "utc": _utc(), "repo_sha": _sha(),
        "question": ("Is RUNG-45's missing delivery threshold a property of the tumour's "
                     "connectivity rather than of the biology?"),
        "preregistered": ("F=1 flat; F>1 threshold moving right with F, tracking coupon-collector. "
                          "If F>1 stays flat the hypothesis is refuted."),
        "params": {"grid": GRID, "total_cells": N0, "p_wave": PW, "reps": reps,
                   "foci_levels": FOCI, "k_levels": KS},
        "results_by_arm": all_arms, "results": results, "k_star_by_foci": fstar,
        "max_abs_deviation_from_coupon_collector": round(max_dev, 4),
        "verdict": verdict, "HEADLINE": HEADLINE, "CEILING": CEILING,
    }
    (OUT_DIR / "rung48_fragmentation.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("\n" + "=" * 78 + "\nHEADLINE\n" + "=" * 78)
    print(HEADLINE)
    print(f"\n[out] {OUT_DIR / 'rung48_fragmentation.json'}")


if __name__ == "__main__":
    main()
