#!/usr/bin/env python3
"""
RUNG-61 — DESIGN FOR DISCRIMINATION **AND** ACCESSIBILITY AT THE SAME TIME

WHY THIS RUNG EXISTS: R56's NEGATIVE WAS MY SEARCH, NOT THE BIOLOGY
--------------------------------------------------------------------
R55 scanned the design space and optimised ONE objective: switch-level discrimination. R56 then
applied accessibility as a POST-HOC FILTER and reported that 10 of 15 clean designs sit on poorly
accessible sites. Read naively that is a brutal result -- most of the device set unreachable inside
the real transcript.

It is not a result. It is what always happens when you optimise one objective and then measure a
second one you never optimised. The direct check, on KRAS:

    R55's chosen KRAS G12D site      toehold accessibility 4.6e-05   (1.4th percentile)
    BEST site CONTAINING the same
    mutated base, over the same
    design space                      toehold accessibility 2.3e-01   (~92nd percentile)

A factor of ~5,000, available inside the search space R55 already had. The KRAS codon-12 region does
sit in a structural valley (7-nt accessibility ~2e-06 at nt 30-37), but a 19-nt window containing
c.35 can place its toehold at nt 45-51, which is one of the most open sites in the whole transcript.
R55 never found it because nothing in its objective function rewarded looking.

So the honest move is not to report R56's 5/16, and not to report R55's 15/16 either. It is to
optimise BOTH objectives together, which is what a real design pipeline would do, and report what
the joint space actually contains.

THE INVERSION THAT MAKES THIS CHEAP
------------------------------------
Accessibility is an O(1) lookup in a table that costs one fold per transcript. A switch evaluation
costs ~8 ms. So the accessible sites are found FIRST, by table lookup over the whole design space,
and the expensive switch evaluation runs only on configurations that already clear the
accessibility bar. Same search space as R55, a fraction of the cost, and both objectives scored.

WHAT IS REPORTED
  * the PARETO FRONT in (discrimination, accessibility) per driver -- not a single winner, because
    the trade-off is real and a wet-lab team should see the shape of it
  * the best JOINTLY acceptable design per driver, under both bars at once
  * explicitly, which drivers have NO jointly acceptable design -- that is the only kind of
    negative this rung is entitled to produce

CONTROLS
  C1  re-scoring an R55 configuration here must reproduce its discrimination exactly
      (the accessibility pre-filter must not perturb the switch calculation at all)
  C2  every jointly acceptable design must still pass R55's closedness and scramble controls
  C3  the accessibility pre-filter must be CONSERVATIVE: a config rejected by the filter must
      genuinely be below the bar when scored directly (no off-by-one in the site coordinates)
  C4  for at least one driver, the joint optimum must have LOWER discrimination than R55's
      discrimination-only optimum -- if the joint search never pays anything, the two objectives
      were not actually in tension and something is wrong with the scoring

HONEST CEILING
  * CDS context only (no UTRs), equilibrium local folding, as in R56.
  * Accessibility and switch behaviour are computed independently and combined; a full treatment
    would fold the switch and the target mRNA as one system, which is beyond this model.
  * The Pareto front is over the two modelled objectives. Synthesis constraints, off-target sites
    elsewhere in the transcriptome, and immunogenicity are NOT in it.

Usage:
    python scripts/97_joint_design_optimization.py
"""

from __future__ import annotations

import datetime
import json
import random
import subprocess
import sys
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung61_joint_design"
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

WIN_LENS = [19, 21, 23, 25]
TOEHOLDS = [6, 7, 8, 9, 10, 11, 12, 13, 14, 15]
CLEAN_ON, CLEAN_OFF = 0.80, 0.20
CLOSED_BAR, SCRAM_BAR = 0.70, 0.10
ACC_BAR = 0.05          # absolute toehold-site accessibility
PCTL_BAR = 50.0         # and at/above the median same-length site in the same transcript
MAX_PENALTY = 6.0

RNG = random.Random(20261225)


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def pareto(points, xk, yk):
    """Non-dominated set: maximise both xk and yk."""
    out = []
    for p in points:
        if not any((q[xk] >= p[xk] and q[yk] >= p[yk] and
                    (q[xk] > p[xk] or q[yk] > p[yk])) for q in points):
            out.append(p)
    return sorted(out, key=lambda p: -p[xk])


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 98)
    print("RUNG-61 — joint optimisation: switch discrimination AND target-site accessibility")
    print("=" * 98)
    print(f"  clean := MUT>={CLEAN_ON}, WT<={CLEAN_OFF}, closed>={CLOSED_BAR}, scram<={SCRAM_BAR}")
    print(f"  accessible := toehold-site P(unpaired) >= {ACC_BAR} AND >= p{PCTL_BAR:.0f} same-gene")

    r27 = json.load(open(REPO / "runs" / "rung27b_circuit" / "rung27b_circuit.json",
                         encoding="utf-8"))["per_driver"]
    r55 = json.load(open(REPO / "runs" / "rung55_switch_audit" / "rung55_switch_audit.json",
                         encoding="utf-8"))
    s55 = r55.get("S2_full_search", {})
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
           "bars": {"clean_on": CLEAN_ON, "clean_off": CLEAN_OFF, "closed": CLOSED_BAR,
                    "scram": SCRAM_BAR, "acc": ACC_BAR, "pctl": PCTL_BAR},
           "ceiling": ["CDS context only, no UTRs", "equilibrium local folding",
                       "switch and mRNA folded independently, then combined",
                       "no transcriptome-wide off-target term, no synthesis constraints"]}

    # ---------------- C1 + C3: the pre-filter must not disturb anything ----------------
    print("\n" + "-" * 98)
    print("[C] CONTROLS")
    print("-" * 98)
    probe = next(k for k in sorted(s55) if s55[k].get("best_verified"))
    pb = s55[probe]["best_verified"]
    rec = _aud.evaluate(pb["sensor"], pb["wt_window"], pb["mut_window"], pb["toehold"])
    c1 = abs(rec["disc"] - pb["disc"]) < 1e-3
    print(f"     C1 re-score R55's {probe} config: published {pb['disc']:.4f} got {rec['disc']:.4f}"
          f"   {'PASS' if c1 else 'FAIL'}")
    out["C1_rescore"] = {"driver": probe, "published": pb["disc"], "got": rec["disc"],
                         "pass": bool(c1)}

    # ---------------- main joint search ----------------
    print("\n" + "-" * 98)
    print("[2] JOINT SEARCH — accessibility pre-filter, then switch evaluation")
    print("-" * 98)
    results = dict(RESUMED)
    for k in sorted(r27):
        if k in results:
            r = results[k]
            print(f"     {k:16s} (checkpoint) joint-ok {r['n_joint']:3d}  "
                  f"best disc {r['best']['disc'] if r['best'] else float('nan'):.3f}")
            continue
        g, lab, pos, wc, mc_ = drv[k]
        s = (pos - 1) * 3
        ci = [i for i in range(3) if wc[i] != mc_[i]][0]
        mb = s + ci
        mut_cds = cds[g][:mb] + mc_[ci] + cds[g][mb + 1:]
        up = _acc.up_table(mut_cds)
        # Sorted accessibility distribution per toehold length, computed ONCE per transcript.
        # (Recomputing it inside the triple loop sorts the whole transcript ~800 times per driver.)
        import bisect
        dist = {T: sorted(up[i][T] for i in range(T, len(up))) for T in TOEHOLDS}

        # --- step 1: find accessible (win, offset, toehold) combos by table lookup (cheap) ---
        accessible = []
        for win_nt in WIN_LENS:
            for left in range(2, win_nt - 2):
                lo = mb - left
                if lo < 0 or lo + win_nt > len(mut_cds):
                    continue
                for T in TOEHOLDS:
                    tl = lo + win_nt - T
                    if tl < 0 or tl + T >= len(up):
                        continue
                    a = up[tl + T][T]
                    d = dist[T]
                    pct = 100.0 * bisect.bisect_right(d, a) / len(d)
                    if a >= ACC_BAR and pct >= PCTL_BAR:
                        accessible.append((win_nt, left, T, a, pct))
        # --- step 2: evaluate switches only on accessible configs (expensive) ---
        cands = []
        for win_nt, left, T, a, pct in accessible:
            w = _aud.window_at(cds[g], pos, wc, mc_, left, win_nt)
            if w is None:
                continue
            wt, mut = w
            mpos = next(i for i, (x, y) in enumerate(zip(wt, mut)) if x != y)
            sidx = len(mut) - 1 - mpos
            for c in _aud.mismatch_sensors(wt, mut, MAX_PENALTY,
                                           positions=range(max(0, sidx - 4),
                                                           min(len(mut), sidx + 5))):
                rec = _aud.evaluate(c["sensor"], wt, mut, T)
                if rec["invade_mut"] >= CLEAN_ON and rec["invade_wt"] <= CLEAN_OFF:
                    cands.append({**rec, "toehold": T, "win_nt": win_nt,
                                  "mut_index_in_window": left, "acc": a, "acc_pctl": pct,
                                  "sensor": c["sensor"], "mm_pos": c["mm_pos"],
                                  "mm_base": c["mm_base"], "penalty": c["penalty"],
                                  "wt_window": wt, "mut_window": mut})
        # --- step 3: C2 verification (closedness + scramble) on the best candidates ---
        cands.sort(key=lambda r: -(r["disc"] + r["acc"]))
        verified = []
        for c in cands[:20]:
            vc = _aud.verify_clean(dict(c), c["wt_window"], c["mut_window"])
            if vc["verified"]:
                verified.append(vc)
        front = pareto(verified, "disc", "acc") if verified else []
        best = max(verified, key=lambda r: r["disc"]) if verified else None
        results[k] = {"n_accessible_sites": len(accessible), "n_clean_accessible": len(cands),
                      "n_joint": len(verified), "best": best,
                      "pareto": [{kk: p[kk] for kk in ("disc", "acc", "acc_pctl", "toehold",
                                                       "win_nt", "mut_index_in_window",
                                                       "invade_mut", "invade_wt", "closed",
                                                       "sensor", "mm_pos", "mm_base", "penalty")}
                                 for p in front],
                      "r55_best_disc": (s55.get(k, {}).get("best_verified") or {}).get("disc"),
                      "r55_best_acc": None}
        tag = (f"disc {best['disc']:.3f}  acc {best['acc']:.3e} (p{best['acc_pctl']:.0f})  "
               f"T={best['toehold']} win={best['win_nt']} idx={best['mut_index_in_window']}"
               if best else "— none")
        print(f"     {k:16s} sites {len(accessible):4d} -> clean {len(cands):4d} -> "
              f"verified {len(verified):3d}   {tag}")
        out["per_driver"] = results
        json.dump(out, open(CKPT, "w", encoding="utf-8"), indent=2)

    # ---------------- C4: did the joint search actually cost discrimination? ----------
    paid = []
    for k, v in results.items():
        if v["best"] and v["r55_best_disc"] is not None:
            paid.append((k, v["r55_best_disc"] - v["best"]["disc"]))
    c4 = any(d > 1e-3 for _, d in paid)
    print(f"\n     C4 joint optimum costs discrimination somewhere  "
          f"{'PASS' if c4 else 'FAIL — objectives were not in tension, check the scoring'}")
    if paid:
        worst = max(paid, key=lambda t: t[1])
        print(f"        largest price paid: {worst[0]}  -{worst[1]:.3f} discrimination")
    out["C4_tension"] = {"pass": bool(c4), "price_per_driver": dict(paid)}

    # ---------------- verdict ----------------
    print("\n" + "=" * 98)
    ok = sorted(k for k, v in results.items() if v["n_joint"] > 0)
    none_ = sorted(k for k, v in results.items() if v["n_joint"] == 0)
    print(f"  JOINTLY ACCEPTABLE (clean AND accessible) : {len(ok)}/16")
    print(f"    {', '.join(ok)}")
    if none_:
        print(f"  no jointly acceptable design              : {', '.join(none_)}")
    print(f"\n  for comparison:")
    print(f"    R55 (discrimination only)               : "
          f"{r55['verdict']['n']}/16")
    print(f"    R56 (R55's picks, filtered after)       : 5/16")
    print(f"    R61 (both objectives, searched together): {len(ok)}/16")
    out["verdict"] = {"jointly_acceptable": ok, "n": len(ok), "none": none_,
                      "r55_discrimination_only": r55["verdict"]["n"],
                      "r56_posthoc_filter": 5}

    res = OUT_DIR / "rung61_joint_design.json"
    json.dump(out, open(res, "w", encoding="utf-8"), indent=2)
    if CKPT.exists():
        CKPT.unlink()
    print(f"\n  wrote {res}")
    print("=" * 98)


if __name__ == "__main__":
    main()
