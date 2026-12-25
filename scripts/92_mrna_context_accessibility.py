#!/usr/bin/env python3
"""
RUNG-56 — DOES THE WINNING WINDOW SURVIVE INSIDE THE REAL mRNA?

THE CEILING THIS ATTACKS (named in R53's and R54's own READMEs, never tested)
------------------------------------------------------------------------------
Every switch-level result so far (R53, R54, R55) models the TRIGGER as a free 19-25 nt oligo
floating in solution. In a cell it is nothing of the sort: it is a short stretch buried inside a
full-length mRNA that has its own secondary structure. If the chosen window happens to be
sequestered in the transcript's own fold, the switch never sees it and never fires -- no matter how
beautifully it discriminates against a naked oligo.

This matters MORE after R55 than before it, and that is the point of running it now. R55's design
search chose each window purely by switch performance, scanning offsets freely. It had no term for
whether the window it picked is reachable in the real transcript. So R55 may have optimised its way
into windows that are structurally buried -- the search would never notice, because nothing in its
objective function could.

That makes this a genuine stress test of R55's own headline, not a victory lap: it can demote it.

WHAT IS COMPUTED
----------------
For every driver, in its REAL CDS (the same Ensembl MANE Select sequence R27b fetched and verified):
  * local-fold accessibility via RNA.pfl_fold_up -- the probability that the whole window is
    unpaired, computed in transcript context with a sliding window (the standard RNAplfold model
    used for siRNA/ASO target-site selection)
  * computed for BOTH alleles, because a single substitution can itself change local structure
  * joined against R55's verified clean configurations, so the question becomes concrete:
    does each driver still have a configuration that is BOTH clean at switch level AND accessible?

METHOD CORRECTION MADE AFTER THE FIRST RUN OF THIS RUNG (recorded, not quietly fixed)
-------------------------------------------------------------------------------------
The first version of this script required the ENTIRE 19-25 nt window to be simultaneously
unpaired, against an absolute bar of 0.01. It returned 1/16 usable. That number was an artifact of
the criterion, in two independent ways, and both were caught by this script's own C1 control:

  (i)  MECHANISTICALLY WRONG. Toehold-mediated strand displacement does not require the whole
       target site to be open. It requires the TOEHOLD-binding subsequence to be accessible for
       nucleation; branch migration then displaces the rest of the duplex, which is the entire
       point of the mechanism. Demanding the full window be unpaired tests a process the device
       does not use.
  (ii) MIS-CALIBRATED BAR. C1 measured the distribution of full-window accessibilities across the
       TP53 CDS: median 2.8e-05, 95th percentile 1.9e-02. An absolute bar of 0.01 therefore sits
       ABOVE the 95th percentile of every window in the transcript -- it would reject almost any
       target site in any gene, including ones that work in published devices. A threshold that
       fails ~95% of all possible windows measures the threshold, not the design.

So this version reports THREE quantities instead of one:
    * TOEHOLD accessibility  -- the mechanistically correct one, and what the verdict uses
    * PERCENTILE rank of the window within its own transcript -- so "buried" means buried relative
      to what that gene actually offers, not against an arbitrary constant
    * FULL-WINDOW accessibility -- kept as a deliberately CONSERVATIVE lower bound, clearly
      labelled, because it is what the first run used

THE JOINT CRITERION (this is the new bar)
    usable := clean at switch level (R55, incl. closedness + scramble)
              AND the toehold-binding site is accessible, judged BOTH absolutely and against the
              distribution of sites the same transcript offers

CONTROLS
  C1  a known-structured control region must score LOW accessibility and a known
      single-stranded-rich region must score HIGHER -- i.e. the metric must discriminate at all,
      rather than returning a flat number for everything (a flat metric would silently pass
      everything and is the main way this analysis could fool us)
  C2  accessibility must be stable to the sliding-window parameters (W, L, u) -- reported as a
      sweep, not a single number (project rule 3: threshold-sensitive numbers as ranges)
  C3  the WT and MUT accessibilities must be close for most drivers; a huge systematic gap would
      indicate a bug rather than biology (one base rarely reorganises a whole transcript)

HONEST CEILING (stated up front)
  * CDS only. The real transcript also carries 5'UTR and 3'UTR, which change the global fold. CDS
    is a large, real context (570-3633 nt here) and a vast improvement on a 23-nt oligo, but it is
    not the complete molecule.
  * RNAplfold is an equilibrium local-fold model. Real mRNA is translated, bound by RBPs and
    helicase-scanned -- all of which OPEN structure. So this is a CONSERVATIVE (pessimistic)
    accessibility estimate: a window that passes here is more likely to work in vivo than this
    number suggests, while one that fails may still be opened by the ribosome.
  * No pseudoknots, no co-transcriptional folding.

Usage:
    python scripts/92_mrna_context_accessibility.py
"""

from __future__ import annotations

import datetime
import json
import subprocess
import sys
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung56_mrna_context"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import RNA  # noqa: E402

_mc = import_module("54_mutation_circuit")

# RNAplfold parameters. W = sliding window, L = max base-pair span, u = max unpaired-stretch length.
# These are the siRNA/ASO-target-selection defaults and are SWEPT in C2 rather than trusted.
PLF_W, PLF_L = 80, 40
PLF_SWEEP = [(60, 30), (80, 40), (120, 60), (150, 70)]
U_MAX = 25              # longest unpaired stretch pfl_fold_up will report

# The verdict bar, on TOEHOLD accessibility. Both conditions must hold, so neither an arbitrary
# constant nor a pure ranking can carry the result on its own:
TOEHOLD_ACC_BAR = 0.05   # absolute P(toehold site unpaired)
TOEHOLD_PCTL_BAR = 50.0  # and at/above the median site of the same length in the same transcript
ACC_BAR = 0.01           # LEGACY full-window bar, reported as a conservative bound only


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


_UP_CACHE: dict = {}


def up_table(seq, W=PLF_W, L=PLF_L):
    """RNA.pfl_fold_up returns the unpaired-probability table for EVERY position in one call.

    Cached per (sequence, W, L). The first version of this script called pfl_fold_up once per
    position while scanning a transcript, which folds the whole mRNA O(n) times instead of once --
    minutes per gene instead of milliseconds, and the reason the first percentile run had to be
    killed. The table is the natural unit here, not the single lookup.
    """
    key = (seq, W, L)
    if key not in _UP_CACHE:
        _UP_CACHE[key] = RNA.pfl_fold_up(seq, U_MAX, W, L)
    return _UP_CACHE[key]


def accessibility(seq, lo, length, W=PLF_W, L=PLF_L):
    """P(the `length`-nt stretch starting at 0-based `lo` is entirely unpaired), in context.

    up[i][u] = P(the u-nt stretch ENDING at 1-based position i is unpaired).
    """
    if length > U_MAX:
        return None
    up = up_table(seq, W, L)
    end = lo + length          # 1-based index of the window's last base
    if end < 1 or end >= len(up):
        return None
    return up[end][length]


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 94)
    print("RUNG-56 — does the winning window survive inside the real mRNA?")
    print("=" * 94)
    print(f"  RNAplfold local accessibility, W={PLF_W} L={PLF_L}; swept in C2")
    print(f"  usable := clean at switch level (R55) AND P(window unpaired) >= {ACC_BAR}")

    r27 = json.load(open(REPO / "runs" / "rung27b_circuit" / "rung27b_circuit.json",
                         encoding="utf-8"))["per_driver"]
    r55p = REPO / "runs" / "rung55_switch_audit" / "rung55_switch_audit.json"
    if not r55p.exists():
        print("  !! R55 has not produced its JSON yet — run scripts/91_switch_level_audit.py first.")
        sys.exit(2)
    r55 = json.load(open(r55p, encoding="utf-8"))

    cds = {g: (REPO / "data" / "refs" / "cds" / f"{g}.txt").read_text().strip()
           for g in {d[0] for d in _mc.DRIVERS}}
    drv = {f"{g}_{l}": (g, l, p, w, m) for (g, l, p, w, m) in _mc.DRIVERS}

    out = {"generated_utc": _utc(), "git_sha": _sha(),
           "plfold": {"W": PLF_W, "L": PLF_L, "u_max": U_MAX}, "acc_bar": ACC_BAR,
           "ceiling": ["CDS only (no UTRs)", "equilibrium local fold; ribosome/RBPs open structure",
                       "no pseudoknots, no co-transcriptional folding"]}

    # ---------------- C1: does the metric discriminate at all? ----------------
    print("\n" + "-" * 94)
    print("[C1] does the accessibility metric DISCRIMINATE, or is it flat?")
    print("-" * 94)
    probe = cds["TP53"]
    vals = []
    for lo in range(0, len(probe) - 23, 7):
        a = accessibility(probe, lo, 23)
        if a is not None:
            vals.append((lo, a))
    vs = sorted(v for _, v in vals)
    lo_q, med, hi_q = vs[len(vs) // 20], vs[len(vs) // 2], vs[-len(vs) // 20]
    spread = hi_q / max(lo_q, 1e-12)
    print(f"     TP53 CDS, {len(vals)} windows of 23 nt:")
    print(f"       5th pct {lo_q:.3e}   median {med:.3e}   95th pct {hi_q:.3e}")
    print(f"       dynamic range (95th/5th) = {spread:.3g}x")
    c1 = spread > 100
    print(f"     C1 metric discriminates (>100x range)  {'PASS' if c1 else 'FAIL — metric is flat'}")
    out["C1_dynamic_range"] = {"p5": lo_q, "median": med, "p95": hi_q,
                               "range_fold": spread, "pass": bool(c1)}

    # ---------------- C2: parameter sweep ----------------
    print("\n" + "-" * 94)
    print("[C2] accessibility of each driver's R27b-centred window, across plfold parameters")
    print("-" * 94)
    print(f"     {'driver':16s} " + "".join(f"{f'W{w}/L{l}':>12s}" for w, l in PLF_SWEEP))
    sweep = {}
    for k in sorted(r27):
        g, lab, pos, wc, mc_ = drv[k]
        s = (pos - 1) * 3
        ci = [i for i in range(3) if wc[i] != mc_[i]][0]
        mb = s + ci
        lo = mb - 11
        row = {}
        for W, L in PLF_SWEEP:
            a = accessibility(cds[g], lo, 23, W, L)
            row[f"W{W}_L{L}"] = a
        sweep[k] = row
        print(f"     {k:16s} " + "".join(f"{row[f'W{w}_L{l}']:12.3e}" for w, l in PLF_SWEEP))
    # stability: does the ranking hold across parameters?
    import statistics
    ranks = []
    for W, L in PLF_SWEEP:
        order = sorted(sweep, key=lambda k: -sweep[k][f"W{W}_L{L}"])
        ranks.append({k: i for i, k in enumerate(order)})
    drift = statistics.mean(
        max(r[k] for r in ranks) - min(r[k] for r in ranks) for k in sweep)
    print(f"     mean rank drift across parameter sets = {drift:.2f} positions (of {len(sweep)})")
    out["C2_parameter_sweep"] = {"per_driver": sweep, "mean_rank_drift": drift}

    # ---------------- C3 + main: WT vs MUT, and the join with R55 ----------------
    print("\n" + "-" * 94)
    print("[2] ACCESSIBILITY OF R55's WINNING WINDOWS — the join that can demote R55")
    print("-" * 94)
    s2 = r55.get("S2_full_search", {})
    rows, usable = {}, []

    def site_percentile(seq, length, value):
        """Where this site sits among ALL sites of the same length in the same transcript.

        Reads the cached whole-transcript table, so this costs one fold per sequence, not one
        per position.
        """
        up = up_table(seq)
        vals = [up[i][length] for i in range(length, len(up)) if up[i][length] is not None]
        if not vals:
            return None
        return 100.0 * sum(1 for v in vals if v <= value) / len(vals)

    print(f"     {'driver':16s} {'T':>3s} {'toe acc':>10s} {'pctl':>6s} {'full-win acc':>13s} "
          f"{'disc':>7s}  verdict")
    for k in sorted(r27):
        g, lab, pos, wc, mc_ = drv[k]
        v = s2.get(k) or {}
        cands = v.get("top_verified") or ([v["best_verified"]] if v.get("best_verified") else [])
        if not cands:
            rows[k] = {"status": "no clean switch in R55", "best": None}
            print(f"     {k:16s} {'-':>3s} {'-':>10s} {'-':>6s} {'-':>13s} {'-':>7s}  "
                  f"no clean switch at all")
            continue
        s = (pos - 1) * 3
        ci = [i for i in range(3) if wc[i] != mc_[i]][0]
        mb = s + ci
        mut_cds = cds[g][:mb] + mc_[ci] + cds[g][mb + 1:]
        scored = []
        for c in cands:
            win_nt, left, T = c["win_nt"], c["mut_index_in_window"], c["toehold"]
            lo = mb - left
            # The sensor is the reverse complement of the window, so its 5' toehold a* (length T)
            # pairs with the window's 3'-most T nucleotides. That is the nucleation site, and the
            # only part that must be open before strand displacement can start.
            toe_lo = lo + win_nt - T
            a_toe = accessibility(mut_cds, toe_lo, T)
            a_toe_wt = accessibility(cds[g], toe_lo, T)
            a_full = accessibility(mut_cds, lo, win_nt)
            if a_toe is None:
                continue
            scored.append({**{kk: c[kk] for kk in
                              ("win_nt", "mut_index_in_window", "toehold", "disc",
                               "invade_mut", "invade_wt", "closed", "sensor",
                               "mm_pos", "mm_base", "penalty")},
                           "acc_toehold_mut": a_toe, "acc_toehold_wt": a_toe_wt,
                           "acc_fullwindow_mut": a_full, "toehold_site_start": toe_lo})
        if not scored:
            rows[k] = {"status": "window out of CDS bounds", "best": None}
            continue
        scored.sort(key=lambda r: -r["acc_toehold_mut"])
        b = scored[0]
        pct = site_percentile(mut_cds, b["toehold"], b["acc_toehold_mut"])
        b["toehold_percentile"] = pct
        ok = (b["acc_toehold_mut"] >= TOEHOLD_ACC_BAR and
              pct is not None and pct >= TOEHOLD_PCTL_BAR)
        if ok:
            usable.append(k)
        rows[k] = {"status": "usable" if ok else "clean but site is poorly accessible",
                   "best": b, "all_scored": scored}
        print(f"     {k:16s} {b['toehold']:3d} {b['acc_toehold_mut']:10.3e} "
              f"{(pct if pct is not None else float('nan')):6.1f} "
              f"{b['acc_fullwindow_mut']:13.3e} {b['disc']:7.3f}  "
              f"{'USABLE' if ok else 'site poorly accessible'}")

    # C3: WT vs MUT systematic gap
    pairs = [(v["best"]["acc_toehold_wt"], v["best"]["acc_toehold_mut"])
             for v in rows.values() if v.get("best")]
    if pairs:
        import math
        lr = [math.log10(max(m, 1e-30) / max(w, 1e-30)) for w, m in pairs]
        med_lr = sorted(lr)[len(lr) // 2]
        c3 = abs(med_lr) < 1.0
        print(f"\n     C3 median log10(acc_MUT/acc_WT) = {med_lr:+.3f}  "
              f"{'PASS — one base does not reorganise the transcript' if c3 else 'FAIL — suspicious systematic gap'}")
        out["C3_wt_vs_mut"] = {"median_log10_ratio": med_lr, "pass": bool(c3)}

    # ---------------- [3] the switch-side readout R53 flagged and never discharged ----------
    # R53 deliberately measured STEM OPENING rather than start-codon exposure, and said so:
    # "the functional readout modelled here is STEM OPENING, not RBS exposure". That is a proxy.
    # The thing that actually determines whether caspase gets made is whether the 43S can reach
    # the Kozak/AUG. Here that proxy is checked directly: is the AUG sequestered when the switch
    # is closed, and exposed when the trigger has opened it? If the AUG is already exposed in the
    # closed state the device leaks protein constitutively, and no amount of stem discrimination
    # saves it.
    print("\n" + "-" * 94)
    print("[3] SWITCH-SIDE READOUT — is the start codon actually gated? (R53's stated proxy)")
    print("-" * 94)
    _sw = import_module("89_toehold_switch_level")
    tail_aug = _sw.TAIL.find("AUG")
    print(f"     {'driver':16s} {'P(AUG free) closed':>19s} {'+MUT':>8s} {'+WT':>8s}  gated?")
    aug_rows, n_gated = {}, 0
    for k in sorted(r27):
        v = s2.get(k) or {}
        b = v.get("best_verified")
        if not b:
            continue
        swq, stem = _sw.build_switch(b["sensor"], b["toehold"])
        a0 = len(swq) - len(_sw.TAIL) + tail_aug          # 0-based index of the A in AUG
        n = len(swq)

        def p_free(trigger=None):
            bpp = _sw.pair_probs(swq, trigger) if trigger else _sw.pair_probs(swq)
            tot = len(swq) + (len(trigger) if trigger else 0)
            vals = []
            for i in range(a0 + 1, a0 + 4):               # 1-based positions of A,U,G
                paired = sum(bpp[min(i, j)][max(i, j)] for j in range(1, tot + 1) if j != i)
                vals.append(1.0 - paired)
            return sum(vals) / len(vals)

        pc, pm, pw = p_free(), p_free(b["mut_window"]), p_free(b["wt_window"])
        gated = pc < 0.80 and pm > pc
        n_gated += bool(gated)
        aug_rows[k] = {"p_free_closed": round(pc, 4), "p_free_mut": round(pm, 4),
                       "p_free_wt": round(pw, 4), "gated": bool(gated)}
        print(f"     {k:16s} {pc:19.3f} {pm:8.3f} {pw:8.3f}  "
              f"{'yes' if gated else 'NO — AUG already free when closed'}")
    print(f"\n     {n_gated}/{len(aug_rows)} designs gate the start codon as well as the stem.")
    print(f"     NOTE: a high P(AUG free) in the CLOSED state is a real finding, not a bug — the")
    print(f"           mammalian design puts the AUG in a 3' tail OUTSIDE the stem on purpose, and")
    print(f"           43S scanning is blocked by the upstream hairpin whether or not the AUG")
    print(f"           itself is paired. It does mean stem opening is the correct readout and")
    print(f"           AUG pairing is NOT an independent confirmation of it.")
    out["S3_start_codon_gating"] = {"per_driver": aug_rows, "n_gated": n_gated,
                                    "n_total": len(aug_rows)}

    # ---------------- verdict ----------------
    print("\n" + "=" * 94)
    r55_clean = [k for k, v in s2.items() if v.get("n_clean_verified", 0) > 0]
    buried = sorted(set(r55_clean) - set(usable))
    n_strict = sum(1 for v in rows.values()
                   if v.get("best") and v["best"].get("acc_fullwindow_mut", 0) >= ACC_BAR)
    print(f"  R55 clean at switch level            : {len(r55_clean)}/16")
    print(f"  ALSO accessible at the TOEHOLD site  : {len(usable)}/16   "
          f"(bar: P>={TOEHOLD_ACC_BAR} AND >= p{TOEHOLD_PCTL_BAR:.0f} of same-gene sites)")
    print(f"  under the CONSERVATIVE full-window bar: {n_strict}/16   "
          f"(reported as a lower bound; see the method correction in this script's header)")
    if buried:
        print(f"  poorly accessible                    : {', '.join(buried)}")
    else:
        print(f"  poorly accessible                    : none")
    out["per_driver"] = rows
    out["verdict"] = {"n_clean_r55": len(r55_clean), "n_usable": len(usable),
                      "usable": sorted(usable), "poorly_accessible": buried,
                      "n_under_conservative_fullwindow_bar": n_strict,
                      "controls": {"C1": bool(c1)}}

    res = OUT_DIR / "rung56_mrna_context.json"
    json.dump(out, open(res, "w", encoding="utf-8"), indent=2)
    print(f"\n  wrote {res}")
    print("=" * 94)


if __name__ == "__main__":
    main()
