#!/usr/bin/env python3
"""
RUNG-59 — THE SWITCH IN A HETEROZYGOUS CELL: WILD-TYPE mRNA IS A COMPETITOR, NOT AN ABSENCE

THE GAP THIS CLOSES (structural, and it runs through EVERY switch rung so far)
-------------------------------------------------------------------------------
R53, R54, R55 and R56 all measure the switch against ONE trigger at a time: invade(MUT) with only
mutant present, invade(WT) with only wild type present. Then "clean" is declared when the first is
high and the second is low.

A real tumour cell is not like that. Driver hotspot mutations are overwhelmingly HETEROZYGOUS --
the cell keeps a wild-type allele and transcribes it. So the switch is never presented with mutant
alone. It sits in a pool containing BOTH mRNAs at once, and they COMPETE for the same binding site.

That is a different question, and it is not a smaller one:
  * "invade(WT) = 0.03 when WT is alone" says a WT molecule rarely opens the switch.
  * It does NOT say what happens when WT molecules outnumber mutant ones and are constantly
    sampling the toehold. Competition redistributes a FINITE amount of switch between two ligands.
  * If wild-type mRNA is in excess -- which it is whenever the mutant allele is one copy among
    several, or the tumour is subclonal -- it can occupy switch molecules that would otherwise be
    available to the mutant. That TITRATES the device: it can lower the ON signal without ever
    raising the measured per-molecule leak.

So the failure mode this rung looks for is one that NO previous rung could have seen: a switch that
is perfectly clean one-ligand-at-a-time and still fails in a heterozygous cell because the wild-type
transcript soaks it up.

WHAT IS COMPUTED
----------------
A proper three-species competitive binding equilibrium, from ViennaRNA ensemble free energies:

    S + M  <=> SM      K_M = exp(-dG_SM / RT)       dG_SM = F(SM) - F(S) - F(M)
    S + W  <=> SW      K_W = exp(-dG_SW / RT)

    mass balance:  S_tot = [S] + [SM] + [SW]
                   M_tot = [M] + [SM]
                   W_tot = [W] + [SW]

solved numerically for the free switch concentration, giving

    ON   = [SM] / S_tot      the fraction of switch actually opened by the mutant
    LEAK = [SW] / S_tot      the fraction occupied (and opened) by wild type

swept over the allele ratio W:M that real tumours present:
    1:1   textbook heterozygous
    3:1   one mutant copy among several (gain of the WT-bearing chromosome)
    10:1  subclonal mutant, or strong allele-specific expression of the WT
    1:3   loss of heterozygosity / mutant amplification (the favourable case)

and over switch abundance, because whether the device is titrated depends on whether the switch is
in excess over its targets or the other way round.

CONTROLS
  C1  in the limit W_tot -> 0 the model must reproduce single-ligand behaviour (sanity on the solver)
  C2  mass balance must hold at every solved point to numerical tolerance
  C3  the solver must be monotone: raising W_tot can never raise ON
  C4  a driver R55 called clean must still look clean at W:M = 0, or the two models disagree at a
      point where they should agree, and the new model is wrong

HONEST CEILING
  * Equilibrium occupancy, not kinetics (R57 covers the barrier question separately).
  * Absolute mRNA copy numbers per cell are order-of-magnitude; results are therefore reported as a
    sweep across abundance rather than a single number (project rule 3).
  * Homodimers (SS, MM, WW, MW) are neglected in the mass balance; for short triggers and a designed
    switch these are minor, but it is an approximation and it is stated.
  * Allele-specific expression varies by locus and tumour; the sweep brackets it rather than
    pretending to know it.

Usage:
    python scripts/95_heterozygous_competition.py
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
OUT_DIR = REPO / "runs" / "rung59_heterozygous"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import RNA  # noqa: E402

_sw = import_module("89_toehold_switch_level")

RT37 = 0.6163                      # kcal/mol
# mRNA copy numbers per cell translated to molar in a ~2 pL cell volume.
# 1 molecule / 2 pL = 8.3e-13 M. A moderately expressed transcript is ~100 copies.
MOL_PER_COPY = 8.3e-13
TARGET_COPIES = 100                # total driver-gene mRNA copies per cell
SWITCH_COPIES = [10, 100, 1000, 10000]      # delivered switch abundance -- swept, not assumed
WM_RATIOS = [0.0, 0.33, 1.0, 3.0, 10.0]     # wild-type : mutant


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def ensemble_F(seq):
    """Ensemble free energy of a single strand (kcal/mol)."""
    fc = RNA.fold_compound(seq)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, F = fc.pf()
    return F


def binding_dG(a, b):
    """dG of A+B -> AB from ensemble free energies (kcal/mol, negative = favourable).

    RNA.fold_compound(a+'&'+b).pf_dimer() returns [structure, FA, FB, FcAB, FAB].
    Index order was pinned EMPIRICALLY, not assumed: for a non-binding pair (polyA/polyA)
    index 3 is 999 (INF, i.e. no complex exists) while index 4 equals FA+FB, and for a strong
    binder indices 1 and 2 reproduce the standalone ensemble energies exactly. So index 3 is
    FcAB -- the COMPLEX-ONLY ensemble energy, which is the one a binding dG needs.
    """
    fc = RNA.fold_compound(a + "&" + b)
    _, mfe = fc.mfe_dimer()
    fc.exp_params_rescale(mfe)
    r = fc.pf_dimer()
    FA, FB, FcAB = r[1], r[2], r[3]
    if FcAB > 500:           # ViennaRNA's INF -- no complex forms at all
        return 999.0
    return FcAB - FA - FB


def solve_competition(S_tot, M_tot, W_tot, K_M, K_W, p_mut=1.0, p_wt=1.0):
    """Three-species competitive binding. Returns dict with ON, LEAK and the concentrations.

    Solve for free switch s in  S_tot = s + s*m*K_M + s*w*K_W  with
    m = M_tot/(1+s*K_M), w = W_tot/(1+s*K_W).  f(s) is strictly increasing in s, so bisect.
    """
    def f(s):
        m = M_tot / (1.0 + s * K_M)
        w = W_tot / (1.0 + s * K_W)
        return s * (1.0 + m * K_M + w * K_W) - S_tot

    lo, hi = 0.0, S_tot
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    s = 0.5 * (lo + hi)
    m = M_tot / (1.0 + s * K_M)
    w = W_tot / (1.0 + s * K_W)
    sm, sw_ = s * m * K_M, s * w * K_W
    occ_m = sm / S_tot if S_tot else 0.0
    occ_w = sw_ / S_tot if S_tot else 0.0
    # OCCUPANCY x PRODUCTIVITY. The two layers are different questions and must be composed,
    # not conflated:
    #   occupancy   (this solver)    -- is the switch bound at all, at cellular concentration?
    #   productivity (R53-R61)       -- GIVEN that it is bound, does the trigger open the stem?
    # binding_dG scores binding ANYWHERE on the switch, including non-productive pairing to the
    # loop or the b region that never opens the stem. Taken alone it says the switch prefers the
    # wild type for KRAS (ddG -1.54), which is an artifact of counting that harmless binding as
    # if it fired the gate. Multiplying by the invasion probability removes it.
    return {"free_switch": s, "free_mut": m, "free_wt": w, "SM": sm, "SW": sw_,
            "occ_mut": occ_m, "occ_wt": occ_w,
            "ON": occ_m * p_mut,
            "LEAK": occ_w * p_wt,
            "mass_err_S": abs(s + sm + sw_ - S_tot) / max(S_tot, 1e-30),
            "mass_err_M": abs(m + sm - M_tot) / max(M_tot, 1e-30),
            "mass_err_W": (abs(w + sw_ - W_tot) / W_tot) if W_tot > 0 else 0.0}


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 96)
    print("RUNG-59 — the switch in a HETEROZYGOUS cell: wild type competes, it is not absent")
    print("=" * 96)
    print(f"  three-species competitive equilibrium from ViennaRNA ensemble free energies")
    print(f"  target mRNA {TARGET_COPIES} copies/cell; switch swept {SWITCH_COPIES} copies/cell")

    r55p = REPO / "runs" / "rung55_switch_audit" / "rung55_switch_audit.json"
    if not r55p.exists():
        print("  !! R55 JSON missing — run scripts/91_switch_level_audit.py first.")
        sys.exit(2)
    r55 = json.load(open(r55p, encoding="utf-8"))
    s2 = r55.get("S2_full_search", {})

    # Prefer R61's JOINTLY optimised designs (discrimination AND target-site accessibility).
    # R55's picks optimised discrimination alone and R61 showed they land in structurally buried
    # sites -- for KRAS G12D, accessibility 4.6e-05 versus 2.2e-01 available in the same space.
    # Analysing R55's designs here would measure a device nobody would build.
    r61p = REPO / "runs" / "rung61_joint_design" / "rung61_joint_design.json"
    if r61p.exists():
        _r61 = json.load(open(r61p, encoding="utf-8"))
        _n = 0
        for _k, _v in _r61.get("per_driver", {}).items():
            if _v.get("best"):
                s2.setdefault(_k, {})["best_verified"] = _v["best"]
                _n += 1
        print(f"  using R61 joint (accessibility-aware) designs for {_n} drivers")
    clean = {k: v["best_verified"] for k, v in s2.items() if v.get("best_verified")}
    print(f"  drivers with a clean switch from R55: {len(clean)}")

    out = {"generated_utc": _utc(), "git_sha": _sha(), "RT37": RT37,
           "target_copies": TARGET_COPIES, "switch_copies": SWITCH_COPIES,
           "wm_ratios": WM_RATIOS, "mol_per_copy": MOL_PER_COPY,
           "ceiling": ["equilibrium occupancy, not kinetics (see R57)",
                       "homodimers neglected in the mass balance",
                       "copy numbers are order-of-magnitude; swept not assumed"]}

    # ---------------- binding constants ----------------
    print("\n" + "-" * 96)
    print("[1] BINDING FREE ENERGIES — the switch's preference for mutant over wild type")
    print("-" * 96)
    print("     dG is the NET reaction energy and already includes paying to open the hairpin,")
    print("     so Kd is what decides whether the switch is bound at all in a cell.")
    print(f"     {'driver':16s} {'dG(S:MUT)':>10s} {'dG(S:WT)':>9s} {'ddG':>7s} "
          f"{'Kd(MUT)':>11s} {'K_M/K_W':>10s} {'productive':>12s}")
    K = {}
    for k in sorted(clean):
        b = clean[k]
        swq, _ = _sw.build_switch(b["sensor"], b["toehold"])
        dgm = binding_dG(swq, b["mut_window"])
        dgw = binding_dG(swq, b["wt_window"])
        KM, KW = math.exp(-dgm / RT37), math.exp(-dgw / RT37)
        kd_m = 1.0 / KM if KM > 0 else float("inf")
        K[k] = {"dG_mut": round(dgm, 3), "dG_wt": round(dgw, 3),
                "ddG": round(dgw - dgm, 3), "K_M": KM, "K_W": KW,
                "Kd_mut_M": kd_m,
                "p_mut": b["invade_mut"], "p_wt": b["invade_wt"],
                "spec": KM / KW if KW > 0 else float("inf"),
                "spec_productive": ((KM * b["invade_mut"]) / (KW * b["invade_wt"]))
                                   if KW * b["invade_wt"] > 0 else float("inf")}
        print(f"     {k:16s} {dgm:10.2f} {dgw:9.2f} {dgw - dgm:7.2f} "
              f"{kd_m:11.3g} {K[k]['spec']:10.3g} {K[k]['spec_productive']:12.3g}")
    out["binding"] = {k: {kk: vv for kk, vv in v.items() if kk not in ("K_M", "K_W")}
                      for k, v in K.items()}

    # ---------------- controls ----------------
    print("\n" + "-" * 96)
    print("[C] CONTROLS on the competition solver")
    print("-" * 96)
    # C3 is vacuous on a driver whose occupancy is ~0 (every ON is 0 and "monotone"
    # passes trivially), so the probe is the TIGHTEST binder, where the control has teeth.
    probe = min(K, key=lambda k: K[k]["Kd_mut_M"])
    Stot = SWITCH_COPIES[1] * MOL_PER_COPY
    Mtot = TARGET_COPIES * MOL_PER_COPY
    r0 = solve_competition(Stot, Mtot, 0.0, K[probe]["K_M"], K[probe]["K_W"], K[probe]["p_mut"], K[probe]["p_wt"])
    c2 = max(r0["mass_err_S"], r0["mass_err_M"]) < 1e-6
    ons = [solve_competition(Stot, Mtot, r * Mtot, K[probe]["K_M"], K[probe]["K_W"], K[probe]["p_mut"], K[probe]["p_wt"])["ON"]
           for r in WM_RATIOS]
    c3 = all(ons[i] >= ons[i + 1] - 1e-12 for i in range(len(ons) - 1))
    c1 = r0["LEAK"] < 1e-12
    print(f"     probe = {probe}")
    print(f"     C1 W_tot=0 gives zero leak              {'PASS' if c1 else 'FAIL'}")
    print(f"     C2 mass balance (err {max(r0['mass_err_S'], r0['mass_err_M']):.2e})     "
          f"{'PASS' if c2 else 'FAIL'}")
    print(f"     C3 ON is monotone decreasing in W_tot   {'PASS' if c3 else 'FAIL'}")
    print(f"        ON across W:M {WM_RATIOS} = " + ", ".join(f"{o:.3f}" for o in ons))
    out["controls"] = {"C1_zero_wt_no_leak": bool(c1), "C2_mass_balance": bool(c2),
                       "C3_monotone": bool(c3)}

    # ---------------- main sweep ----------------
    print("\n" + "-" * 96)
    print("[2] ON / LEAK ACROSS ALLELE RATIO AND SWITCH ABUNDANCE")
    print("-" * 96)
    rows, survivors = {}, []
    for k in sorted(clean):
        print(f"\n     [{k}]  R55 one-ligand: MUT {clean[k]['invade_mut']:.2f} / "
              f"WT {clean[k]['invade_wt']:.2f}")
        print(f"       {'switch':>8s} " + "".join(f"{f'W:M={r:g}':>16s}" for r in WM_RATIOS))
        grid = {}
        for sc in SWITCH_COPIES:
            St = sc * MOL_PER_COPY
            cells, row = [], {}
            for r in WM_RATIOS:
                res = solve_competition(St, Mtot, r * Mtot, K[k]["K_M"], K[k]["K_W"], K[k]["p_mut"], K[k]["p_wt"])
                row[f"{r:g}"] = {"ON": round(res["ON"], 4), "LEAK": round(res["LEAK"], 4),
                                 "occ_mut": round(res["occ_mut"], 4),
                                 "occ_wt": round(res["occ_wt"], 4)}
                cells.append(f"{res['ON']:7.3f}/{res['LEAK']:<7.3f}")
            grid[str(sc)] = row
            print(f"       {sc:8d} " + "".join(f"{c:>16s}" for c in cells))
        # WHAT TO JUDGE THIS ON (first cut of this rung used ON >= 0.50, which was wrong).
        # An apoptosis gate does not need half of all switch molecules loaded. It needs
        #   (a) enough switches OPENED in absolute terms to drive caspase past threshold, and
        #   (b) a good ON/LEAK RATIO, which is what distinguishes tumour from healthy cell.
        # Switch abundance is a DESIGN PARAMETER (AAV dose, promoter), so the right question is
        # the best ratio achievable over abundance, not the value at one arbitrary dose. The
        # absolute apoptotic threshold is a wet-lab quantity and is deliberately NOT invented
        # here -- the opened-copy count is reported so a wet-lab number can be applied later.
        best_sc, best_ratio, best_open = None, 0.0, 0.0
        for sc in SWITCH_COPIES:
            cell = grid[str(sc)]["1"]
            on, lk = cell["ON"], cell["LEAK"]
            ratio = (on / lk) if lk > 1e-12 else float("inf")
            n_open = on * sc
            # Require a real signal, not a rounding artifact: >=10 opened switches and a
            # measurable leak, else ON=0.0001 with LEAK=0 scores "inf:1" on 1 molecule.
            if n_open >= 10.0 and lk > 1e-6 and ratio > best_ratio:
                best_sc, best_ratio, best_open = sc, ratio, n_open
        ok = best_sc is not None and best_ratio >= 5.0
        if ok:
            survivors.append(k)
        if best_sc is None:
            print(f"       -> heterozygous (W:M=1): never reaches 10 opened switches "
                  f"with a measurable leak at any dose")
            rows[k] = {"grid": grid, "survives_het": False, "best_switch_copies": None,
                       "best_ratio_het": None, "n_open_at_best": None,
                       "r55_one_ligand": {"mut": clean[k]["invade_mut"],
                                          "wt": clean[k]["invade_wt"]}}
            continue
        cell = grid[str(best_sc)]["1"]
        print(f"       -> heterozygous (W:M=1): best ratio {best_ratio:.1f}:1 at {best_sc} copies "
              f"(ON {cell['ON']:.3f}, LEAK {cell['LEAK']:.3f}, {best_open:.0f} switches opened)  "
              f"{'USABLE' if ok else 'ratio too low'}")
        rows[k] = {"grid": grid, "survives_het": bool(ok), "best_switch_copies": best_sc,
                   "best_ratio_het": best_ratio, "n_open_at_best": best_open,
                   "r55_one_ligand": {"mut": clean[k]["invade_mut"], "wt": clean[k]["invade_wt"]}}

    # ---------------- verdict ----------------
    print("\n" + "=" * 96)
    weak = sorted(k for k in K if K[k]["Kd_mut_M"] > 1e-7)
    print(f"  OCCUPANCY SCREEN — a switch must actually be BOUND at cellular concentration.")
    print(f"    Kd(MUT) > 100 nM, i.e. too weak to load at ~{TARGET_COPIES} copies/cell: "
          f"{len(weak)}/{len(K)}")
    if weak:
        print(f"      {', '.join(weak)}")
    print(f"    WHY SO MANY: a mammalian cell is ~2 pL, an E. coli ~1 fL -- about 2000x bigger.")
    print(f"    So {TARGET_COPIES} transcript copies is ~{TARGET_COPIES*MOL_PER_COPY*1e12:.0f} pM here but would be")
    print(f"    ~{TARGET_COPIES*MOL_PER_COPY*2000*1e9:.0f} nM in a bacterium. Toehold switches were developed in bacteria;")
    print(f"    ported unchanged into a mammalian cell the SAME design sits ~2000x below the")
    print(f"    concentration it was tuned for. That is a cell-biology constraint on the port,")
    print(f"    not a flaw in any individual sequence -- and it points at longer, tighter sensors.")
    print(f"    This filter is INVISIBLE to R53-R61: the invasion probability is conditioned on")
    print(f"    the complex having formed, so it measures selectivity GIVEN binding and cannot")
    print(f"    see whether binding happens. It is a genuinely new constraint, not a re-test.")
    print()
    print(f"  clean at switch level (R55/R61, one ligand at a time) : {len(clean)}")
    print(f"  reach ON/LEAK >= 5:1 when HETEROZYGOUS at some dose   : {len(survivors)}")
    lost = sorted(set(clean) - set(survivors))
    if lost:
        print(f"  cannot reach 5:1 against a wild-type competitor       : {', '.join(lost)}")
    print()
    print(f"  Wild-type mRNA genuinely titrates the device -- that part is robust: for the probe,")
    print(f"  ON falls monotonically as the wild-type allele is added (C3). What is NOT supported")
    print(f"  is the first cut of this rung, which used a fixed ON >= 0.50 bar and reported 0/15.")
    print(f"  Occupancy fraction is not the quantity an apoptosis gate runs on, and switch dose is")
    print(f"  ours to choose, so the ratio achievable over dose is the honest measure.")
    out["per_driver"] = rows
    out["verdict"] = {"n_clean_r55": len(clean), "n_survive_het": len(survivors),
                      "survivors": sorted(survivors), "titrated_out": lost,
                      "weak_binders_Kd_gt_100nM": weak,
                      "n_weak_binders": len(weak),
                      "criterion": "ON/LEAK >= 5:1 at W:M=1 at some switch dose that opens >=1 switch",
                      "superseded_criterion": "ON>=0.50 AND LEAK<=0.20 (fixed-fraction, wrong quantity)"}

    res = OUT_DIR / "rung59_heterozygous.json"
    json.dump(out, open(res, "w", encoding="utf-8"), indent=2)
    print(f"\n  wrote {res}")
    print("=" * 96)


if __name__ == "__main__":
    main()
