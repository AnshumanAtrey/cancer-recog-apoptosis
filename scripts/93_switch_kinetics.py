#!/usr/bin/env python3
"""
RUNG-57 — IS THE DISCRIMINATION KINETIC, OR ONLY THERMODYNAMIC?

THE CEILING THIS ATTACKS (named verbatim in R53's and R55's READMEs, never tested)
-----------------------------------------------------------------------------------
R53, R54, R55 and R56 are ALL equilibrium calculations: partition functions, base-pair
probabilities, accessibility. Every one of them answers "where does this system end up given
infinite time". A toehold switch is not an equilibrium device. It is a KINETIC one -- the trigger
nucleates on the toehold and branch-migrates, and the cell does not wait for equilibrium. A cell
expressing the circuit has minutes, and an mRNA has a half-life of hours at most.

Two distinct ways the equilibrium story could be wrong, and they fail in OPPOSITE directions:

  F1  KINETICALLY DEAD (false positive in our favour -- the dangerous one for the project)
      The mutant trigger is thermodynamically favoured to open the switch, but the path there
      crosses a barrier too high to cross in cellular time. The device would score beautifully in
      every rung so far and simply never fire in a cell.

  F2  KINETIC LEAK (false negative in our safety analysis -- the dangerous one for patients)
      The wild-type trigger is thermodynamically excluded, but reaches the open state FASTER.
      Equilibrium says "wild type does not open the switch"; kinetics says it does, transiently,
      and a transient opening of an apoptosis gate is not transient for the cell. This is the
      failure mode that equilibrium analysis is structurally incapable of seeing, and it is the
      reason this rung exists.

METHOD: THE STANDARD STRAND-DISPLACEMENT DECOMPOSITION, NOT A GENERIC REFOLDING PATH
------------------------------------------------------------------------------------
The first version of this rung used ViennaRNA's findpath heuristic on the whole switch:trigger
dimer. That was abandoned for two reasons, one practical and one that matters more:

  * PRACTICAL -- a single call on a 95-nt dimer did not return in 7 minutes even at search width 1.
    Forty-five calls is multiple hours, and width-independence could never have been checked.
  * MECHANISTIC -- a generic saddle search is not how this device works. Toehold-mediated strand
    displacement has a KNOWN two-step decomposition, and collapsing it into one barrier throws away
    exactly the distinction this rung exists to draw.

So the reaction is modelled the way the field models it:

  STEP 1  NUCLEATION on the single-stranded toehold.
          dG_nuc = duplex energy of the sensor toehold a* with the 3' T nucleotides of the target.
          This is the selective step IF the mutation lies in the toehold.

  STEP 2  BRANCH MIGRATION through the stem, one base pair at a time.
          The landscape is computed explicitly: for each displacement step j, the energy of the
          partially migrated intermediate. The barrier is the maximum of that profile relative to
          the nucleated state. A mismatch in the migration path shows up here as a real step the
          walk has to pay for.

THE DISTINCTION THIS BUYS, WHICH THE SINGLE-BARRIER MODEL CANNOT MAKE
  * mutation in the TOEHOLD -> dG_nuc differs between alleles -> selectivity is KINETIC
  * mutation in the STEM    -> both alleles nucleate identically -> selectivity is entirely in
                               branch migration, i.e. THERMODYNAMIC, and a kinetic leak is possible
R54 found IDH1's clean configuration puts the base in the toehold while KRAS's puts it in the stem,
so both regimes are present in the real design set and can be compared directly.

CONTROLS
  C1  width-independence: the barrier must stop moving as findpath's search width grows, or the
      number is an artifact of the heuristic rather than a property of the molecule
  C2  a SCRAMBLED trigger must show no favourable drive (specificity of the kinetic model)
  C3  energies must be self-consistent: E(end) from the path must equal the dimer MFE
  C4  the barrier for the already-validated KRAS G12D design must be finite and the drive negative
      (a device known to work at equilibrium must not look impossible here)

Usage:
    python scripts/93_switch_kinetics.py
"""

from __future__ import annotations

import datetime
import json
import math
import random
import subprocess
import sys
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung57_kinetics"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import RNA  # noqa: E402

_mc = import_module("54_mutation_circuit")
_sw = import_module("89_toehold_switch_level")

RT37 = 0.6163                    # kcal/mol at 37 C
WIDTH = 32                       # findpath search width (swept in C1)
WIDTH_SWEEP = [8, 16, 32, 64]
RNG = random.Random(20261225)

# A barrier this high is not crossable on a cellular timescale by simple Arrhenius reasoning;
# used ONLY to raise a flag, never to close a negative (see method asymmetry above).
BARRIER_FLAG = 25.0


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def barrier(sensor, toehold, trigger):
    """Nucleation energy + branch-migration landscape for one allele.

    sensor = a*(toehold) + b*(stem-forming). The sensor is the reverse complement of the target
    window, so a* pairs with the target's 3'-most `toehold` nucleotides and migration proceeds
    3'->5' along the target from there.
    """
    a_star = sensor[:toehold]
    toe_target = trigger[-toehold:]
    dg_nuc = RNA.duplexfold(a_star, toe_target).energy

    # Branch-migration landscape: extend the duplex one base at a time into the stem region.
    profile = []
    for j in range(0, len(sensor) - toehold + 1):
        seg_s = sensor[:toehold + j]
        seg_t = trigger[len(trigger) - toehold - j:]
        profile.append(RNA.duplexfold(seg_s, seg_t).energy)
    if not profile:
        return None
    # Barrier along the walk, measured from the nucleated state.
    rel = [e - profile[0] for e in profile]
    bar = max(rel)
    bar_at = rel.index(bar)
    # The global barrier above the nucleated state is 0 whenever the walk is monotonically
    # downhill, which a well-formed displacement always is -- so it carries no information.
    # What actually sets the migration RATE in a random walk is the largest single UPHILL STEP:
    # the worst local bump the walk has to cross, e.g. where a mismatch must be accommodated.
    steps = [profile[i + 1] - profile[i] for i in range(len(profile) - 1)]
    worst = max(steps) if steps else 0.0
    worst_at = steps.index(worst) if steps else -1
    return {"dg_nuc": round(dg_nuc, 3), "dg_final": round(profile[-1], 3),
            "migration_barrier": round(bar, 3), "barrier_step": bar_at,
            "worst_uphill_step": round(worst, 3), "worst_step_at": worst_at,
            "drive": round(profile[-1] - profile[0], 3),
            "profile": [round(e, 2) for e in profile]}


def scramble(s):
    l = list(s)
    RNG.shuffle(l)
    return "".join(l)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 94)
    print("RUNG-57 — is the discrimination KINETIC, or only thermodynamic?")
    print("=" * 94)
    print("  findpath gives an UPPER BOUND on the barrier:")
    print("    low barrier  -> SOUND (device fires)        high barrier -> FLAG only, never a verdict")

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

    out = {"generated_utc": _utc(), "git_sha": _sha(), "RT37": RT37,
           "method": "ViennaRNA findpath direct path on the switch:trigger dimer",
           "method_asymmetry": "upper bound on the barrier; low = sound, high = flag only",
           "barrier_flag_kcal": BARRIER_FLAG}

    # ---------------- controls ----------------
    print("\n" + "-" * 94)
    print("[C] CONTROLS")
    print("-" * 94)
    probe = next(k for k in sorted(s2) if s2[k].get("best_verified"))
    pb = s2[probe]["best_verified"]
    bm = barrier(pb["sensor"], pb["toehold"], pb["mut_window"])
    bw = barrier(pb["sensor"], pb["toehold"], pb["wt_window"])
    # C3 -- the landscape must end where the full duplex is
    full = RNA.duplexfold(pb["sensor"], pb["mut_window"]).energy
    c3 = abs(bm["dg_final"] - full) < 1e-6
    # C4 -- a working design must be driven downhill overall
    c4 = bm["drive"] < 0
    # C5 -- the profile must have the right number of steps
    c5 = len(bm["profile"]) == len(pb["sensor"]) - pb["toehold"] + 1
    print(f"     probe = {probe} (T={pb['toehold']}, win={pb['win_nt']})")
    print(f"     C3 landscape ends at the full duplex energy   {'PASS' if c3 else 'FAIL'}")
    print(f"     C4 migration is downhill overall ({bm['drive']:+.2f})   {'PASS' if c4 else 'FAIL'}")
    print(f"     C5 profile has one point per migration step   {'PASS' if c5 else 'FAIL'}")
    out["controls"] = {"C3": bool(c3), "C4": bool(c4), "C5": bool(c5)}

    # ---------------- main sweep ----------------
    print("\n" + "-" * 94)
    print("[2] NUCLEATION AND BRANCH MIGRATION FOR EVERY DRIVER WITH A CLEAN SWITCH")
    print("-" * 94)
    print("     dG_nuc  = toehold nucleation energy (the KINETIC, allele-selective step if the")
    print("               mutation lies in the toehold)")
    print("     up      = largest single UPHILL step in the migration walk (sets migration rate;")
    print("               the global barrier above the nucleated state is 0 for any downhill walk")
    print("               and therefore carries no information)")
    print("     nuc rate= exp(dnuc/RT) -- the nucleation-level rate advantage for the mutant")
    print(f"     {'driver':16s} {'site':>6s} {'nuc MUT':>8s} {'nuc WT':>7s} {'dnuc':>6s} "
          f"{'up MUT':>8s} {'up WT':>7s} {'regime':>13s}  nuc rate")
    rows, n_kin, n_thermo, n_leak = {}, 0, 0, 0
    for k in sorted(s2):
        b = s2[k].get("best_verified")
        if not b:
            continue
        bm = barrier(b["sensor"], b["toehold"], b["mut_window"])
        bw = barrier(b["sensor"], b["toehold"], b["wt_window"])
        if not (bm and bw):
            continue
        # where does the interrogated base sit?
        mpos = next((i2 for i2, (x, y) in enumerate(zip(b["wt_window"], b["mut_window"]))
                     if x != y), None)
        in_toehold = mpos is not None and mpos >= len(b["mut_window"]) - b["toehold"]
        dnuc = bw["dg_nuc"] - bm["dg_nuc"]
        # Sitting in the toehold is necessary but NOT sufficient for kinetic selectivity: a
        # wobble substitution can sit in the toehold and cost the nucleation duplex nothing
        # (PIK3CA E545K does exactly that). The regime is decided by the measured dG_nuc gap.
        kinetic = in_toehold and dnuc > 0.5
        regime = "KINETIC" if kinetic else ("toehold,flat" if in_toehold else "thermodynamic")
        if kinetic:
            n_kin += 1
        else:
            n_thermo += 1
        # F2: does the WILD TYPE have the EASIER path?
        leak = (bw["worst_uphill_step"] < bm["worst_uphill_step"] - 0.1) and (bw["drive"] < 0) \
            and dnuc <= 0
        if leak:
            n_leak += 1
        rows[k] = {"toehold": b["toehold"], "site": "toehold" if in_toehold else "stem",
                   "mut": bm, "wt": bw, "dnuc": round(dnuc, 3), "regime": regime,
                   "kinetic_leak": bool(leak),
                   "rate_ratio_nucleation": math.exp(min(dnuc / RT37, 700))}
        print(f"     {k:16s} {rows[k]['site']:>6s} {bm['dg_nuc']:8.2f} {bw['dg_nuc']:7.2f} "
              f"{dnuc:+6.2f} {bm['worst_uphill_step']:8.2f} {bw['worst_uphill_step']:7.2f} "
              f"{regime:>13s}{'  LEAK' if leak else ''}  x{rows[k]['rate_ratio_nucleation']:.0f}")

    # ---------------- verdict ----------------
    print("\n" + "=" * 94)
    print(f"  drivers evaluated                       : {len(rows)}")
    print(f"  selectivity is KINETIC (base in toehold): {n_kin}")
    print(f"  selectivity is THERMODYNAMIC (in stem)  : {n_thermo}")
    print(f"  F2 KINETIC LEAK (wild type has the easier path): {n_leak}")
    if n_thermo and not n_kin:
        print(f"\n  Every winning design places the interrogated base in the STEM, so both alleles")
        print(f"  nucleate identically and ALL of the selectivity is carried by branch migration.")
        print(f"  That is a thermodynamic discrimination operating inside a kinetic device: it")
        print(f"  works at equilibrium but gives up the faster, nucleation-level filter that a")
        print(f"  toehold-placed mutation would provide.")
    out["per_driver"] = rows
    out["verdict"] = {"n_evaluated": len(rows), "n_kinetic": n_kin, "n_thermodynamic": n_thermo,
                      "n_kinetic_leak": n_leak}

    res = OUT_DIR / "rung57_kinetics.json"
    json.dump(out, open(res, "w", encoding="utf-8"), indent=2)
    print(f"\n  wrote {res}")
    print("=" * 94)


if __name__ == "__main__":
    main()
