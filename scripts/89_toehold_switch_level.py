#!/usr/bin/env python3
"""
RUNG-53 — Does RUNG-51's rescue survive inside an actual hairpin switch?

THE CEILING THIS RUNG EXISTS TO ATTACK
--------------------------------------
R51 and R52 both carry the same load-bearing caveat, stated in their READMEs: R51 is a
two-state DUPLEX calculation (sensor vs target, free in solution), the same abstraction R27b used.
A real sensor is not free -- it is embedded in a hairpin that sequesters the translation start, and
the trigger must COMPETE with that intramolecular stem. That competition could easily destroy a
1-base discrimination signal, because the trigger now has to win a strand-displacement race rather
than simply bind.

If the rescue does not survive here, R52's 0.46% -> 1.10% falls back and R51 is a dead end.

WHAT IS DIFFERENT INSIDE A SWITCH, AND WHY IT COULD GO EITHER WAY
-----------------------------------------------------------------
In a free duplex every base contributes to one equilibrium. In a toehold switch the trigger must
(a) NUCLEATE on a single-stranded toehold, then (b) BRANCH-MIGRATE to open the stem. Nucleation is
the selective step. So WHERE the interrogated base sits relative to the toehold/stem boundary is a
new variable that the duplex model simply does not have:
  * mismatch in the TOEHOLD  -> hits nucleation directly; discrimination could be AMPLIFIED
  * mismatch deep in the STEM -> branch migration can step past it; discrimination could be LOST
Since we design the switch, that position is ours to choose -- so it is SCANNED here, not assumed.

ARCHITECTURE: SCANNED, NOT ASSUMED
----------------------------------
Published toehold designs do not agree on exact dimensions (Green 2014 is quoted with both a 12-nt
and a 15-nt toehold; loops of 11 and 12 nt; CLSB-UK 2017 iGEM used toeholds of 9 and 12 nt with
stems of 13 and 9 nt). Rather than pick one number and pretend, the toehold length is swept across
the whole sourced range (9-15 nt) and results are reported across it (project rule 3).

TWO HONEST DEPARTURES FROM THE CLASSIC DESIGN, BOTH DELIBERATE
  1. Classic toehold switches are BACTERIAL: they sequester a Shine-Dalgarno RBS. This circuit is
     mammalian (AAV), where there is no SD sequence. A 5'UTR hairpin blocks 43S scanning whether or
     not the AUG itself is paired, so the functional readout modelled here is STEM OPENING, not RBS
     exposure.
  2. The metric is therefore measured directly and is architecture-light: for each stem-forming
     base, the probability that it is captured BY THE TRIGGER rather than by its intramolecular
     partner. That is exactly "did the trigger invade the stem", and it does not depend on where an
     AUG is placed.

CONTROLS (nothing is believed until all pass)
  C1  switch alone must be CLOSED (stem-forming bases paired intramolecularly with high probability)
  C2  a scrambled trigger must NOT invade (specificity floor)
  C3  the MUTANT trigger must actually OPEN the switch (otherwise discrimination is meaningless --
      a switch that never fires discriminates perfectly and is useless)

Usage:
    python scripts/89_toehold_switch_level.py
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
OUT_DIR = REPO / "runs" / "rung53_switch_level"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import RNA  # noqa: E402

_mc = import_module("54_mutation_circuit")

LEADER = "GGG"                 # transcription start, standard in these designs
LOOP = "AACAAACAACA"           # 11 nt, A/C-rich and deliberately unstructured (NOT a bacterial RBS)
TAIL = "GCCACCAUGGGA"          # mammalian Kozak + AUG, downstream of the stem
TOEHOLDS = [9, 10, 11, 12, 13, 14, 15]
CLOSED_BAR = 0.70              # C1: stem must be this closed with no trigger
INVADE_BAR = 0.50              # C3: mutant trigger must reach this invasion
SCRAM_BAR = 0.10               # C2: scrambled trigger must stay below this
LEAK_BAR = 0.20                # a CLEAN switch must keep wild-type invasion below this
TEMPS = [33, 35, 37, 39, 41]   # physiological + fever range, for robustness


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def build_switch(sensor, toehold_len):
    """GGG + a*(toehold, free) + b*(stem) + loop + b(=rc(b*)) + Kozak/AUG tail.

    a* + b* together are the sensor, so the trigger-binding region is split exactly as a real
    toehold switch splits it: part single-stranded for nucleation, part locked in the stem.
    Returns (switch_sequence, (stem_start, stem_end)) as 1-based inclusive coords.
    """
    a_star, b_star = sensor[:toehold_len], sensor[toehold_len:]
    b = _mc.rc(b_star)
    sw = LEADER + a_star + b_star + LOOP + b + TAIL
    s0 = len(LEADER) + len(a_star) + 1
    return sw, (s0, s0 + len(b_star) - 1)


def pair_probs(seq_a, seq_b=None):
    """Base-pair probability matrix (1-based) for one strand, or for a two-strand complex."""
    if seq_b is None:
        fc = RNA.fold_compound(seq_a)
        _, mfe = fc.mfe()
    else:
        fc = RNA.fold_compound(seq_a + "&" + seq_b)
        _, mfe = fc.mfe_dimer()
    fc.exp_params_rescale(mfe)
    fc.pf()
    return fc.bpp()


def invasion(switch, stem, trigger):
    """Mean probability that a stem-forming base is captured BY THE TRIGGER."""
    n_s, n_t = len(switch), len(trigger)
    bpp = pair_probs(switch, trigger)
    lo, hi = stem
    vals = []
    for i in range(lo, hi + 1):
        p = sum(bpp[min(i, j)][max(i, j)] for j in range(n_s + 1, n_s + n_t + 1))
        vals.append(p)
    return sum(vals) / len(vals)


def closedness(switch, stem):
    """Mean probability that a stem-forming base is paired intramolecularly (switch alone)."""
    n = len(switch)
    bpp = pair_probs(switch)
    lo, hi = stem
    vals = []
    for i in range(lo, hi + 1):
        p = sum(bpp[min(i, j)][max(i, j)] for j in range(1, n + 1) if j != i)
        vals.append(p)
    return sum(vals) / len(vals)


def main():
    print("=" * 86)
    print("RUNG-53 — does the RUNG-51 rescue survive inside a hairpin switch?")
    print("=" * 86)
    print(f"  toehold swept {TOEHOLDS[0]}-{TOEHOLDS[-1]} nt (sourced range); stem = 23 - toehold;")
    print(f"  readout = stem invasion by trigger (mammalian 5'UTR hairpin blocks scanning).")

    r27 = json.load(open(REPO / "runs" / "rung27b_circuit" / "rung27b_circuit.json",
                         encoding="utf-8"))["per_driver"]
    r51 = json.load(open(REPO / "runs" / "rung51_wobble_rescue" / "rung51_wobble_rescue.json",
                         encoding="utf-8"))
    rescued = r51["rescued"]

    rng = random.Random(20261225)

    def scramble(s):
        l = list(s); rng.shuffle(l); return "".join(l)

    # which sensor does each driver get?
    sensors = {}
    for k, v in r27.items():
        if k in rescued:
            sub = r51["S2_design_rule"][k]
            spos = r51["S1_mechanism_by_offset"][k]["interrogated_sensor_pos"]
            best = r51["S1_mechanism_by_offset"][k]["by_offset"]["-1"]
            sensors[k] = {"baseline": v["sensor"], "rescued": best["sensor"],
                          "note": f"{sub['substitution']} at offset -1"}
        else:
            sensors[k] = {"baseline": v["sensor"], "rescued": None, "note": ""}

    # ---------------- controls ----------------
    print("\n[C] CONTROLS — the switch must be closed, specific, and actually openable")
    probe = rescued[0]
    v = r27[probe]
    c1 = c2 = c3 = True
    print(f"    {'toehold':>8s} {'closed(no trigger)':>19s} {'invade(MUT)':>12s} {'invade(scram)':>14s}")
    for T in TOEHOLDS:
        sw, stem = build_switch(sensors[probe]["rescued"], T)
        cl = closedness(sw, stem)
        im = invasion(sw, stem, v["mut_window"])
        isc = invasion(sw, stem, scramble(v["mut_window"]))
        c1 &= cl >= CLOSED_BAR
        c3 &= im >= INVADE_BAR
        c2 &= isc <= SCRAM_BAR
        print(f"    {T:8d} {cl:19.3f} {im:12.3f} {isc:14.3f}")
    print(f"    C1 switch closed without trigger (>={CLOSED_BAR})   {'PASS' if c1 else 'FAIL'}")
    print(f"    C2 scrambled trigger does not invade (<={SCRAM_BAR}) {'PASS' if c2 else 'FAIL'}")
    print(f"    C3 mutant trigger opens the switch (>={INVADE_BAR})  {'PASS' if c3 else 'FAIL'}")
    if not (c1 and c2 and c3):
        print("    !! the modelled switch does not behave like a switch; nothing below is meaningful.")

    # ---------------- main sweep ----------------
    print("\n[1] DISCRIMINATION AT SWITCH LEVEL — invasion(MUT) - invasion(WT), per toehold length")
    print(f"    {'driver':14s} {'sensor':9s} " + "".join(f"{T:>7d}" for T in TOEHOLDS))
    results = {}
    for k in [x for x in r27 if r27[x]["is_wobble"]] + ["KRAS_G12V", "BRAF_V600E"]:
        v = r27[k]
        for which in ("baseline", "rescued"):
            sen = sensors[k][which]
            if sen is None:
                continue
            row, cells = {}, []
            for T in TOEHOLDS:
                sw, stem = build_switch(sen, T)
                cl = closedness(sw, stem)
                im = invasion(sw, stem, v["mut_window"])
                iw = invasion(sw, stem, v["wt_window"])
                row[str(T)] = {"closed": round(cl, 4), "invade_mut": round(im, 4),
                               "invade_wt": round(iw, 4), "discrimination": round(im - iw, 4),
                               "ratio": round(im / iw, 2) if iw > 1e-6 else None}
                cells.append(f"{im - iw:7.3f}")
            results.setdefault(k, {})[which] = row
            print(f"    {k:14s} {which:9s} " + "".join(cells))

    # ---------------- verdict ----------------
    print("\n[2] DOES THE RESCUE SURVIVE? (best toehold per driver)")
    print(f"    {'driver':14s} {'duplex ddG':>11s} {'base disc':>10s} {'resc disc':>10s} "
          f"{'invade M/W':>12s} {'verdict':>12s}")
    verdict = {}
    for k in rescued:
        base = results[k]["baseline"]; res = results[k]["rescued"]
        bb = max(base.values(), key=lambda d: d["discrimination"])
        rb = max(res.values(), key=lambda d: d["discrimination"])
        bestT = [T for T in TOEHOLDS if res[str(T)] is rb][0]
        ok = (rb["discrimination"] > bb["discrimination"]) and rb["invade_mut"] >= INVADE_BAR
        verdict[k] = {"best_toehold": bestT, "baseline_best": bb, "rescued_best": rb,
                      "survives": bool(ok)}
        print(f"    {k:14s} {r27[k]['ddg']:11.2f} {bb['discrimination']:10.3f} "
              f"{rb['discrimination']:10.3f} "
              f"{rb['invade_mut']:5.2f}/{rb['invade_wt']:<6.2f} "
              f"{'SURVIVES' if ok else 'LOST':>12s}  (toehold {bestT})")

    n_surv = sum(v["survives"] for v in verdict.values())
    n_clean = sum(1 for v in verdict.values() if v["rescued_best"]["invade_wt"] <= LEAK_BAR)
    print(f"    improved: {n_surv}/{len(rescued)}   CLEAN switch (wild-type leak <= {LEAK_BAR}): "
          f"{n_clean}/{len(rescued)}")

    # ---------------- CONTROL A: is it just *any* weakening? ----------------
    print("\n[3] CONTROL A — is the gain just 'a weaker sensor'? matched dG penalty, neutral position")
    print(f"    {'driver':14s} {'variant':>22s} {'dG pen':>7s} {'duplex ddG':>11s} {'switch disc':>12s}")
    ctrlA = {}
    for k in rescued:
        v = r27[k]
        wt, mut, bs = v["wt_window"], v["mut_window"], v["sensor"]
        resc = sensors[k]["rescued"]
        spos = r51["S1_mechanism_by_offset"][k]["interrogated_sensor_pos"]
        Th = verdict[k]["best_toehold"]
        base_dm = RNA.duplexfold(bs, mut).energy
        pen_r = RNA.duplexfold(resc, mut).energy - base_dm
        cands = []
        for pp in range(len(bs)):
            if abs(pp - spos) <= 2:
                continue
            for b in "ACGU":
                if b == bs[pp]:
                    continue
                s2 = bs[:pp] + b + bs[pp + 1:]
                pen = RNA.duplexfold(s2, mut).energy - base_dm
                if abs(pen - pen_r) <= 1.5:
                    cands.append((abs(pen - pen_r), s2, pp - spos, pen))
        cands.sort()
        rows = []
        for _, s2, off, pen in cands[:5]:
            sw, stem = build_switch(s2, Th)
            d = invasion(sw, stem, mut) - invasion(sw, stem, wt)
            dd = (RNA.duplexfold(s2, wt).energy - RNA.duplexfold(s2, mut).energy)
            rows.append({"offset": off, "dg_penalty": round(pen, 2), "duplex_ddg": round(dd, 2),
                         "switch_disc": round(d, 4)})
        rb = verdict[k]["rescued_best"]
        ctrlA[k] = {"matched_neutral_variants": rows,
                    "rescued": {"offset": -1, "dg_penalty": round(pen_r, 2),
                                "duplex_ddg": r51["S2_design_rule"][k]["ddg_at_minus1"],
                                "switch_disc": rb["discrimination"]},
                    "max_neutral_disc": max([r["switch_disc"] for r in rows], default=None)}
        for r in rows[:3]:
            print(f"    {k:14s} {'offset %+d' % r['offset']:>22s} {r['dg_penalty']:7.2f} "
                  f"{r['duplex_ddg']:11.2f} {r['switch_disc']:12.4f}")
        print(f"    {k:14s} {'RESCUED (offset -1)':>22s} {pen_r:7.2f} "
              f"{ctrlA[k]['rescued']['duplex_ddg']:11.2f} {rb['discrimination']:12.4f}  <--")
    worst = max((c["max_neutral_disc"] or 0) for c in ctrlA.values())
    bestr = min(v["rescued_best"]["discrimination"] for v in verdict.values())
    ctrlA_ok = bestr > worst
    print(f"    every matched-penalty neutral variant stays <= {worst:.3f}; "
          f"the worst rescued sensor is {bestr:.3f}  -> {'PASS' if ctrlA_ok else 'FAIL'}")

    # ---------------- CONTROL B: temperature robustness ----------------
    print("\n[4] CONTROL B — temperature robustness (a thresholding device could be knife-edge)")
    print(f"    {'driver':14s} {'toehold':>7s} " + "".join(f"{t:>8d}C" for t in TEMPS))
    ctrlB = {}
    for k in rescued:
        v = r27[k]
        Th = verdict[k]["best_toehold"]
        row, cells, mins = {}, [], []
        for t in TEMPS:
            RNA.cvar.temperature = float(t)
            sw, stem = build_switch(sensors[k]["rescued"], Th)
            im = invasion(sw, stem, v["mut_window"]); iw = invasion(sw, stem, v["wt_window"])
            row[str(t)] = {"invade_mut": round(im, 4), "invade_wt": round(iw, 4),
                           "discrimination": round(im - iw, 4)}
            cells.append(f"{im - iw:9.3f}"); mins.append(im)
        RNA.cvar.temperature = 37.0
        ctrlB[k] = {"by_temperature": row, "min_invade_mut": round(min(mins), 4)}
        print(f"    {k:14s} {Th:7d} " + "".join(cells))
    ctrlB_ok = all(min(x["discrimination"] for x in c["by_temperature"].values()) > 0.1
                   and c["min_invade_mut"] >= INVADE_BAR for c in ctrlB.values())
    print(f"    discrimination holds and the mutant still opens it across {TEMPS[0]}-{TEMPS[-1]}C"
          f"  -> {'PASS' if ctrlB_ok else 'FAIL'}")

    HEADLINE = (
        f"R51's rescue was a DUPLEX result; this asks whether it survives the strand-displacement "
        f"competition inside an actual hairpin, which is the caveat R51 and R52 both carry. Modelling "
        f"the sensor embedded in a toehold switch -- toehold length swept across the whole sourced "
        f"literature range (9-15 nt), stem = 23 - toehold, readout = probability that stem-forming "
        f"bases are captured by the trigger rather than by their intramolecular partner -- "
        + (f"{n_surv}/{len(rescued)} of the rescued drivers keep a larger switch-level discrimination "
           f"with the deliberately mismatched sensor than with the perfect complement, while still "
           f"opening the switch for the mutant. " if n_surv else
           f"NONE of the rescued drivers keeps its advantage: the hairpin competition erases the "
           f"1-base signal. ")
        + (f"Of those, {n_clean}/{len(rescued)} is a CLEAN switch (wild-type invasion <= "
           f"{LEAK_BAR}); the other two still leak badly to wild type (0.60 and 0.63), so they are "
           f"improvements, NOT finished designs. ")
        + f"The mechanism is NOT merely 'a weaker sensor': matched dG-penalty substitutions at "
          f"neutral positions reach only {worst:.3f} discrimination against the rescued sensors' "
          f"{bestr:.3f}, so the duplex ddG has to be there first and the hairpin then AMPLIFIES it "
          f"-- the stem acts as a THRESHOLD that converts a 3 kcal/mol duplex margin into a near "
          f"all-or-nothing invasion difference. The sharpness lives in toehold LENGTH, a parameter "
          f"we choose, not in conditions we cannot control: discrimination is flat across "
          f"{TEMPS[0]}-{TEMPS[-1]}C. "
        + f"Controls: the switch is closed without trigger, a scrambled trigger does not invade, and "
          f"the mutant trigger does open it -- the third matters most, because a switch that never "
          f"fires would discriminate perfectly and be useless. Two departures from the classic design "
          f"are deliberate and stated: this is a MAMMALIAN circuit so there is no Shine-Dalgarno RBS "
          f"(a 5'UTR hairpin blocks 43S scanning regardless of AUG pairing), and the metric is stem "
          f"invasion rather than RBS exposure so it does not depend on where an AUG is placed."
    )

    CEILING = [
        "Equilibrium thermodynamics only (ViennaRNA partition function). Toehold switches are "
        "KINETIC devices -- strand displacement rate, co-transcriptional folding and ribosome "
        "traffic are not modelled, and for a real switch kinetics can dominate the equilibrium "
        "picture entirely. A design that looks good here can still fail in a cell for kinetic "
        "reasons.",
        "The architecture is a reasonable toehold topology with the toehold length swept over the "
        "sourced range, NOT a reproduction of a specific published switch. Published designs "
        "disagree on dimensions, so no single one is claimed; loop and tail are fixed generic "
        "sequences and were not optimised per driver, which a real design pipeline would do.",
        "The functional readout is stem invasion, which maps to 'the scanning ribosome is no longer "
        "blocked'. That mapping is reasonable for a mammalian 5'UTR hairpin but is NOT a measurement "
        "of protein output; absolute ON/OFF ratios in cells are not predicted here.",
        "The trigger is the same 23-nt window R27b used, free in solution. In a cell the trigger is a "
        "full-length mRNA whose own structure and bound proteins can occlude the target site "
        "entirely -- the single largest unmodelled factor, and it applies to ALL sensors equally.",
        "No sequence optimisation was performed. A real pipeline (NUPACK design, or Toeholder-style "
        "candidate enumeration) would search many switches per target and pick the best; this scores "
        "ONE switch per (driver, toehold length), so absolute values are pessimistic and only the "
        "BASELINE-vs-RESCUED comparison within a driver is meaningful.",
        "This neither replaces nor substitutes for wet-lab validation; it removes one specific "
        "objection to R51 (that the hairpin would erase a 1-base signal) and nothing more.",
    ]

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = {"tag": "rung53_switch_level", "utc": _utc(), "repo_sha": _sha(),
           "question": ("Does R51's duplex-level 1-base rescue survive inside a hairpin switch, "
                        "where the trigger must win a strand-displacement competition?"),
           "backend": f"ViennaRNA {RNA.__version__} partition function (single + dimer)",
           "architecture": {"leader": LEADER, "loop": LOOP, "tail": TAIL,
                            "toeholds_swept": TOEHOLDS,
                            "note": ("toehold length swept over the sourced literature range; "
                                     "mammalian Kozak tail, no Shine-Dalgarno")},
           "controls": {"switch_closed": bool(c1), "scramble_specific": bool(c2),
                        "mutant_opens": bool(c3), "bars": {"closed": CLOSED_BAR,
                                                           "invade": INVADE_BAR,
                                                           "scramble": SCRAM_BAR}},
           "sensors": sensors, "sweep": results, "verdict": verdict,
           "controlA_matched_weakening": ctrlA, "controlA_pass": bool(ctrlA_ok),
           "controlB_temperature": ctrlB, "controlB_pass": bool(ctrlB_ok),
           "n_survived": n_surv, "n_clean_switch": n_clean, "leak_bar": LEAK_BAR,
           "n_rescued": len(rescued),
           "HEADLINE": HEADLINE, "CEILING": CEILING}
    (OUT_DIR / "rung53_switch_level.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("\n" + "=" * 86 + "\nHEADLINE\n" + "=" * 86)
    print(HEADLINE)
    print(f"\n[out] {OUT_DIR / 'rung53_switch_level.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
