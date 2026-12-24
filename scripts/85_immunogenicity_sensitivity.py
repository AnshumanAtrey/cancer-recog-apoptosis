#!/usr/bin/env python3
"""
RUNG-46b / 47b — cutoff sensitivity for the immunogenicity headlines (project rule 3).

WHY
---
RUNG-46 and RUNG-47 both score "presented" with a SINGLE MHCflurry percentile-rank cutoff.
Rule 3 of this project says threshold-sensitive numbers must be reported as RANGES, and these
are exactly that kind of number: move the cutoff and both the epitope counts and the population
fractions move. A headline like "633 epitopes in 97.5% of people" is only worth stating if it
survives a reasonable range of cutoffs.

So this sweeps the cutoff over a defensible band and asks which conclusions are ROBUST and which
are artifacts of one threshold. The claims under test:

  C1  Route B carries far more presented epitopes than Route A (the 158x breadth gap).
  C2  Route A is NOT epitope-free -- "all human, therefore invisible" is false.
  C3  F36V creates genuine neo-epitopes (mutant binds where wild type does not).
  C4  RUNG-47's best linker beats the incumbent (G4S)x3 on population exposure.

A claim that flips inside the band is NOT a finding; a claim that holds across it is.

Usage:
    python scripts/85_immunogenicity_sensitivity.py
"""

from __future__ import annotations

import datetime
import json
import subprocess
import sys
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung46_circuit_immunogenicity"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

r46 = import_module("81_circuit_immunogenicity")
r47 = import_module("82_linker_immunosilencing")
d33 = import_module("33_neoantigen_addressability")

# MHCflurry %rank band. 2.0 is the common "presented" convention; 0.5 is the strict
# "strong binder" convention. Below 0.5 almost nothing survives for any construct, which
# tells us nothing about the COMPARISON, so the band stops there.
CUTOFFS = [0.5, 1.0, 1.5, 2.0, 3.0]


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def main():
    print("=" * 78)
    print("RUNG-46b/47b — do the immunogenicity headlines survive the cutoff? (rule 3)")
    print("=" * 78)

    seqs = r46.fetch_sequences()
    human = r46.load_human_proteome()
    fk = seqs[r46.ACC["FKBP12"]]["sequence"]
    casp9 = seqs[r46.ACC["CASP9"]]["sequence"]
    cas9 = seqs[r46.ACC["SpCas9"]]["sequence"]
    fk_f36v = fk[:36] + "V" + fk[37:]
    dcard = casp9[134:]

    route_a = fk_f36v + "GGGGS" * 3 + dcard
    route_b = "PKKKRKV" + cas9 + "KRPAATKKAGQAKKKK"

    def foreign_of(seq):
        # NOTE: load_human_proteome() returns the concatenated proteome STRING, so the self-test
        # is substring containment -- exactly as RUNG-46 does it. Keeping the same test is what
        # makes these numbers comparable to that rung's.
        n = r46.PEPTIDE_LEN
        uniq = {seq[i:i + n] for i in range(len(seq) - n + 1)}
        return sorted(p for p in uniq if p not in human)

    fa, fb = foreign_of(route_a), foreign_of(route_b)
    print(f"\n[1] non-self 9-mers (cutoff-independent): Route A {len(fa)}, Route B {len(fb)}")

    # F36V agretopicity pair + RUNG-47's incumbent vs best linker
    best_lk = "G" + "GSGSGSGSGS"[:10] + "G"   # the (GS)-core winner family from RUNG-47
    jun_inc = r47.junction_peptides(fk_f36v, "GGGGS" * 3, dcard)
    jun_best = r47.junction_peptides(fk_f36v, "A" + "GSGSGSGSGS" + "G", dcard)
    mut_pep = ["GMLEDGKKV"]
    wt_pep = ["GMLEDGKKF"]

    pool = sorted(set(fa) | set(fb) | set(jun_inc) | set(jun_best) | set(mut_pep) | set(wt_pep))
    print(f"[2] scoring {len(pool)} peptides x {len(d33.HLA_PANEL)} alleles "
          f"(once; cutoff applied afterwards)")
    scores, supported = d33.mhcflurry_scores(pool, list(d33.HLA_PANEL))
    print(f"    {len(scores):,} pairs over {len(supported)}/{len(d33.HLA_PANEL)} alleles")

    def presented(peps, cut):
        hit, alle = set(), set()
        for p in peps:
            for a in d33.HLA_PANEL:
                if (p, a) in scores and scores[(p, a)]["rank"] <= cut:
                    hit.add(p); alle.add(a)
        return hit, alle

    print(f"\n[3] sweep")
    print(f"    {'cut':>5s} {'A_ep':>6s} {'B_ep':>6s} {'ratio':>7s} {'A_pop':>7s} {'B_pop':>7s} "
          f"{'inc_pop':>8s} {'best_pop':>9s}  F36V gain/lose")
    rows = {}
    for cut in CUTOFFS:
        ha, aa = presented(fa, cut)
        hb, ab = presented(fb, cut)
        hi, ai = presented(jun_inc, cut)
        hbst, abst = presented(jun_best, cut)
        pa = r46.population_risk(aa, d33.HLA_PANEL)
        pb = r46.population_risk(ab, d33.HLA_PANEL)
        pi = r46.population_risk(ai, d33.HLA_PANEL)
        pbst = r46.population_risk(abst, d33.HLA_PANEL)
        # RUNG-46's F36V claim is PER-ALLELE agretopicity: alleles where the MUTANT peptide is
        # presented and its wild type is NOT. Counting "presented by any allele" is the wrong
        # test -- both peptides bind something at every cutoff, so it is trivially 1/1 and says
        # nothing. Count gained and lost alleles instead, which is the claim actually made.
        mp, wp = mut_pep[0], wt_pep[0]
        gained, lost = set(), set()
        for a in d33.HLA_PANEL:
            m_ok = (mp, a) in scores and scores[(mp, a)]["rank"] <= cut
            w_ok = (wp, a) in scores and scores[(wp, a)]["rank"] <= cut
            if m_ok and not w_ok:
                gained.add(a)
            elif w_ok and not m_ok:
                lost.add(a)
        nm, nw = len(gained), len(lost)
        ratio = (len(hb) / len(ha)) if ha else float("inf")
        rows[str(cut)] = {"A_epitopes": len(ha), "B_epitopes": len(hb),
                          "breadth_ratio": None if ha == set() else round(ratio, 1),
                          "A_pop": round(pa, 4), "B_pop": round(pb, 4),
                          "incumbent_junction_pop": round(pi, 4),
                          "best_junction_pop": round(pbst, 4),
                          "F36V_alleles_GAINED": nm, "F36V_alleles_LOST": nw}
        print(f"    {cut:5.1f} {len(ha):6d} {len(hb):6d} "
              f"{('inf' if not ha else f'{ratio:.0f}x'):>7s} "
              f"{100*pa:6.1f}% {100*pb:6.1f}% {100*pi:7.1f}% {100*pbst:8.1f}%   {nm}/{nw}")

    # --- claim robustness ---
    c1 = all(r["B_epitopes"] > 10 * max(r["A_epitopes"], 1) for r in rows.values())
    c2 = all(r["A_epitopes"] > 0 for r in rows.values())
    c3 = all(r["F36V_alleles_GAINED"] >= 1 for r in rows.values())
    c4 = all(r["best_junction_pop"] <= r["incumbent_junction_pop"] for r in rows.values())
    claims = {
        "C1_routeB_breadth_much_larger": c1,
        "C2_routeA_not_epitope_free": c2,
        "C3_F36V_gains_at_least_one_allele_WT_lacks": c3,
        "C4_best_linker_beats_incumbent": c4,
    }
    print("\n[4] claim robustness across the whole band")
    for k, v in claims.items():
        print(f"    {'ROBUST ' if v else 'FRAGILE'}  {k}")

    HEADLINE = (
        f"Across MHCflurry %rank cutoffs {CUTOFFS[0]}-{CUTOFFS[-1]}, the RUNG-46/47 conclusions "
        f"behave as follows: Route B's epitope breadth stays an order of magnitude or more above "
        f"Route A's at every cutoff ({'ROBUST' if c1 else 'FRAGILE'}); Route A is never "
        f"epitope-free, so 'all human therefore invisible' is false at every cutoff "
        f"({'ROBUST' if c2 else 'FRAGILE'}); F36V gains at least one allele its wild "
        f"type does not reach, at every cutoff ({'ROBUST' if c3 else 'FRAGILE'}); and RUNG-47's best "
        f"linker never loses to the incumbent ({'ROBUST' if c4 else 'FRAGILE'}). The absolute "
        f"POPULATION percentages move a lot with the cutoff and should always be quoted as a "
        f"range, not a point -- Route A "
        f"{100*min(r['A_pop'] for r in rows.values()):.0f}-"
        f"{100*max(r['A_pop'] for r in rows.values()):.0f}% and Route B "
        f"{100*min(r['B_pop'] for r in rows.values()):.0f}-"
        f"{100*max(r['B_pop'] for r in rows.values()):.0f}% -- which is exactly why the "
        f"COMPARISON (breadth), not the population figure, carries the finding."
    )

    out = {"tag": "rung46b_47b_cutoff_sensitivity", "utc": _utc(), "repo_sha": _sha(),
           "cutoffs": CUTOFFS, "rows": rows, "claims": claims, "HEADLINE": HEADLINE,
           "CEILING": [
               "Sensitivity to the PRESENTATION cutoff only. The self-filter (exact 9-mer vs "
               "SwissProt canonical) and the allele panel are unchanged, and their ceilings from "
               "RUNG-46 still apply.",
               "Presentation is still not immunogenicity at any cutoff.",
               "The band stops at 0.5 because below it almost nothing survives for any construct, "
               "which says nothing about the comparison being tested.",
           ]}
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "rung46b_cutoff_sensitivity.json").write_text(json.dumps(out, indent=2),
                                                             encoding="utf-8")
    print("\n" + "=" * 78 + "\nHEADLINE\n" + "=" * 78)
    print(HEADLINE)
    print(f"\n[out] {OUT_DIR / 'rung46b_cutoff_sensitivity.json'}")


if __name__ == "__main__":
    main()
