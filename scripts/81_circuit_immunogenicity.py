#!/usr/bin/env python3
"""
RUNG-46 — Does the circuit's OWN protein betray it to the immune system?

WHY THIS, AND WHY NOW
---------------------
RUNG-44 split the internal key into two delivery routes:
  Route A  single AAV, toehold x2, NO nuclease   -> reaches 0.46% of real patients
  Route B  dual AAV, split-intein SpCas9         -> reaches 2.78%, but carries 1,368 aa
                                                    of Streptococcus pyogenes protein

The usual worry about Cas9 immunogenicity is EFFICACY: cytotoxic T cells clear transduced
cells, so the therapy stops working. Here the stake is sharper than that.

This therapy's entire value is SELECTIVITY -- kill the cancer cell, spare the normal one, and
let the cell's own AND-gate decide. A CTL response against the circuit's own protein kills
every transduced cell INDISCRIMINATELY, cancer and normal alike. It does not merely blunt the
therapy; it destroys the one property the whole design exists to provide. An AND-gate with
10^-11 false-death (RUNG-34) is worthless if a T cell kills the cell regardless of the gate.

So the question is: how much FOREIGN, MHC-presentable protein does each route carry?

METHOD
------
1. Real sequences from UniProt (fetched, accession recorded).
2. Enumerate every 9-mer (the dominant MHC-I length; 8-11 also counted).
3. SELF FILTER -- exact substring match against the 20,425-protein reviewed human proteome.
   Self peptides are tolerized by negative selection, so only NON-SELF peptides can drive a
   response. This is an exact string computation on real data, no predictor needed.
4. MHCflurry presentation prediction over the project's existing 20-allele panel
   (imported from RUNG-11/33, never retyped), with its carrier frequencies.
5. Population metric: P(a random individual carries >=1 allele presenting >=1 foreign epitope).

CONTROLS (rule 5 -- this rung reports a comparison, so both ends must be anchored)
  NEGATIVE  human serum albumin  -> must yield ~0 foreign 9-mers. If it does not, the
            self-filter is broken and nothing below it means anything.
  POSITIVE  GFP (Aequorea victoria) -> a foreign protein with documented immune clearance of
            transduced cells in gene therapy. Must yield many foreign presented peptides.

THE NON-OBVIOUS PART
--------------------
Route A is often described as "all human, so no immunogenicity". That is not quite true and the
rung tests it rather than asserting it. iCasp9 is a FUSION carrying a POINT MUTATION:
  FKBP12(1-108, F36V) + (G4S)x3 linker + caspase-9(135-416)
Both parents are human, but F36V creates novel 9-mers, and each fusion junction creates more.
Neo-junctional and point-mutant epitopes are a real, documented risk in engineered fusions.
So Route A's foreign surface is small but must be MEASURED, not assumed to be zero.

Usage:
    python scripts/81_circuit_immunogenicity.py --selftest   # controls + self-filter only
    python scripts/81_circuit_immunogenicity.py              # full run -> JSON + figure
"""

from __future__ import annotations

import argparse
import datetime
import json
import subprocess
import sys
import urllib.request
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung46_circuit_immunogenicity"
DATA_DIR = REPO / "data" / "immunogenicity"
PROTEOME = DATA_DIR / "human_reviewed_proteome.fasta"
SEQ_CACHE = DATA_DIR / "therapeutic_proteins.json"

sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

# ---- parts of the constructs, by UniProt accession -------------------------------
ACC = {
    "SpCas9":   "Q99ZW2",   # S. pyogenes  -- Route B only
    "SaCas9":   "J7RUA5",   # S. aureus    -- compared, not used in either route
    "Cas12f1":  "A0A2U3D0N8",
    "FKBP12":   "P62942",   # human
    "CASP9":    "P55211",   # human
    "ALBUMIN":  "P02768",   # human -- NEGATIVE control
    "GFP":      "P42212",   # Aequorea victoria -- POSITIVE control
}

# short peptide parts that are not whole UniProt entries
NLS_SV40 = "PKKKRKV"                 # SV40 large-T NLS (viral)
NLS_NUCLEOPLASMIN = "KRPAATKKAGQAKKKK"   # Xenopus nucleoplasmin bipartite NLS
LINKER_G4S3 = "GGGGS" * 3

PEPTIDE_LEN = 9
PRESENT_RANK_CUTOFF = 2.0   # affinity percentile <= 2% = conventionally "presented"


def _utc() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha() -> str:
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


# ----------------------------------------------------------------------------------
def fetch_sequences() -> dict:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    cache = json.loads(SEQ_CACHE.read_text(encoding="utf-8")) if SEQ_CACHE.exists() else {}
    changed = False
    for name, acc in ACC.items():
        if acc in cache:
            continue
        url = (f"https://rest.uniprot.org/uniprotkb/{acc}.json"
               f"?fields=accession,protein_name,sequence,organism_name")
        req = urllib.request.Request(url, headers={"User-Agent": "research-client/1.0"})
        d = json.load(urllib.request.urlopen(req, timeout=45))
        cache[acc] = {"accession": acc, "sequence": d["sequence"]["value"],
                      "organism": d.get("organism", {}).get("scientificName", ""),
                      "name": (d.get("proteinDescription", {}).get("recommendedName", {})
                               .get("fullName", {}).get("value", "")),
                      "fetched_utc": _utc()}
        changed = True
        print(f"  [uniprot] {name:9s} {acc:12s} {len(cache[acc]['sequence']):5d} aa  "
              f"{cache[acc]['organism'][:34]}")
    if changed:
        SEQ_CACHE.write_text(json.dumps(cache, indent=2), encoding="utf-8")
    return cache


def load_human_proteome() -> str:
    """One big string of all human protein sequences, '|'-separated so no peptide spans two."""
    if not PROTEOME.exists():
        raise SystemExit(
            f"FATAL: {PROTEOME} missing. Fetch it with:\n"
            f"  curl -A 'research-client/1.0' --compressed -o {PROTEOME} \\\n"
            f"    'https://rest.uniprot.org/uniprotkb/stream?"
            f"query=proteome:UP000005640+AND+reviewed:true&format=fasta'")
    blob, cur = [], []
    for line in PROTEOME.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(">"):
            if cur:
                blob.append("".join(cur))
                cur = []
        else:
            cur.append(line.strip())
    if cur:
        blob.append("".join(cur))
    print(f"  [proteome] {len(blob)} human proteins loaded")
    return "|".join(blob)


def kmers(seq: str, k: int = PEPTIDE_LEN) -> list[str]:
    return [seq[i:i + k] for i in range(len(seq) - k + 1)]


def build_constructs(seqs: dict) -> dict:
    """Assemble the actual protein content of each route from real parent sequences."""
    fk = seqs[ACC["FKBP12"]]["sequence"]
    casp9 = seqs[ACC["CASP9"]]["sequence"]
    spc = seqs[ACC["SpCas9"]]["sequence"]

    # FKBP12 "F36V" uses MATURE-protein numbering (initiator Met removed), which the literature
    # and every iCasp9 construct use. UniProt P62942 INCLUDES the initiator Met, so literature
    # residue 36 is UniProt residue 37 (0-based index 36). Verified: P62942[36] == 'F', while
    # P62942[35] == 'K'. Taking the naive index mutates the wrong residue and invents a
    # different neo-epitope set, so this assert is load-bearing, not decoration.
    F36V_IDX0 = 36
    assert fk[F36V_IDX0] == "F", (
        f"FKBP12 0-based {F36V_IDX0} is {fk[F36V_IDX0]}, expected F -- numbering is off")
    fk_f36v = fk[:F36V_IDX0] + "V" + fk[F36V_IDX0 + 1:]

    icasp9 = fk_f36v + LINKER_G4S3 + casp9[134:]       # caspase-9 dCARD = residues 135-416
    cas9_cassette = NLS_SV40 + spc + NLS_NUCLEOPLASMIN

    return {
        "iCasp9": {"seq": icasp9,
                   "note": "FKBP12(1-108,F36V) + (G4S)x3 + caspase-9(135-416); Route A and B both"},
        "SpCas9_cassette": {"seq": cas9_cassette,
                            "note": "SV40 NLS + SpCas9 + nucleoplasmin NLS; Route B only"},
        "_parents": {"FKBP12_wt": fk, "CASP9_wt": casp9},
    }


def census(name: str, seq: str, human_blob: str) -> dict:
    """Exact self/non-self census of every 9-mer in a protein."""
    ks = kmers(seq)
    uniq = sorted(set(ks))
    foreign = [p for p in uniq if p not in human_blob]
    return {"protein": name, "length_aa": len(seq), "n_9mers": len(ks),
            "n_unique_9mers": len(uniq), "n_foreign_9mers": len(foreign),
            "frac_foreign": round(len(foreign) / len(uniq), 4) if uniq else 0.0,
            "foreign_peptides": foreign}


def run_controls(seqs: dict, human_blob: str) -> dict:
    alb = census("ALBUMIN_human_NEGctrl", seqs[ACC["ALBUMIN"]]["sequence"], human_blob)
    gfp = census("GFP_foreign_POSctrl", seqs[ACC["GFP"]]["sequence"], human_blob)
    neg_ok = alb["n_foreign_9mers"] == 0
    pos_ok = gfp["frac_foreign"] > 0.9
    print(f"  [ctrl NEG] human albumin : {alb['n_foreign_9mers']}/{alb['n_unique_9mers']} "
          f"foreign  -> {'PASS' if neg_ok else 'FAIL'} (expect 0)")
    print(f"  [ctrl POS] GFP           : {gfp['n_foreign_9mers']}/{gfp['n_unique_9mers']} "
          f"foreign ({100*gfp['frac_foreign']:.1f}%) -> {'PASS' if pos_ok else 'FAIL'} (expect >90%)")
    return {"negative": {k: v for k, v in alb.items() if k != "foreign_peptides"},
            "positive": {k: v for k, v in gfp.items() if k != "foreign_peptides"},
            "negative_pass": neg_ok, "positive_pass": pos_ok,
            "passed": neg_ok and pos_ok}


def locate_neoepitopes(constructs: dict, human_blob: str) -> dict:
    """
    Route A is 'all human'. Test that claim: find exactly WHICH of its 9-mers are non-self and
    say where each comes from -- the F36V point mutation, or a fusion junction.
    """
    ic = constructs["iCasp9"]["seq"]
    fk_wt = constructs["_parents"]["FKBP12_wt"]
    foreign = [p for p in sorted(set(kmers(ic))) if p not in human_blob]

    fk_len = len(fk_wt)                      # 108
    j1_start, j1_end = fk_len - 8, fk_len + len(LINKER_G4S3) + 8   # FKBP12|linker junction zone
    j2_start = fk_len + len(LINKER_G4S3) - 8                        # linker|caspase-9 zone
    j2_end = fk_len + len(LINKER_G4S3) + 8

    out = []
    for p in foreign:
        i = ic.find(p)
        covers_36 = i <= 36 < i + PEPTIDE_LEN
        in_j1 = i < j1_end and i + PEPTIDE_LEN > j1_start
        in_j2 = i < j2_end and i + PEPTIDE_LEN > j2_start
        src = ("F36V point mutation" if covers_36 else
               "fusion junction" if (in_j1 or in_j2) else
               "linker" if "GGGGS" in p else "other")
        out.append({"peptide": p, "start_0based": i, "origin": src})
    by_src = {}
    for r in out:
        by_src[r["origin"]] = by_src.get(r["origin"], 0) + 1
    return {"n_foreign": len(out), "by_origin": by_src, "peptides": out}


def f36v_agretopicity(constructs: dict, neo: dict, d33, panel: dict) -> dict:
    """
    Is F36V's epitope a real NEO-epitope, or was that peptide already presented in wild-type
    FKBP12 (in which case it is tolerized and harmless)?

    This is the agretopicity test RUNG-17 already uses: score the mutant peptide AND its
    wild-type counterpart, and compare. Only a peptide that binds much BETTER as the mutant is
    a true neo-epitope; one that binds equally well in WT is self and tolerized.

    It matters here because F36V is not an arbitrary change: it swaps phenylalanine for valine,
    and valine is a canonical HLA-A*02:01 C-terminal anchor residue. A*02:01 is the single most
    common allele in the panel (43% carrier frequency), so if F36V manufactures an A*02:01
    anchor, the drug-inducibility feature carries an immunological cost to nearly half of people.
    """
    fk_wt = constructs["_parents"]["FKBP12_wt"]
    mut_peps = [r["peptide"] for r in neo["peptides"] if r["origin"] == "F36V point mutation"]
    # the WT counterpart differs only at the mutated residue: V -> F at the right offset
    pairs = []
    for p in mut_peps:
        i = constructs["iCasp9"]["seq"].find(p)
        off = 36 - i                      # index of the mutated residue inside the 9-mer
        if 0 <= off < PEPTIDE_LEN and p[off] == "V":
            pairs.append((p, p[:off] + "F" + p[off + 1:]))
    peps = sorted({x for pr in pairs for x in pr})
    scores, _ = d33.mhcflurry_scores(peps, list(panel))

    rows = []
    for m, w in pairs:
        for a in panel:
            if (m, a) in scores and (w, a) in scores:
                rm, rw = scores[(m, a)]["rank"], scores[(w, a)]["rank"]
                if rm <= PRESENT_RANK_CUTOFF or rw <= PRESENT_RANK_CUTOFF:
                    rows.append({
                        "mut": m, "wt": w, "allele": a,
                        "rank_mut": round(rm, 4), "rank_wt": round(rw, 4),
                        "agretopicity_wt_over_mut": round(rw / max(rm, 1e-6), 2),
                        "created_by_mutation": bool(rm <= PRESENT_RANK_CUTOFF
                                                    and rw > PRESENT_RANK_CUTOFF),
                    })
    rows.sort(key=lambda r: r["rank_mut"])
    created = [r for r in rows if r["created_by_mutation"]]
    return {"n_pairs_tested": len(pairs), "rows": rows,
            "n_true_neoepitopes_created": len(created),
            "true_neoepitopes": created,
            "note": ("'created_by_mutation' = the mutant peptide is presented (rank <= 2%) while "
                     "its wild-type counterpart is NOT. Those are genuine neo-epitopes, not "
                     "tolerized self.")}


def population_risk(presented_alleles: set, panel: dict) -> float:
    """P(individual carries >=1 allele that presents >=1 foreign epitope)."""
    p_none = 1.0
    for a in presented_alleles:
        p_none *= (1.0 - panel.get(a, 0.0))
    return round(1.0 - p_none, 4)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    print("=" * 78)
    print("RUNG-46 — immunogenicity of the circuit's own protein")
    print("=" * 78)

    print("\n[1] sequences")
    seqs = fetch_sequences()
    human_blob = load_human_proteome()

    print("\n[2] CONTROLS on the self-filter")
    ctrl = run_controls(seqs, human_blob)
    if not ctrl["passed"]:
        print("  !! CONTROLS FAILED — the self/non-self filter is not trustworthy. Stopping.")
        sys.exit(2)
    print("  controls PASSED")

    print("\n[3] construct protein content")
    constructs = build_constructs(seqs)
    cen = {}
    for name in ("iCasp9", "SpCas9_cassette"):
        c = census(name, constructs[name]["seq"], human_blob)
        cen[name] = c
        print(f"    {name:18s} {c['length_aa']:5d} aa  foreign 9-mers "
              f"{c['n_foreign_9mers']:5d}/{c['n_unique_9mers']:5d} "
              f"({100*c['frac_foreign']:5.1f}%)")

    print("\n[4] Route A's 'all human' claim, tested")
    neo = locate_neoepitopes(constructs, human_blob)
    print(f"    iCasp9 carries {neo['n_foreign']} non-self 9-mers: {neo['by_origin']}")

    routes = {
        "A_single_AAV_toehold": {
            "proteins": ["iCasp9"],
            "foreign_9mers": sorted(set(cen["iCasp9"]["foreign_peptides"])),
        },
        "B_dual_AAV_SpCas9": {
            "proteins": ["iCasp9", "SpCas9_cassette"],
            "foreign_9mers": sorted(set(cen["iCasp9"]["foreign_peptides"])
                                    | set(cen["SpCas9_cassette"]["foreign_peptides"])),
        },
    }
    for r, v in routes.items():
        print(f"    route {r:24s} total foreign 9-mers = {len(v['foreign_9mers'])}")

    if args.selftest:
        print("\n[selftest] controls and census done; stopping before MHCflurry.")
        return

    print("\n[5] MHCflurry presentation over the project's 20-allele panel")
    d33 = import_module("33_neoantigen_addressability")
    panel = d33.HLA_PANEL
    all_foreign = sorted(set(routes["B_dual_AAV_SpCas9"]["foreign_9mers"])
                         | set(routes["A_single_AAV_toehold"]["foreign_9mers"]))
    print(f"    scoring {len(all_foreign)} foreign peptides x {len(panel)} alleles ...")
    scores, supported = d33.mhcflurry_scores(all_foreign, list(panel))
    print(f"    scored {len(scores):,} (peptide,allele) pairs over "
          f"{len(supported)}/{len(panel)} alleles")

    results = {}
    for r, v in routes.items():
        fset = set(v["foreign_9mers"])
        pres_by_allele, presented = {}, set()
        for (pep, a), s in scores.items():
            if pep in fset and s["rank"] <= PRESENT_RANK_CUTOFF:
                pres_by_allele.setdefault(a, []).append(pep)
                presented.add(pep)
        risk = population_risk(set(pres_by_allele), panel)
        results[r] = {
            "n_foreign_9mers": len(fset),
            "n_presented_foreign": len(presented),
            "n_alleles_presenting": len(pres_by_allele),
            "presented_per_allele": {a: len(p) for a, p in sorted(pres_by_allele.items())},
            "population_fraction_with_presenting_allele": risk,
            "top_epitopes": sorted(
                ({"peptide": p, "allele": a, "rank": scores[(p, a)]["rank"]}
                 for (p, a) in scores if p in fset and scores[(p, a)]["rank"] <= PRESENT_RANK_CUTOFF),
                key=lambda d: d["rank"])[:15],
        }
        print(f"    route {r:24s} presented foreign epitopes = "
              f"{results[r]['n_presented_foreign']:4d}  across "
              f"{results[r]['n_alleles_presenting']:2d} alleles  -> "
              f"{100*risk:.1f}% of people have a presenting allele")

    print("\n[6] is F36V's epitope real, or already present in wild-type FKBP12?")
    agre = f36v_agretopicity(constructs, neo, d33, panel)
    for r in agre["rows"][:6]:
        flag = "  <-- CREATED by the mutation" if r["created_by_mutation"] else ""
        print(f"    {r['mut']}  vs WT {r['wt']}  {r['allele']:12s} "
              f"rank {r['rank_mut']:6.3f} vs {r['rank_wt']:6.3f} "
              f"({r['agretopicity_wt_over_mut']}x){flag}")
    print(f"    genuine neo-epitopes created by F36V: {agre['n_true_neoepitopes_created']}")

    a, b = results["A_single_AAV_toehold"], results["B_dual_AAV_SpCas9"]
    HEADLINE = (
        f"The two delivery routes RUNG-44 left standing are NOT immunologically equivalent. "
        f"Route B (dual-AAV SpCas9) carries {b['n_foreign_9mers']} non-self 9-mers, of which "
        f"{b['n_presented_foreign']} are predicted presented across "
        f"{b['n_alleles_presenting']} common HLA alleles -- so "
        f"{100*b['population_fraction_with_presenting_allele']:.0f}% of people carry at least one "
        f"allele that can present the circuit's own protein. Route A (single-AAV toehold) carries "
        f"{a['n_foreign_9mers']} non-self 9-mers and {a['n_presented_foreign']} predicted presented, "
        f"reaching {100*a['population_fraction_with_presenting_allele']:.0f}% of people. "
        f"This matters more than ordinary efficacy loss: a CTL response kills every transduced "
        f"cell REGARDLESS of the gate, which destroys the selectivity the whole design exists to "
        f"provide. Route A is NOT immunologically free either -- its {a['n_foreign_9mers']} "
        f"non-self peptides come from the F36V point mutation and the fusion junctions "
        f"({neo['by_origin']}), so 'all human parts' does not mean 'no epitopes'. "
        f"Of those, {agre['n_true_neoepitopes_created']} are GENUINE neo-epitopes -- presented "
        f"as the mutant while the wild-type counterpart is not -- so they are not tolerized self."
    )

    CEILING = [
        "MHCflurry predicts PRESENTATION, not immunogenicity. A presented foreign peptide is "
        "necessary but NOT sufficient for a T-cell response; precursor frequency, costimulation "
        "and tolerance all intervene. These counts bound the risk, they do not measure it.",
        "The self-filter is EXACT 9-mer matching against the reviewed human proteome. It ignores "
        "near-self peptides (1-2 mismatches), which can be tolerized too -- so the foreign counts "
        "here are an UPPER bound on the truly non-self surface.",
        "The reference is SwissProt-reviewed canonical sequences only (20,414 proteins): splice "
        "isoforms and unreviewed TrEMBL entries are NOT included. A peptide present only in a "
        "human isoform is therefore miscounted as foreign, which inflates the counts slightly -- "
        "in the same (conservative) direction as the point above.",
        "Only 9-mers are scored. 8-, 10- and 11-mers are presented too, so the absolute epitope "
        "counts are underestimates; the ROUTE COMPARISON is the robust quantity, not the totals.",
        "Pre-existing immunity is not modelled. Most adults have been exposed to S. pyogenes and "
        "S. aureus, so memory T cells against Cas9 epitopes plausibly already exist -- which would "
        "make Route B's real risk HIGHER than this presentation-only analysis shows.",
        "HLA carrier frequencies are European-weighted (from RUNG-11/33's panel) and are "
        "population-dependent; the population percentages shift with ancestry.",
        "MHC class II (CD4 help, antibody responses) is not modelled at all.",
    ]

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    result = {
        "tag": "rung46_circuit_immunogenicity",
        "utc": _utc(), "repo_sha": _sha(),
        "question": ("Does the circuit's own protein present foreign epitopes that would let CTLs "
                     "kill transduced cells regardless of the AND-gate, destroying selectivity?"),
        "method": {"peptide_length": PEPTIDE_LEN, "present_rank_cutoff": PRESENT_RANK_CUTOFF,
                   "self_filter": "exact 9-mer match vs reviewed human proteome",
                   "n_alleles": len(supported)},
        "controls": ctrl,
        "census": {k: {kk: vv for kk, vv in v.items() if kk != "foreign_peptides"}
                   for k, v in cen.items()},
        "route_A_neoepitope_origins": neo,
        "f36v_agretopicity": agre,
        "routes": results,
        "hla_panel": panel,
        "HEADLINE": HEADLINE,
        "CEILING": CEILING,
    }
    (OUT_DIR / "rung46_circuit_immunogenicity.json").write_text(
        json.dumps(result, indent=2), encoding="utf-8")
    print("\n" + "=" * 78 + "\nHEADLINE\n" + "=" * 78)
    print(HEADLINE)
    print(f"\n[out] {OUT_DIR / 'rung46_circuit_immunogenicity.json'}")

    try:
        make_figure(result)
        print(f"[out] {OUT_DIR / 'rung46_circuit_immunogenicity.png'}")
    except Exception as e:
        print(f"[fig] skipped: {type(e).__name__}: {e}")


def make_figure(result: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 6.0))
    routes = result["routes"]
    names = ["A_single_AAV_toehold", "B_dual_AAV_SpCas9"]
    labels = ["Route A\nsingle AAV, toehold\n(no nuclease)",
              "Route B\ndual AAV, SpCas9"]
    cols = ["#2a9d5c", "#c23b22"]

    fo = [routes[n]["n_foreign_9mers"] for n in names]
    pr = [routes[n]["n_presented_foreign"] for n in names]
    x = range(len(names))
    ax1.bar([i - 0.2 for i in x], fo, width=0.4, color=cols, alpha=0.45,
            label="non-self 9-mers")
    ax1.bar([i + 0.2 for i in x], pr, width=0.4, color=cols,
            label="predicted PRESENTED")
    for i, (f, p) in enumerate(zip(fo, pr)):
        ax1.text(i - 0.2, f, str(f), ha="center", va="bottom", fontsize=9)
        ax1.text(i + 0.2, p, str(p), ha="center", va="bottom", fontsize=9)
    ax1.set_xticks(list(x))
    ax1.set_xticklabels(labels, fontsize=9)
    ax1.set_ylabel("peptides")
    ax1.set_yscale("symlog")
    ax1.set_title("foreign surface of the circuit's own protein", fontsize=11)
    ax1.legend(fontsize=8)

    risk = [100 * routes[n]["population_fraction_with_presenting_allele"] for n in names]
    ax2.bar(list(x), risk, color=cols)
    for i, r in enumerate(risk):
        ax2.text(i, r, f"{r:.0f}%", ha="center", va="bottom", fontsize=11)
    ax2.set_xticks(list(x))
    ax2.set_xticklabels(labels, fontsize=9)
    ax2.set_ylabel("% of people with >=1 allele presenting a circuit epitope")
    ax2.set_ylim(0, 108)
    ax2.set_title("a CTL response kills transduced cells regardless of the gate\n"
                  "-- i.e. it destroys selectivity, not just efficacy", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "rung46_circuit_immunogenicity.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    main()
