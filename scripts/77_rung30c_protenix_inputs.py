#!/usr/bin/env python3
"""
RUNG-30c — build the Protenix webserver inputs for the MUT-vs-WT discrimination test.

The second half of the R30c bar. AF2-IG (ColabDesign) is scored by
`notebooks/binder_score_r30c_colab.ipynb`; the pre-registered KRAS-v2 standard is
co-certification by **Protenix AND AF2-IG**, so the same binder x {MUT, WT} set has to be
folded on protenix-server.com too.

Each job is a THREE-chain complex:
    chain A = HLA-A*11:01 groove (taken from the staging PDB, so it is byte-identical to
              what AF2 folds -- no silent sequence drift between the two oracles)
    chain B = the 10-mer peptide: MUT `VVVGADGVGK` (p6 = Asp) or WT `VVVGAGGVGK` (p6 = Gly)
    chain C = the ODesign binder (80-mer)

Pairing is seed-matched by construction: the MUT and WT jobs for one binder differ in
exactly ONE residue of chain B, so any ipTM/pLDDT gap is attributable to the mutation.

MSA paths are deliberately omitted -- the ones in the old `folds/*/inputs.json` are
server-side scratch paths from a June run and will not resolve; the webserver computes
fresh MSAs on submit.

Usage:
    python scripts/77_rung30c_protenix_inputs.py            # top 8 (16 jobs)
    python scripts/77_rung30c_protenix_inputs.py --top 50   # all 50 (100 jobs)
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RUN = ROOT / "runs" / "rung30_kras_g12d"
STAGING = RUN / "staging"
ODESIGN = RUN / "odesign"

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def chain_seq(pdb: Path, chain: str) -> str:
    """One-letter sequence of `chain`, in residue order, from a PDB's CA records."""
    seq, seen = [], set()
    for line in pdb.read_text().splitlines():
        if not line.startswith("ATOM") or line[12:16].strip() != "CA":
            continue
        if line[21] != chain:
            continue
        key = line[22:27].strip()
        if key in seen:
            continue
        seen.add(key)
        seq.append(AA3TO1.get(line[17:20].strip(), "X"))
    return "".join(seq)


def protein_chain(seq: str) -> dict:
    return {"proteinChain": {"count": 1, "sequence": seq, "modifications": []}}


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=8,
                    help="how many binders, by ODesign hotspot engagement (default 8)")
    ap.add_argument("--out", default=str(RUN / "rung30c_protenix"),
                    help="output directory")
    args = ap.parse_args(argv[1:])

    meta = json.loads((STAGING / "meta.json").read_text())
    mut_pdb = STAGING / "kras_g12d_A1101_free_mut_pmhc.pdb"
    wt_pdb = STAGING / "kras_g12d_A1101_free_wt_pmhc.pdb"

    mhc = chain_seq(mut_pdb, "A")
    pep_mut = chain_seq(mut_pdb, "B")
    pep_wt = chain_seq(wt_pdb, "B")
    mhc_wt = chain_seq(wt_pdb, "A")

    # --- guards: refuse to emit inputs that cannot test what we claim -------------------
    if mhc != mhc_wt:
        print("FATAL: MHC chain differs between the MUT and WT staging PDBs — a MUT/WT gap "
              "would not be attributable to the peptide.", file=sys.stderr)
        return 2
    if pep_mut != meta["pep_mut"] or pep_wt != meta["pep_wt"]:
        print(f"FATAL: staging peptides {pep_mut}/{pep_wt} disagree with meta.json "
              f"{meta['pep_mut']}/{meta['pep_wt']}.", file=sys.stderr)
        return 2
    diffs = [i + 1 for i, (a, b) in enumerate(zip(pep_mut, pep_wt)) if a != b]
    if diffs != [meta["p_in_pep"]]:
        print(f"FATAL: peptides differ at {diffs}, expected only position "
              f"{meta['p_in_pep']}.", file=sys.stderr)
        return 2
    print(f"[guard] MHC identical in both states ({len(mhc)} aa)")
    print(f"[guard] peptides differ at position {diffs[0]} ONLY "
          f"({meta['wt_aa']}->{meta['mut_aa']})")

    # --- binders, ordered by ODesign hotspot engagement ---------------------------------
    seqs, name = {}, None
    for line in (ODESIGN / "odesign_binders.fasta").read_text().splitlines():
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = ""
        elif name:
            seqs[name] += line

    rows = sorted(csv.DictReader((ODESIGN / "odesign_design_metrics.csv").open()),
                  key=lambda r: int(r["rank"]))
    picked = []
    for r in rows:
        key = f"kras_g12d_odesign_seed{r['seed']}_bb{r['backbone']}"
        if key in seqs:
            picked.append((key, seqs[key], r))
        if len(picked) >= args.top:
            break
    print(f"[input] {len(picked)} binders -> {len(picked) * 2} Protenix jobs")

    jobs = []
    for bid, bseq, r in picked:
        for state, pep in (("MUT", pep_mut), ("WT", pep_wt)):
            jobs.append({
                "name": f"r30c_{bid}_{state}",
                "covalent_bonds": [],
                "sequences": [protein_chain(mhc), protein_chain(pep), protein_chain(bseq)],
            })

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    combined = out_dir / "rung30c_protenix_inputs.json"
    combined.write_text(json.dumps(jobs, indent=2))
    print(f"[write] {combined}  ({len(jobs)} jobs)")

    # one file per job too — the webserver takes a single JSON per submission
    per_dir = out_dir / "jobs"
    per_dir.mkdir(exist_ok=True)
    for j in jobs:
        (per_dir / f"{j['name']}.json").write_text(json.dumps([j], indent=2))
    print(f"[write] {per_dir}/  ({len(jobs)} single-job files)")

    manifest = {
        "rung": "30c",
        "purpose": "MUT-vs-WT discrimination, Protenix half of the dual-oracle bar",
        "allele": meta["allele"],
        "pep_mut": pep_mut, "pep_wt": pep_wt, "mutated_position": meta["p_in_pep"],
        "mhc_len": len(mhc), "n_binders": len(picked), "n_jobs": len(jobs),
        "binders": [b for b, _, _ in picked],
        "scoring": "ptx_iptm per job; discrimination = MUT - WT per binder; "
                   "a binder passes only if it ALSO passes on AF2-IG (see "
                   "notebooks/binder_score_r30c_colab.ipynb)",
        "note": "MSA paths intentionally omitted; the webserver computes them on submit.",
    }
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))
    print(f"[write] {out_dir / 'manifest.json'}")
    print("\nNext: submit each jobs/*.json on protenix-server.com (Add Prediction), then "
          "record ptx_iptm per job and compute MUT-WT per binder.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
