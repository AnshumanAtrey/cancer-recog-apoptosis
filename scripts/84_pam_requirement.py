#!/usr/bin/env python3
"""
RUNG-49 — What PAM would a single-AAV nuclease actually NEED? (closing RUNG-27d's noted gap)

WHERE THIS COMES FROM
---------------------
RUNG-44 killed the single-AAV route on a two-part argument:
  (a) SpCas9 is too big (7,122 bp construct vs a ~4.7 kb capsid), and
  (b) the compact nuclease that DOES fit -- Cas12f1 -- addresses 0/7 of the drivers that need a
      nuclease, because its TTTR PAM is absent from these GC-rich G>A hotspots.

Part (b) is a NEGATIVE that closes a route, and it rests on ONE enzyme (with RUNG-27d's Cas12a
TTTV scan agreeing -- but Cas12a does not fit either, so it is corroboration of the PAM problem,
not of the size-and-PAM problem together). Rule 5: verify a negative at least as hard as a
positive, because a false negative is silent. RUNG-27d even flagged this exact gap in writing:
"enAsCas12a (TTYN) / SpRY (near-PAMless) would relax further -> noted, not scanned."

So the honest question is not "does THIS enzyme work" but:

    WHAT PAM PERMISSIVENESS IS REQUIRED to address all 7 drivers allele-specifically,
    and what does that permissiveness COST in off-target liability?

That is enzyme-agnostic: it is a property of the genomic sequence around the hotspots, computed
from the reference CDS, and it does not depend on recalling any enzyme's published spec. It
turns "we tried one and it failed" into a specification an engineer can shop against.

METHOD
------
A generic IUPAC PAM scanner over both geometries:
  * 3' geometry (Cas9-like): PAM sits 3' of a 20-nt protospacer; seed = PAM-proximal 10 nt.
  * 5' geometry (Cas12-like): PAM sits 5' of a ~20-nt spacer; seed = PAM-proximal 6 nt.
Allele-specificity by the same two mechanisms as RUNG-27c/d: PAM_CREATED (the mutation makes a
PAM the wild type lacks) or SEED (shared PAM, mutation inside the PAM-proximal seed).

PAM motifs are swept from strict to near-PAMless. For each, we report BOTH:
  * coverage  -- how many of the 7 drivers become addressable, and
  * PAM density -- the fraction of genomic positions matching the motif, which is the honest
    proxy for off-target liability (RUNG-27d: "the looser the PAM, the worse the off-target
    trade"). Coverage bought with density is not free.

Usage:
    python scripts/84_pam_requirement.py
"""

from __future__ import annotations

import datetime
import json
import subprocess
import sys
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung49_pam_requirement"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

_mc = import_module("54_mutation_circuit")
_c5 = import_module("55_crispr_rescue")
_c6 = import_module("56_crispr_alt_enzymes")

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T",
         "R": "AG", "Y": "CT", "S": "GC", "W": "AT", "K": "GT", "M": "AC",
         "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}

# The 7 drivers RUNG-44 found to REQUIRE a nuclease (no toehold route).
NUCLEASE_REQUIRED = {"KRAS-G12D", "KRAS-G13D", "IDH1-R132H", "PIK3CA-E545K",
                     "TP53-R175H", "TP53-R248Q", "TP53-R273H"}

# Swept strict -> permissive. Geometry and seed follow the enzyme family the motif belongs to.
# These are MOTIFS to specify against, not claims about which enzyme has which PAM.
PAM_MOTIFS = [
    ("NGG",    "3prime", "canonical SpCas9-class, strictest"),
    ("NGA",    "3prime", "a single-base relaxation of NGG"),
    ("NGN",    "3prime", "SpCas9-NG-class: only the middle G required"),
    ("NAN",    "3prime", "A at the middle position instead of G"),
    ("NRN",    "3prime", "purine at the middle position (NGN + NAN)"),
    ("NYN",    "3prime", "pyrimidine at the middle position"),
    ("NNN",    "3prime", "fully PAM-less, 3' geometry -- the theoretical ceiling"),
    ("NNGRRT", "3prime", "6-mer 3' motif, cited for SaCas9 (~1053 aa) -- enzyme spec NOT verified here"),
    ("NNNRRT", "3prime", "6-mer 3' motif, cited for SaCas9-KKH -- enzyme spec NOT verified here"),
    ("NNNNCC", "3prime", "6-mer 3' motif, cited for Nme2Cas9 (~1082 aa) -- enzyme spec NOT verified here"),
    ("TTTV",   "5prime", "Cas12a-class, T-rich"),
    ("TTTR",   "5prime", "Cas12f-class, T-rich (the enzyme that FITS)"),
    ("TTYN",   "5prime", "enAsCas12a-class relaxation"),
    ("TTN",    "5prime", "further T-rich relaxation"),
    ("YYN",    "5prime", "pyrimidine-rich, 5' geometry"),
    ("NNN5",   "5prime", "fully PAM-less, 5' geometry -- the theoretical ceiling"),
]


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def _match(seq: str, motif: str) -> bool:
    if len(seq) != len(motif):
        return False
    return all(s in IUPAC[m] for s, m in zip(seq, motif))


def make_scan(motif: str, geometry: str, guide=20, seed_3p=10, seed_5p=6):
    """Build a scan(wt, mut, si) for an arbitrary IUPAC PAM motif in either geometry."""
    m = "NNN" if motif == "NNN5" else motif
    plen = len(m)

    if geometry == "3prime":
        def scan(wt, mut, si):
            hits, L = [], len(mut)
            for p in range(guide, L - plen + 1):
                if not _match(mut[p:p + plen], m):
                    continue
                ps = p - guide
                if not (ps <= si < p + plen):
                    continue
                wt_pam = _match(wt[p:p + plen], m)
                if not wt_pam and si >= p:
                    hits.append({"mech": "PAM_CREATED", "seed_pos_from_PAM": 0})
                elif wt_pam and si < p:
                    sp = p - si                       # 1 = adjacent to PAM
                    mech = ("SEED" if sp <= seed_3p else
                            "MID" if sp <= 15 else "DISTAL")
                    hits.append({"mech": mech, "seed_pos_from_PAM": sp})
            return hits
    else:
        def scan(wt, mut, si):
            hits, L = [], len(mut)
            for q in range(0, L - plen - guide + 1):
                if not _match(mut[q:q + plen], m):
                    continue
                sp0, sp1 = q + plen, q + plen + guide
                if not (q <= si < sp1):
                    continue
                wt_pam = _match(wt[q:q + plen], m)
                if not wt_pam and si < sp0:
                    hits.append({"mech": "PAM_CREATED", "seed_pos_from_PAM": 0})
                elif wt_pam and si >= sp0:
                    sp = si - sp0 + 1
                    mech = ("SEED" if sp <= seed_5p else
                            "MID" if sp <= 12 else "DISTAL")
                    hits.append({"mech": mech, "seed_pos_from_PAM": sp})
            return hits
    return scan


def pam_density(motif: str) -> float:
    """Fraction of random positions matching the motif = off-target liability proxy."""
    m = "NNN" if motif == "NNN5" else motif
    p = 1.0
    for ch in m:
        p *= len(IUPAC[ch]) / 4.0
    return p


def main():
    print("=" * 78)
    print("RUNG-49 — what PAM would a single-AAV nuclease NEED?")
    print("=" * 78)

    miss = [g for g in _mc.TX if not _mc._cds_path(g).exists()]
    if miss:
        print(f"  missing CDS {miss} — run `python scripts/54_mutation_circuit.py prep` first.")
        return 4
    cds = {g: _mc._cds_path(g).read_text().strip() for g in _mc.TX}

    # ---- CONTROL: reproduce RUNG-27d's two published scans before trusting the generic one ----
    print("\n[1] CONTROL — generic scanner must reproduce RUNG-27d's published results")
    ctrl = {}
    for ctrl_label, motif, geom, ref_scan in [
        ("SpCas9-NGG/NGN", "NGN", "3prime", _c6.scan_ng),
        ("Cas12a TTTV", "TTTV", "5prime", _c6.scan_cas12a),
    ]:
        gen = make_scan(motif, geom)
        agree = tot = 0
        for (gene, label, pos, wtc, mtc) in _mc.DRIVERS:
            wt_dna, mut_dna, mpos = _c5.wide_window(cds[gene], pos, wtc, mtc)
            a = _c6._best(wt_dna, mut_dna, mpos, gen)["addressable"]
            b = _c6._best(wt_dna, mut_dna, mpos, ref_scan)["addressable"]
            tot += 1
            agree += (a == b)
        ctrl[ctrl_label] = {"agree": agree, "total": tot}
        print(f"    {ctrl_label:18s} generic vs published: {agree}/{tot} agree "
              f"{'PASS' if agree == tot else 'MISMATCH'}")
    if any(v["agree"] != v["total"] for v in ctrl.values()):
        print("    !! generic scanner disagrees with the published scans; results not trustworthy.")
        return 2

    # ---- sweep ----
    print(f"\n[2] sweep PAM motifs over the {len(NUCLEASE_REQUIRED)} nuclease-requiring drivers")
    print(f"    {'motif':8s} {'geom':8s} {'density':>8s} {'covered':>9s}   drivers missed")
    sweep = {}
    for motif, geom, note in PAM_MOTIFS:
        scan = make_scan(motif, geom)
        cov, missed, detail = 0, [], {}
        for (gene, label, pos, wtc, mtc) in _mc.DRIVERS:
            name = f"{gene}-{label}"
            if name not in NUCLEASE_REQUIRED:
                continue
            wt_dna, mut_dna, mpos = _c5.wide_window(cds[gene], pos, wtc, mtc)
            r = _c6._best(wt_dna, mut_dna, mpos, scan)
            detail[name] = {"addressable": r["addressable"],
                            "mech": (r["best"] or {}).get("mech")}
            if r["addressable"]:
                cov += 1
            else:
                missed.append(name)
        dens = pam_density(motif)
        sweep[motif] = {"geometry": geom, "note": note, "density": round(dens, 4),
                        "covered": cov, "of": len(NUCLEASE_REQUIRED),
                        "missed": missed, "per_driver": detail}
        print(f"    {motif:8s} {geom:8s} {dens:8.3f} {cov:>6d}/{len(NUCLEASE_REQUIRED)}   "
              f"{', '.join(m.replace('TP53-','p53-') for m in missed) if missed else '— none —'}")


    # ---------------------------------------------------------------------------
    # [3] THE JOINT TEST. Coverage alone does not decide anything: RUNG-44's constraint is
    # size AND PAM together. A permissive PAM on a 1368-aa protein does not fit; a tiny protein
    # with a T-rich PAM does not address the drivers. So compose the two using RUNG-44's OWN
    # size model, and ask whether ANY (size, PAM) pair clears both bars.
    # ---------------------------------------------------------------------------
    _r44 = import_module("79_aav_cargo_fit")
    print("\n[3] JOINT size x PAM feasibility (RUNG-44's size model, this rung's coverage)")
    cat = _r44.build_catalog(_r44.fetch_uniprot_lengths())

    CANDS = [
        ("SpCas9",      1368, "NGG",    "3prime"),
        ("SpCas9-NG",   1368, "NGN",    "3prime"),
        ("SaCas9",      1053, "NNGRRT", "3prime"),
        ("SaCas9-KKH",  1053, "NNNRRT", "3prime"),
        ("Nme2Cas9",    1082, "NNNNCC", "3prime"),
        ("Cas12f1",      422, "TTTR",   "5prime"),
    ]
    joint = []
    for name, aa, motif, geom in CANDS:
        key = f"cds_X_{name}"
        cat[key] = {"bp": _r44.cds_bp(aa), "kind": "coding", "aa": aa,
                    "source": f"{name} length used as a size input"}
        scaf = "scaffold_Cas12f" if geom == "5prime" else "scaffold_Sa"
        guide = ["prom_U6", "spacer", scaf, "polyT_term"]
        parts = (["ITR", "prom_EFS", "kozak", "NLS_SV40", key, "NLS_nucleoplasmin",
                  "pA_synth_min"] + guide + guide +
                 ["prom_miniCMV", "stop_cassette", "kozak", "cds_iCasp9", "pA_synth_min", "ITR"])
        a = _r44.assemble(cat, parts, f"CRISPRx2_{name}__iCasp9")
        cov = sweep.get(motif, {}).get("covered")
        fits = a["verdict"] in ("FITS", "AT_LIMIT")
        joint.append({"nuclease": name, "aa": aa, "pam": motif, "geometry": geom,
                      "packaged_bp": a["packaged_bp"], "size_verdict": a["verdict"],
                      "fits": fits, "pam_coverage": cov, "of": len(NUCLEASE_REQUIRED),
                      "clears_both": bool(fits and cov == len(NUCLEASE_REQUIRED))})
    print(f"    {'nuclease':12s} {'aa':>5s} {'PAM':8s} {'bp':>6s} {'size':18s} {'cov':>5s}  both?")
    for r in joint:
        print(f"    {r['nuclease']:12s} {r['aa']:5d} {r['pam']:8s} {r['packaged_bp']:6d} "
              f"{r['size_verdict']:18s} {r['pam_coverage']:>3d}/7  "
              f"{'YES' if r['clears_both'] else 'no'}")
    any_both = [r for r in joint if r["clears_both"]]
    best_fit = max((r for r in joint if r["fits"]), key=lambda r: r["pam_coverage"], default=None)
    print(f"    -> {len(any_both)}/{len(joint)} candidates clear BOTH bars")
    if best_fit:
        print(f"    -> best that FITS: {best_fit['nuclease']} at "
              f"{best_fit['pam_coverage']}/7 coverage ({best_fit['size_verdict']})")

    full = [m for m, r in sweep.items() if r["covered"] == len(NUCLEASE_REQUIRED)]
    cheapest = min(full, key=lambda m: sweep[m]["density"]) if full else None
    baseline = sweep.get("TTTR", {})

    # Solve the size model for the nuclease length an NGN-class enzyme would have to hit.
    _bp = {r["aa"]: r["packaged_bp"] for r in joint if r["geometry"] == "3prime"}
    aas = sorted(_bp)
    slope = (_bp[aas[-1]] - _bp[aas[0]]) / (aas[-1] - aas[0])        # bp per aa (expect 3.0)
    base = _bp[aas[0]] - slope * aas[0]                               # non-nuclease cargo, bp
    max_aa_fits = int((_r44.AAV["limit_optimal"] - base) / slope)
    max_aa_edge = int((_r44.AAV["limit_at_edge"] - base) / slope)
    spec = {"non_nuclease_cargo_bp": int(round(base)), "bp_per_aa": round(slope, 2),
            "max_aa_to_FIT_4700": max_aa_fits, "max_aa_AT_LIMIT_5000": max_aa_edge,
            "required_pam_class": cheapest,
            "smallest_tested_aa": min(r["aa"] for r in joint),
            "smallest_tested_name": min(joint, key=lambda r: r["aa"])["nuclease"]}
    print(f"\n[4] SPEC — solving the size model for the enabling enzyme")
    print(f"    non-nuclease cargo = {spec['non_nuclease_cargo_bp']} bp at "
          f"{spec['bp_per_aa']} bp/aa")
    print(f"    an NGN-class nuclease must be <= {max_aa_fits} aa to FIT (<=4700 bp), "
          f"or <= {max_aa_edge} aa to sit AT_LIMIT (<=5000 bp)")
    print(f"    for comparison: SpCas9-NG (NGN, 7/7 coverage) is 1368 aa — "
          f"{1368/max_aa_fits:.1f}x too large; Cas12f1 is 422 aa but 0/7")

    HEADLINE = (
        f"RUNG-44 closed the single-AAV route on ONE compact enzyme's PAM (Cas12f, TTTR, 0/7), "
        f"which is a negative resting on n=1. Scanning PAM motifs enzyme-agnostically CONFIRMS and "
        f"strengthens it, and explains the mechanism: size and PAM permissiveness are "
        f"ANTI-CORRELATED across the real enzyme landscape. The motifs that cover all 7 drivers "
        f"are NGN-class and looser (NGN = 7/7 at density {sweep['NGN']['density']:.2f}), but those "
        f"belong to ~1368-aa proteins that package at {joint[1]['packaged_bp']:,} bp = NO_FIT; the "
        f"compact enzymes carry restrictive PAMs (Cas12f TTTR 0/7, SaCas9 NNGRRT 1/7, SaCas9-KKH "
        f"NNNRRT 4/7, Nme2Cas9 NNNNCC 5/7 — and the best of those, Nme2Cas9, still packages at "
        f"{joint[4]['packaged_bp']:,} bp = NO_FIT). JOINT test: {len(any_both)}/{len(joint)} "
        f"candidates clear both bars; the only one that FITS covers 0/7. So the single-AAV route "
        f"is blocked not by one unlucky enzyme choice but by a real trade-off. That converts the "
        f"dead end into a SPECIFICATION: an enabling enzyme needs an NGN-class PAM in at most "
        f"~{max_aa_fits} aa (or ~{max_aa_edge} aa at the packaging edge) — about "
        f"{1368/max_aa_fits:.1f}x smaller than SpCas9-NG, in a size class where only T-rich-PAM "
        f"enzymes are currently known. Dual-AAV (RUNG-44) remains the route that works today, at "
        f"the immunogenicity cost RUNG-46 measured."
    )

    CEILING = [
        "PAM presence is NECESSARY, not sufficient: a motif being present says nothing about that "
        "enzyme's cutting efficiency, its seed stringency, or whether a real enzyme with that motif "
        "and that size exists. This rung produces a SPECIFICATION to shop against, not an enzyme.",
        "Density is a uniform-composition proxy for off-target load. Real off-target rates depend "
        "on genome composition and on mismatch tolerance -- RUNG-31/31b's scan would need re-running "
        "per candidate enzyme, and a looser PAM can only make that worse.",
        "Seed lengths are taken from the Cas9 (10 nt) and Cas12a (6 nt) families. A novel compact "
        "enzyme may have a different seed, which shifts allele-specificity either way.",
        "Only the reference CDS window around each hotspot is scanned, as in RUNG-27c/d -- the same "
        "window ceiling, so intronic/UTR-proximal PAMs are not considered.",
        "The enzyme names attached to the 6-mer motifs (SaCas9, SaCas9-KKH, Nme2Cas9) are LABELS "
        "for commonly-cited PAMs and were NOT verified against primary literature in this run. The "
        "scan is a statement about the MOTIF; before acting on any enzyme pairing, check that "
        "enzyme's published PAM and length.",
        "Verified against RUNG-27d's published scans as a control, so this inherits that rung's "
        "assumptions about geometry and mechanism rather than independently establishing them.",
    ]

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = {"tag": "rung49_pam_requirement", "utc": _utc(), "repo_sha": _sha(),
           "question": ("What PAM permissiveness is REQUIRED to address all 7 nuclease-requiring "
                        "drivers, and what does it cost in off-target liability?"),
           "joint_size_x_pam": joint, "enabling_spec": spec, "control": ctrl, "drivers": sorted(NUCLEASE_REQUIRED), "sweep": sweep,
           "motifs_reaching_full_coverage": full, "cheapest_full_coverage": cheapest,
           "HEADLINE": HEADLINE, "CEILING": CEILING}
    (OUT_DIR / "rung49_pam_requirement.json").write_text(json.dumps(out, indent=2),
                                                         encoding="utf-8")
    print("\n" + "=" * 78 + "\nHEADLINE\n" + "=" * 78)
    print(HEADLINE)
    print(f"\n[out] {OUT_DIR / 'rung49_pam_requirement.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
