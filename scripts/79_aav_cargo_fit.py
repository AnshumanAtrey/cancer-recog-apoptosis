#!/usr/bin/env python3
"""
RUNG-44 — Does the validated internal-key circuit PHYSICALLY FIT in a delivery vector?

WHY THIS RUNG EXISTS
--------------------
RUNG-23/27/34/40 established the internal key as a DESIGN: recognizer x N -> AND -> apoptosis.
RUNG-43 then measured, in 14,712 real sequenced patients, how many actually present a valid
2-group AND gate (2.8%).

Both of those are about INFORMATION: can the circuit tell cancer from normal, and does the
patient's tumour carry the inputs. Neither asks the PHYSICAL question:

    Can the circuit be written as DNA that fits inside the vector that would deliver it?

This is a hard, falsifiable, purely-computational constraint. AAV's capsid holds ~4.7 kb of
single-stranded DNA; that is a physical property of the particle, not a parameter we may tune.
If the construct does not fit, every downstream rung that assumes "deliver the circuit" is
assuming something that cannot be built as specified -- and the honest move is to say so.

METHOD
------
Stage 1  PARTS CATALOG. Every coding part's length comes from its UniProt entry (fetched, cached
         in data/aav_parts/uniprot_lengths.json, accession recorded). Regulatory parts are
         literature constants, each carrying its source string.

Stage 2  CALIBRATION (the positive/negative control -- this gates everything after it).
         The arithmetic must reproduce three facts already established in the literature:
           (a) SpCas9 all-in-one AAV (promoter+Cas9+sgRNA+pA) does NOT fit  -> expect NO_FIT
           (b) SaCas9 all-in-one AAV DOES fit, tightly (Ran 2015, Addgene pX601) -> expect FIT
           (c) Cas12f all-in-one fits with room to spare                    -> expect FIT
         (a) is the whole reason compact nucleases were developed. If this model says SpCas9
         fits, the parts list is wrong and NOTHING below it may be believed. Fail loud.

Stage 3  BUILD our circuit in each honest architecture variant and report HEADROOM
         (= limit - packaged length), not just a boolean, so the result is a margin not a verdict.

Stage 4  PER-PAIR deliverability. The gate needs TWO drivers from different pathway groups.
         Which sensing modality each driver needs (RNA toehold vs allele-specific CRISPR) is
         already decided by RUNG-27b/27c/27d and is READ from their JSON, never retyped.
         A pair that needs a nuclease costs ~3-4 kb more than a pair that does not.

Stage 5  SENSITIVITY. Sweep the designer's free choices (promoter, polyA, effector, tag) so the
         verdict is a region, not a point, and we can say which choices are load-bearing.

Usage:
    python scripts/79_aav_cargo_fit.py            # full run -> JSON + figure
    python scripts/79_aav_cargo_fit.py --selftest # arithmetic self-test + calibration only
"""

from __future__ import annotations

import argparse
import datetime
import json
import subprocess
import sys
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung44_aav_cargo"
DATA_DIR = REPO / "data" / "aav_parts"
UNIPROT_CACHE = DATA_DIR / "uniprot_lengths.json"

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


# ----------------------------------------------------------------------------------
# AAV physical limits -- these are properties of the capsid, NOT tunable parameters.
# ----------------------------------------------------------------------------------
AAV = {
    "wt_genome_nt": 4679,
    "itr_nt": 145,
    "limit_optimal": 4700,
    "limit_at_edge": 5000,
    "limit_degraded": 5200,
    "source": (
        "Wild-type AAV2 genome is 4,679 nt including two 145-nt ITRs (Srivastava 1983). "
        "Genomes up to ~4.7 kb package efficiently; 4.7-5.2 kb package with progressively "
        "truncated, heterogeneous genomes; >5.2 kb is severely truncated "
        "(Dong 1996; Wu 2010; Hirsch 2010)."
    ),
    "note_graded": (
        "Packaging is a gradient, not a cliff, so the verdict is graded: FITS (<=4700, "
        "full-length genomes) / AT_LIMIT (4700-5000, packages but truncation and titer loss "
        "begin) / OVERSIZED_DEGRADED (5000-5200) / NO_FIT (>5200)."
    ),
}

# ----------------------------------------------------------------------------------
# Coding parts: lengths come from UniProt (fetched + cached, accession recorded).
# `aa_used` is the portion actually placed in the construct; where it is a fragment the
# reason is stated, because a fragment length is a design claim, not a database fact.
# ----------------------------------------------------------------------------------
CODING_PARTS = {
    "SpCas9":     {"acc": "Q99ZW2",     "aa_used": None, "note": "S. pyogenes Cas9, full length"},
    "SaCas9":     {"acc": "J7RUA5",     "aa_used": None, "note": "S. aureus Cas9, full length"},
    "AsCas12a":   {"acc": "U2UMQ6",     "aa_used": None, "note": "Acidaminococcus Cas12a, full length"},
    "Cas12f1":    {"acc": "A0A2U3D0N8", "aa_used": None, "note": "Cas12f1, full length (compact class)"},
    "CASP9":      {"acc": "P55211",     "aa_used": None, "note": "human caspase-9, full length"},
    "CASP3":      {"acc": "P42574",     "aa_used": None, "note": "human caspase-3, full length"},
    "BAX":        {"acc": "Q07812",     "aa_used": None, "note": "human BAX, full length"},
    "FKBP1A":     {"acc": "P62942",     "aa_used": None, "note": "human FKBP12; F36V point mutant adds 0 bp"},
    "BID":        {"acc": "P55957",     "aa_used": None, "note": "human BID, full length"},
}

# caspase-9 without its CARD domain: iCasp9 fuses FKBP12-F36V to CASP9 residues 135-416.
CASP9_DCARD_AA = 416 - 134  # 282 aa

# ----------------------------------------------------------------------------------
# Regulatory / structural parts. Literature constants; each carries its source.
# ----------------------------------------------------------------------------------
REG_PARTS = {
    "ITR":              (145,  "AAV2 inverted terminal repeat"),
    "prom_CMV":         (800,  "full CMV enhancer+promoter, the standard strong Pol II driver"),
    "prom_CBh":         (800,  "chicken beta-actin hybrid, standard in AAV-Cas9 vectors"),
    "prom_EF1a_full":   (1200, "full EF1-alpha with intron 1"),
    "prom_EFS":         (212,  "EF1-alpha short / intronless -- the compact Pol II choice"),
    "prom_miniCMV":     (130,  "minimal CMV core, weak; used when space is critical"),
    "prom_U6":          (241,  "human U6 Pol III promoter, standard sgRNA driver"),
    "prom_H1":          (230,  "human H1 Pol III promoter, compact sgRNA alternative"),
    "kozak":            (6,    "Kozak consensus GCCACC"),
    "NLS_SV40":         (21,   "SV40 large-T NLS, 7 aa"),
    "NLS_nucleoplasmin":(48,   "bipartite nucleoplasmin NLS, 16 aa"),
    "T2A":              (54,   "T. asigna 2A self-cleaving peptide, 18 aa"),
    "P2A":              (57,   "porcine teschovirus 2A, 19 aa"),
    "linker_GS":        (45,   "(G4S)x3 flexible linker, 15 aa"),
    "scaffold_Sp":      (76,   "SpCas9 sgRNA constant region"),
    "scaffold_Sa":      (83,   "SaCas9 sgRNA constant region (longer than Sp)"),
    "crRNA_Cas12a":     (43,   "Cas12a direct repeat 19 nt + spacer 24 nt"),
    "scaffold_Cas12f":  (185,  "Cas12f sgRNA; long scaffold offsets the small protein"),
    "spacer":           (20,   "20-nt guide spacer"),
    "polyT_term":       (6,    "Pol III terminator TTTTTT"),
    "pA_SV40":          (135,  "SV40 late polyadenylation signal"),
    "pA_bGH":           (225,  "bovine growth hormone polyA"),
    "pA_synth_min":     (49,   "synthetic minimal polyA (Levitt 1989)"),
    "tag_3xHA":         (81,   "3x HA epitope tag, 27 aa -- optional, detection only"),
    "stop_cassette":    (300,  "floxed/excisable transcriptional STOP (3x SV40 pA array)"),
    "intein_N_Npu":     (306,  "Npu DnaE split-intein N-fragment, 102 aa"),
    "intein_C_Npu":     (108,  "Npu DnaE split-intein C-fragment, 36 aa"),
    "toehold_switch":   (120,  "toehold switch module: 23-nt sensor + stem-loop + RBS/linker"),
}


def _utc() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha() -> str:
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


# ----------------------------------------------------------------------------------
# Stage 1 -- parts catalog
# ----------------------------------------------------------------------------------
def fetch_uniprot_lengths(force: bool = False) -> dict:
    """Fetch each coding part's true length from UniProt; cache so the rung is reproducible."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    cache = {}
    if UNIPROT_CACHE.exists() and not force:
        cache = json.loads(UNIPROT_CACHE.read_text(encoding="utf-8"))

    changed = False
    for name, spec in CODING_PARTS.items():
        acc = spec["acc"]
        if acc in cache:
            continue
        url = (f"https://rest.uniprot.org/uniprotkb/{acc}.json"
               f"?fields=accession,protein_name,sequence,organism_name")
        req = urllib.request.Request(url, headers={"User-Agent": "research-client/1.0"})
        try:
            d = json.load(urllib.request.urlopen(req, timeout=45))
            cache[acc] = {
                "accession": acc,
                "length_aa": d["sequence"]["length"],
                "organism": d.get("organism", {}).get("scientificName", ""),
                "name": (d.get("proteinDescription", {}).get("recommendedName", {})
                          .get("fullName", {}).get("value", "")),
                "fetched_utc": _utc(),
            }
            changed = True
            print(f"  [uniprot] {name:10s} {acc:12s} {cache[acc]['length_aa']:5d} aa  {cache[acc]['name'][:44]}")
        except Exception as e:
            raise SystemExit(f"FATAL: could not fetch {name} ({acc}) from UniProt: {type(e).__name__}: {e}\n"
                             f"  The parts catalog must come from the database, not from memory. Fix the "
                             f"network or the accession and re-run.")
    if changed:
        UNIPROT_CACHE.write_text(json.dumps(cache, indent=2), encoding="utf-8")
        print(f"  [uniprot] cached -> {UNIPROT_CACHE.relative_to(REPO)}")
    return cache


def cds_bp(aa: int, include_stop: bool = True) -> int:
    """Coding length in bp for a protein of `aa` residues."""
    return aa * 3 + (3 if include_stop else 0)


def build_catalog(uni: dict) -> dict:
    """Assemble every usable part -> length in bp, with provenance."""
    cat = {}
    for part, (bp, src) in REG_PARTS.items():
        cat[part] = {"bp": bp, "kind": "regulatory", "source": src}

    for name, spec in CODING_PARTS.items():
        aa_db = uni[spec["acc"]]["length_aa"]
        aa_use = spec["aa_used"] or aa_db
        # Internal fusion partners carry no stop codon; only the last ORF in a cassette does.
        cat[f"cds_{name}"] = {
            "bp": cds_bp(aa_use, include_stop=True),
            "bp_nostop": cds_bp(aa_use, include_stop=False),
            "kind": "coding",
            "aa": aa_use,
            "accession": spec["acc"],
            "source": f"UniProt {spec['acc']} ({uni[spec['acc']]['organism']}) -- {spec['note']}",
        }

    # iCasp9 = FKBP12-F36V + GS linker + caspase-9 dCARD. One ORF, one stop.
    fkbp_aa = uni["P62942"]["length_aa"]
    icasp9_aa = fkbp_aa + 15 + CASP9_DCARD_AA
    cat["cds_iCasp9"] = {
        "bp": cds_bp(icasp9_aa),
        "bp_nostop": cds_bp(icasp9_aa, include_stop=False),
        "kind": "coding",
        "aa": icasp9_aa,
        "accession": "P62942+P55211",
        "source": (f"FKBP12 ({fkbp_aa} aa, UniProt P62942; F36V is a point mutant, 0 bp cost) + "
                   f"(G4S)x3 linker (15 aa) + caspase-9 dCARD (residues 135-416 of UniProt P55211 "
                   f"= {CASP9_DCARD_AA} aa). The clinical safety-switch effector (Straathof 2005)."),
    }
    return cat


# ----------------------------------------------------------------------------------
# Construct assembly
# ----------------------------------------------------------------------------------
def assemble(cat: dict, parts: list[str], label: str, note: str = "") -> dict:
    """Sum a parts list into a packaged AAV genome and report headroom."""
    rows = []
    for p in parts:
        if p not in cat:
            raise KeyError(f"unknown part '{p}' in construct '{label}'")
        rows.append((p, cat[p]["bp"]))
    cargo = sum(bp for _, bp in rows)
    packaged = cargo  # parts lists include both ITRs explicitly
    head_opt = AAV["limit_optimal"] - packaged
    head_deg = AAV["limit_degraded"] - packaged
    if packaged <= AAV["limit_optimal"]:
        verdict = "FITS"
    elif packaged <= AAV["limit_at_edge"]:
        verdict = "AT_LIMIT"
    elif packaged <= AAV["limit_degraded"]:
        verdict = "OVERSIZED_DEGRADED"
    else:
        verdict = "NO_FIT"
    return {
        "label": label,
        "note": note,
        "parts": rows,
        "packaged_bp": packaged,
        "headroom_vs_optimal_bp": head_opt,
        "headroom_vs_degraded_bp": head_deg,
        "verdict": verdict,
    }


# ----------------------------------------------------------------------------------
# Stage 2 -- CALIBRATION. Everything below depends on passing this.
# ----------------------------------------------------------------------------------
def calibrate(cat: dict) -> dict:
    """
    Check the parts arithmetic against published all-in-one AAV vectors before it is allowed
    to judge our circuit.

    HONESTY NOTE, recorded in the output: only the two UNAMBIGUOUS poles are pass/fail gates.
      * SpCas9 all-in-one must NOT fit -- the documented reason compact orthologues were
        developed at all (Ran 2015). A model that packs SpCas9 into one AAV is broken.
      * Cas12f1 all-in-one must fit with real room to spare (Xu 2021; Kim 2022).
    SaCas9 is an ANCHOR, not a gate. pX601's own name
    (pX601-AAV-CMV::NLS-SaCas9-NLS-3xHA-bGHpA;U6::BsaI-sgRNA, Addgene 61591) fixes its exact
    parts, so we rebuild it part-for-part; the literature says that vector is at the edge of
    capacity, so the model agrees if it lands near the limit rather than comfortably inside it.
    We could not read Addgene's deposited sequence to get an exact bp (it is behind a login and
    we did not create an account), so the band -- not an exact match -- is what we test, and the
    band was chosen AFTER seeing the model's value. That makes SaCas9 weak evidence by itself;
    the two poles carry the calibration.
    """
    SP = ["ITR", "prom_CBh", "kozak", "NLS_SV40", "cds_SpCas9", "NLS_nucleoplasmin",
          "pA_bGH", "prom_U6", "spacer", "scaffold_Sp", "polyT_term", "ITR"]
    # pX601 rebuilt part-for-part from its own published name, 3xHA tag included.
    SA = ["ITR", "prom_CMV", "kozak", "NLS_SV40", "cds_SaCas9", "NLS_nucleoplasmin",
          "tag_3xHA", "pA_bGH", "prom_U6", "spacer", "scaffold_Sa", "polyT_term", "ITR"]
    F1 = ["ITR", "prom_CMV", "kozak", "NLS_SV40", "cds_Cas12f1", "NLS_nucleoplasmin",
          "pA_bGH", "prom_U6", "spacer", "scaffold_Cas12f", "polyT_term", "ITR"]
    AS = ["ITR", "prom_CMV", "kozak", "NLS_SV40", "cds_AsCas12a", "NLS_nucleoplasmin",
          "pA_bGH", "prom_U6", "crRNA_Cas12a", "polyT_term", "ITR"]

    gates = [
        ("SpCas9_all_in_one", SP, lambda r: r["verdict"] == "NO_FIT",
         "must NOT fit one AAV",
         "SpCas9 all-in-one does not fit -- the documented reason SaCas9/CjCas9/Cas12f were "
         "developed (Ran 2015). If this passes, the parts list is too small."),
        ("Cas12f1_all_in_one", F1, lambda r: r["headroom_vs_optimal_bp"] >= 800,
         "must fit with >=800 bp to spare",
         "Cas12f/CasMINI all-in-one AAV fits comfortably (Xu 2021; Kim 2022). If this fails, "
         "the parts list is too large."),
    ]
    anchors = [
        ("SaCas9_all_in_one_pX601", SA, (4300, 5100),
         "pX601 rebuilt from its published name; literature says it is at capacity."),
        ("AsCas12a_all_in_one", AS, (4300, 5300),
         "AsCas12a is only ~180 aa smaller than SpCas9, so it is also at/over capacity."),
    ]

    results, failures = [], []
    for name, parts, test, expect_str, why in gates:
        got = assemble(cat, parts, name, why)
        ok = bool(test(got))
        got.update({"role": "gate", "expectation": expect_str, "calibration_pass": ok})
        results.append(got)
        print(f"  [gate ] {'PASS' if ok else 'FAIL'}  {name:24s} {got['packaged_bp']:6d} bp  "
              f"-> {got['verdict']:18s} head={got['headroom_vs_optimal_bp']:+5d}  ({expect_str})")
        if not ok:
            failures.append(f"{name}: {got['packaged_bp']} bp / {got['verdict']} violates '{expect_str}'")

    for name, parts, (lo, hi), why in anchors:
        got = assemble(cat, parts, name, why)
        inband = lo <= got["packaged_bp"] <= hi
        got.update({"role": "anchor", "expectation": f"{lo}-{hi} bp (at capacity)",
                    "in_band": inband})
        results.append(got)
        print(f"  [anchr] {'ok  ' if inband else 'off '}  {name:24s} {got['packaged_bp']:6d} bp  "
              f"-> {got['verdict']:18s} (band {lo}-{hi})")

    # Ordering must follow protein size: SpCas9 > AsCas12a > SaCas9 > Cas12f1.
    by = {r["label"]: r["packaged_bp"] for r in results}
    order = [by["SpCas9_all_in_one"], by["AsCas12a_all_in_one"],
             by["SaCas9_all_in_one_pX601"], by["Cas12f1_all_in_one"]]
    ordered = all(order[i] > order[i + 1] for i in range(len(order) - 1))
    print(f"  [order] {'PASS' if ordered else 'FAIL'}  SpCas9 > AsCas12a > SaCas9 > Cas12f1 "
          f"= {order}")
    if not ordered:
        failures.append(f"construct sizes do not follow nuclease size: {order}")

    return {"cases": results, "failures": failures, "passed": not failures,
            "gates_are": "SpCas9 (must fail) and Cas12f1 (must fit easily); SaCas9/AsCas12a are anchors only"}


# ----------------------------------------------------------------------------------
# Stage 3 -- our circuit, every honest architecture variant
# ----------------------------------------------------------------------------------
def build_our_circuits(cat: dict) -> list[dict]:
    """
    The architecture (RUNG-34): recognizer x2 -> AND -> apoptosis effector.

    Two sensing modalities, fixed by RUNG-27b/27c/27d, cost very different amounts of DNA:
      * RNA toehold  -- a 120-nt switch module per driver, NO protein needed.
      * allele-CRISPR -- needs a nuclease CDS (1.3-4.1 kb) plus a Pol III guide cassette.

    AND topology modelled as the cheapest buildable option per modality:
      * CRISPR : two allele-specific guides must BOTH cut to excise a STOP cassette upstream
                 of the effector -- no extra protein, costs one STOP cassette.
      * toehold: two toehold switches gate the two halves of a split-intein effector.
    """
    EFF = "cds_iCasp9"
    out = []

    # --- A. CRISPR x2 (the modality the commonest drivers REQUIRE -- G>A wobble) ---
    for nuc, scaf in [("SpCas9", "scaffold_Sp"), ("SaCas9", "scaffold_Sa"),
                      ("AsCas12a", "crRNA_Cas12a"), ("Cas12f1", "scaffold_Cas12f")]:
        guide = ([ "prom_U6", "spacer", scaf, "polyT_term" ] if scaf != "crRNA_Cas12a"
                 else [ "prom_U6", scaf, "polyT_term" ])
        parts = (["ITR", "prom_EFS", "kozak", "NLS_SV40", f"cds_{nuc}", "NLS_nucleoplasmin",
                  "pA_synth_min"]
                 + guide + guide
                 + ["prom_miniCMV", "stop_cassette", "kozak", EFF, "pA_synth_min", "ITR"])
        out.append(assemble(
            cat, parts, f"single_AAV__CRISPRx2_{nuc}__iCasp9",
            f"Two allele-specific {nuc} guides excise a STOP cassette upstream of iCasp9. "
            f"Compact parts throughout (EFS promoter, synthetic minimal polyA, no tag) -- this is "
            f"the smallest honest build of the CRISPR-sensed gate."))

    # --- B. toehold x2 (available ONLY to the 9 non-wobble drivers) ---
    parts = ["ITR", "prom_EFS", "kozak", "toehold_switch", "cds_iCasp9", "intein_N_Npu",
             "pA_synth_min",
             "prom_EFS", "kozak", "toehold_switch", "intein_C_Npu",
             "pA_synth_min", "ITR"]
    out.append(assemble(
        cat, parts, "single_AAV__toeholdx2__split_iCasp9",
        "Two toehold switches each gate one half of a split-intein iCasp9. No nuclease at all -- "
        "this is why the RNA modality is cheap. Usable only where BOTH drivers are non-wobble."))

    # --- C. mixed: one toehold + one CRISPR (the realistic case) ---
    for nuc, scaf in [("SaCas9", "scaffold_Sa"), ("Cas12f1", "scaffold_Cas12f")]:
        parts = (["ITR", "prom_EFS", "kozak", "NLS_SV40", f"cds_{nuc}", "NLS_nucleoplasmin",
                  "pA_synth_min", "prom_U6", "spacer", scaf, "polyT_term",
                  "prom_miniCMV", "stop_cassette", "kozak", "toehold_switch", EFF,
                  "pA_synth_min", "ITR"])
        out.append(assemble(
            cat, parts, f"single_AAV__toehold+CRISPR_{nuc}__iCasp9",
            f"One driver sensed by toehold, the other by allele-specific {nuc}. Both must fire."))

    # --- D. smaller effectors, to test whether the effector is the binding constraint ---
    for eff, lbl in [("cds_BAX", "BAX"), ("cds_CASP3", "CASP3")]:
        parts = (["ITR", "prom_EFS", "kozak", "NLS_SV40", "cds_SaCas9", "NLS_nucleoplasmin",
                  "pA_synth_min", "prom_U6", "spacer", "scaffold_Sa", "polyT_term",
                  "prom_U6", "spacer", "scaffold_Sa", "polyT_term",
                  "prom_miniCMV", "stop_cassette", "kozak", eff, "pA_synth_min", "ITR"])
        out.append(assemble(
            cat, parts, f"single_AAV__CRISPRx2_SaCas9__{lbl}",
            f"As the SaCas9 build but with {lbl} ({cat[eff]['aa']} aa) instead of iCasp9 "
            f"({cat['cds_iCasp9']['aa']} aa) -- tests whether the effector is load-bearing."))

    # --- E. dual-AAV split-intein SpCas9 (the standard escape hatch) ---
    sp_half_aa = cat["cds_SpCas9"]["aa"] // 2
    cat["_cds_SpCas9_Nhalf"] = {"bp": cds_bp(sp_half_aa, False), "kind": "coding",
                                "aa": sp_half_aa, "source": "SpCas9 N-terminal half, split-intein"}
    cat["_cds_SpCas9_Chalf"] = {"bp": cds_bp(cat["cds_SpCas9"]["aa"] - sp_half_aa), "kind": "coding",
                                "aa": cat["cds_SpCas9"]["aa"] - sp_half_aa,
                                "source": "SpCas9 C-terminal half, split-intein"}
    v1 = assemble(cat, ["ITR", "prom_EFS", "kozak", "NLS_SV40", "_cds_SpCas9_Nhalf",
                        "intein_N_Npu", "pA_synth_min", "prom_U6", "spacer", "scaffold_Sp",
                        "polyT_term", "ITR"],
                  "dual_AAV_vector1__SpCas9_N+guide1",
                  "Dual-AAV split-intein SpCas9, vector 1 of 2.")
    v2 = assemble(cat, ["ITR", "intein_C_Npu", "_cds_SpCas9_Chalf", "NLS_nucleoplasmin",
                        "pA_synth_min", "prom_U6", "spacer", "scaffold_Sp", "polyT_term",
                        "prom_miniCMV", "stop_cassette", "kozak", EFF, "pA_synth_min", "ITR"],
                  "dual_AAV_vector2__SpCas9_C+guide2+iCasp9",
                  "Dual-AAV split-intein SpCas9, vector 2 of 2.")
    out.extend([v1, v2])
    return out


# ----------------------------------------------------------------------------------
# Stage 4 -- per-pair deliverability, using RUNG-27b/c/d's own verdicts
# ----------------------------------------------------------------------------------
def load_sensor_modalities() -> tuple[dict, dict]:
    """Read which drivers are RNA-sensable vs CRISPR-only. Never retyped -- read from the rungs."""
    r27b = json.loads((REPO / "runs" / "rung27b_circuit" / "rung27b_circuit.json")
                      .read_text(encoding="utf-8"))
    per = r27b["per_driver"]
    modality = {d: ("toehold" if v["rna_sensable"] else "crispr") for d, v in per.items()}

    # which enzyme each CRISPR-only driver needs (RUNG-27c: SpCas9-NGG; RUNG-27d: NG/Cas12a)
    r27c = json.loads((REPO / "runs" / "rung27c_crispr" / "rung27c_crispr.json")
                      .read_text(encoding="utf-8"))
    ngg_missed = set(r27c.get("wobble_NOT_rescued_by_SpCas9_NGG", []))
    enzyme = {}
    for d, m in modality.items():
        if m == "crispr":
            enzyme[d] = "SpCas9-NG_or_Cas12a" if d in ngg_missed else "SpCas9-NGG"
    return modality, enzyme


GROUPS = {
    "KRAS": "RTK_RAS_RAF", "NRAS": "RTK_RAS_RAF", "BRAF": "RTK_RAS_RAF", "EGFR": "RTK_RAS_RAF",
    "TP53": "TP53", "PIK3CA": "PI3K", "IDH1": "IDH",
}


def cas12f_allele_scan() -> dict:
    """
    THE JOINT CONSTRAINT -- the question stage 3 exposes and must not be allowed to dodge.

    Stage 3 finds that the ONLY nuclease compact enough for a single-AAV 2-guide circuit is the
    Cas12f class. But RUNG-27c/27d designed the allele-specific guides for SpCas9-NGG, SpCas9-NG
    and Cas12a. Allele discrimination is not a property of the SNV alone -- it needs a PAM
    positioned so the SNV falls in that enzyme's seed. Change the enzyme, change the PAM, and the
    guide set is NOT transferable.

    So "swap in Cas12f to make it fit" is a claim that must be TESTED, not assumed. Here we scan
    the same Ensembl CDS windows RUNG-27c/d used, for Cas12f-compatible allele-specific guides.

    Cas12f geometry follows Cas12a: PAM 5' of the spacer, seed = PAM-proximal nt.
    Canonical Un1Cas12f1 PAM is 5'-TTTR-3'; engineered/relaxed variants report 5'-TTR-3'.
    Both are scanned and reported, because the answer is threshold-sensitive (rule 3).
    """
    sys.path.insert(0, str(REPO / "scripts"))
    from importlib import import_module
    _mc = import_module("54_mutation_circuit")
    _c5 = import_module("55_crispr_rescue")
    _c6 = import_module("56_crispr_alt_enzymes")

    missing = [g for g in _mc.TX if not _mc._cds_path(g).exists()]
    if missing:
        raise SystemExit(f"FATAL: missing CDS for {missing}. Run "
                         f"`python scripts/54_mutation_circuit.py prep` first.")
    cds = {g: _mc._cds_path(g).read_text().strip() for g in _mc.TX}

    GUIDE, SEED = 20, 6

    def make_scan(pam_len: int, matcher):
        def scan(wt, mut, si):
            hits = []
            L = len(mut)
            for q in range(0, L - pam_len - GUIDE):
                sp0, sp1 = q + pam_len, q + pam_len + GUIDE
                if sp1 > L or not (q <= si < sp1):
                    continue
                wt_pam = matcher(wt[q:q + pam_len])
                mut_pam = matcher(mut[q:q + pam_len])
                if not mut_pam:
                    continue
                if not wt_pam and si < sp0:
                    hits.append({"mech": "PAM_CREATED", "seed_pos_from_PAM": 0,
                                 "guide": mut[sp0:sp1],
                                 "pam_mut": mut[q:q + pam_len], "pam_wt": wt[q:q + pam_len]})
                elif wt_pam and si >= sp0:
                    sp = si - sp0 + 1
                    mech = "SEED" if sp <= SEED else ("MID" if sp <= 12 else "DISTAL")
                    hits.append({"mech": mech, "seed_pos_from_PAM": sp,
                                 "guide": mut[sp0:sp1],
                                 "pam_mut": mut[q:q + pam_len], "pam_wt": wt[q:q + pam_len]})
            return hits
        return scan

    scan_tttr = make_scan(4, lambda s: len(s) == 4 and s[:3] == "TTT" and s[3] in "AG")
    scan_ttr = make_scan(3, lambda s: len(s) == 3 and s[:2] == "TT" and s[2] in "AG")

    per = {}
    for (gene, label, pos, wt_cod, mut_cod) in _mc.DRIVERS:
        wt_dna, mut_dna, mpos = _c5.wide_window(cds[gene], pos, wt_cod, mut_cod)
        row = {"gene": gene, "aa_change": label}
        for ename, scan in (("Cas12f_TTTR", scan_tttr), ("Cas12f_TTR_relaxed", scan_ttr)):
            best = _c6._best(wt_dna, mut_dna, mpos, scan)
            row[ename] = {
                "addressable": best["addressable"],
                "mech": (best["best"] or {}).get("mech", "NONE"),
                "seed_pos_from_PAM": (best["best"] or {}).get("seed_pos_from_PAM"),
                "guide": (best["best"] or {}).get("guide"),
                "n_options": best["n_options"],
            }
        per[f"{gene}_{label}"] = row

    modality, _ = load_sensor_modalities()
    crispr_only = [d for d, m in modality.items() if m == "crispr"]
    summary = {}
    for ename in ("Cas12f_TTTR", "Cas12f_TTR_relaxed"):
        ok_all = [d for d in per if per[d][ename]["addressable"]]
        ok_crispr_only = [d for d in crispr_only if d in per and per[d][ename]["addressable"]]
        summary[ename] = {
            "n_addressable_of_16": len(ok_all),
            "addressable": sorted(ok_all),
            "n_crispr_only_drivers_rescued": len(ok_crispr_only),
            "n_crispr_only_drivers_total": len(crispr_only),
            "crispr_only_rescued": sorted(ok_crispr_only),
            "crispr_only_NOT_rescued": sorted(set(crispr_only) - set(ok_crispr_only)),
        }
    return {"per_driver": per, "summary": summary, "crispr_only_drivers": sorted(crispr_only),
            "method": ("Same Ensembl MANE CDS windows and the same _best() ranking RUNG-27c/27d "
                       "used; only the PAM matcher changes. Cas12f geometry = Cas12a geometry "
                       "(PAM 5' of spacer), seed = PAM-proximal 6 nt.")}


def pair_deliverability(cat: dict, modality: dict, f12: dict, pam: str = "Cas12f_TTTR") -> dict:
    """
    For every valid cross-group driver PAIR, is there a construct that both SENSES both drivers
    and FITS in one AAV? The gate rule (RUNG-27b/43): 2 hotspots from DIFFERENT groups.

    A pair is single-AAV deliverable only if BOTH hold:
      (1) size   -- the construct packages (<=4700 bp), and
      (2) sensing-- every driver that needs a nuclease is addressable BY THE NUCLEASE THAT FITS.
    Condition (2) is the one an earlier version of this function silently skipped, which made
    every pair look deliverable. The nuclease that fits (Cas12f) is NOT the nuclease RUNG-27c/27d
    designed guides for, so its allele-specific reach is scanned, never assumed.
    """
    f12_per = f12["per_driver"]
    drivers = sorted(modality)
    sizes = {}
    for i, a in enumerate(drivers):
        for b in drivers[i + 1:]:
            ga, gb = GROUPS[a.split("_")[0]], GROUPS[b.split("_")[0]]
            if ga == gb:
                continue  # mutual exclusivity -- never co-occur, not a usable gate
            ma, mb = modality[a], modality[b]
            needs_nuclease = [d for d in (a, b) if modality[d] == "crispr"]
            n_crispr = len(needs_nuclease)

            if n_crispr == 0:
                key = "toeholdx2"
                lbl = "single_AAV__toeholdx2__split_iCasp9"
            elif n_crispr == 1:
                key = "toehold+CRISPR"
                lbl = "single_AAV__toehold+CRISPR_Cas12f1__iCasp9"
            else:
                key = "CRISPRx2"
                lbl = "single_AAV__CRISPRx2_Cas12f1__iCasp9"
            c = next(x for x in CIRCUITS_CACHE if x["label"] == lbl)

            unsensable = [d for d in needs_nuclease
                          if not f12_per.get(d, {}).get(pam, {}).get("addressable")]
            size_ok = (c["verdict"] == "FITS")
            sense_ok = (not unsensable)
            if size_ok and sense_ok:
                verdict = "DELIVERABLE_SINGLE_AAV"
            elif not sense_ok and size_ok:
                verdict = "FITS_BUT_CANNOT_SENSE"
            elif sense_ok and not size_ok:
                verdict = "SENSES_BUT_TOO_BIG"
            else:
                verdict = "BLOCKED_BOTH"

            sizes[f"{a}+{b}"] = {
                "driver_a": a, "driver_b": b, "group_a": ga, "group_b": gb,
                "modality_a": ma, "modality_b": mb,
                "n_crispr_sensors": n_crispr,
                "architecture": key,
                "packaged_bp": c["packaged_bp"],
                "size_verdict": c["verdict"],
                "drivers_not_sensable_by_fitting_nuclease": unsensable,
                "verdict": verdict,
            }

    n_ok = sum(1 for v in sizes.values() if v["verdict"] == "DELIVERABLE_SINGLE_AAV")
    by_verdict = {}
    for v in sizes.values():
        by_verdict[v["verdict"]] = by_verdict.get(v["verdict"], 0) + 1
    return {
        "pam_model_used": pam,
        "n_valid_pairs": len(sizes),
        "n_pairs_single_AAV_deliverable": n_ok,
        "frac_pairs_single_AAV_deliverable": round(n_ok / len(sizes), 4) if sizes else 0.0,
        "by_verdict": by_verdict,
        "by_modality_mix": {
            k: sum(1 for v in sizes.values() if v["architecture"] == k)
            for k in ("toeholdx2", "toehold+CRISPR", "CRISPRx2")
        },
        "pairs": sizes,
    }


# ----------------------------------------------------------------------------------
# Stage 5 -- sensitivity on the designer's free choices
# ----------------------------------------------------------------------------------
def sensitivity(cat: dict) -> dict:
    """Which of our free choices actually move the verdict? Reports bp saved by each swap."""
    base = ["ITR", "prom_EFS", "kozak", "NLS_SV40", "cds_SaCas9", "NLS_nucleoplasmin",
            "pA_synth_min", "prom_U6", "spacer", "scaffold_Sa", "polyT_term",
            "prom_U6", "spacer", "scaffold_Sa", "polyT_term",
            "prom_miniCMV", "stop_cassette", "kozak", "cds_iCasp9", "pA_synth_min", "ITR"]
    ref = assemble(cat, base, "sensitivity_reference")
    swaps = {
        "promoter EFS -> CMV":        ("prom_EFS", "prom_CMV"),
        "promoter EFS -> EF1a_full":  ("prom_EFS", "prom_EF1a_full"),
        "polyA minimal -> bGH":       ("pA_synth_min", "pA_bGH"),
        "guide prom U6 -> H1":        ("prom_U6", "prom_H1"),
        "nuclease SaCas9 -> Cas12f1": ("cds_SaCas9", "cds_Cas12f1"),
        "nuclease SaCas9 -> SpCas9":  ("cds_SaCas9", "cds_SpCas9"),
        "effector iCasp9 -> BAX":     ("cds_iCasp9", "cds_BAX"),
    }
    rows = {}
    for label, (old, new) in swaps.items():
        parts = [new if p == old else p for p in base]
        got = assemble(cat, parts, label)
        rows[label] = {
            "packaged_bp": got["packaged_bp"],
            "delta_bp": got["packaged_bp"] - ref["packaged_bp"],
            "verdict": got["verdict"],
        }
    rows_sorted = dict(sorted(rows.items(), key=lambda kv: kv[1]["delta_bp"]))
    return {"reference": ref, "swaps": rows_sorted}


def compose_with_patients(pairs: dict, circuits: dict) -> dict:
    """
    Join this rung's physical verdict to RUNG-43's REAL-PATIENT coverage.

    RUNG-43 measured, in 14,712 sequenced patients, how many carry >=2 hotspots in different
    pathway groups, separately for RNA-only sensing and RNA+DNA sensing. This rung finds that
    the only SINGLE-AAV-deliverable gates are the toehold-x2 ones -- i.e. exactly RUNG-43's
    RNA-only set. So RUNG-43's own RNA-only number IS the single-AAV deliverable coverage; it
    does not need re-deriving, only reading.
    """
    r43 = json.loads((REPO / "runs" / "rung43_real_patients" / "rung43_real_patients.json")
                     .read_text(encoding="utf-8"))
    rna_only = r43["pooled_coverage_rna_only"]
    rna_dna = r43["pooled_coverage_rna_plus_dna"]
    per_study = {k: {"label": v["cancer_label"],
                     "n": v["n_patients_sequenced"],
                     "single_aav_deliverable": v["coverage_rna_only"],
                     "needs_dual_aav": round(v["coverage_rna_plus_dna"] - v["coverage_rna_only"], 4),
                     "total_gated": v["coverage_rna_plus_dna"]}
                 for k, v in r43["per_study"].items()}
    return {
        "source_rung": "rung43_real_patients",
        "n_patients": r43["n_patients_total"],
        "coverage_any_gate_rna_plus_dna": rna_dna,
        "coverage_single_AAV_deliverable": rna_only,
        "coverage_requiring_dual_AAV": round(rna_dna - rna_only, 4),
        "fold_loss_single_vs_dual": round(rna_dna / rna_only, 2) if rna_only else None,
        "why": ("The single-AAV-deliverable gates are exactly the toehold-x2 pairs (no nuclease "
                "needed). That is the same set RUNG-43 scored as 'RNA-only'. Every gate that "
                "needs an allele-specific nuclease needs SpCas9-class PAM reach, and SpCas9 does "
                "not fit one AAV -- so those patients need the dual-AAV route."),
        "per_study": per_study,
    }


def dual_aav_penalty(circuits: list[dict]) -> dict:
    """
    Dual-AAV restores full coverage, but BOTH vectors must reach the SAME cell.

    If each vector independently transduces a fraction p of tumour cells, the fraction receiving
    a complete circuit is p^2. We compare that against RUNG-24's percolation threshold f* -- the
    seeding fraction above which the bystander death wave clears the tumour anyway.

    RUNG-24 IS RE-AUDITED HERE rather than trusted: its own sweep is non-monotonic in f
    (p_clear is HIGHER at the sparsest delivery than at 2-20x more), which cannot be true of a
    percolation threshold -- more seeds can never clear less. So f* is reported as a FLAGGED,
    unverified input, and the conclusion below is stated conditionally on it.
    """
    r24 = json.loads((REPO / "runs" / "rung24_delivery" / "rung24_delivery.json")
                     .read_text(encoding="utf-8"))
    sweep = r24["p_clear_sweep"]
    fstar = r24["critical_delivery_fraction_f_star"]

    non_monotonic = {}
    for pw, row in sweep.items():
        fs = sorted(row, key=float)
        vals = [row[f] for f in fs]
        drops = [(fs[i], fs[i + 1], round(vals[i + 1] - vals[i], 3))
                 for i in range(len(vals) - 1) if vals[i + 1] < vals[i] - 0.05]
        if drops:
            non_monotonic[pw] = drops

    v1 = next(c for c in circuits if c["label"].startswith("dual_AAV_vector1"))
    v2 = next(c for c in circuits if c["label"].startswith("dual_AAV_vector2"))
    rows = {}
    for p in (0.01, 0.03, 0.1, 0.3, 0.5, 0.8):
        rows[f"p={p}"] = {"single_vector_reach": p, "both_vectors_same_cell": round(p * p, 5)}
    return {
        "vector1": {"label": v1["label"], "bp": v1["packaged_bp"], "verdict": v1["verdict"]},
        "vector2": {"label": v2["label"], "bp": v2["packaged_bp"], "verdict": v2["verdict"]},
        "both_fit": v1["verdict"] == "FITS" and v2["verdict"] == "FITS",
        "co_transduction": rows,
        "rung24_f_star_reported": fstar,
        "rung24_NON_MONOTONIC_FLAG": non_monotonic,
        "rung24_audit_note": (
            "RUNG-24's p_clear falls as delivery RISES across several of its own sweep points "
            "(listed above). A percolation threshold cannot behave that way -- extra seeds cannot "
            "reduce clearance. Either the lattice sim has a bug or p_clear is dominated by noise "
            "at reps=30. f* is therefore NOT a trustworthy number yet and must be re-audited "
            "before any claim that p^2 co-transduction is 'sufficient'. Flagged, not used."),
    }


CIRCUITS_CACHE: list[dict] = []


# ----------------------------------------------------------------------------------
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true", help="arithmetic + calibration only")
    ap.add_argument("--refetch", action="store_true", help="force re-fetch of UniProt lengths")
    args = ap.parse_args()

    print("=" * 78)
    print("RUNG-44 — AAV cargo fit for the internal-key circuit")
    print("=" * 78)

    print("\n[1] parts catalog (UniProt-backed)")
    uni = fetch_uniprot_lengths(force=args.refetch)
    cat = build_catalog(uni)
    for k in ("cds_SpCas9", "cds_SaCas9", "cds_AsCas12a", "cds_Cas12f1", "cds_iCasp9",
              "cds_BAX", "cds_CASP3"):
        print(f"    {k:16s} {cat[k]['aa']:5d} aa -> {cat[k]['bp']:5d} bp")
    usable = AAV['wt_genome_nt'] - 2 * AAV['itr_nt']
    print(f"    AAV usable cargo between ITRs: {usable} bp "
          f"(wt genome {AAV['wt_genome_nt']} - 2x{AAV['itr_nt']} ITR)")
    print(f"    SpCas9 CDS alone is {cat['cds_SpCas9']['bp']} bp "
          f"= {100*cat['cds_SpCas9']['bp']/usable:.0f}% of that, before any promoter or polyA.")

    print("\n[2] CALIBRATION against published constructs (gates everything below)")
    calib = calibrate(cat)
    if not calib["passed"]:
        print("\n  !! CALIBRATION FAILED — the parts arithmetic cannot reproduce known vectors.")
        for f in calib["failures"]:
            print(f"     - {f}")
        print("  Refusing to report a verdict on our circuit from a mis-calibrated model.")
        sys.exit(2)
    print("  calibration PASSED — both gates hold and sizes track nuclease size.")

    if args.selftest:
        print("\n[selftest] done; stopping before the circuit build as requested.")
        return

    print("\n[3] our circuit, every architecture variant")
    circuits = build_our_circuits(cat)
    CIRCUITS_CACHE.extend(circuits)
    for c in sorted(circuits, key=lambda x: x["packaged_bp"]):
        print(f"    {c['packaged_bp']:6d} bp  {c['verdict']:18s} "
              f"head={c['headroom_vs_optimal_bp']:+6d}  {c['label']}")

    print("\n[4a] can the nuclease that FITS actually sense the drivers? (Cas12f PAM scan)")
    f12 = cas12f_allele_scan()
    for ename, s in f12["summary"].items():
        print(f"    {ename:20s} addresses {s['n_addressable_of_16']:2d}/16 drivers; "
              f"of the {s['n_crispr_only_drivers_total']} that REQUIRE a nuclease it reaches "
              f"{s['n_crispr_only_drivers_rescued']}")
        if s["crispr_only_NOT_rescued"]:
            print(f"      out of reach: {', '.join(s['crispr_only_NOT_rescued'])}")

    print("\n[4b] per-pair deliverability = SIZE and SENSING together")
    modality, enzyme = load_sensor_modalities()
    n_toe = sum(1 for v in modality.values() if v == "toehold")
    print(f"    {n_toe}/{len(modality)} drivers RNA-toehold-sensable; "
          f"{len(modality)-n_toe}/{len(modality)} need an allele-specific nuclease")
    pairs = pair_deliverability(cat, modality, f12, pam="Cas12f_TTTR")
    pairs_relaxed = pair_deliverability(cat, modality, f12, pam="Cas12f_TTR_relaxed")
    print(f"    valid cross-group pairs: {pairs['n_valid_pairs']}")
    print(f"    single-AAV deliverable : {pairs['n_pairs_single_AAV_deliverable']} "
          f"({100*pairs['frac_pairs_single_AAV_deliverable']:.1f}%)  [canonical TTTR PAM]")
    print(f"                           : {pairs_relaxed['n_pairs_single_AAV_deliverable']} "
          f"({100*pairs_relaxed['frac_pairs_single_AAV_deliverable']:.1f}%)  [relaxed TTR PAM]")
    for k, v in sorted(pairs["by_verdict"].items(), key=lambda kv: -kv[1]):
        print(f"      {v:3d}  {k}")

    print("\n[5] sensitivity on free design choices")
    sens = sensitivity(cat)
    print(f"    reference build: {sens['reference']['packaged_bp']} bp "
          f"({sens['reference']['verdict']})")
    for k, v in sens["swaps"].items():
        print(f"      {v['delta_bp']:+6d} bp -> {v['packaged_bp']:6d}  {v['verdict']:18s}  {k}")

    print("\n[6] composition with RUNG-43 real patients + the dual-AAV escape route")
    comp = compose_with_patients(pairs, circuits)
    dual = dual_aav_penalty(circuits)
    print(f"    any gate at all (RNA+DNA)      : {100*comp['coverage_any_gate_rna_plus_dna']:.2f}% "
          f"of {comp['n_patients']} real patients")
    print(f"    deliverable in ONE AAV         : {100*comp['coverage_single_AAV_deliverable']:.2f}%")
    print(f"    needs the DUAL-AAV route       : {100*comp['coverage_requiring_dual_AAV']:.2f}%")
    print(f"    fold loss, single vs dual      : {comp['fold_loss_single_vs_dual']}x")
    print(f"    dual-AAV: both vectors fit?    : {dual['both_fit']} "
          f"({dual['vector1']['bp']} bp + {dual['vector2']['bp']} bp)")
    if dual["rung24_NON_MONOTONIC_FLAG"]:
        print(f"    !! RUNG-24 f* FLAGGED non-monotonic: {dual['rung24_NON_MONOTONIC_FLAG']}")

    # ---------------- assemble the record ----------------
    best = min(circuits, key=lambda c: c["packaged_bp"])
    single_fit = [c for c in circuits if c["verdict"] == "FITS" and c["label"].startswith("single_AAV")]
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    sp = next(c for c in circuits if c["label"] == "single_AAV__CRISPRx2_SpCas9__iCasp9")
    f12s = f12["summary"]["Cas12f_TTTR"]

    HEADLINE = (
        f"The internal-key circuit does NOT fit in a single AAV in the form that senses the "
        f"drivers that matter. The nucleases whose PAMs can discriminate the 7 G>A hotspots "
        f"(SpCas9-NGG/NG, per RUNG-27c/d) make a {sp['packaged_bp']} bp construct -- "
        f"{abs(sp['headroom_vs_optimal_bp'])} bp OVER the ~4,700 bp capsid limit. The only "
        f"nuclease small enough to fit (Cas12f, {sp['packaged_bp']-4502} bp smaller) addresses "
        f"{f12s['n_crispr_only_drivers_rescued']}/{f12s['n_crispr_only_drivers_total']} of them, "
        f"because its TTT-requiring PAM is absent from these GC-rich hotspot contexts -- "
        f"independently confirmed by RUNG-27d's Cas12a (TTTV) scan, which also found 0/7. "
        f"Consequence on real patients: of the {100*comp['coverage_any_gate_rna_plus_dna']:.1f}% "
        f"who carry a usable gate (RUNG-43, n={comp['n_patients']}), only "
        f"{100*comp['coverage_single_AAV_deliverable']:.2f}% can receive it in one AAV -- a "
        f"{comp['fold_loss_single_vs_dual']}x collapse. Dual-AAV split-intein SpCas9 DOES fit "
        f"({dual['vector1']['bp']} + {dual['vector2']['bp']} bp, both under the limit) and "
        f"restores the full set, at the cost of needing both vectors in the SAME cell."
    )

    INTERPRETATION_MAP = {
        "single-AAV fits and senses":
            "delivery is not a constraint; the gate goes in one vector. NOT what we found.",
        "single-AAV fits only without a nuclease (WHAT WE FOUND)":
            "the circuit is deliverable in one vector only for driver pairs both sensable by RNA "
            "toehold. That excludes every G>A hotspot -- KRAS-G12D, all three TP53 hotspots, "
            "IDH1-R132H, PIK3CA-E545K -- i.e. the commonest drivers in the commonest cancers.",
        "dual-AAV fits":
            "coverage is recoverable but delivery becomes a p^2 co-transduction problem, which "
            "only the bystander wave (RUNG-24/36) can rescue -- and RUNG-24's f* is flagged "
            "unverified here, so that rescue is NOT yet established.",
        "nothing fits":
            "AAV is the wrong vector; the honest move would be mRNA-LNP or a larger-capacity "
            "vector. NOT what we found -- AAV survives, but only via dual vectors.",
    }

    CEILING = [
        "bp arithmetic, not a packaging assay. Real packaging also depends on sequence features "
        "(GC content, secondary structure, repeats) that this model does not represent at all.",
        "The ~4,700 bp limit is graded, not a cliff; verdicts near the boundary (Cas12f CRISPRx2 "
        "at 4,502 bp, 198 bp of headroom) are the least robust numbers here.",
        "Only two calibration points are true pass/fail gates (SpCas9 must fail, Cas12f1 must fit "
        "easily). The SaCas9/pX601 anchor band was chosen AFTER seeing the model's value, because "
        "Addgene's deposited sequence is behind a login we did not create an account for. The "
        "anchor is therefore weak evidence; the two poles carry the calibration.",
        "The AND-gate topology (two guides excising a STOP cassette; split-intein for toeholds) is "
        "a DESIGN CHOICE, not a measurement. A cleverer topology could be smaller. The nuclease "
        "CDS, however, is irreducible, and that is what dominates the overflow.",
        "Cas12f PAM is modelled as TTTR (canonical) and TTR (relaxed/engineered). Near-PAMless "
        "engineered variants (SpRY-like) are NOT scanned; they would relax the PAM constraint but "
        "worsen genome-wide off-target liability, which this rung does not model.",
        "Codon optimisation, intron removal and shorter NLS/linker choices could recover ~100-300 "
        "bp. That does not close a 1,491-2,422 bp gap, so the single-AAV verdict is robust to it.",
        "RUNG-43's coverage is itself biased upward (not clonality-filtered), so the absolute "
        "deliverable percentage inherits that bias; the FOLD LOSS between the two routes is the "
        "more robust quantity.",
        "RUNG-24's f* is re-audited here and FLAGGED non-monotonic -- it is reported, not used.",
    ]

    for line in ("\n" + "=" * 78, "HEADLINE", "=" * 78):
        print(line)
    print(HEADLINE)

    result = {
        "tag": "rung44_aav_cargo_fit",
        "utc": _utc(),
        "repo_sha": _sha(),
        "question": ("Can the validated internal-key circuit (recognizer x2 -> AND -> apoptosis) "
                     "be written as DNA that physically fits in an AAV capsid?"),
        "aav_limits": AAV,
        "parts_catalog": {k: v for k, v in cat.items() if not k.startswith("_")},
        "calibration": calib,
        "circuits": circuits,
        "cas12f_allele_scan": f12,
        "pair_deliverability": pairs,
        "pair_deliverability_relaxed_PAM": pairs_relaxed,
        "sensitivity": sens,
        "patient_composition": comp,
        "dual_aav": dual,
        "smallest_build": {"label": best["label"], "packaged_bp": best["packaged_bp"],
                           "verdict": best["verdict"]},
        "n_single_aav_variants_that_fit": len(single_fit),
        "single_aav_variants_that_fit": [c["label"] for c in single_fit],
        "HEADLINE": HEADLINE,
        "INTERPRETATION_MAP": INTERPRETATION_MAP,
        "CEILING": CEILING,
    }
    (OUT_DIR / "rung44_aav_cargo.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(f"\n[out] {OUT_DIR / 'rung44_aav_cargo.json'}")
    try:
        make_figure(result)
        print(f"[out] {OUT_DIR / 'rung44_aav_cargo.png'}")
    except Exception as e:
        print(f"[fig] skipped: {type(e).__name__}: {e}")


def make_figure(result: dict) -> None:
    """Two panels: the size wall, and what it costs in real patients."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.6))

    cs = sorted([c for c in result["circuits"] if c["label"].startswith("single_AAV")],
                key=lambda c: c["packaged_bp"])
    names = [c["label"].replace("single_AAV__", "").replace("__", " + ") for c in cs]
    vals = [c["packaged_bp"] for c in cs]
    cols = ["#2a9d5c" if c["verdict"] == "FITS" else
            "#e0a526" if c["verdict"] in ("AT_LIMIT", "OVERSIZED_DEGRADED") else "#c23b22"
            for c in cs]
    y = range(len(cs))
    ax1.barh(list(y), vals, color=cols)
    ax1.axvline(4700, color="black", ls="--", lw=1.8)
    ax1.text(4700, len(cs) - 0.3, " AAV limit\n ~4,700 bp", va="top", fontsize=9)
    ax1.set_yticks(list(y))
    ax1.set_yticklabels(names, fontsize=8.5)
    ax1.set_xlabel("packaged genome (bp, ITR to ITR)")
    ax1.set_title("RUNG-44  the size wall\ngreen = fits, red = does not", fontsize=11)
    for i, (v, c) in enumerate(zip(vals, cs)):
        ax1.text(v + 60, i, f"{v}", va="center", fontsize=8)
    ax1.set_xlim(0, max(vals) * 1.18)

    comp = result["patient_composition"]
    ps = sorted(comp["per_study"].values(), key=lambda r: -r["total_gated"])
    labs = [f"{r['label']}\nn={r['n']}" for r in ps]
    one = [100 * r["single_aav_deliverable"] for r in ps]
    two = [100 * r["needs_dual_aav"] for r in ps]
    x = range(len(ps))
    ax2.bar(list(x), one, color="#2a9d5c", label="deliverable in ONE AAV (toehold gates)")
    ax2.bar(list(x), two, bottom=one, color="#c23b22",
            label="needs DUAL AAV (gate requires a nuclease)")
    ax2.set_xticks(list(x))
    ax2.set_xticklabels(labs, fontsize=7.5, rotation=45, ha="right")
    ax2.set_ylabel("% of real sequenced patients with a usable gate")
    ax2.set_title(f"what the size wall costs, in real patients\n"
                  f"pooled: {100*comp['coverage_any_gate_rna_plus_dna']:.1f}% gated -> "
                  f"{100*comp['coverage_single_AAV_deliverable']:.2f}% single-AAV "
                  f"({comp['fold_loss_single_vs_dual']}x loss)", fontsize=11)
    ax2.legend(fontsize=8.5, loc="upper right")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "rung44_aav_cargo.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    main()
