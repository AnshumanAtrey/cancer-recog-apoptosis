# PRE-REGISTRATION — Anthropic × Adaptyv Challenge 05 (KRAS G12D / HLA-A\*11:01)

**Written and committed 2026-12-25. The data it predicts is published "first week of January 2027."**
Nothing in this file may be edited after the data is released. Corrections go in a dated
appendix below, never in the predictions.

---

## 0. Why this file exists

Adaptyv is about to publish **measured wet-lab binding data on ~1,500 designs against the exact
target we have been designing for, scored on the exact three objectives we use.** That is the only
external, independent, ground-truth check our external-key work will ever get for free.

It is worth nothing unless our predictions are written down **first**. This file is that record.
Its GitHub commit timestamp on a public repository is the proof of date.

### A correction to our own plan

`NEXT_MOVE.md` T0-1 said to "freeze our 50 ODesign binders' predicted rankings." Read literally
that is not testable: **we never entered the competition, so our 50 binders are not in their
dataset and will never be measured.** Submissions closed 8–9 November 2026; we found the
competition on 24 December.

What *is* testable is strictly more useful:

1. **Our oracle stack** — run our scoring pipeline over *their* published sequences and ask
   whether it predicts *their* measured binding. This is a real blind calibration test.
2. **Our mechanistic claim** — that a p6 Gly→Asp at ~5% solvent exposure is too small a
   perturbation to give clean MUT-vs-WT selectivity. Their WT counter-screen measures this
   directly, on 1,500 attempts, where we had 50.
3. **Whether our 50 would have been worth testing** — by calibration transfer, not by scoring
   them directly.

---

## 1. Verified target facts (read at proteinbase.com, 2026-12-24/25)

| Item | Value |
|---|---|
| Target | KRAS G12D peptide **`VVVGADGVGK`** on **HLA-A\*11:01** (A\*11:01:01:01, IPD-IMGT/HLA HLA00043) |
| Complex | HLA-A\*11:01 heavy chain (281 aa) + β2-microglobulin (99 aa) + 10-mer peptide |
| Structure reference | **PDB 7OW6, chains A–C, TCR removed** |
| Mutation | KRAS Gly12→Asp, **peptide position 6** (UniProt P01116 residues 7–16) |
| Counter-screen 1 | **WT peptide `VVVGAGGVGK`** on the same HLA-A\*11:01 |
| Counter-screen 2 | **Peptide-free (empty) HLA-A\*11:01 + β2m** |
| Binding call | a fittable curve and a K_D, **or** association shift >300% over negative control; else "no detectable binding" |
| Format | design immobilised, target in solution; binding to a tag does not count |
| Ranking | no detectable binding to each counter-target → then K_D ratio → then lowest G12D K_D |
| Scale | **~1,500 designs screened for this problem** (Track 1 50%, Tracks 2 and 3 25% each) |
| Submissions closed | **8 or 9 November 2026** — the terms page says Nov 8, the challenge page says Nov 9. Both are past. |
| Data release | **first week of January 2027** (terms). The challenge page says "December 2026" and the main page "EARLY JAN" — *the pages disagree; recorded as-is.* |
| Licence | **ODC-BY**, "every measurement, including the failures" |
| Download | `https://storage.proteinbase.com/proteinbase_latest.csv` and HuggingFace `adaptyvbio/proteinbase` |

**This is our staging, not merely a similar one.** `runs/rung30_kras_g12d/staging_crystal/meta.json`
records target `kras_g12d_A1101`, allele `HLA-A*11:01`, `pep_mut VVVGADGVGK`, `pep_wt VVVGAGGVGK`,
`p_in_pep 6`, structure **"PDB 7OW6 (2.64A, crystal, TCR stripped)"**. Same peptide, same allele,
same PDB entry, same hotspot position, same WT comparator.

*(An earlier staging file, `runs/rung30_kras_g12d/kras_g12d_inputs.json`, carries HLA-A\*03:01.
That is superseded: the ODesign input is named `kras_g12d_a1101_odesign` and builds from
`kras_g12d_A1101_free_mut_cropped.pdb`. The designs are A\*11:01 designs.)*

---

## 2. Our state as of this commit — frozen

### The binder set

```
50 ODesign binders, all 80 aa
runs/rung30_kras_g12d/odesign/odesign_binders.fasta
  sha256 411307152c7dffafcdc2a583e26f600814019c2be313442a80be59309862196c
runs/rung30_kras_g12d/odesign/odesign_design_metrics.csv
  sha256 f3f21144d4d1106df3d19c1c0624c210362acec5f53e9d2585d409eeb38b4d1e
```

ODesign geometry: min distance to the G12D Asp **1.80–5.83 Å, median 3.94**, **44/50 ≤ 5 Å**;
hotspot interface residues 0–8, median 4.

### What our oracles say about them

| Oracle | Config | n | Result |
|---|---|---|---|
| AF2-IG (ColabDesign) | no multimer, 3 recycles, hotspot B6 | 8 × {MUT,WT} | `pae_interaction` **26–29** (bar ≤10); `i_ptm` **0.11–0.20** (bar >0.5); binder pLDDT ~60 (bar 80). **0/8 pass.** |
| AnewFold v1 | MSA **on**, templates **on**, 10 recycles, 5 samples | 5 × {MUT,WT} | binder↔peptide chain-pair i_ptm **0.040–0.091, mean 0.0616**; binder↔MHC 0.083–0.158; **native pMHC positive control 0.910–0.949, mean 0.9297** — designed interface **15× below the in-run control**. **0/5 pass at 0.80.** |
| Protenix (AF3-class) | `protenix_base_default_v1.0.0`, 16 jobs | **PENDING** | not run as of this commit |

MUT−WT discrimination on the AnewFold chain-pair metric: **mean −0.0029, sd 0.0046, positive in
2 of 5** — centred on zero, inconsistent in sign.

**Our stated position going in: two independent oracles, one of them carrying its own positive
control, say these binders do not form an interface in either state. We predict all 50 would have
failed Adaptyv's assay.** That is the belief this file puts at risk.

### A known internal disagreement, also frozen

ODesign's own geometric rank does **not** track either oracle. ODesign ranked `seed2024_bb7` #1;
AF2 gave it the joint-worst `i_ptm` (0.111). AnewFold's best chain-pair score went to
`seed123_bb1` (ODesign rank 4) and its worst to `seed31337_bb2` (ODesign rank 3). Generator and
evaluator disagree — the same split as the r = −0.41 AF2/Protenix anti-correlation in v2.

---

## 3. THE PREDICTIONS

Each has a point estimate, an 80% interval, and an explicit falsifier. **Tier A needs only their
published CSV — no compute from us. Tier B needs us to run our pipeline over their sequences.**

### Tier A — answerable by reading their data alone

**A1 · Base rate of any detectable G12D binding.**
Of designs tested against the G12D complex, the fraction with any detectable binding (fittable
K_D *or* >300% association shift) is **8%**, 80% interval **2–20%**.
*Falsified high if >25%. Falsified low if <0.5%.*

**A2 · Rate of genuinely selective binders. ← the load-bearing one.**
Fraction of tested designs that bind G12D **and** show no detectable binding to WT `VVVGAGGVGK`
**and** none to empty MHC: **0.3%** (≈4 of 1,500), 80% interval **0–1.5%** (0–22 designs).
*Falsified if >3% (>45 designs).*

**A3 · Selectivity is the hard part, not binding.**
Among designs that do bind G12D, the fraction that **also** binds WT is **80%**, 80% interval
**55–95%**.
*Falsified if <40%.* This is our mechanistic claim stated as a number: p6 Asp is only ~5%
solvent-exposed in 7OW6, and Gly→Asp is a small perturbation of a large, mostly-conserved surface.

**A4 · Best affinity achieved.**
The lowest G12D K_D with a clean counter-screen is **~1 µM**, 80% interval **50 nM – 50 µM**.
*Falsified if any design achieves <10 nM with clean counter-screens.*

**A5 · Accidental overlap with our designs.**
No sequence in their tested set aligns to any of our 50 at ≥70% identity over ≥60 aa.
*Falsified by any such hit — which would hand us a near-direct read on one of our own binders.*

### Tier B — requires running our pipeline over their published sequences

**B1 · Does our oracle stack predict their measurements at all?**
Spearman ρ between our binder↔peptide chain-pair i_ptm and their measured outcome, over a sample
of ≥100 of their designs spanning binders and non-binders: **ρ = 0.30**, 80% interval
**0.15–0.45**.
***Kill rule: if ρ ≤ 0.10, our in-silico screening is uninformative on this target.*** Every
external-key negative we have recorded (R26, R30b, R30c) would then downgrade from "does not
bind" to "we cannot tell", and Protenix could not close R30c either.

**B2 · Our methodology correction was right.**
Chain-pair binder↔peptide i_ptm achieves a **higher AUROC** than whole-complex i_ptm at separating
their binders from their non-binders.
*Falsified if whole-complex ≥ chain-pair* — which would mean the retraction in
`rung30c_anewfold/RESULTS.md` (superseding commit `318958d`) was itself wrong, and our
"never compare a whole-complex i_ptm against a binder-interface i_ptm" rule is unfounded.

**B3 · Would our 50 have been worth testing?**
Our binders sit at chain-pair C↔B **0.040–0.091**. Among *their* designs that our pipeline scores
into the band **[0.04, 0.10]**, the measured binding rate will be **≤ the overall base rate (A1)**.
*Falsified if that band binds at ≥2× base rate* — meaning our oracles' dead zone contains real
binders, and we wrongly discarded 50 designs that deserved an assay.

---

## 4. DECISION RULES — fixed now, so the data cannot be argued with later

| If the data shows | Then we do this |
|---|---|
| **A2 ≥ 1% selective** (≥15 designs) | The external key is **achievable, and cheaper to take than to build.** Stop designing binders. Their sequences are ODC-BY; adopt the best ones as our external key with attribution, and move all design effort to the internal key and the kill-coupling. |
| **A2 = 0 and A1 < 2%** | The external key is a **confirmed dead end for this target**. Formally retire it, write it up as a well-powered negative (1,500 attempts, not our 50), and the internal key becomes the entire thesis. |
| **A3 < 40%** | Our core mechanistic claim is wrong — a buried p6 Asp *is* readable by de novo binders. Reopen the external key and re-read why our staging failed. |
| **B1 ρ ≤ 0.10** | Our oracle stack is blind here. Downgrade every external-key negative to "untested". Do **not** spend further Colab time on Protenix for R30c until a predictor is validated against this dataset. |
| **B2 whole-complex ≥ chain-pair** | Reopen the retraction; our methodology rule is unfounded and R30c's negative needs re-reading. |
| **B3 band binds at ≥2× base rate** | We discarded 50 designs wrongly. The AF2/AnewFold screen is not a valid filter and R30c's "0/8" means nothing. |

---

## 5. What this file does not claim

- It does **not** claim our 50 binders will be tested. They will not be. They were never submitted.
- It does **not** predict a winner, because we have no entry.
- The Protenix half of R30c is **still pending** at the time of writing, so the oracle stack being
  tested here is AF2-IG + AnewFold + ODesign geometry only. If Protenix completes before the data
  release, its numbers may be appended **with their own commit timestamp**, dated, below — never
  folded silently into Section 2.
- The release date is **disputed between Adaptyv's own pages** (December 2026 vs early January
  2027 vs first week of January 2027). If the data turns out to have been released before
  2026-12-25, this pre-registration is void and must be reported as void.

---

## 6. Verification procedure when the data lands

1. Download `proteinbase_latest.csv` (and/or the HuggingFace dataset) into a **fresh empty
   directory**. Record its sha256 and the download date before reading it.
2. Filter to Challenge 05 / the pMHC problem. Record n tested.
3. Score Tier A **before running anything** — A1–A5 need only their columns.
4. Only then run Tier B. The pipeline, bars and metric are fixed in Section 2 and
   `predictions.json`; they may not be tuned after seeing the outcomes.
5. Write results to `prereg/adaptyv_challenge05/RESULT.md` as a new file. **Do not edit this one.**

---

## Appendix — dated corrections only

*(empty at commit time)*
