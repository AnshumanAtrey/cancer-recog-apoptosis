# RUNG-52 — the wobble rescue reaches real patients (0.46% → 1.10%)

**Script:** `scripts/88_rescued_patient_coverage.py` · **Result:** `rung52_rescued_coverage.json`
**Source:** cBioPortal public REST API — the same 10 studies, 14,712 patients, as RUNG-43

---

## The question

RUNG-51 was chemistry: three drivers moved from "RNA cannot read this" to "RNA reads this at
ΔΔG ≥ 2.0", taking the RNA-sensable set from 9 to 12 of 16. That only matters if it changes how
many **actual people** the AND-gate can be built for.

## Control — reproduce RUNG-43 from scratch first

Nothing here is believed until the re-implementation reproduces R43's published numbers
independently:

| | published (R43) | reproduced | |
|---|---:|---:|:--:|
| patients | 14,712 | 14,712 | ✅ |
| pooled coverage, RNA-only (9) | 0.0046 | **0.0046** | ✅ |
| pooled coverage, RNA+DNA (16) | 0.0278 | **0.0279** | ✅ |
| per-study ALL16 | — | 10/10 within 0.0015 | ✅ |

Gate rule is R43's, unchanged: *≥2 hotspots from different mutual-exclusivity groups, each sensable
in the given modality, measured per patient.*

## Result

| sensor set | pooled coverage | patients | |
|---|---:|---:|---|
| RNA-only, **9** sensors (R27b) | 0.0046 | 67 / 14,712 | |
| **RNA-only, 12 sensors (after R51)** | **0.0110** | **162 / 14,712** | **2.4×** |
| RNA+DNA, 16 sensors (needs SpCas9) | 0.0279 | 410 / 14,712 | |

**The rescue closes 27% of the entire gap between RNA-only and the nuclease-requiring full set —
without a nuclease.** That gain is therefore carried by the **2,696 bp** toehold-only circuit, which
**fits a single AAV** (R44) and carries **none** of SpCas9's 633 epitopes (R46).

## Where the gain lands

| study | RNA9 | RNA12 | patients gained |
|---|---:|---:|---:|
| msk_impact_2017 | 0.0038 | 0.0091 | **+55** |
| lgg (low-grade glioma) | **0.0000** | **0.0389** | +20 |
| coadread (CRC) | 0.0300 | 0.0506 | +11 |
| paad (PDAC) | 0.0056 | 0.0279 | +4 |
| brca | 0.0009 | 0.0038 | +3 |
| gbm | 0.0000 | 0.0026 | +1 |
| luad | 0.0000 | 0.0018 | +1 |

The glioma row is the sharpest: **low-grade glioma had exactly zero RNA-only coverage and now has
3.9%**, because **IDH1 R132H defines that disease class** — and it was one of the three drivers
R51 rescued. Melanoma is unchanged (BRAF V600E was already sensable, and the rescued drivers are
not common there).

## What this changes

The AND-gate's addressable population is **no longer limited mainly by RNA chemistry**. After this
rung it is limited by how few patients carry two hotspots in *different mutual-exclusivity groups*
at all — which is a **tumour-biology** limit that R43 already identified, and **not something sensor
design can fix**. That re-points the next effort: away from better sensors, toward either a
different gate rule or a larger hotspot panel.

## CEILING

- **Every RUNG-43 ceiling carries over unchanged**, because this is the same measurement on the same
  source. In particular cBioPortal calls are **not clonality-filtered**: a subclonal hotspot counts
  the same as a clonal one, so measured coverage is biased **upward** relative to what a real gate
  could use.
- Coverage **inherits RUNG-51's ΔΔG ≥ 2.0 rescue, which is a duplex-level hypothesis, not a
  validated toehold switch.** If NUPACK-level design of the full switch (hairpin included) fails for
  any of the three rescued drivers, that driver drops out and this number falls back toward 0.46%.
- The gate rule is R43's modelling choice about what makes a safe AND-gate, not a measured
  requirement.
- The 10 studies are not a random sample of cancer: **MSK-IMPACT is 10,336 of the 14,712 patients**
  and is a targeted panel of advanced disease, so the pooled figure is weighted toward that
  population.
- Only the 16 R27b hotspots are counted. Other recurrent drivers exist and would raise coverage for
  **all** sensor sets; this measures the rescue's effect, not the ceiling of the approach.
- Patient-level, not sample-level: a patient with several sequenced samples counts once and their
  hotspots are pooled across samples, which can overstate what is present in any single biopsy.
