# RUNG-43 · Real-patient AND-gate coverage

**Question.** For *real sequenced patients*, what fraction can actually be given a
2-sensor AND-gate using the **16 sensors we actually designed** in RUNG-27b?

**Answer: 2.8% (RNA+DNA), 0.5% (RNA alone), across 14,712 patients.**
Every cancer type we can compare is **overstated** by the RUNG-27b model. None is
understated.

---

## Why this rung exists

RUNG-27b designed the sensors against real CDS, then estimated per-cancer coverage
from TCGA/COSMIC frequency **bands**. Its own `CEILING` names the two soft spots:

> "Per-cancer driver frequencies are TCGA/COSMIC approximations -> coverage is
> order-of-magnitude."
> "Co-occurrence across pathway groups modelled INDEPENDENT."

This rung replaces both with per-patient measurement.

## Method

- **Source:** cBioPortal public REST API — `msk_impact_2017` + 9 TCGA PanCancer
  Atlas studies, chosen to match RUNG-27b's cancer labels.
- **Sensors:** read from `runs/rung27b_circuit/rung27b_circuit.json`, never
  retyped; the count is asserted against `n_drivers` so this cannot silently
  measure a different panel.
- **Gate rule:** ≥2 hotspots from **different** mutual-exclusivity groups
  (`RTK_RAS_RAF` / `TP53` / `PI3K` / `IDH`), each sensable in the given modality.
- **Denominator:** every **patient** in the study's `_sequenced` sample list —
  not patients carrying a hit. Samples are mapped to patients and de-duplicated.
- **Independence test:** measured 2-group co-occurrence vs what independence
  predicts from the *same cohort's own* marginals.

## Results

| study | label | n | RNA-only | RNA+DNA | indep ratio |
|---|---|---:|---:|---:|---:|
| coadread_tcga_pan_can_atlas_2018 | CRC | 534 | 3.0% | 12.9% | 1.22 |
| lgg_tcga_pan_can_atlas_2018 | GLIOMA | 514 | 0.0% | 6.4% | 1.09 |
| paad_tcga_pan_can_atlas_2018 | PDAC | 179 | 0.6% | 5.6% | 1.44 |
| skcm_tcga_pan_can_atlas_2018 | MELANOMA | 438 | 2.3% | 3.0% | 1.14 |
| **msk_impact_2017** | **PANCANCER** | **10336** | **0.4%** | **2.5%** | **1.00** |
| gbm_tcga_pan_can_atlas_2018 | GLIOMA | 390 | 0.0% | 1.8% | 2.36 |
| brca_tcga_pan_can_atlas_2018 | BREAST | 1066 | 0.1% | 1.0% | 1.19 |
| luad_tcga_pan_can_atlas_2018 | LUAD | 566 | 0.0% | 0.9% | 1.23 |
| laml_tcga_pan_can_atlas_2018 | AML | 200 | 0.0% | 0.0% | 0.0 |
| thca_tcga_pan_can_atlas_2018 | THYROID | 489 | 0.0% | 0.0% | n/a |

Measured vs RUNG-27b model (RNA+DNA): GBM **−17.7pp**, LGG **−13.1pp**,
PDAC **−9.5pp**, CRC **−8.2pp**, LUAD **−8.2pp**, BREAST −3.1pp,
MELANOMA −2.2pp, AML −1.2pp, THYROID ±0.0pp.

## What actually went wrong in the model

**Not the independence assumption.** Median independence ratio is **1.19** — real
groups co-occur *more* than independence predicts, so that assumption was
**conservative**. On the largest cohort (MSK, n=10,336) it is 1.00, i.e. exact.

**The frequencies.** RUNG-27b used **gene-level** driver frequencies while our
sensors are **hotspot-specific**:

- TP53 is mutated in most PDAC, but only **8.4%** of PDAC patients carry one of
  our three hotspots (R175H / R248Q / R273H).
- Glioma collapses 19.5% → 1.8–6.4%: IDH1-R132H is common, but the gate needs a
  **second** group to AND against, and our TP53 hotspots are largely absent.
- Thyroid is 0.0% structurally — BRAF-V600E-dominant, a single pathway group,
  nothing to AND with.

## Interpretation

The gate architecture is not refuted. What is refuted is the **coverage claim**.
Coverage is limited by how few patients carry two of **these specific 16**
hotspots. The actionable move is to **widen the hotspot panel** (especially a
second group that co-occurs with RTK/RAS/RAF and with IDH), not to abandon the
AND-gate design.

RNA-only sensing is effectively dead at this panel size: **0.5%** pooled, and
**0.0%** in glioma, LUAD, AML and thyroid. The 7 wobble (G·U) drivers that RNA
cannot discriminate include the most common ones, so DNA (CRISPR) sensing is
carrying essentially all of the coverage.

## CEILING

- cBioPortal calls are **not clonality-filtered**: a subclonal hotspot counts the
  same as a clonal one, whereas RUNG-27b modelled CLONAL drivers. This biases
  these numbers **upward** — the true figures are likely lower.
- MSK-IMPACT is a targeted panel, TCGA is exome. All 7 genes are on both, so
  presence is comparable, but tumour-type mix differs; studies are reported
  separately and never pooled across panel/exome for a per-cancer claim.
- A multi-sample patient contributes the **union** of their hotspots.
- `dna_sensable` is taken from RUNG-27b, not re-derived here.

## Files

- `rung43_real_patients.json` — full result, incl. `per_study`
- `colab_runs/20261224T190723Z_69c5e77/` — Colab run artifacts (flat, by convention)
- Notebook: `notebooks/rung43_real_patients_colab.ipynb`
