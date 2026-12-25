# RUNG-64 — one criterion for all sixteen: 1.10% → 2.19%, 64.5% of the nuclease gap

**Script:** `scripts/100_unified_set_coverage.py` · **Result:** `rung64_unified_coverage.json`
**Log:** `runs/logs/rung64_unified_coverage_20261225T052259Z_9677c5c.log`

---

## Why this rung exists

R63 recovered five group-diverse sensors on a **null-corrected occupancy** metric. R62's eight
passed a hard **Kd ≤ 1 nM** bar with invasion-level discrimination. Those are different questions,
and a sensor set assembled from both would be a like-for-like error — the coverage number would
mix sensors that met incomparable standards.

So every candidate from R61, R62 and R63 is **re-scored on one criterion**, and only then counted.

## The criterion, stated once

| | |
|---|---|
| `closedness ≥ 0.70` | structural safety — a switch open with no trigger fires constitutively, which is apoptosis in a healthy cell |
| `invade_mut ≥ 0.50` | it must actually open on the mutant |
| **null-corrected ON/LEAK ≥ 5.0** | R59's three-species heterozygous competition at the best switch dose, divided by its own measured null (floored at 1.0) |

## Controls

| | result |
|---|---|
| C1 patients | **14,712** ✅ |
| C2 RNA9 / RNA12 / ALL16 | **0.0046 / 0.0110 / 0.0279** — all three reproduce published ✅ |
| C3 does not exceed the 16-sensor ceiling | ✅ |
| **C4 all 8 RTK_RAS_RAF sensors alone** | **0.0000** |

**C4 is the direct proof of R58's structural claim.** Eight sensors in one mutual-exclusivity group
cover *nobody*, because the AND-gate requires two hotspots from **different** groups. Coverage is
bought with group diversity, never with sensor count.

## Result — 15/16, four groups

| set | n | covered | fraction | vs RNA12 |
|---|---:|---:|---:|---:|
| RNA9 (R27b duplex) | 9 | 67 | 0.0046 | 0.41× |
| RNA12 (R51/R52) | 12 | 162 | 0.0110 | 1.00× |
| LOADABLE (R62 only) | 8 | 40 | 0.0027 | 0.25× |
| **UNIFIED (R64)** | **15** | **322** | **0.0219** | **1.99×** |
| ALL16 (nuclease ceiling) | 16 | 410 | 0.0279 | 2.53× |

Groups: RTK_RAS_RAF 8 · **IDH 2** · PI3K 2 · TP53 3. **64.5% of the RNA-vs-nuclease gap closed.**

| study | n | RNA12 | unified | |
|---|---:|---:|---:|---|
| colorectal | 534 | 0.0506 | **0.1049** | +5.43 pts |
| low-grade glioma | 514 | 0.0389 | 0.0525 | +1.36 pts |
| MSK-IMPACT | 10,336 | 0.0091 | 0.0199 | +1.08 pts |
| pancreatic | 179 | 0.0279 | 0.0391 | +1.12 pts |
| glioblastoma | 390 | 0.0026 | 0.0103 | +0.77 pts |

Only **TP53 R175H** fails (3.9 against a bar of 5.0).

## The caveat that matters most, stated where it cannot be missed

**The group diversity that rescues this number comes entirely from the weaker mechanism.** The
three highest scorers — IDH1 R132C (706), TP53 R273H (516), IDH1 R132H (251) — are all R63
designs with **invasion ratio ≈ 1.0**: the switch opens on wild-type mRNA too, and is protected
only by binding the mutant far more often. The R61/R62 designs (invasion ratio 5–28) keep the
switch **shut** on the wild type, which is a strictly safer posture.

So 0.0219 is **not** 0.0219 of equally-safe sensors. It is ten invasion-discriminating sensors plus
five loading-discriminating ones, and the loading ones are carrying the IDH and TP53 groups.

Four of the invasion designs — BRAF V600E (7.9), KRAS G12C (7.0), G12D (6.1), G13D (5.9),
G12V (5.8) — sit **just above** the 5.0 bar. Threshold-sensitive, as rule 3 requires reporting.

## Honest ceiling

* Equilibrium occupancy throughout; R57's kinetics has not been re-run on the R63 designs.
* The null is a median over 8 scrambles per design.
* Patient data, AND-gate rule and mutual-exclusivity groups are unchanged from R43/R52/R58, so the
  delta is attributable to the sensor set alone.
* Coverage remains limited first by **how few patients carry two hotspots in different groups at
  all** — R43's tumour-biology limit, which no sensor design can move.
