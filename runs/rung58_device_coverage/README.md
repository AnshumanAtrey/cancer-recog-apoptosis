# RUNG-58 — patient coverage at device level: 0.46% → 2.41%, then back down to 0.27%

**Script:** `scripts/94_device_level_coverage.py` · **Result:** `rung58_device_coverage.json`
**Log:** `runs/logs/rung58_device_coverage_20261225T035609Z_2515c89.log`

---

## Why this replaces R52's headline rather than extending it

R43 (2.79%) and R52 (0.46% → 1.10%) both compute coverage from a **duplex** criterion. R55 showed
that criterion is not a proxy for the device in either direction, and R59 added a constraint neither
could see. So the honest number is recomputed on the **same 14,712 patients**, same 10 cBioPortal
studies, same AND-gate rule — only the membership of the sensor set changes.

## Controls — all four reproduce R52 exactly

| | published | got |
|---|---:|---:|
| patients | 14,712 | **14,712** ✅ |
| RNA9 | 0.0046 | **0.0046** ✅ |
| RNA12 | 0.0110 | **0.0110** ✅ |
| ALL16 | 0.0279 | **0.0279** ✅ |

Plus C4 monotonicity ✅. Without these the comparison would be meaningless.

## Result

| sensor set | n | covered | fraction | vs RNA12 |
|---|---:|---:|---:|---:|
| RNA9 (R27b duplex) | 9 | 67 | 0.0046 | 0.41× |
| RNA12 (R51/R52 rescue) | 12 | 162 | 0.0110 | 1.00× |
| **SWITCH (R55 device)** | 15 | 354 | **0.0241** | **2.19×** |
| POSTHOC (R56 filter) | 5 | 23 | 0.0016 | 0.14× |
| **USABLE (R61 joint)** | 15 | 354 | **0.0241** | **2.19×** |
| **LOADABLE (R62, all 3 objectives)** | 8 | 40 | **0.0027** | 0.25× |
| ALL16 (nuclease ceiling) | 16 | 410 | 0.0279 | 2.53× |

### Two honest headlines, not one

**At switch level with discrimination and accessibility (R61): 0.0110 → 0.0241, closing 77.4% of
the entire RNA-vs-nuclease gap** — against R52's claimed 27% at duplex level. CRC goes 0.0506 →
0.1086; nearly 11% of colorectal patients.

**Adding R59's occupancy constraint (R62): 0.0027 — below R52's own number.**

## Why the strictest set covers *less*, and it is structural

R62's eight surviving sensors cluster in **one mutual-exclusivity group**: six of eight are
RTK/RAS/RAF. The AND-gate requires two hotspots from **different** groups, so what it needs is
**group diversity, not sensor count**. The occupancy constraint happens to knock out exactly the
IDH1 and TP53 sensors that supplied that diversity.

**The occupancy constraint currently costs more coverage than the wobble rescue ever gained.**

That is the honest state of this arc. It is not a closed negative — R62's search was capped and
coarse, and recovering an IDH1 or TP53 sensor that also loads is the single highest-value next
move, because one group-diverse partner is worth more than several more RAS-pathway sensors.

## Ceiling

* The AND-gate rule, mutual-exclusivity groups and patient data are unchanged from R43/R52 by
  design, so the delta is attributable only to the sensability criterion.
* Coverage is limited first by **how few patients carry two hotspots in different groups at all** —
  R43's own finding, a tumour-biology limit no sensor design can fix.
