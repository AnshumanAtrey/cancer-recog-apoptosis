# RUNG-53 — the rescue survives inside a hairpin, and the hairpin *amplifies* it

**Script:** `scripts/89_toehold_switch_level.py` · **Result:** `rung53_switch_level.json`
**Log:** `runs/logs/rung53_switch_level_20261225T005148Z_c01ba1e.log`
**Backend:** ViennaRNA 2.8.0 partition function (single strand + dimer)

---

## The caveat this rung exists to attack

R51 and R52 both carry the same load-bearing caveat: **R51 is a two-state duplex calculation** —
sensor vs target, free in solution. A real sensor is embedded in a **hairpin** that sequesters the
translation start, and the trigger must **compete** with that intramolecular stem. That competition
could easily destroy a 1-base signal, because the trigger must now win a strand-displacement race
rather than simply bind. **If the rescue dies here, R52's 0.46% → 1.10% falls back and R51 is a dead
end.**

## What's genuinely new inside a switch

In a free duplex every base feeds one equilibrium. In a switch the trigger must **nucleate** on a
single-stranded toehold, then **branch-migrate** to open the stem. Nucleation is the selective step,
so *where the interrogated base sits relative to the toehold/stem boundary* is a variable the duplex
model does not have — and it could go either way (a mismatch in the toehold amplifies; one deep in
the stem can be stepped past). Since we design the switch, that position is **scanned, not assumed**.

**Architecture is swept, not invented.** Published designs disagree on dimensions (Green 2014 is
quoted with both 12-nt and 15-nt toeholds; loops of 11 and 12 nt; CLSB-UK 2017 used toeholds of 9
and 12 nt with stems of 13 and 9 nt), so the toehold is swept across the whole sourced range, 9–15 nt.

**Two deliberate departures from the classic design, both stated:**
1. Classic toehold switches are **bacterial** and sequester a Shine–Dalgarno RBS. This circuit is
   **mammalian** (AAV) — there is no SD sequence. A 5′UTR hairpin blocks 43S scanning whether or not
   the AUG is paired, so the modelled readout is **stem opening**.
2. The metric is therefore **stem invasion**: for each stem-forming base, the probability it is
   captured *by the trigger* rather than its intramolecular partner. That is architecture-light — it
   doesn't depend on where an AUG is placed.

## Result

| driver | duplex ΔΔG | baseline disc. | **rescued disc.** | invade MUT/WT | toehold |
|---|---:|---:|---:|---:|---:|
| KRAS G12D | 0.60 | 0.001 | **0.955** | 0.99 / **0.03** | 9 |
| IDH1 R132H | 0.40 | 0.000 | **0.403** | 1.00 / 0.60 | 9 |
| TP53 R273H | 0.40 | 0.000 | **0.368** | 1.00 / 0.63 | 10 |

**Improved: 3/3. Clean switch (wild-type leak ≤ 0.20): 1/3.**

That distinction is the honest headline. **KRAS G12D is a clean switch** — 0.99 vs 0.03. IDH1 R132H
and TP53 R273H still **leak badly to wild type** (0.60, 0.63): they are **improvements, not finished
designs**. (See the ceiling — no per-driver optimisation was done, which is exactly what a real
pipeline would fix.)

Note the baseline rows: discrimination ≈ 0.000 even for **KRAS G12V (ΔΔG 4.3)** and **BRAF V600E
(ΔΔG 4.4)**. With a perfect-complement sensor the stem is **saturated — both alleles open it**. That
is the real failure mode of the naive design, and it is visible only at switch level.

## Control A — it is *not* "just a weaker sensor"

The obvious alternative explanation: the rescued sensor works merely because it binds more weakly,
so the stem can reject the wild type. Tested directly, with substitutions at **neutral positions**
matched on ΔG penalty:

| driver | matched neutral variants | **rescued (offset −1)** |
|---|---:|---:|
| KRAS G12D | 0.0498 / 0.0150 / 0.0007 | **0.9552** |
| IDH1 R132H | 0.0001 / 0.0002 / 0.0002 | **0.4028** |
| TP53 R273H | 0.0010 / 0.0001 / 0.0001 | **0.3682** |

Every matched-penalty neutral variant stays **≤ 0.050**; the worst rescued sensor is **0.368**. ✅

**So the duplex ΔΔG has to be there first, and the hairpin then amplifies it.** The stem acts as a
**threshold**, converting a ~3 kcal/mol duplex margin into a near all-or-nothing invasion difference.
This is why R51's mechanism matters and generic weakening does not.

## Control B — the threshold is not knife-edge

| driver | 33 °C | 35 °C | 37 °C | 39 °C | 41 °C |
|---|---:|---:|---:|---:|---:|
| KRAS G12D | 0.952 | 0.954 | **0.955** | 0.956 | 0.957 |
| IDH1 R132H | 0.377 | 0.390 | **0.403** | 0.416 | 0.430 |
| TP53 R273H | 0.338 | 0.353 | **0.368** | 0.385 | 0.401 |

Flat across the physiological and fever range, and the mutant still opens the switch throughout. ✅
**The sharpness lives in toehold length — a parameter we choose — not in conditions we cannot
control.** Discrimination collapses by toehold 13 (stem too short, both alleles invade), which is a
design choice, not a fragility.

## Controls C1–C3

| | |
|---|---|
| C1 switch closed without trigger (≥0.70) | 0.966–0.996 ✅ |
| C2 scrambled trigger does not invade (≤0.10) | 0.000–0.001 ✅ |
| C3 **mutant trigger does open it** (≥0.50) | 0.982–0.990 ✅ |

C3 matters most: **a switch that never fires would discriminate perfectly and be useless.**

## What this changes

The caveat on R51/R52 is **partially discharged**: the 1-base signal survives hairpin competition,
and for one driver becomes a near-ideal switch. It is **not fully discharged** — two of three leak,
and this is equilibrium thermodynamics, not kinetics.

## CEILING

- **Equilibrium thermodynamics only.** Toehold switches are **kinetic** devices — strand-displacement
  rate, co-transcriptional folding and ribosome traffic are not modelled, and kinetics can dominate.
  A design that looks good here can still fail in a cell for kinetic reasons.
- The architecture is a reasonable toehold topology with the toehold swept over the sourced range —
  **not a reproduction of a specific published switch**. Loop and tail are fixed generic sequences.
- **No sequence optimisation was performed.** A real pipeline (NUPACK design, Toeholder-style
  enumeration) searches many switches per target and picks the best; this scores **one** switch per
  (driver, toehold). So absolute values are **pessimistic**, only the baseline-vs-rescued comparison
  *within* a driver is meaningful — and **the two leaky drivers are not shown to be unfixable, only
  un-optimised**.
- The readout maps "stem opened" → "scanning ribosome no longer blocked". Reasonable for a mammalian
  5′UTR hairpin, but **not a measurement of protein output**; absolute ON/OFF ratios are not predicted.
- The trigger is R27b's 23-nt window **free in solution**. In a cell it is a full-length mRNA whose
  own structure and bound proteins can occlude the site entirely — **the single largest unmodelled
  factor**, applying to all sensors equally.
- This does not replace wet-lab validation. It removes **one specific objection** to R51 — that the
  hairpin would erase a 1-base signal — and nothing more.
