# RUNG-57 — the discrimination is mostly thermodynamic, and there is no kinetic leak

**Script:** `scripts/93_switch_kinetics.py` · **Result:** `rung57_kinetics.json`
**Log:** `runs/logs/rung57_kinetics_20261225T043542Z_2515c89.log`

---

## The ceiling this attacks

R53–R62 are **all** equilibrium calculations. They answer "where does this system end up given
infinite time". A toehold switch is a **kinetic** device, and a cell does not wait for equilibrium.

Two ways the equilibrium story could be wrong, failing in opposite directions:

* **F1 — KINETICALLY DEAD.** The mutant is thermodynamically favoured to open the switch, but the
  path crosses a barrier too high to cross in cellular time. Scores beautifully everywhere and
  never fires.
* **F2 — KINETIC LEAK.** The wild type is thermodynamically excluded but reaches the open state
  **faster**. Equilibrium says it does not open the switch; kinetics says it does, transiently —
  and a transient opening of an apoptosis gate is not transient for the cell. **This is the failure
  mode equilibrium analysis is structurally incapable of seeing**, and the reason this rung exists.

## Method change, recorded

The first version used ViennaRNA's **findpath** heuristic on the whole switch:trigger dimer. It was
abandoned for two reasons:

* **practical** — a single call on a 95-nt dimer did not return in **7 minutes** even at search
  width 1. Forty-five calls is multiple hours, and width-independence could never have been checked.
* **mechanistic, and this matters more** — a generic saddle search is not how this device works.
  Toehold-mediated strand displacement has a known two-step decomposition, and collapsing it into
  one barrier discards exactly the distinction this rung exists to draw.

Replaced with the standard decomposition: **nucleation** on the toehold, then **branch migration**
through the stem with the landscape computed step by step.

A second correction followed from the first run: the global barrier above the nucleated state is
**0 for any monotonically downhill walk**, which a well-formed displacement always is — so it
carries no information. Reported instead: the **largest single uphill step**, which is what sets
the migration rate in a random walk.

## Result

| | count |
|---|---:|
| selectivity is **KINETIC** (mutation in toehold, ΔG_nuc gap > 0.5) | **5** |
| selectivity is **thermodynamic** (carried entirely by branch migration) | **10** |
| **F2 kinetic leaks** | **0** |

### The kinetic five, with their nucleation-level rate advantage

| driver | Δ(ΔG_nuc) | mutant nucleation rate advantage |
|---|---:|---:|
| BRAF V600E | +3.90 | **560×** |
| EGFR L858R | +2.50 | 58× |
| PIK3CA H1047R | +2.10 | 30× |
| NRAS Q61R | +1.80 | 19× |
| IDH1 R132H | +0.80 | 4× |

### The distinction the single-barrier model could not have made

* **mutation in the TOEHOLD** → the alleles nucleate differently → selectivity is **kinetic**, and
  arrives *before* any strand displacement happens
* **mutation in the STEM** → both alleles nucleate **identically** (ΔG_nuc gap exactly 0.00 for all
  ten) → selectivity is entirely thermodynamic, operating inside a kinetic device

All four KRAS designs and all three TP53 designs are in the second class. They work at equilibrium
but give up the faster, nucleation-level filter a toehold-placed mutation provides.

**Sitting in the toehold is necessary but not sufficient.** PIK3CA E545K and NRAS Q61K sit in the
toehold with ΔG_nuc gaps of 0.00 and 0.30 — a wobble substitution in the toehold can cost the
nucleation duplex nothing. Those are reported as `toehold,flat`, not kinetic.

## Both failure modes are absent

* **F1** — every migration landscape is downhill (largest uphill step ≤ +0.10 kcal/mol). Nothing is
  kinetically dead.
* **F2** — **0 of 15**. No design gives the wild type the easier path.

## Controls

| control | result |
|---|---|
| C3 landscape ends at the full duplex energy | ✅ |
| C4 migration downhill overall (−25.90 on the probe) | ✅ |
| C5 one profile point per migration step | ✅ |

## Ceiling

* Nearest-neighbour duplex energies along a **single** displacement coordinate; no explicit
  three-strand intermediates, no fraying, no secondary-structure rearrangement of the target during
  migration.
* Nucleation is scored as a duplex energy, not an association rate constant — the rate ratios above
  are equilibrium-derived and assume a shared pre-factor.
* Analysed on R61's joint designs; R62's longer sensors have longer migration walks and are **not**
  covered here.
