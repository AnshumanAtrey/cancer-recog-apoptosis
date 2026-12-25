# RUNG-54 — 2/3 clean switches, by moving the window and changing nothing else

**Script:** `scripts/90_switch_placement_opt.py` · **Result:** `rung54_switch_placement.json`
**Log:** `runs/logs/rung54_switch_placement_20261225T005508Z_f3f2c05.log`

---

## Where this came from

R53 left 2 of 3 rescued drivers leaking to wild type and named the likely reason: **no per-driver
optimisation** — one switch scored per (driver, toehold), where a real pipeline searches many.

R53's own sweep held an unexploited clue. Discrimination was high at toehold 9–10 and gone by 13.
R27b's windows are **centred**, so the interrogated base sits at sensor index 11 of 23 — meaning it
is in the **stem** when the toehold is short and in the **toehold** when it is long. Discrimination
was high exactly when it was in the stem.

That is the opposite of the naive expectation, and on reflection it is the right way round: a
mismatch in the toehold barely dents nucleation (the toehold carries little of the binding energy),
and branch migration then runs through a matched stem. **The selective step is the strand
displacement itself.**

**R27b centred its windows for no stated reason.** So this rung scanned the one parameter nobody had
varied: *where the mutation sits inside the sensor*, crossed with toehold length.

**Control:** the centred column reproduces R53 exactly — 0.955 / 0.403 / 0.368 ✅

## Result — 2/3 clean, up from 1/3

Clean switch defined up front: `invade(MUT) ≥ 0.80 AND invade(WT) ≤ 0.20`.

| driver | mut index | toehold | invade MUT/WT | discrimination |
|---|---:|---:|---:|---:|
| KRAS G12D | 10 | 8 | **1.00 / 0.00** | 0.998 |
| IDH1 R132H | 19 | 7 | **0.96 / 0.16** | 0.795 |
| TP53 R273H | — | — | **no clean configuration** | — |

**Nothing about the molecule changed — only where the window was cut.**

## The pre-registered prediction is REFUTED — and the aggregate hid it

> *Predicted: clean switches require the interrogated base in the stem (sensor index ≥ toehold).*

Headline count: 46 clean configurations, **45 in the stem**. That looks like confirmation. It isn't:

| driver | clean configs | in stem |
|---|---:|---:|
| KRAS G12D | **45** | 45 |
| IDH1 R132H | 1 | **0** |
| TP53 R273H | 0 | 0 |

**45 of the 46 belong to a single driver.** They are grid cells of *one* solution basin, not
independent observations — **pseudo-replication**. Counted per driver the evidence is **one driver
supporting the rule and one contradicting it**:

> **Counterexample:** IDH1 R132H's *only* clean configuration puts the interrogated base in the
> **toehold**, four nucleotides inside it (mut index 19, toehold 7, sensor index 3) — and it is
> clean at 0.96 / 0.16.

So stem placement is a **useful heuristic for finding clean switches, not an established
requirement**. The transferable finding is simpler and more robust:

**Where the window is cut matters as much as what the sensor is made of — and R27b's centring was an
unexamined default that was costing us clean designs.**

## CEILING

- Inherits every R53 ceiling unchanged — most importantly that this is **equilibrium
  thermodynamics** while toehold switches are **kinetic** devices, and that the trigger is a 23-nt
  window **free in solution** rather than a full-length cellular mRNA whose own structure can occlude
  the site.
- **Moving the window is not free in ways this model cannot see.** An off-centre window shifts which
  flanking sequence is used, and in a real transcript some offsets will be occluded by mRNA structure
  or bound protein. The scan says a good placement **exists**, not that it is accessible in vivo.
  IDH1's solution sits at index 19 of 23 — near the window edge, where this risk is highest.
- The clean bars (0.80 / 0.20) are stated up front but are **modelling thresholds on a thermodynamic
  proxy**, not measured ON/OFF ratios in cells.
- Only window **offset** and toehold length were scanned; window length stayed at 23 nt and the loop
  and tail were fixed. A full pipeline would vary those too, so **TP53 R273H having no clean
  configuration here does not mean it has none** — only that this slice of design space contains none.
- The prediction was formed **after** seeing R53's sweep, so it was a post-hoc hypothesis tested on a
  new scan: stronger than fitting, weaker than pre-registration on independent data. **It was
  refuted** and must be checked on the non-wobble drivers before the stem heuristic is used generally.
- **n = 3 drivers.** Clean-configuration *counts* must never be read as sample size.
