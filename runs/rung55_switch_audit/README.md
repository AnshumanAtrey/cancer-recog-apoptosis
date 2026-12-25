# RUNG-55 — 15/16 at switch level, and R51's "unrescuable" four were a false negative

**Script:** `scripts/91_switch_level_audit.py` · **Result:** `rung55_switch_audit.json`
**Log:** `runs/logs/rung55_switch_audit_20261225T020141Z_5e09513.log`

---

## Why this rung exists

Every coverage number in this project — R43's 2.79%, R52's 0.46% → 1.10% — counts a driver as
RNA-sensable on a **duplex** criterion: sensor vs target, free in solution, ΔΔG ≥ 2.0 kcal/mol.

R53 then showed the duplex layer does not predict the switch layer **in either direction**:

* **upward** — the hairpin AMPLIFIES: a 3 kcal/mol margin became near all-or-nothing invasion
* **downward** — at R27b's centred placement the stem is **saturated**. KRAS G12V (ΔΔG 4.3) and
  BRAF V600E (ΔΔG 4.4), both counted as comfortably sensable, scored ~0.000 discrimination.
  Both alleles opened the switch.

Two consequences were left unexamined when R54 shipped. Both are load-bearing, and the second is the
kind of silent false negative project rule 5 exists to catch.

## What was found

### [1] The audit — R27b's own design is not a device

| | count |
|---|---:|
| R27b / R43 / R52 count as RNA-sensable | **9/16** |
| actually clean at switch level, using R27b's own centred 23-nt design | **5/16** |

Four drivers counted as sensable fail at switch level despite ΔΔG 3.7–6.0: **BRAF V600E (0.114),
IDH1 R132C (0.134), NRAS Q61K (0.093), NRAS Q61R (0.134)**. The duplex criterion over-counts.

### [2] The full design search — and the false negative

Scanning window offset × window length (19–25) × toehold (6–15) × mismatch position × mismatch base:

**15 of 16 drivers have at least one VERIFIED clean switch** (clean + closed + scramble-rejecting).

**Q2 ANSWERED: 4/4 of R51's "unrescuable" drivers are clean at switch level.**

| driver | R51 verdict | duplex ΔΔG | switch discrimination | verified configs |
|---|---|---:|---:|---:|
| KRAS G13D | UNRESCUABLE | 0.6 | **0.992** | 10 |
| PIK3CA E545K | UNRESCUABLE | **−0.1** | **0.670** | 1 |
| TP53 R175H | UNRESCUABLE | 0.4 | **0.904** | 11 |
| TP53 R248Q | UNRESCUABLE | 0.7 | **0.768** | 10 |

R51 called these chemically unrescuable on **duplex** evidence. Since the hairpin amplifies, that
verdict never transferred — and it was never tested. PIK3CA E545K has a *negative* duplex ΔΔG and
still yields a clean switch.

### [3] P1 — the mechanism is desaturation, not wobble chemistry

**9/9 clean non-wobble drivers required a deliberate mismatch.** R51 found the mismatch for a
wobble-specific reason; the real mechanism is that a perfect complement **saturates** the stem, and
any correctly-sized weakening pulls it back off saturation. Winning penalties span **0.40–5.40
kcal/mol, median 2.90** — a band, as predicted (P2), not "weaker is better".

C5 confirms the mechanism directly: with a perfect complement, **10/16 drivers are saturated**
(best discrimination < 0.20) regardless of their duplex ΔΔG.

### [4] R54's control gap (Q4) — checked, no artifact

R54 scored configurations clean on invasion alone, never checking the switch is **closed** without a
trigger. An already-open switch fires constitutively — apoptosis in healthy cells, the worst failure
mode here. Re-checked: R54's winners pass (closed 0.9991 and 0.9911). Every clean call in this rung
carries the closedness requirement.

## The one honest negative

**TP53 R273H has no clean switch anywhere in this space** — and it is the driver R51 *rescued*.
The reversal is the clearest statement of the headline: duplex ΔΔG is simply not the predictor.
R51's three "rescued" drivers and its four "unrescuable" ones do not sort the way the duplex number
says they should.

## Controls

| control | result |
|---|---|
| C1 reproduce R53's three centred values | 0.9552 / 0.4028 / 0.3682 — **exact** ✅ |
| C5 perfect complement stays saturated | 10/16 below 0.20 ✅ |
| closedness on every reported clean switch | ✅ |
| scramble rejection on every reported clean switch | ✅ |

## Ceiling

* Equilibrium thermodynamics; **kinetics not modelled** (R57).
* The trigger is a free oligo — **mRNA context not modelled** (R56, R61).
* **Occupancy at cellular concentration not modelled** — the invasion probability is conditioned on
  the complex having formed (R59). This turned out to be the binding constraint.
* The search is a grid, not exhaustive. TP53 R273H failing here does not prove it has no design.

## Process note

The first run was killed by SIGTERM at 12/16. The checkpoint allowed a resume — but the first
resume attempt recomputed everything, because stage 1 rewrites the checkpoint *before* stage 2 read
it. Fixed by reading the checkpoint at the top of `main()`. The log contains both halves.
