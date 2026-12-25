# RUNG-67 — the gold standard exists for 3 of 7, and demanding it everywhere costs more coverage than it buys

**Script:** `scripts/103_gold_standard_pass.py` · **Result:** `rung67_gold_standard.json`
**Log:** `runs/logs/rung67_gold_standard_20261225T060233Z_6389327.log`

---

## Why a third pass

The device ended up with two discrimination mechanisms, and they are **not equally trustworthy**:

| | what it is | model risk |
|---|---|---|
| **invasion** | the switch stays **shut** on the wild type — a direct structural readout | low |
| **loading** | the switch opens on whatever it binds, protected only by binding the mutant more often | **rests entirely on the equilibrium binding model — the one part of this pipeline with a measured artifact** (R63: median 68× scramble inflation, nulls spanning 1.6–28.9) |

Both are scored honestly by the device metric, and it says loading discrimination works. But a
design that discriminates at the invasion step does not depend on the model that is known to be
biased. That is worth searching for explicitly rather than accepting whichever mechanism the
optimiser happened to land on.

## The geometry of the problem

```
short sensor + long toehold  -> weak stem    -> off-target promiscuity   (R65: NRAS, 34 openers)
long sensor + short toehold  -> strong stem  -> both alleles open it     (R55 saturation; R66)
somewhere in between         -> ???                                       <- this rung
```

**Gold** = loads (corrected ratio ≥ 5) **and** invasion-discriminates (inv ratio ≥ 3) **and**
hairpin ≤ −35 **and** zero off-target openers. All four at once.

## Result — the middle exists, for 3 of 7

| driver | candidates clearing invR≥3 | inv ratio | hairpin | corrected | openers | gold |
|---|---:|---:|---:|---:|---:|:--:|
| IDH1 R132C | 371 | **34.21** | −61.70 | 441.7 | **0** | ✅ |
| NRAS Q61K | 1,594 | **93.36** | −46.60 | 1997.5 | **0** | ✅ |
| NRAS Q61R | 3,362 | **1523.79** | −59.60 | 18677.3 | **0** | ✅ |
| IDH1 R132H | 45 | — | — | — | — | ❌ |
| TP53 R248Q | 39 | — | — | — | — | ❌ |
| PIK3CA E545K | 11 | — | — | — | — | ❌ |
| **TP53 R273H** | **0** of 992 | — | — | — | — | ❌ |

**P3 confirmed, and visible in one column.** The three successes have 371–3,362 candidates in the
window between "stem too soft" and "sensor saturates"; the four failures have 45, 39, 11 and
**zero**. The failure is structural, not a search budget.

**TP53 R273H now fails three independent searches** — R55 (no clean switch), R61 (no joint
optimum), R67 (not one candidate of 992 reaches invR ≥ 3).

**P2 is only partly supported.** Gold costs device ratio for two of three (0.625×, **0.044×**) but
NRAS Q61R *gains* (1.250×). So the gold requirement is not uniformly a tax.

## The result that matters most, and it is negative

| set | n | covered | fraction | gap closed |
|---|---:|---:|---:|---:|
| RNA12 baseline | 12 | 162 | 0.0110 | 0.0% |
| **R66 off-target clean, mixed mechanism** | 15 | 322 | **0.0219** | **64.5%** |
| **R67 gold only, invasion-discriminating** | 11 | 99 | **0.0067** | **−25.4%** |
| ALL16 ceiling | 16 | 410 | 0.0279 | 100% |

**Demanding the strongest mechanism everywhere drops coverage below the R51/R52 baseline.**
Insisting on gold removes IDH1 R132H, PIK3CA E545K, TP53 R248Q and TP53 R273H, leaving
IDH 1 · TP53 1 · PI3K 1 — and group diversity, not sensor count, is what the AND-gate needs
(R64's C4: eight RTK_RAS_RAF sensors alone cover 0.0000).

> **The device can be broad, or it can rest entirely on its most trustworthy mechanism. With
> these designs it cannot be both.** 0.0219 at mixed mechanism versus 0.0067 at gold is the
> honest statement of that trade, and it is a real design decision, not a number to optimise away.

## Honest ceiling

* The hairpin floor (−35) and invasion bar (≥3) are **design choices, not measured physical
  limits**. The 3/7 split moves if they move.
* Only the top 30 candidates by invasion ratio get a device record per driver.
* Gold designs use a perfect stem by construction (no stem mismatches).
* CDS-only off-target screen with a 12-nt seed, as R65 — UTRs and non-coding RNA still unscreened.
