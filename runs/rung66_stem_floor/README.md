# RUNG-66 — a floor under the stem rescues both NRAS sensors, and restores the coverage

**Script:** `scripts/102_stem_floor_rescue.py` · **Result:** `rung66_stem_floor.json`
**Log:** `runs/logs/rung66_stem_floor_20261225T054759Z_6389327.log`

---

## The hypothesis

R65's two failures were not bad luck. Both NRAS designs sit in the extreme corner of R62's grid —
longest toehold (15) with the shortest window (25) — which maximises nucleation affinity and
leaves only a **10-nt stem**. If the stem is the specificity element, a **floor on hairpin
strength** should remove the liability using nothing R62 did not already have.

## C1 — validate the pipeline before believing anything from it

The screen was refactored into reusable functions for this rung, so it must first reproduce the
result it is being reused to fix:

| | R65 | this pipeline |
|---|---:|---:|
| NRAS Q61K openers | 32 | **32** |
| NRAS Q61R openers | 2 | **2** |

✅ **PASS.** Only then are the rescue numbers reported.

## Result — both rescued, 0 openers

| driver | | hairpin | stem | openers | corrected ratio | Kd |
|---|---|---:|---:|---:|---:|---:|
| NRAS Q61K | R62 (picked by **Kd**) | −16.70 | 10 nt | **32** | 110.5 | 1.65e-15 |
| | R66 (picked by **device metric**) | **−62.20** | 34 nt | **0** | 45882.5 | 1.48e-11 |
| NRAS Q61R | R62 (picked by **Kd**) | −22.20 | 10 nt | **2** | 154.7 | 3.33e-18 |
| | R66 (picked by **device metric**) | **−58.40** | 29 nt | **0** | 14946.1 | 1.74e-10 |

**Coverage restored: 0.0203 → 0.0219, back to 64.5% of the gap — now with every sensor screened
against 123,845 transcripts.**

## What actually fixed it was the objective, not the floor

The floor turned out **not to bind**: −30, −35 and −40 all select the *same* design, because once
candidates are ranked by the **device metric** rather than by Kd, the optimiser picks a strong
stem on its own. P4 (a monotone fall in off-target count as the floor rises) is therefore
**untestable here** — honestly reported as degenerate rather than dressed up.

> **R62 ranked by Kd. Kd rewards a weak stem, because a weak stem is cheap to open.** The device
> metric does not have that pathology, because a weak stem also leaks. The liability was an
> artifact of the objective function, and changing the objective removed it.

**P3 is supported:** the rescue costs affinity — Kd worsens by ~9.0e+03× and ~5.2e+07×.

## The cost that must be stated with the rescue

The rescued designs have **invade_wt 0.9641 and 0.9170** — the wild type opens them too
(invasion ratio 1.04 and 1.09). So the rescue moved both sensors from **invasion** discrimination
(the direct structural readout) to **loading** discrimination, which rests entirely on the
equilibrium binding model — the one part of this pipeline with a measured artifact.

Mechanism split of the final 15: **8 invasion-discriminating, 7 loading-discriminating.**

That is the trade, and it is why R67 exists: with a 40-nt sensor the trigger saturates even a
−62 kcal/mol stem, so both alleles open it. R67 asks whether the middle ground exists.

## Honest ceiling

* CDS only; UTRs and non-coding RNA still unscreened. 12-nt seed scope as in R65.
* The floor is applied to the top 400 candidates by duplex ΔΔG, not exhaustively.
* Expression is not weighted.
