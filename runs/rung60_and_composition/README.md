# RUNG-60 — R40's correlation assumption, measured instead of assumed

**Script:** `scripts/96_and_gate_composition.py` · **Result:** `rung60_and_composition.json`
**Log:** `runs/logs/rung60_and_composition_20261225T041534Z_2515c89.log`

---

## The assumption this tests

R40's verdict is one of the most consequential statements in the project:

> "INDEPENDENCE, not individual cleanliness, is the currency of an AND-gate … The mutation-sensors
> that carry our recognition all read the SAME signal class, so their leaks are **plausibly
> CORRELATED**; stacking three of them does NOT give the independent N=3 that R38 requires"

That is what sends the design toward a microenvironment sniffer as the third input. But the word is
**plausibly**. R40 did not measure the correlation — it could not, because there was no switch-level
model of a sensor's leak. R55 built one.

Two switches sensing different mutations in different genes share no sequence, so they can only
correlate through a **shared cell-state variable**. Swept here: temperature 33–41 °C and relative
ionic strength 0.7–1.3.

## Result — the leaks correlate in sign, and it does not matter

| quantity | value |
|---|---:|
| same-driver positive control (C3) | r = **+1.000** |
| different-driver AND-pairs, median r | **−0.756** |
| **joint-leak inflation vs independence** | **0.999×** |
| median relative leak fluctuation | **0.17% of the mean** |

## Which statistic decides this — and my first verdict used the wrong one

The first cut gated on \|median r\| and concluded **R40 was supported**, while its own inflation
figure said **0.999×**. That was wrong. Pearson r is **scale-free**: it reports the *shape* of a
fluctuation, not its size. What an AND-gate cares about is

```
E[leak_A · leak_B] / (E[leak_A] · E[leak_B])  =  1 + r · (sd_A/mu_A) · (sd_B/mu_B)
```

With fluctuations at ~0.2% of the mean, a correlation of ±1 moves the composed leak by ~1e-5. The
correlations are also **bimodal** (+0.99 and −0.97), so a median of −0.756 does not describe a
coherent "they move together" in the first place.

**A large r on a tiny wiggle does not make an AND-gate leakier.**

## Verdict — R40 narrowed, not overturned

R40's correlation assumption is **not supported for thermodynamic shared modes**. The composed gate
leak is indistinguishable from the independent product.

This **narrows** R40 rather than overturning it. Copy number, transcription rate and RBP load are
shared modes this model cannot represent and remain possible sources of real coupling. What it does
remove is *"they read the same signal class"* as a sufficient reason to assume correlation —
**signal class is not a coupling mechanism.**

## Best real AND-pair

**BRAF V600E + PIK3CA H1047R** — joint kill 0.866, joint leak 2.43e-03, therapeutic index **356**.

## Ceiling

Only temperature and ionic strength are representable in a nearest-neighbour thermodynamic model.
Copy number, transcription-rate fluctuation, RBP load and global translation state are **not**
modelled. This rung rules out *thermodynamic* coupling of the leaks; it does **not** establish full
statistical independence in a cell, and must not be cited as if it did.
