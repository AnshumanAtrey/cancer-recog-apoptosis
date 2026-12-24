# RUNG-45 — Auditing RUNG-24's delivery threshold f\*

**Script:** `scripts/80_delivery_threshold_audit.py` · **Result:** `rung45_delivery_audit.json` · **Figure:** `rung45_delivery_audit.png`
**Log:** `runs/logs/rung45_delivery_audit_20261224T221638Z_5178775.log`

---

## Why this rung exists

While composing RUNG-44 I re-read RUNG-24's sweep and found it **non-monotonic**: at p_wave=0.85,
P(clear) *fell* from 0.867 at f=0.0005 to 0.700 at f=0.001 — more delivery, less clearance. That
cannot be true of a percolation model. I reported it and refused to build on it. This rung
settles it, because RUNG-44's dual-AAV escape route depends on f\* being a real quantity.

## S1 — reproduce before criticising

The audit re-runs RUNG-24 with its own seeds and reps. All 18 sweep points come out
**bit-for-bit identical**. So the anomaly is in the published run, not in my reading of it.

## S2 — is the inversion real? **NOISE**

Re-run at **reps=400** with independent `SeedSequence` streams and Wilson 95% CIs:

> **NOISE — no inversion survives a 95% CI at this rep count; RUNG-24's non-monotonicity was an
> artifact of reps=30 on arithmetically-derived, correlated seeds.**

RUNG-24 derived its seeds arithmetically, so neighbouring sweep points shared random structure and
their differences were not independent. At 30 reps that manufactured a clean-looking inversion.

## S3 — the bigger problem: **there is no threshold at all**

Sweeping the seed **count** k directly (k = 1 … 320, i.e. f = 0.00043 … 0.139, three orders of
magnitude, 300 reps/point):

| p_wave | P(clear) at k=1 | at k=320 | range across the whole sweep |
|---|---:|---:|---|
| 0.85 | 0.773 | 0.753 | ~0.70 – 0.77, **flat** |
| 0.92 | 0.890 | 0.907 | ~0.87 – 0.91, **flat** |
| 0.98 | 0.887 | 0.867 | ~0.87 – 0.91, **flat** |

`f_star_interval` comes back as **[None, 0.000434]** at *every* p_wave: even the smallest k tested
— **one seeded cell in 2,304** — already clears ≥50% of the time.

**So f\* was never a meaningful quantity.** RUNG-24's headline — "below f\* the wave dies, above it
percolates" — describes behaviour this simulation never exhibits. A 320× increase in seeding moves
P(clear) by less than the CI width. The model has no percolation transition in the tested range.

RUNG-48 diagnosed *why*: the tumour is one connected blob, and RUNG-24's regrowth rule actively
**restores** connectivity (16 separated foci merge into 1 by step ~20, while the wave needs ~67).
A contact wave on a connected mass reaches everything from any single starting cell, so seeding
density cannot matter.

**Second observation, easy to miss:** the plateau sits at **~0.89, not 1.0**. About **11% of
tumours fail to clear no matter how much you deliver.** Those failures are driven by something
other than delivery — in this model, regrowth outrunning the front. Delivery is simply not the
limiting factor here.

## S4 — what RUNG-44 wanted, and why it does not hold

The script computes the dual-AAV co-transduction requirement:

> p² ≥ 0.000434 → **each vector must independently reach ≥ 2.08% of tumour cells**

**This number must not be quoted on its own.** It is derived from `f_star_upper`, which is an
*upper bound on a threshold that does not exist* — it is simply the smallest seeding tested. The
true requirement in this model is lower still, and the model cannot resolve it.

**Consequence: RUNG-24 cannot validate RUNG-44's dual-AAV escape route.** That question is open,
not answered. ⚠️ The committed JSON's `meaning` string states the 2.08% without this caveat; it is
left unedited as the raw record, and `scripts/80_delivery_threshold_audit.py` has been amended so a
future run emits the caveat inline.

## What this changes

- RUNG-24's **anomaly** is explained: noise from correlated seeds at low reps.
- RUNG-24's **headline** does not survive: there is no threshold to be above or below.
- Any downstream claim resting on f\* — including RUNG-36's "delivery ⊥ kill above p_c" framing —
  needs re-deriving on a model that actually has a transition.
- **A real delivery threshold needs a geometry the wave cannot trivially traverse.** RUNG-48 shows
  that disconnected foci are the right idea but that RUNG-24's regrowth re-merges them, so the
  model must change, not just its initial condition.

## CEILING

- Everything inherits RUNG-24's 2D lattice CA and its kinetics; this rung audits that model, it
  does not replace it.
- "No threshold **in the tested range**" (k = 1…320 of 2,304 cells, p_wave 0.85/0.92/0.98). A
  transition below one seeded cell is not resolvable on a 2,304-cell lattice.
- Wilson 95% CIs at 300–400 reps; differences smaller than ~±0.05 are not resolvable.
- S1's reproduction confirms the *computation*, not the *modelling assumptions*.
