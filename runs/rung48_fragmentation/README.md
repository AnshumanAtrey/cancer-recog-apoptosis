# RUNG-48 — Why does the delivery model show no threshold? Test the assumption, don't assert it

**Script:** `scripts/83_fragmentation_threshold.py` · **Result:** `rung48_fragmentation.json`
**Log:** `runs/logs/rung48_fragmentation_*.log`

---

## Why this rung exists

RUNG-45 found P(clear) **flat** from 1 seeded cell to 230 — apparently "delivery is free". That is
exactly the conclusion RUNG-44 needed, and therefore exactly the one to distrust (rule 5: verify a
convenient result at least as hard as an inconvenient one). A model that says one cell suffices is
more likely describing **its own geometry** than tumour biology.

**Hypothesis:** RUNG-24 grows its tumour from one seed, producing a **single connected blob**. A
contact-spreading wave on a connected blob reaches everything from any starting point, so seeding
density cannot matter. Break connectivity and the threshold should return — and in a specific,
falsifiable form: a wave cannot jump between disconnected foci, so clearing F foci requires seeds in
all F, which is a **coupon-collector** problem with a closed form to check against.

**Pre-registered before running:** F=1 flat; F>1 shows a threshold moving right as F grows; the
measured curve tracks the coupon-collector curve. *If F>1 stays flat, the hypothesis is wrong.*

## First attempt: refuted — and the reason was the finding

With RUNG-24's dynamics unchanged, **P(clear) stayed ~1.000 at every F and every k**, including
16 disconnected foci with a single seed. That is impossible for a contact wave — 15 foci should
survive untouched. Rule 5's biological-sanity tripwire: **can't-be-true ⇒ a bug, not a result.**

Replaying one episode step by step found it immediately:

```
start:    alive= 2620  components=16
step   5: alive= 6228  components=16
step  20: alive=12805  components=1     <-- foci have MERGED
step  67: alive=    0  cleared
```

**RUNG-24's regrowth rule fills empty space, so the foci grow into each other and merge by step ~20,
while the wave needs ~67.** The tumour re-connects faster than the wave travels. A "fragmented"
tumour is never fragmented during the episode, so the hypothesis was **untestable as written** —
my experimental design was wrong, not the hypothesis.

(The grower also had a real bug, caught before any of this: from a single starting cell there is a
~10% chance no neighbour is drawn on the first step, and `break` then killed the focus permanently,
silently producing a **one-cell "tumour"**. Visible only at F=1, where no second focus masks it.)

## Second attempt: isolate the variable — **CONFIRMED**

Two arms, identical in every other respect:

| | regrow ON (RUNG-24 unchanged) | regrow OFF (foci stay disconnected) |
|---|---|---|
| F=1 | ~1.000 at all k | ~1.000 at all k |
| F=4 | ~1.000 at all k | **0.000 → 1.000** across k |
| F=9 | ~1.000 at all k | **0.000 → 0.995** across k |
| F=16 | ~1.000 at all k | **0.000 → 0.765** across k |

**k\*** (smallest seed count whose CI clears 0.5): **1 → 8 → 32 → 64** for **1 → 4 → 9 → 16 foci.**

And it is not merely a trend — it is the closed form:

| foci | k | measured | coupon-collector |
|---:|---:|---:|---:|
| 4 | 4 | 0.075 | 0.094 |
| 4 | 8 | 0.600 | 0.623 |
| 4 | 16 | 0.960 | 0.960 |
| 9 | 16 | 0.170 | 0.161 |
| 9 | 32 | 0.785 | 0.804 |
| 9 | 64 | 0.995 | 0.995 |
| 16 | 32 | 0.070 | 0.073 |
| 16 | 64 | 0.765 | 0.765 |

**Maximum absolute deviation: 0.023 across all 28 points.** Clearance probability *is* the
probability that every focus receives at least one seed.

## What this means

1. **RUNG-45's "delivery is free" is an artifact of geometry**, and of two compounding causes:
   RUNG-24 only ever grew one blob, **and** its regrowth would have re-merged any others.
2. **The delivery requirement is set by the NUMBER OF DISCONNECTED FOCI** — not by tumour size and
   not by seeding density. That is the clinically relevant quantity, and it is the one RUNG-24
   assumed away.
3. **Consequence for RUNG-44's dual-AAV route:** co-transduction at p² must succeed in **every
   focus**. "p² is small but non-zero" is *not* sufficient on a metastatic tumour — the requirement
   scales with focus count. This is a harder bar than RUNG-44 assumed, not an easier one.
4. **The answer for real tissue lies BETWEEN the two arms.** Real bystander signalling has finite
   but non-zero range (gap junctions, soluble factors, immune relay — RUNG-12p/36), so real tumours
   are neither perfectly re-connecting nor perfectly isolated. **This rung brackets the answer; it
   does not pinpoint it.**

## CEILING

- Still RUNG-24's 2D lattice CA and kinetics — this rung changes **only** connectivity and the
  regrowth switch, and inherits every other ceiling unchanged.
- `regrow OFF` is a **bracket, not a tumour**: real tumours do regrow. It isolates the variable; it
  is not a claim about tissue.
- Foci are **equal-sized** and on a regular grid. Real metastatic burden is heavy-tailed in focus
  size, which makes the coupon-collector requirement **harder** (a seed landing in the big focus is
  wasted on the small ones).
- Seeds are placed uniformly over tumour **cells**, so bigger foci attract proportionally more
  seeds. Real biodistribution is perfusion-weighted and less uniform still.
- p_wave fixed at 0.92; the F-dependence was not re-swept across coupling strengths.
- The early-exit optimisation (stop when the front dies with regrowth off) was verified to leave
  results **identical** to the pre-optimisation run on every overlapping point.
