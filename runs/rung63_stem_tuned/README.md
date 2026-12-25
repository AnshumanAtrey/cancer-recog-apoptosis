# RUNG-63 — the stem is the discrimination threshold, and the discrimination relocates rather than vanishes

**Script:** `scripts/99_stem_tuned_group_diverse.py` · **Result:** `rung63_stem_tuned.json`
**Log:** `runs/logs/rung63_stem_tuned_20261225T051017Z_9677c5c.log`

---

## The target, and why it is six drivers and not sixteen

R58 showed the coverage collapse is **structural**. R62's eight survivors sat in three groups,
lopsided — RTK_RAS_RAF 6, PI3K 1, TP53 1, **IDH 0** — and the AND-gate only fires on two hotspots
from **different** mutual-exclusivity groups. A seventh RAS sensor is worth nearly nothing; one IDH
sensor is worth a disease, because R52 measured low-grade glioma at exactly 0.0000 without one.

So: the six group-diverse drivers R62 could not load.

## The axis, and the prediction that was wrong

Occupancy is set by `dG_net = duplex gain − hairpin opening cost`. Every rung from R53 to R62
attacked only the first term, by changing the **sensor** — which is also what carries specificity.
That is why R62 reads as a hard trade.

The second term had an untouched knob: the stem strand `b` has been the exact reverse complement
of `b*` since R53. Mismatching it weakens the hairpin and lowers the opening cost. **P2** predicted
that this leaves the sensor, and therefore the discrimination, untouched — two independent levers.

### P2 is refuted, and the refutation is the finding

| stem mm | hairpin ΔG | closed | inv MUT | inv WT | **disc** | ΔG net |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | −28.20 | 0.994 | 0.955 | 0.067 | **0.888** | −5.65 |
| 1 | −23.80 | 0.914 | 0.987 | 0.986 | **0.000** | −12.95 |
| 2 | −18.90 | 0.821 | 0.987 | 0.986 | 0.000 | −14.06 |
| 3 | −12.80 | 0.726 | 0.987 | 0.987 | 0.000 | −23.47 |

One mismatch takes discrimination from 0.888 to **0.000**. The stem **is** the discrimination
threshold — weaken it and the **wild type** wins the displacement race too. This is R55's
saturation result arriving from the other direction, and it should have been predicted.

## C5 — but the discrimination did not vanish, it moved

| stem mm | occupancy ratio | invasion ratio | **total** | ΔG net |
|---:|---:|---:|---:|---:|
| 0 | 14.4 | 14.2 | **205.1** | −5.65 |
| 1 | 205.0 | 1.0 | **205.1** | −12.95 |
| 2 | 205.1 | 1.0 | **205.1** | −14.06 |
| 3 | 205.1 | 1.0 | **205.1** | −23.47 |

The device metric is `ON/LEAK = occupancy × invasion`. The product is conserved to four significant
figures while absolute affinity improves by **17.8 kcal/mol**. The stem lever trades invasion
discrimination for occupancy discrimination at **1:1**, and the affinity is free.

**This was nearly thrown away.** The first run's stage-B filter required `invade_wt <= 0.20` — an
invasion-layer bar applied to a regime where the signal had moved to occupancy — and returned
"scored 0" for every driver. Third instance of the same mistake in this arc.

## C6 — the control that decides whether any of it is real

The occupancy term compares binding to two **different** sequences, so part of it is a property of
the windows, not the design. Eight **scrambled** sensors on TP53 R273H:

> occupancy ratios **29× to 483×**, median **68×**, where a sound metric must give ~1.

The cause is specific and physical: R273H is G>A, so the **wild-type** window carries an extra G,
folds on itself more, and pays a larger opening penalty against *any* sensor. That is an artifact of
an **excised** window — the real transcript's accessibility is what R56/R61 already measure — so
counting it here double-counts it. A sign-flip control passes (an rc(WT) sensor correctly prefers
WT at 7.7e-03), so there is real signal underneath the bias.

Every ratio is divided by its own measured null, and the null is **floored at 1.0**: it may penalise
inflation but never reward a headwind. Without that floor KRAS G12V read **71,041:1** on a raw
ratio of 5.8.

| driver | raw | null | **corrected** | verdict |
|---|---:|---:|---:|---|
| IDH1 R132C | 13211.7 | 18.7 | **706.5** | usable |
| TP53 R273H | 8487.1 | 16.4 | **516.1** | usable |
| IDH1 R132H | 7253.2 | 28.9 | **251.1** | usable |
| PIK3CA E545K | 94.4 | 1.8 | **52.3** | usable |
| TP53 R248Q | 56.3 | 1.6 | **35.9** | usable |
| TP53 R175H | 14.0 | 3.6 | **3.9** | **fails** |

**5/6, not 6/6.** The nulls range 1.6–28.9, so a single global constant would have been wrong —
the per-design null was necessary.

## Honest ceiling

* **The survivors discriminate at the LOADING step, not the invasion step** (invasion ratio ~1.0).
  That is a weaker safety posture than R55/R61's designs, which stay **shut** on the wild type:
  here the switch opens on whatever it binds and is protected only by binding the mutant far more
  often. Said plainly rather than buried.
* Equilibrium occupancy; R57's kinetic analysis has **not** been re-run on these designs, and a
  mismatched stem migrates differently.
* The null is a median over 8 scrambles per design, not an exhaustive null distribution.
* TP53 R175H is now the only unrecovered group-diverse driver, and TP53 R273H — which failed R55
  and R61 — is recovered only by the loading mechanism.
