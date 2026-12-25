# RUNG-61 — optimise discrimination AND accessibility together: 15/16

**Script:** `scripts/97_joint_design_optimization.py` · **Result:** `rung61_joint_design.json`
**Log:** console in run; see `runs/logs/` for the rung-62 chain that consumes it

---

## Why this rung exists: R56's negative was my search, not the biology

R55 optimised **one** objective, switch-level discrimination. R56 then applied accessibility as a
**post-hoc filter** and reported that 10 of 15 clean designs sit on poorly accessible sites.

Read naively that is brutal — most of the device set unreachable in the real transcript. It is not a
result. It is what always happens when you optimise one objective and measure a second one you never
optimised. The direct check, on KRAS:

| | toehold accessibility |
|---|---:|
| R55's chosen KRAS G12D site | 4.6e-05 (1.4th percentile) |
| best site containing the same mutated base, **same design space** | **2.3e-01 (~92nd percentile)** |

~5,000×, available inside the space R55 already had. R55 never found it because nothing in its
objective rewarded looking.

## The inversion that makes this cheap

Accessibility is an **O(1) table lookup** (one fold per transcript). A switch evaluation costs ~8 ms.
So accessible sites are found **first**, by lookup across the whole design space, and the expensive
switch evaluation runs only on configurations that already clear the accessibility bar. Same space
as R55, a fraction of the cost, both objectives scored.

## Result — 15/16 jointly acceptable

**Clean AND accessible: 15/16.** Only TP53 R273H has no jointly acceptable design — the same driver
R55 could not solve, now failing for the second time in an independent search.

| | count |
|---|---:|
| R55 — discrimination only | 15/16 |
| R56 — R55's picks, filtered afterwards | 5/16 |
| **R61 — both objectives, searched together** | **15/16** |

### The trade is real and it is paid

C4 required the joint optimum to cost discrimination *somewhere*, or the two objectives were never
in tension and the scoring is wrong. It passed — largest price **BRAF V600E, −0.226**.

KRAS G12D is the clearest case:

| | discrimination | toehold accessibility |
|---|---:|---:|
| R55 (discrimination only) | 0.998 | 4.6e-05 |
| R61 (joint) | 0.827 | **2.244e-01** |

A 4,900× accessibility gain for a discrimination cost that keeps it comfortably clean.

### KRAS is genuinely constrained — but not blocked

KRAS drivers have only **3–4 accessible sites** in the whole space (vs 384 for IDH1 R132H, 604 for
NRAS Q61K). The codon-12 structural valley is real. It just is not fatal.

## Controls

| control | result |
|---|---|
| C1 re-scoring an R55 config reproduces it exactly | ✅ |
| C2 closedness + scramble on every reported design | ✅ |
| C4 the joint optimum costs discrimination somewhere | ✅ (BRAF −0.226) |

## Ceiling

* CDS context only; equilibrium local folding.
* Switch and target mRNA are folded **independently** and combined — a full treatment would fold
  them as one system.
* The Pareto front covers the two **modelled** objectives. Occupancy at cellular concentration is
  **not** in it — R59 found that to be the binding constraint, and R62 adds it.
* No transcriptome-wide off-target term, no synthesis constraints.
