# RUNG-62 — longer sensors buy the affinity a mammalian cell needs: 8/16

**Script:** `scripts/98_affinity_scaled_design.py` · **Result:** `rung62_affinity_design.json`

---

## Why this rung exists

R59 found the constraint nothing before it could see: **11/15 designs have Kd > 100 nM** against a
target at ~83 pM, and the cause is that a mammalian cell is ~2000× an *E. coli*, so a bacterially
tuned toehold switch sits three orders of magnitude below its design concentration.

That has an obvious lever the whole arc had left untouched. **R27b fixed the window at 23 nt; R55
and R61 swept only 19–25.** Binding free energy grows roughly linearly with base pairs, so Kd falls
roughly **exponentially** with sensor length. Nothing was stopping a longer sensor except an
inherited default — and R51 already showed discrimination (ΔΔG) is **flat** across 9–29 nt, so the
affinity should come close to free.

## P1 confirmed — Kd falls with length

KRAS G12D, perfect complement, toehold 10:

| window nt | ΔG(S:MUT) | Kd (M) |
|---:|---:|---:|
| 19 | −20.84 | 2.06e-15 |
| 25 | −20.19 | 5.90e-15 |
| **30** | **−25.18** | **1.80e-18** |
| 35 | −25.14 | 1.94e-18 |
| 45 | −22.17 | 2.37e-16 |

P4 checked explicitly: **ON does not collapse** anywhere in 19–45 nt.

## Result — 8/16 clean AND accessible AND loadable

Three objectives at once, the first rung in this arc to carry all of them.

| | count |
|---|---:|
| R59 (R61 designs, 19–25 nt, occupancy applied) | 4/15 |
| **R62 (25–45 nt, all three objectives)** | **8/16** |

Usable: BRAF V600E, EGFR L858R, KRAS G12C, KRAS G13D, NRAS Q61K, NRAS Q61R, PIK3CA H1047R,
TP53 R248W.

The affinity gains are large — EGFR L858R goes from Kd 8.6e-07 (R59) to **3.7e-21**; BRAF V600E from
1.1e-03 to **9.5e-12**.

## The discrimination/affinity trade is the real structure of this problem

A **perfect complement** binds at femtomolar. The **deliberate mismatch** that creates
discrimination costs 4–7 orders of magnitude of affinity. That is the whole design tension in one
sentence, and it is why neither objective alone produces a device.

## Cargo — longer sensors are not free, but they fit

Switch cassette 61–106 bp each; two for an AND-gate = **212 bp**. R44's budget is 4,700 bp and
R52's toehold-only circuit was 2,696 bp, leaving **2,004 bp headroom**. **Fits.**

## This 8/16 is a LOWER BOUND, and the coverage consequence is bad

The search was capped (`MAX_EVAL_PER_DRIVER = 900`, several drivers hit the cap) on a coarse grid —
offset step 2, four toeholds, five lengths. Drivers that failed may well have solutions in unsearched
space. **8/16 is not a closed negative.**

And the coverage consequence (R58) is genuinely unfavourable: the eight surviving sensors cluster in
**one mutual-exclusivity group** (six of eight are RTK/RAS/RAF), and the AND-gate needs *group
diversity*, not sensor count. Device-level coverage falls to **0.0027**, below R52's 0.0110.

**The occupancy constraint currently costs more coverage than the wobble rescue ever gained.** That
is the honest state of this arc, and closing it is the next job — not a claim that it is closed.

## Ceiling

* Equilibrium occupancy; kinetics scale differently with length and are **not** covered here.
* Longer sensors have more opportunity for transcriptome off-targets — not modelled anywhere in
  this arc.
* Search is capped and coarse; see above.
