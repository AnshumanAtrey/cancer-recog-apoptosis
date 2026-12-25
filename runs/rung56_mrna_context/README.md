# RUNG-56 — the mRNA-context filter, and two ways I got its threshold wrong

**Script:** `scripts/92_mrna_context_accessibility.py` · **Result:** `rung56_mrna_context.json`
**Log:** `runs/logs/rung56_mrna_context_20261225T032211Z_2515c89.log`

---

## Why this rung exists

R53, R54 and R55 all model the trigger as a free 19–25 nt oligo. In a cell it is a short stretch
buried inside a full-length mRNA with its own structure. If the chosen window is sequestered, the
switch never sees it — no matter how well it discriminates against a naked oligo.

This matters **more** after R55, not less: R55 chose windows purely by switch performance, with no
term for whether the window is reachable. So it could have optimised into buried sites and never
noticed.

## The method correction (recorded, not quietly fixed)

The first version required the **entire** window to be unpaired, against an absolute bar of 0.01.
It returned **1/16**. That number was an artifact, in two independent ways — and this script's own
C1 control is what exposed both:

1. **Mechanistically wrong.** Toehold-mediated strand displacement does not need the whole target
   site open. It needs the **toehold-binding subsequence** accessible for nucleation; branch
   migration displaces the rest. That is the entire point of the mechanism. Demanding a fully
   unpaired window tests a process the device does not use.
2. **Mis-calibrated bar.** C1 measured the distribution across the TP53 CDS: median 2.8e-05,
   **95th percentile 1.9e-02**. A bar of 0.01 sits *above the 95th percentile of every window in
   the transcript* — it rejects almost any target site in any gene. A threshold that fails ~95% of
   all possible windows measures the threshold, not the design.

Corrected to **toehold-site accessibility**, judged both absolutely (≥ 0.05) and against the
distribution the same transcript offers (≥ p50): **5/16**.

## Result

| criterion | count |
|---|---:|
| clean at switch level (R55) | 15/16 |
| toehold site accessible (corrected criterion) | **5/16** |
| whole window unpaired (conservative lower bound, the first run's bar) | 1/16 |

Accessible: IDH1 R132C, IDH1 R132H, NRAS Q61K, NRAS Q61R, PIK3CA E545K.

All four KRAS drivers sit at the **1.2nd–1.4th percentile** of their own transcript.

## But this number is also wrong — see R61

**5/16 is still not a result about the biology.** It is what always happens when you optimise one
objective and then measure a second you never optimised. The direct check:

| | toehold accessibility |
|---|---:|
| R55's chosen KRAS G12D site | 4.6e-05 (1.4th percentile) |
| best site **containing the same mutated base**, same design space | **2.3e-01 (~92nd percentile)** |

A factor of ~5,000, available inside the space R55 already had. The KRAS codon-12 region genuinely
is a structural valley (7-nt accessibility ~2e-06 at nt 30–37) — but a 19-nt window containing c.35
can place its toehold at nt 45–51, one of the most open sites in the whole transcript.

**R61 searches both objectives together and recovers 15/16.** This rung's 5/16 should be cited only
as "what a post-hoc filter does to discrimination-only designs", never as the device-level number.

## Stage 3 — the start codon

R53 deliberately measured stem opening rather than start-codon exposure, and said so. Checked here:
**13/15 designs leave the AUG unpaired in the closed state.**

That is **not a bug** — the mammalian design puts the Kozak/AUG in a 3′ tail *outside* the stem on
purpose, and 43S scanning is blocked by the upstream hairpin whether or not the AUG is paired. What
it does establish is that stem opening is the correct readout and AUG pairing is **not** an
independent confirmation of it.

## Controls

| control | result |
|---|---|
| C1 metric discriminates (not flat) | 2.2e+06× dynamic range ✅ |
| C2 stable across plfold parameters | mean rank drift 2.44 of 16 ✅ |
| C3 one base does not reorganise the transcript | median log10(MUT/WT) −0.016 ✅ |

## Ceiling

* **CDS only** — no 5′/3′ UTRs, which change the global fold.
* RNAplfold is an **equilibrium** local model. Real mRNA is translated, helicase-scanned and
  RBP-bound, all of which **open** structure — so this is a conservative (pessimistic) estimate.
* No pseudoknots, no co-transcriptional folding.
