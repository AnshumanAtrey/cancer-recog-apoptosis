# Project STATUS — recognition-gated cancer self-apoptosis (one-page map)

**Goal:** a system that fires (kills) ONLY in cancer cells, never normal — discrimination by the cell's
own driver *mutation*. Two "keys" that recognize the mutation, then trigger death.

## The core safety logic (normal vs cancer) — TESTED
- **Expression/antigen LEVEL leaks** into normal cells (RUNG-23) → we do NOT rely on "more antigen."
- **The somatic MUTATION is the only tumour-exclusive signal** → both keys gate on the mutation, so the
  system is "tumour-exclusive by construction" (normal cells lack the mutation). (RUNG-27b)
- Per-cell gate safety quantified (RUNG-7 → grounded by RUNG-8 HLA data → RUNG-12 q_n ≤ 0.02 per handle).

## Pipeline status
| Layer | What | Status |
|---|---|---|
| **Recognition BASIS** (what distinguishes cancer) | driver mutations are addressable + tumour-exclusive | ✅ TESTED (R5/6/7/8/11/12/23/27a) |
| **Internal key** (intracellular mutation-sensing AND-gate self-destruct) | RNA toehold + allele-specific CRISPR | ✅ DONE — **7/7 wobble drivers DNA-addressable** (R27b/c/d). Build the AND-gate from **orthogonal modalities** (mutation + 2-HG R33 + microenvironment R40), not same-modality stacks — independence is the currency (R40) |
| **External key** (de novo pMHC binder = immune-route recognizer) | design a binder that's mutation-specific | ⏳ PXDesign BOUNDED (all 4 targets, 0 dual-oracle passers: IDH1/BRAF NULL; PIK3CA 1 single-oracle; KRAS 0/80). **ODesign (the different-generator lever) now GENERATES** — 50 KRAS-G12D binders, 44/50 docked on the mutation (R30b). **R30c (2026-12-23) ran the AF2-IG half of the discrimination test: 0/8 — but nothing binds EITHER state** (MUT pae 26–29 vs bar 10, iptm 0.11–0.20, plddt ~60), so discrimination is **unmeasurable from that oracle**, NOT refuted; v2's WT-gate was removed so WT numbers exist now. **R30c AnewFold (2026-12-24, third oracle, MSA+templates on) resolved it: the binder DOES NOT ENGAGE in either state** — chain-pair C↔B 0.04–0.09, C↔A 0.08–0.16, against a **built-in positive control A↔B (native pMHC) of 0.91–0.95 in every fold**, so this is not oracle blindness. Two independent evaluators now agree. Protenix half PENDING for formal closure. Until then, and on this evidence, the internal key carries recognition |
| **Effector / KILL-COUPLING** (recognition → death) | recognizer × N → AND-gate → apoptosis (iCasp9-class) | ✅ LOGIC DESIGNED (R34) + ⚠️ MARGIN CORRECTED (R35) — kill-coupling logic holds, but headline TI ~10¹⁰ was optimistic (assumed graded leak). Under all-or-none leak: N=2→~2.5×10⁻³ (ρ=0), →5×10⁻² (ρ→1). **Conditional** on leak amplitude + **duration**≪commit-time + **correlation ρ→0** + **N≥3**. #1 wet measurement: leak correlation in stressed normal cells |
| **Delivery / tumour-clearance** (does a partial seed clear the tumour?) | seed fraction f → bystander wave (percolation) | ✅ MODELLED (R36) — **delivery⊥kill IF the wave is super-critical**: above p_c a 5% seed clears ~99% & min-delivery collapses ~3 orders; partial kill clears ONLY if super-critical (validates R35's escape hatch). Resistance caps clearance at ~1−r → needs R21 agnostic 2nd killer. 3D more forgiving. Residual = the wave-coupling potency b (wet) |
| **Wave CONTAINMENT** (does the wave stay in the tumour?) | recognition-gated bystander (b_t super-, b_n sub-critical) | ⚠️ CONDITIONAL (R37) — an UNGATED super-critical wave kills ~99.8% of normal tissue by **boundary spillover alone** (even at zero leak). Safe ONLY if the bystander signal is **recognition-gated**: b_n well below p_c. The wave **amplifies** the R35 leak by the normal-tissue cluster size → tightens R35's leak target. **2nd load-bearing residual** (beside leak-correlation) |
| **END-TO-END SAFETY ENVELOPE** (is the whole thing safe + curative?) | compose molecular leak × wave × delivery | ✅ ENVELOPE (R38) — tissue false-death = **(R35 leak)×(R37 amplification)×(delivery footprint)**, residuals MULTIPLY (~7600× grid span). Safe+curative region = **N≥3 + transient + uncorrelated leak + tight gate + localised delivery**; best 1.5×10⁻⁵ (N=4→<10⁻⁶). Delivery localisation = a safety lever too. "Safe enough" = product of 4 measurable numbers × footprint |
| **SYSTEMIC REACH / METASTASES** (local cure or whole-body cure?) | immunogenic cell death → abscopal immunity | ✅ TESTED (R39, Shriya's H7) — the bystander wave is LOCAL; reaching untreated metastases needs **immunogenic** death (ICD), not clean apoptosis. Tolerogenic→local-only (metastases regrow); immunogenic-above-threshold→**abscopal cure**; heavy immunosuppression→needs R21 NK/checkpoint. **DESIGN REQ: engineer the kill for ICD.** 3rd clearance layer (wave R36 + ICD-immunity R39 + NK R21) |
| **RESISTANCE / EVOLUTIONARY ESCAPE** (does the tumour evolve around the kill?) | escape race + agnostic cross-kill + collateral trap (H10) | ⚠️→✅ ANSWERED (R19/R21/R42) — the bare kill escapes at clinical size (R19, L=μ·N0); the **resistance-AGNOSTIC 2nd killer (R21 NK/wave) is the robust closer** (T+NK+wave 100%). The H10 **collateral-sensitivity trap (R42)** closes the *coupled* escape (curable-ceiling ×1/p_decouple, analytic-validated) but is **blind to the DECOUPLING escape** (new residual **p_decouple**) and **efficacy-dominated by the agnostic killer** at equal budget → a toxicity-sparing COMPLEMENT, not the answer. Robust resistance = R21 + R22 multi-target essential drivers; sharpen by recognising the **driver mutation itself** (min p_decouple) |

## 🛡️ SAFETY SCREEN AND THE TRADE IT EXPOSES (R65/R66/R67)

The RNA arm had **never been screened for off-targets.** R31b did it for the CRISPR guides; every
rung from R53 to R64 asked only whether a sensor tells the mutant allele from the wild-type allele
*of its own gene*. An off-target hit fires the apoptosis gate in a cell with no cancer mutation at
all, and no amount of allele discrimination protects against that.

| | finding |
|---|---|
| **R65 — off-target screen** | ⚠️ **13/15 clean, 2 dangerous.** 123,845 Ensembl CDS transcripts, 148.8 Mnt; seed → energetic filter against the sensor's own hairpin → the real switch. **Positive control 15/15** (every sensor finds its own gene), so the negatives are measured, not silent. **NRAS Q61K opens 32 off-target transcripts, NRAS Q61R opens 2 — including TBX10 at invasion 0.999**, a fully opened gate on an unrelated mRNA. **The cause is one number:** those two have the weakest hairpins in the set (−16.70, −22.20 vs median −53.80) and are the only two whose hairpin is weaker than their own best off-target duplex. Both are 25-nt sensors with a 15-nt toehold — a **10-nt stem**. **R63 showed weakening the stem destroys ALLELE discrimination; R65 shows it also destroys TRANSCRIPT specificity. One element, both roles.** Deeper cause: **R62 ranked by Kd, and Kd rewards a weak stem** — the liability was selected for |
| **R66 — the rescue** | ✅ **both fixed, 0 openers, coverage restored 0.0203 → 0.0219.** C1 first: the refactored screen reproduces R65's 32 and 2 exactly before any rescue number is reported. But **the floor was not what fixed it** — −30, −35 and −40 all pick the *same* design, because ranking by the **device metric** instead of Kd selects a strong stem unaided (P4 therefore degenerate and reported as untestable). Costs affinity (Kd ~9.0e3× and ~5.2e7× worse). ⚠️ **And it downgrades the mechanism:** invade_wt 0.96 and 0.92, so both NRAS sensors moved from invasion to **loading** discrimination |
| **R67 — the gold standard** | ⚠️ **3/7, and demanding it everywhere makes things worse.** Gold = loads **and** invasion-discriminates **and** hairpin ≤ −35 **and** zero off-target openers. Found for IDH1 R132C (invR 34), NRAS Q61K (93), NRAS Q61R (1524), all off-target clean. **P3 confirmed structurally:** successes have 371–3,362 candidates in the window between "stem too soft" and "sensor saturates"; failures have 45, 39, 11 and **zero**. **TP53 R273H fails a third independent search** (0 of 992). P2 only partly supported — gold costs ratio for 2 of 3 but NRAS Q61R gains |

### The trade, stated as a decision rather than a number

| set | n | coverage | gap closed |
|---|---:|---:|---:|
| RNA12 baseline | 12 | 0.0110 | 0% |
| **off-target clean, mixed mechanism (R66)** | 15 | **0.0219** | **64.5%** |
| **gold only, invasion-discriminating (R67)** | 11 | **0.0067** | **−25.4%** |

**Demanding the most trustworthy mechanism everywhere drops coverage below the R51/R52 baseline**,
because it removes IDH1 R132H, PIK3CA E545K, TP53 R248Q and TP53 R273H and collapses group
diversity to IDH 1 · TP53 1 · PI3K 1. **The device can be broad, or it can rest entirely on its
most trustworthy mechanism — with these designs, not both.** That is a design decision for a human
to make, not a number to optimise away.

**Still unscreened:** 5′/3′ UTRs and non-coding RNA; expression weighting; sequence liabilities
(polyA signals, splice donors); R57 kinetics on the R63/R66/R67 designs.

---

## 🧬 GROUP DIVERSITY RECOVERED (R63/R64) — 1.10% → 2.19%, on ONE criterion

R58 left the arc with the occupancy constraint costing more coverage than the wobble rescue gained,
for a **structural** reason: R62's survivors sat in three lopsided groups (RTK_RAS_RAF 6, PI3K 1,
TP53 1, **IDH 0**) and an AND-gate needs two hotspots from **different** mutual-exclusivity groups.
So the target was never "more sensors" — it was the six group-diverse drivers R62 could not load.

| | finding |
|---|---|
| **R63 — the stem lever** | ✅ **5/6 recovered, including both IDH drivers.** Occupancy is `duplex gain − hairpin opening cost`; every rung since R53 attacked only the first term, by changing the **sensor**, which is also what carries specificity. The second term had an untouched knob: the stem strand has been the exact reverse complement of the sensor's stem region since R53. **The prediction that these are independent levers is REFUTED** — one stem mismatch takes discrimination 0.888 → **0.000**, because the stem *is* the discrimination threshold (R55's saturation result from the other side). ⚠️ **But the discrimination did not vanish, it RELOCATED:** occupancy × invasion is conserved to four significant figures (205.1 at every mismatch count) while absolute affinity improves **17.8 kcal/mol**. The stem trades invasion discrimination for occupancy discrimination at 1:1 and the affinity is free |
| **R63 — the null** | ⚠️ **the raw numbers were inflated and the control caught it.** The occupancy term compares binding to two *different* sequences, so part of it belongs to the windows, not the design: eight **scrambled** sensors scored 29–483× (median **68×**) where a sound metric must give ~1. Cause is specific — R273H is G>A, so the *wild-type* window carries an extra G, folds on itself more, and pays a larger opening penalty against **any** sensor; that is an artifact of an **excised** window, and R56/R61 already measure real-transcript accessibility, so counting it twice. Sign-flip control passes, so real signal sits underneath. Every ratio divided by its own measured null, floored at 1.0 (without the floor KRAS G12V read **71,041:1** on a raw 5.8). **6/6 raw → 5/6 corrected**; nulls span 1.6–28.9, so a global constant would have been wrong |
| **R64 — one criterion** | ✅ **15/16, four groups, 0.0110 → 0.0219 = 64.5% of the RNA-vs-nuclease gap.** R63 and R62 passed *different* bars, so every candidate from R61/R62/R63 was re-scored on one: closedness ≥ 0.70, invade_mut ≥ 0.50, null-corrected ON/LEAK ≥ 5.0. All R52 controls reproduce exactly (14,712 / 0.0046 / 0.0110 / 0.0279). Colorectal **0.0506 → 0.1049**; low-grade glioma 0.0389 → 0.0525; MSK-IMPACT 0.0091 → 0.0199. Only TP53 R175H fails (3.9 vs 5.0) |
| **R64 — C4** | ✅ **direct proof of the structural claim:** all **8** RTK_RAS_RAF sensors *alone* cover **0.0000**. Coverage is bought with group diversity, never with sensor count |

### The caveat that must travel with the 2.19%

**The group diversity that rescues the number comes entirely from the weaker mechanism.** The three
highest scorers — IDH1 R132C (706), TP53 R273H (516), IDH1 R132H (251) — are R63 designs with
**invasion ratio ≈ 1.0**: the switch opens on wild-type mRNA too and is protected only by binding
the mutant far more often. R61/R62 designs (invasion ratio 5–28) keep the switch **shut** on the
wild type, a strictly safer posture. So 0.0219 is ten invasion-discriminating sensors plus five
loading-discriminating ones, and the loading ones carry IDH and TP53. Five invasion designs
(BRAF 7.9, KRAS G12C 7.0 / G12D 6.1 / G13D 5.9 / G12V 5.8) sit **just above** the 5.0 bar.

**Still open:** TP53 R175H (the one unrecovered group-diverse driver); R57's kinetics never re-run
on the R63 designs; transcriptome-wide off-target screen and sequence-liability screen never done.

---

## 🔬 THE DEVICE LAYER (R55–R62) — duplex ΔΔG is not the predictor, and three new constraints

R51/R52 below are **duplex-level**. R53 showed that layer does not predict the device in **either**
direction, so the whole sensable set was re-derived at switch level and three constraints that no
earlier rung could see were added. Net: the arc below is **superseded, not extended**.

| | finding |
|---|---|
| **R55 — switch-level audit** | ✅ **15/16 clean at switch level**, and **R51's four "unrescuable" drivers are 4/4 clean** — that negative was a false negative, because R51 judged it on duplex ΔΔG and the hairpin amplifies. PIK3CA E545K has a **negative** duplex ΔΔG and still yields a clean switch. ⚠️ **It cuts both ways:** of the 9 drivers R27b/R43/R52 count as sensable, only **5/16 are clean using R27b's own design** — BRAF V600E, IDH1 R132C, NRAS Q61K/Q61R fail at switch level despite ΔΔG 3.7–6.0. **P1 confirmed: 9/9 clean non-wobble drivers needed a deliberate mismatch**, so R51's mechanism is **desaturation**, not wobble chemistry — it generalises to every driver. Penalty band 0.40–5.40, median 2.90. Closed R54's control gap (closedness never checked); R54's winners pass. **TP53 R273H — the driver R51 *rescued* — has no clean switch anywhere.** |
| **R56 — mRNA context** | ⚠️ **method-corrected twice, and the second correction is in R61.** First cut required the *whole* window unpaired against a bar of 0.01 → 1/16; its own C1 control showed that bar sits **above the 95th percentile of every window in the transcript**, and that strand displacement only needs the **toehold** accessible. Corrected → 5/16. Also established that **stem opening is the right readout**: 13/15 designs leave the AUG unpaired when closed, which is the intended mammalian architecture (AUG in a 3′ tail outside the stem), so AUG pairing is **not** independent confirmation |
| **R61 — joint design** | ✅ **15/16 clean AND accessible.** R56's 5/16 was **my search, not the biology**: R55 optimised discrimination alone, so it landed in structural valleys. KRAS G12D's chosen site had accessibility **4.6e-05 (1.4th pct)** while the best site containing the same base — **in the space R55 already had** — scores **2.3e-01 (~92nd pct)**, a **~5,000×** difference. Optimising both together recovers everything for a discrimination cost that keeps it clean (G12D 0.998→0.827). Inverting the search (accessibility is an O(1) lookup, a switch eval is 8 ms) makes it cheaper than R55 |
| **R57 — kinetics** | ✅ **both kinetic failure modes absent.** **0/15 kinetic leaks** (F2 — the mode equilibrium analysis structurally cannot see) and every migration landscape is downhill, so nothing is kinetically dead (F1). **5 designs are kinetically selective** (mutation in the toehold: BRAF **560×**, EGFR 58×, PIK3CA H1047R 30×, NRAS Q61R 19×, IDH1 R132H 4×); **10 are purely thermodynamic** — both alleles nucleate **identically** (ΔG_nuc gap exactly 0.00) and all selectivity sits in branch migration. All KRAS and TP53 designs are in the second class. Sitting in the toehold is **necessary but not sufficient**: a wobble there can cost nucleation nothing |
| **R60 — AND composition** | ✅ **R40's correlation assumption is NOT supported for thermodynamic shared modes** — and R40 said "**plausibly** correlated", never measured it. Joint-leak inflation vs independence: **0.999×**. The leaks *do* correlate in sign (median r −0.756) but fluctuations are **0.17% of the mean**, and inflation = 1 + r·(sd/μ)·(sd/μ), so a large r on a tiny wiggle cannot make an AND-gate leakier. Positive control (same-driver pair) r = **+1.000**, so the instrument can see correlation. **Narrows R40, does not overturn it** — copy number, transcription rate and RBP load are unmodelled. Best real pair **BRAF V600E + PIK3CA H1047R**, therapeutic index **356** |
| **R59 — heterozygosity** | ⚠️ **a new constraint invisible to every rung before it.** Hotspots are heterozygous, so wild-type mRNA **competes**, it is not absent. Solved as a three-species equilibrium: **ON collapses 0.624 → 0.217 → 0.012** as wild-type excess goes 0 → 1:1 → 10:1. And **11/15 designs have Kd > 100 nM against a target at ~83 pM** — they never load. **Cause is a unit conversion nobody had done:** a mammalian cell is ~2 pL, an *E. coli* ~1 fL, so 100 transcript copies is **83 pM here but ~166 nM in a bacterium**. Toehold switches were tuned in bacteria; ported unchanged they sit **~2000× below** their design concentration. The invasion probability is **conditioned on the complex having formed**, so R53–R61 are structurally unable to ask this |
| **R62 — longer sensors** | ✅ **8/16 clean AND accessible AND loadable**, double R59's 4/15. R27b fixed the window at 23 nt and R55/R61 swept only 19–25; extending to 25–45 nt drops Kd by orders of magnitude (EGFR 8.6e-07 → **3.7e-21**, BRAF 1.1e-03 → **9.5e-12**) and **ON does not collapse** anywhere in range. Cargo fits: two switches = **212 bp** against **2,004 bp** headroom. **The real structure of the problem: a perfect complement binds at femtomolar; the mismatch that creates discrimination costs 4–7 orders of magnitude of affinity.** ⚠️ **Lower bound** — search was capped and coarse |
| **R58 — device coverage** | **Two honest headlines.** All four R52 controls reproduce **exactly** (14,712 / 0.0046 / 0.0110 / 0.0279). At switch level with discrimination + accessibility (R61): **0.0110 → 0.0241, closing 77.4% of the entire RNA-vs-nuclease gap** (R52 claimed 27%); CRC **0.0506 → 0.1086**. But adding R59's occupancy constraint (R62): **0.0027 — below R52's own number** |

### The binding constraint right now, stated plainly

**The occupancy constraint costs more coverage than the wobble rescue ever gained.** Not because the
sensors are bad, but for a **structural** reason: R62's eight survivors cluster in **one**
mutual-exclusivity group (6 of 8 are RTK/RAS/RAF), and the AND-gate needs **group diversity, not
sensor count**. Occupancy knocked out exactly the IDH1 and TP53 sensors that supplied the diversity.

**Highest-value next move:** recover **one** group-diverse sensor (IDH1 or TP53) that also loads.
One such partner is worth more than several more RAS-pathway sensors. R62's search was capped
(`MAX_EVAL_PER_DRIVER=900`, coarse grid), so this is **not a closed negative**.

### A pattern worth naming

Three times in this arc a strong negative turned out to be an **uncalibrated absolute threshold** on
a quantity whose natural scale had never been measured: R56's accessibility bar (above the 95th
percentile of all windows), R59's `ON ≥ 0.50` (occupancy fraction is not what an apoptosis gate runs
on), and R60's gate on |r| (scale-free statistic, wrong quantity). Each produced a dramatic
false negative. **Measure the distribution before setting the bar.**

---

## ✅ FIRST CRACK IN THE PHYSICAL LAYER (R51/R52) — the wobble becomes the tool

The whole physical layer below fails because of **one fact**: 7 of 16 drivers are **G>A**, so a
sensor complementary to the mutant carries U where the wild type has G, and **G:U is a wobble that
still stacks** → ΔΔG ≈ 0.4 vs a 2.0 bar. That one fact is what forces a nuclease into the vector,
and the nuclease is what breaks R44, R46 and R49. So it was attacked directly.

R27b's "no" is **real** — all 16 of its ΔΔG values reproduce **exactly** on ViennaRNA 2.8.0 — but it
is a no about **one sensor**: its code hard-codes `sensor = rc(mut_window)` behind a categorical veto
`rna_sensable = (not is_wobble) and ddg>=2.0`. A **deliberately mismatched** sensor defeats that
veto's premise, so the energy becomes the arbiter. R27b's bar, RT and windows are inherited unchanged.

| | finding |
|---|---|
| **R51 — sensor chemistry** | ✅ **3/7 rescued** above the same 2.0 bar (KRAS G12D, IDH1 R132H, TP53 R273H), false-fire in a *normal* cell **38–52% → 0.29–0.40%, a 130× cut**; all **9/9** already-sensable drivers preserved. **Mechanism is specific, not fitted:** the effect lives at exactly **one** position — the sensor base pairing 3′ of the mutation — and works by installing a **second G:U wobble** there, so the mutant carries one cheap wobble (0.4–0.6 kcal/mol) while the wild type carries **tandem** wobbles, which destabilise cooperatively. **The wobble that caused the problem becomes the tool that solves it.** Falsifiable rule — *rescuable iff the target base 3′ of the mutation is U* — predicts **7/7** of the outcomes and explains the 4 failures exactly (C, A, C, G there → a true mismatch costing 2.6–6.2 instead of a wobble). The remaining limit is **chemical, not search**: doubles add nothing (partner parks at the terminus), the budget sweep is **flat 2→10 kcal/mol**, and window length is **flat 9→29 nt** (the one axis R27b fixed). Scan also rediscovered, unprompted, that the interrogated base must stay U |
| **R52 — real patients** | ✅ **0.46% → 1.10% (2.4×), closing 27% of the entire RNA-vs-nuclease gap** over R43's same 14,712 patients — **without a nuclease**, so carried by the **2,696 bp** toehold circuit that **fits one AAV** and has **none** of SpCas9's 633 epitopes. Controls reproduce R43 from scratch: 14,712 exactly, 0.0046 RNA-only, 0.0279 vs published 0.0278, 10/10 per-study. **Low-grade glioma goes from exactly 0.0000 to 0.0389** — IDH1 R132H defines that disease class |

**Net: RNA-sensable drivers 9 → 12 of 16.** The single-AAV route is **not yet open** (4 drivers still
need a nuclease), but the blocker changed character — from *a whole class of mutation* to *four
specific sequence contexts*. And the addressable population is **no longer limited mainly by RNA
chemistry**: it is now limited by how few patients carry two hotspots in different mutual-exclusivity
groups at all, a **tumour-biology** limit sensor design cannot fix.

| **R53 — switch level** | ✅ **the caveat below is PARTIALLY discharged.** Put the sensor inside a real hairpin, where the trigger must win a **strand-displacement race** against the stem (toehold swept 9–15 nt, the sourced range; readout = stem invasion). **3/3 improved, but only 1/3 is a CLEAN switch:** KRAS G12D hits **0.99 mutant vs 0.03 wild-type**; IDH1 R132H and TP53 R273H still **leak 0.60/0.63** — improvements, not finished designs (no per-driver optimisation was done, which a real pipeline would fix). **Two things visible only at switch level:** with a *perfect-complement* sensor the stem is **saturated — both alleles open it**, so baseline discrimination is ~0.000 even for KRAS G12V (ΔΔG 4.3) and BRAF V600E (ΔΔG 4.4); and the hairpin acts as a **threshold**, converting a ~3 kcal/mol duplex margin into near all-or-nothing invasion. **CONTROL A kills "it's just a weaker sensor":** neutral-position substitutions *matched on ΔG penalty* reach ≤**0.050** vs the rescued sensors' 0.368–0.955 — the ΔΔG must be there first. **CONTROL B:** flat across **33–41 °C**, so the sharpness is in toehold *length* (ours to choose), not conditions. Plus C1 closed-without-trigger, C2 scramble-specific, C3 mutant-opens |

| **R54 — placement** | ✅ **2/3 clean, up from 1/3 — by moving the window and changing nothing else.** R27b **centred** its windows for no stated reason; scanning *where the mutation sits in the sensor* × toehold length gives KRAS G12D **1.00/0.00** (mut index 10, toehold 8) and brings IDH1 R132H to **0.96/0.16**. TP53 R273H has **no** clean configuration in this slice. Control: the centred column reproduces R53 exactly. ⚠️ **The prediction behind it (clean ⇒ base in the stem) is REFUTED, and the aggregate hid it:** 45/46 clean configs are "in stem" — but **45 of the 46 are one driver**, so they are grid cells of a single solution basin, not independent observations (**pseudo-replication**). Per driver it is 1 supporting, 1 contradicting: **IDH1's only clean config puts the base in the TOEHOLD.** Stem placement is a **heuristic, not a requirement**; the robust finding is that **where the window is cut matters as much as what the sensor is made of** |

**Load-bearing caveat (now narrowed by R53, not removed):** R51 is **duplex-level**; R53 shows the
signal survives hairpin competition but is **equilibrium thermodynamics, not kinetics** — and toehold
switches are kinetic devices. The trigger is also a 23-nt window free in solution, whereas in a cell
it is a full-length mRNA whose own structure can occlude the site: **the largest unmodelled factor**.
Two of three rescued drivers are not yet clean switches.

## ⚠️ THE PHYSICAL LAYER — opened 2026-12-25 (R44/R46/R47), and it bites

Every layer above is about INFORMATION: can the gate discriminate, do patients carry the inputs.
None asked whether the circuit can be **built and delivered**. It can't, in the form that senses
the drivers that matter.

| Layer | What | Status |
|---|---|---|
| **VECTOR FIT** (does the construct fit the particle?) | bp arithmetic vs AAV's ~4.7 kb capsid | ❌ **FAILS single-AAV (R44)** — CRISPRx2+iCasp9 with SpCas9 = **7,122 bp, 2,422 bp OVER**. Model gated on reproducing published vectors first (SpCas9 must not fit: PASS; Cas12f1 must fit with room: PASS; pX601/SaCas9 lands at 4,983 bp = at capacity). Sensitivity: the **nuclease is the only load-bearing choice**; promoter/polyA/effector move <1 kb and flip nothing. **The nuclease that FITS (Cas12f) addresses 0/7 of the drivers that REQUIRE one** — its TTT-requiring PAM is absent from these GC-rich G>A hotspots, independently confirmed by R27d's Cas12a (TTTV) scan, also 0/7. Composed with R43 (n=14,712 real patients): of the 2.78% with a usable gate, only **0.46% can receive it in one AAV — a 6.04× collapse**. Dual-AAV split-intein SpCas9 DOES fit (3,279+4,596 bp) and restores the full set, at the cost of needing both vectors in the **same cell** (p²) |
| **CIRCUIT IMMUNOGENICITY** (does the circuit's own protein betray it?) | exact 9-mer self-filter vs human proteome + MHCflurry, 20 alleles | ⚠️ **ROUTE-SPLITTING (R46)** — the stake is **selectivity, not efficacy**: a CTL response kills every transduced cell *regardless of the gate*, deleting the one property the design exists to provide. Route B (dual-AAV SpCas9): **1,407 non-self 9-mers, 633 presented, all 20 alleles, 98% of people** — every one of SpCas9's 1,383 unique 9-mers is non-self. Route A (toehold): 24 non-self, 4 presented, 76%. The population metric **saturates** — epitope *breadth* is what scales a response, and there it is **4 vs 633 (158×)**. Controls anchored both ends (albumin 0/601 foreign PASS; GFP 230/230 PASS). **"Route A is all human" is FALSE**: 9 epitopes from F36V, 15 from fusion junctions; agretopicity testing finds **2 genuine neo-epitopes** — `GMLEDGKKV` binds A\*02:01 at rank 0.392 vs wild-type 2.457, because F36V swaps in valine, a canonical A\*02:01 anchor, on the most common allele (43%) |
| **IMMUNO-SILENCING** (can the foreign surface be designed away?) | exhaustive scan of junction-adjacent residues | ⚠️ **5× REDUCIBLE, NOT REMOVABLE (R47)** — incumbent (G4S)×3 gives 2 presented junction epitopes at 49.4% of people; best of an **exhaustive 20×20 terminal-residue scan** gives **1 at 10.0%** — free, same length and flexibility. **0/400 reach zero**, and the floor is *explained*: the survivor `GSGSGSGGF` is anchored on **caspase-9's own Phe136**, which B\*15:01 prefers and whose carrier frequency is exactly 0.10. No linker can remove it without changing the effector. **Rigid linkers are an immunological mistake** — (PA)×6 exposes 91% of people |

| **PAM REQUIREMENT** (is the nuclease verdict an artifact of one enzyme?) | enzyme-agnostic IUPAC PAM sweep + joint size×PAM | ✅ **RUNG-44 CONFIRMED, STRENGTHENED (R49)** — R44's "0/7" rested on **one** enzyme, so it was re-asked as *what PAM does the sequence require*. The whole **T-rich 5′ family fails** (TTTR/TTTV/TTYN **0/7**, TTN 1/7): these are G>A in GC-rich context, so TTT is simply absent. **NGN covers 7/7.** The deciding test is joint: **0/6 real nuclease sizes clear both bars** — permissive PAMs ride on ~1368-aa proteins (SpCas9-NG, 7/7, but 7,136 bp NO_FIT) while compact proteins carry restrictive PAMs (Cas12f1 422 aa FITS at 4,502 bp, 0/7). **Size and PAM permissiveness are ANTI-CORRELATED** — a structural trade-off, not an unlucky pick. Turns the dead end into a **spec: an NGN-class PAM in ≤556 aa** (≤656 aa at the packaging edge), ~2.5× smaller than SpCas9-NG. Control: generic scanner reproduces R27d 16/16 and 16/16 |

**Net:** the internal key's *logic* is untouched. What changed is that the circuit as specified is
**not a single-AAV product**, the obvious fix (a smaller nuclease) fails for a *structural* reason
(size ⊥ PAM, R49), and the dual-AAV route that restores coverage carries 633 presented epitopes in
98% of people.

## ⚠️ AND THE MODEL THAT WAS SUPPOSED TO RESCUE IT DOESN'T — delivery re-audit (R45/R48)

RUNG-44's escape hatch was dual-AAV, justified by RUNG-24's delivery threshold f\*. Auditing f\*
**removed the justification**:

- **R45:** RUNG-24's non-monotonic sweep (P(clear) *falling* as delivery rose — flagged, not used)
  is **NOISE** — reps=30 on arithmetically-derived, correlated seeds. S1 reproduced RUNG-24
  bit-for-bit first, so the anomaly was real, not a misreading. **But the audit found worse:
  P(clear) is FLAT across k=1…320** (three orders of magnitude) — ~0.70–0.77 at p_wave 0.85,
  ~0.87–0.91 at 0.92/0.98. `f*` returns **[None, 0.000434]** everywhere: **one seeded cell in 2,304
  already clears ≥50%.** So **f\* was never a meaningful quantity**, RUNG-24's "below f\* the wave
  dies, above it percolates" describes behaviour the model never shows, and **R24 cannot validate
  R44's dual-AAV route — that question is OPEN.** Also: the plateau is **~0.89, not 1.0** — ~11% of
  tumours fail regardless of delivery, for reasons other than delivery.
- **R48: CONFIRMED — and clearance *is* coupon-collector.** The first attempt looked refuted
  (p_clear ~1.000 even at 16 foci with ONE seed) but that is impossible for a contact wave, so by
  rule 5's tripwire it was a bug: **RUNG-24's regrowth rule actively RESTORES connectivity**,
  merging 16 foci into 1 by step ~20 while the wave needs ~67 — a "fragmented" tumour is never
  fragmented during the episode, so the hypothesis was untestable as written. Re-run with two arms
  isolating the variable: with regrowth **off**, the threshold returns sharply —
  **k\* = 1, 8, 32, 64 seeds for 1, 4, 9, 16 foci** — and the measured curve matches the
  **closed-form coupon-collector** probability that *every* focus receives a seed **to within 0.023
  at all 28 points**. So **the delivery requirement is set by the NUMBER OF DISCONNECTED FOCI**, not
  by tumour size or seeding density. **For R44's dual-AAV route this is a HARDER bar:** p²
  co-transduction must succeed in *every* focus, so "p² is small but non-zero" does not carry a
  metastatic tumour. Real tissue sits **between** the arms (bystander range is finite but non-zero,
  R12p/36) — the rung **brackets**, it does not pinpoint.
- **⚠️ SCOPE CORRECTION (R50).** I first wrote that *any* claim resting on f\* — including R36's
  "delivery ⊥ kill above p_c" — needed re-deriving. **That was too strong.** R24 has **regrowth**
  and its flat P(clear) came from regrowth re-merging the tumour; **R36 has no regrowth**, is a
  clean percolation model, and its threshold in the coupling `b` is genuine. R45's verdict does
  **not** transfer to it. The axis R36/37/38 actually miss is **focus count**.

## 🔁 R36/R37/R38 RE-DERIVED ACROSS FOCUS COUNT (R50) — the rim, not the leak, is binding

All three assume **one contiguous tumour** (R36 a full lattice; R37/R38 a single centred disk,
`frac=0.126`). R50 re-runs *their own code* with the tumour split into F equal foci of the **same
total area**, so only geometry changes. All four controls reproduce first — including R38's
molecular leak **exactly** (4.6296e-06) — and measured perimeter ratios are **1.00/2.00/2.95/4.00**
against √F.

| | finding |
|---|---|
| **R36** | ⚠️ **"delivery ⊥ kill" is an F=1 statement.** Minimum delivery for 99% clearance rises **0.002 → 0.020 (10×)** from one mass to 16 foci at b_t=0.8. Also: the collapse to "a few percent" needs b well above p_c — at b=0.6 f\* is still 0.70–0.90 |
| **R37** | ⚠️ **the rim is not a fixed cost — it scales with boundary.** rim(16)/rim(1) = **3.55–4.47×** against predicted √16=4.00, and the **rim DEPTH is constant** across F (0.5 cells at b_n=0.2 for both F=1 and F=16), so the mechanism is verified, not merely correlated. At b_n=0.45, F=16 the contained wave takes **26% of normal tissue** |
| **R38** | ⚠️ **the composition law optimises the wrong term.** leak×amp is **F-independent** at 1.3e-05, while R37's rim at the same gate is **3.45e-03**, rising to **4.83e-02** at b_n=0.35/F=16 — the rim exceeds the leak term by **4–5 orders of magnitude**, so R38's levers (N, ρ, transience) move a ~1e-7 term beside an unoptimised ~1e-2 one. **Not reported as an R38 error:** R37 named the rim an intrinsic *surgical margin* and R38's law is about body-wide leak-driven death. The new result is the **scaling** |

**Net:** R38 unified efficacy and safety through localised delivery — that unification is an **F=1
artifact**. Fragmenting forces **broader** delivery *and* yields **more** boundary, so both move the
wrong way together. **Metastatic disease — the case systemic delivery exists for — is exactly where
the envelope is weakest.** Distinct from R39, which covers *distant* deposits that never received
the circuit.

## External key — where we are RIGHT NOW
- ❌ **IDH1-R132H** CLOSED — His↔Arg too subtle; binder binds but can't discriminate (NULL ×4 incl. negative design). R26c/d/f.
- ❌ **BRAF-V600E** CLOSED — mutation buried (2% exposed) + weakly presented. R26e.
- ✅ **Built the target-selection SCREEN we'd skipped** (R28): 16 drivers × 13 HLA → picks targets by presentation + geometry.
- ⏳ **PIK3CA-E545K / A\*03:01** (R29) — *presentation flip*. v1 **0/10**; **v2 (hotspot B4+B6, Extended) = 1/10 Protenix-basic-only, 0 dual-passers** (rank_1 ptx_iptm 0.87 vs af2_iptm 0.14 → single-model artifact). Difficulty gauge: ≤5% hardest tier on BOTH oracles. Binder UNCONFIRMED — flip is real (C8), but the 11-mer binder is at the edge of de-novo tooling at small batch. Next: larger batch / KRAS companion.
- ⏳ **KRAS-G12D / A\*11:01** (R30) — *read-the-mutation*. **PXDesign v2 = 80 designs, 0 dual-oracle passers** → BOUNDED at PXDesign (oracles anti-correlate r=−0.41; MUT-vs-WT never triggered). **ODesign (R30b, 2026-06-27) cleared the GENERATION lever:** the all-atom epitope-controlled generator produced **50 designs (5 seeds × 10), all 80-mer, 50/50 unique, 44/50 docked on the G12D Asp (median 3.9 Å)** — the hotspot targeting PXDesign couldn't reliably do. Artifacts in `runs/rung30_kras_g12d/odesign/` (RESULTS.md + outputs.zip + binders.fasta + ranked metrics). **STILL UNTESTED = the two real bars: MUT-vs-WT discrimination + dual-oracle (Protenix×AF2-IG) certification.** Generation ≠ discrimination — do not claim a KRAS binder until the MUT/WT scoring runs.
- ✅ **Immunopeptidomics check (R32)** — real mass-spec (HLA Ligand Atlas) corroborates: PIK3CA WT **absent** from normal (flip real); KRAS WT **present** on normal lung/testis (binder must read G12D). MUT-in-tumour = next layer.
- → Two complementary shots; **currently fold-bound (hours).**

## Honest residuals (named, not hidden)
- Internal key: ON-target validated (R27c/d); off-target DONE — **0 cutting-competent (≤1mm) off-targets GENOME-WIDE** across all 7 guides (R31 coding-transcriptome + R31b full GRCh38, sanity-checked). Residual: mm2+ intergenic (low-consequence) + measured cutting (GUIDE-seq).
- External key: in-silico fold/affinity ≠ measured; immunopeptidomic presentation + binder SPR/cellular = wet-lab residual.
- Internal-key sensor MOLECULES: thermodynamic feasibility only (R27b); actual molecular design (ODesign) pending.
- **Resistance — `p_decouple` (NEW, R42):** how often the tumour can evade the recognised feature WITHOUT losing the driver (decouples escape from cost/collateral-sensitivity). Decides whether the H10 trap holds; minimised by recognising the driver mutation itself. The H10 analogue of leak-correlation ρ.

## Next experiments (no folds needed)
1. **CRISPR guide off-target scan** (the internal key's named residual — does any allele-specific guide cut a normal-cell locus?).
2. **ODesign** the internal-key sensor molecules (feasibility → real design).
3. When folds land: pre-crop + exposure-audit + PXDesign (PIK3CA no-hotspot, KRAS hotspot-on-p6).
