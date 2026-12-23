# HYPOTHESIS LEDGER — canonical tracker (every hypothesis → test → verdict)

**This is the single place every hypothesis lives and gets crossed off.** After each test (rung), update the
row here. Per-rung detail lives in `runs/<rung>/README.md`; the forward queue in `TODO.md`; the narrative
synthesis in `CAPSTONE.md`; the live one-page state in `STATUS.md`.

**Legend:** ✅ CONFIRMED (in-silico, with residual) · ❌ REFUTED/CLOSED · 🔄 IN-FLIGHT · ⏳ PARTIAL · ⬜ OPEN (untested)
*All ✅ are in-silico predictions with a stated wet-lab residual — never biology proven.*

---

## A. Core chain (the core concept: recognition → binding → killing) — from CAPSTONE
| # | Hypothesis | Verdict | Where |
|---|---|---|---|
| A1 | A surface marker tags cancer and nothing healthy | ❌ REFUTED — every surface marker leaks into a vital organ (0/25 safe) | R5/R15 |
| A2 | The somatic **mutation** is a tumour-exclusive tag | ✅ CONFIRMED — neoantigens tumour-exclusive; ≥1 clean clonal handle in most high-TMB patients | R11/16/17 |
| A3 | The MHC "display window" stays lit on cancer | ✅ CONFIRMED — lit in ~85–90% (genetic 78%/dim 18%/dark 4%; expression dark ~12.6%) | R18/18b |
| A4 | A binder/TCR can grip the tag; safe handles are recognizable | ✅ CONFIRMED (propensity) — safety↔immunogenicity align; mutants present on MHC | R17/R20 |
| A5 | One cell's death spreads & clears the tumour, contained | ✅ CONFIRMED (sim) — death wave snaps on, irreversible, spreads, stays contained | R13/R14 |
| A6 | Expression-LEVEL differences can gate safely | ❌ REFUTED — every expression window leaks → mutation is the ONLY tumour-exclusive signal | R23 |
| A7 | Clinical tumours need a 2nd, resistance-agnostic mechanism | ✅ CONFIRMED — cure collapses at L≈1; bystander shifts curable size ~10× | R19 |
| A8 | **Partial delivery + partial kill still clear the tumour IF the bystander wave is super-critical** (delivery⊥kill) | ✅ CONFIRMED (sim) — wave = bond-percolation ignition: above p_c (0.5 in 2D, ~0.25 in 3D) a **5% seed** clears ~99% and min-delivery f\* collapses ~3 orders (→0.002); below p_c delivery must be ~complete. Partial kill (p_kill=0.5) clears ONLY if super-critical (validates R35's escape hatch with a condition). HARD LIMIT: wave-resistant escapees cap clearance at **~1−r** → needs the R21 agnostic 2nd killer. **Delivery & kill are formally separable** | R36 |
| A9 | **The super-critical wave stays CONTAINED in normal tissue** (doesn't run away once a cell falsely fires) | ⚠️ CONDITIONAL (sim) — a super-critical wave is a catastrophe by **boundary spillover alone** (kills ~99.8% of normal tissue even at ZERO leak). Containment REQUIRES a **recognition-gated** bystander signal: super-critical into tumour (b_t), **sub-critical (well below p_c) into normal** (b_n). The wave **amplifies** the R35 leak by the normal-tissue cluster size (~tens× even when contained, →∞ if ungated) → effective normal false-death = (R35 leak)×(cluster size). Intrinsic collateral **rim** (~1–6%) at the boundary. **2nd load-bearing residual** beside R35 leak-correlation | R37 |
| A10 | **The whole internal root-kill is tissue-safe AND curative in one composed design region** | ✅ ENVELOPE (sim) — tissue false-death = **(R35 molecular leak) × (R37 wave amplification) × (delivery footprint)** — the two residuals MULTIPLY (~7600× span across the design grid). Lever ranking: N (60×) > ρ (42×) > transience (27×) > gate (5×, →210× near p_c). Safe+curative region = **N≥3 + transient + uncorrelated leak + tight gate + localised delivery**; best swept design 1.5×10⁻⁵ of circuit-carrying cells (N=4/tighter→<10⁻⁶). Delivery localisation is a SAFETY lever (unifies R36). "Safe enough" = product of 4 measurable numbers (L,ρ,leak-lifetime,b_n) × footprint | R38 |
| A11 | **The accumulated requirements COMPOSE (immunogenic death R39 vs contained wave R37 don't contradict)** | ✅ COHERENT (sim, red-team) — deliberately hunted for a contradiction; thesis HELD in the realistic regime. At no-suppression the compatible immunogenicity window stays OPEN across all inflammatory-spread κ (narrows, never closes; collateral ≤2.4% at the threshold dose). Contradiction is **cornered**: only lytic death (high κ) **+** immunosuppression (high i*) closes it. New design constraint: tuned immunogenic death — systemic-priming, **low local inflammatory spread κ** (calreticulin/limited-HMGB1, not full lytic pyroptosis). κ joins the measurable-knob list | R41 |
| A12 | **The collateral-sensitivity trap (H10) closes the resistance escape R19 left open** | ⏳ CONDITIONAL/BOUNDED (sim, red-team) — closes the **COUPLED** escape (P(cure) 0→1.00 at perfect coupling; curable-ceiling ×**1/p_decouple**, lattice-validated vs exp(−μ·p_decouple·N0)) but **blind to the DECOUPLING escape** → new residual **p_decouple** (H10 analogue of R35's ρ; minimised by recognising the driver mutation itself), and **efficacy-DOMINATED by R21's resistance-agnostic killer** at equal budget (agnostic 1.00 vs trap 0.22 at pd=0.1; trap's only edge = toxicity-sparing). Cost alone ≠ lethality (s=0.95,no B → 0 cure). **Sharpens, doesn't replace, R21+R22** | R42 |

## B. Recognition-window handles (the 12 candidate "tells") — from TODO.md
| # | Handle | Verdict | Where |
|---|---|---|---|
| B1 | Mutations (neoantigens) | ✅ main handle | R11/16/17 |
| B2 | MHC window | ✅ ~85–90% on | R18/18b |
| B3 | Surface markers (HER2/EGFR/EpCAM) | ❌ leaks | R15 |
| B4 | Glycans (Tn/sialyl-Tn) | ⬜ open (leak-test candidate) | — |
| B5 | Warburg / glucose-acid | ⬜ open | — |
| B6 | Apoptosis machinery (BCL-2 high) | ⏳ listed (BH3 mimetics) | — |
| B7 | CD47 "don't eat me" | ⬜ open (leak-test candidate) | — |
| B8 | Aneuploidy (DNA amount) | ⬜ open | — |
| B9 | Telomerase | ⬜ open | — |
| B10 | Division rate (Ki-67) | ⬜ open | — |
| B11 | PS lipid flip | ⬜ open (leak-test candidate) | — |
| B12 | Synthetic-lethal dependency (MTAP loss) | ✅ tested | R14 |

## C. The two recognition KEYS (current frontier, rungs 26–31)
| # | Hypothesis | Verdict | Where |
|---|---|---|---|
| C1 | **Internal key** — intracellular mutation-sensing AND-gate self-destruct (RNA toehold + allele-specific CRISPR) | ✅ CONFIRMED — 7/7 wobble drivers DNA-addressable | R27b/c/d |
| C2 | Internal-key guides don't fire in normal cells (no off-target) | ✅ CONFIRMED — **0 cutting-competent (≤1mm) off-targets GENOME-WIDE** (all 7 guides, full GRCh38) | R31/31b |
| C3 | **External key** — de novo pMHC binder can discriminate IDH1-R132H (His↔Arg) | ❌ REFUTED — binds but can't discriminate (NULL ×4: AF2-IG, ColabDesign, Protenix, + negative design) | R26c/d/f |
| C4 | External key works for BRAF-V600E | ❌ REFUTED — mutation buried (2% exposed) + weakly presented (3971 nM) | R26e |
| C5 | Pick binder targets by a presentation/exposure SCREEN, not prestige | ✅ CONFIRMED — screen found 3 presentation-flip + 34 up-facing read-the-mutation targets | R28 |
| C6 | **PIK3CA-E545K/A\*03:01** — presentation flip (WT unpresented) → binder auto-specific | ⏳ PARTIAL/UNCONFIRMED — v1 0/10; **v2 (hotspot B4+B6, Extended) = 1/10 Protenix-basic-only, 0/10 AF2-IG, 0 dual-passers**. rank_1 ptx_iptm 0.87 vs af2_iptm 0.14 (oracles disagree → single-model artifact). Difficulty gauge: ≤5% hardest tier on BOTH oracles. Flip is real (C8) but the 11-mer binder is at the edge of de-novo tooling at small batch. NOT a breakthrough binder. Next: larger batch / KRAS companion (C7) | R29v2 |
| C7 | **KRAS-G12D/A\*11:01** — read-the-mutation (Gly→Asp presence/absence) | ❌ BOUNDED at PXDesign method (not NULL like IDH1) — **v2 = 80 designs (8 seeds), 0 dual-oracle passers**, 1 Protenix-basic-only. Binders DO engage (af2_iptm 0.70 vs v1 0.37, ptx_iptm 0.86) but **no design passes AF2 bar** (min ipAE 16.1) and the oracles **anti-correlate r=−0.41** (af2>0.5: 16/80, ptx>0.8: 5/80, both: 0) → dual-pass structurally rare, not under-sampled. MUT-vs-WT test never triggers (no confident binder) = **discrimination UNTESTED**. Softer negative than IDH1 (engages but not dual-certifiable). Next lever = a DIFFERENT generator (ODesign/RFdiffusion), not more PXDesign seeds. **R30b: ODesign CLEARED GENERATION** (50 binders, 44/50 dock the G12D Asp, median 3.9 Å). **R30c (2026-12-23): AF2-IG half of the discrimination test = 0/8 — but the failure mode CHANGED SHAPE: both states were folded this time (v2's WT gate removed), and NEITHER binds** (MUT pae 26–29 vs bar 10, iptm 0.11–0.20, binder_plddt ~60); the MUT−WT deltas (+0.08…+0.76 pae) are noise between two non-binding poses. Discrimination is **UNMEASURABLE from AF2-no-multimer**, NOT refuted — and TOOLS.md records this config under-calls binding. ODesign (docks the Asp) and AF2 (no interface) flatly disagree, reproducing v2's r=−0.41 oracle anti-correlation with a DIFFERENT generator → the bottleneck may be oracle disagreement, not binder quality. **R30c AnewFold (2026-12-24, THIRD oracle, MSA+templates ON): THE BINDER DOES NOT ENGAGE, IN EITHER STATE — and this one is WELL-CONTROLLED.** Chain-pair resolved on the 3-chain complex MHC(A)+peptide(B)+binder(C): C↔B (binder·peptide) **0.040–0.091**, C↔A (binder·MHC) **0.083–0.158**, while **A↔B (the native pMHC) = 0.910–0.949 in all 8 folds**. That A↔B value is a BUILT-IN POSITIVE CONTROL: the oracle resolves a real interface in the same forward pass, same inputs, at 0.93, so the binder's 0.04–0.16 cannot be written off as model insensitivity — which is exactly the escape the AF2 half could not close. Compared LIKE FOR LIKE (binder interface vs binder interface) AF2 (i_ptm 0.18, pae 26–29) and AnewFold AGREE. **Caution recorded: the server's headline global i_ptm (~0.65) is a whole-complex average INFLATED BY the native A↔B interface and must not be used — an earlier reading of mine did exactly that and was retracted (318958d → 954c69c).** MUT−WT on C↔B = +0.002/−0.009/−0.002/−0.005: no signal, WT marginally higher in 3 of 4. Discrimination still not DIRECTLY testable (nothing binds to discriminate with), but 'docking the Asp in the generator's own model' is now shown NECESSARY-BUT-NOT-SUFFICIENT by two independent evaluators. Protenix half PENDING for formal closure; C7 OPEN but the external-binder route is looking in-silico-bounded across BOTH generators | R30v2/R30b/R30c |
| C8 | Target presentation is real (not just MHCflurry-predicted) | ✅ CONFIRMED (real MS) — benign: PIK3CA WT ABSENT (flip corroborated), KRAS WT PRESENT (no flip). MUT-in-tumour (IEDB): KRAS-G12D = gold-standard (MS-eluted+x-ray+T-cell+ on A\*11/03); PIK3CA-E545K = binding-only (thinner) | R32/32b |
| C9 | **Kill-coupling** — recognizers → AND-gate → apoptosis kills mutant, spares normal | ✅ FEASIBLE (logic), ⚠️ headline TI ~10¹⁰ **CORRECTED by R35** — that number assumed leak is a uniform sub-threshold *level* the Hill switch filters. Internal key = detector → root-kill; the *logic* holds, but the safety MARGIN is far smaller and conditional (see C10). Single recognizer (1.3×10⁻⁴) unsafe regardless | R34→R35 |
| C10 | **Kill-circuit kinetics + leak correlation** — does the AND-gate survive realistic (all-or-none, correlated) leak + irreversible kinetics? | ⏳ CONDITIONAL — under all-or-none leak, N=2 gives false-death **~2.5×10⁻³** (ρ=0) → ~5×10⁻² (ρ→1), NOT 4×10⁻¹¹. Recoverable via 4 explicit levers: leak amplitude L, leak **duration**≪commit-time (bistable-MOMP temporal filter, T_min~0.73/k_deg), **correlation ρ→0**, **N≥3**. Transient+N=3+ρ=0 → ~10⁻⁵. **Correlation ρ (not N) is the binding constraint** — the #1 wet measurement | R35 |

## D. The 15 conceptual hypotheses (`docs/hypothesis-to-consider.txt`) — cross-referenced & crossed off
| # | Conceptual hypothesis | Verdict vs our work | Where / next |
|---|---|---|---|
| H1 | Metal Overload (ferroptosis/cuproptosis) | ⏳ PARTIAL — ferroptosis tested as an alt-death mechanism in the arena | R14; metal-ligand delivery OPEN |
| H2 | Sodium Rush (NECSO/TRPM4) | ⬜ OPEN — untested (2025 pathway) | future |
| H3 | Mitochondrial Sabotage (peptide nanostructures) | ⬜ OPEN | future |
| H4 | **AND-Gate logic** (two markers) | ✅ DONE — this is a CORE spec, extensively tested | R10/R27b |
| H5 | Microenvironment Sniffer (pH/ROS/hypoxia) | ✅ DONE (R40) — NOT a standalone recognizer (leaks ~30%, like all non-mutation windows), but the AND-gate's **independence-provider**: a 30%-leaky INDEPENDENT microenvironment input beats a 5%-clean CORRELATED mutation input. Answers R38's "where do N≥3 independent recognizers come from" → **orthogonal modalities** (mutation+2-HG+microenvironment), joint ≈ product of leaks (~3e-4), 16–83× better than a correlated mutation stack. CONDITIONAL on same-modality correlation (R35 residual): if ρ_within=0, clean stacking wins instead | R40 |
| H6 | Metabolic Waste / oncometabolite (2-HG, succinate) | ✅ FEASIBILITY CONFIRMED (R33) — 2-HG recognition gate for IDH1-R132H is feasible & EASIER than the binder route (the ~2000× concentration differential does the discrimination, not binding selectivity; needs a 2-HG-specific/non-agonist sensor). **RECOVERS IDH1** + GROUNDED: the D-2-HG-specific recognizer **DhdR** already exists (Kd 1.16µM, rejects α-KG+28 metabolites, biosensor 0.3-30mM); design = detune to ~0.1-1mM + couple to death | R33/33b |
| H7 | Danger Signal (ICD/DAMPs) | ✅ DONE (R39) — **the pivotal local-vs-systemic determinant.** Tolerogenic apoptosis → local-only cure (metastases regrow); immunogenic death above a priming threshold → **abscopal cure** of untreated metastases (i\*≈0.26 rising with suppression); heavy immunosuppression → immunity alone fails → needs R21 NK/checkpoint. **DESIGN REQ: engineer the self-destruct for ICD, not clean apoptosis** — turns the local kill into a whole-body cure. 3rd clearance layer (wave R36 + ICD-immunity R39 + NK R21) | R39 |
| H8 | Gap-Junction Wave (connexin) | ✅ DONE — connexin relay/bridge tested | R12p_connexin |
| H9 | Fas-FasL Bystander | ✅ DONE — bystander wave modelled with real kinetics (R13), as layered cross-kill (R21), and now as the **delivery-decoupling percolation wave** (R36): quantifies when a partial seed clears the tumour + its 1−r resistance ceiling | R13/R21/R36 |
| H10 | Evolutionary Trap (dual selective pressure) | ✅ DONE (R42) — the collateral-sensitivity double-bind **CLOSES R19's coupled escape** (P(cure) 0→1.00 at perfect coupling; curable-tumour ceiling ×**1/p_decouple**, lattice-validated vs exp(−μ·p_decouple·N0)) BUT a deliberate red-team found two negatives on its cleverness: (a) **blind to the DECOUPLING escape** — every escape took it; **p_decouple is a NEW residual** (the H10 analogue of R35's ρ), and (b) **efficacy-DOMINATED by the resistance-agnostic killer we already have (R21)**: equal-budget agnostic 1.00 vs trap 0.22 at pd=0.1, edged only by toxicity-sparing. Cost alone insufficient (s=0.95, no B → 0 cure; costliness≠lethality). → a **COMPLEMENT, not the resistance answer**; sharpen via driver-mutation targeting (min p_decouple) + keep R21/R22 | R42 |
| H11 | Synthetic-Lethal Partner | ✅ DONE — MTAP synthetic-lethal tested | R14 |
| H12 | Living Drug Factory (engineered bacteria) | ⬜ OPEN (delivery/FUT) | future |
| H13 | Self-Amplifying mRNA | ⬜ OPEN (delivery/FUT) — relates to internal-key delivery | R24-adjacent |
| H14 | Nano-Origami Death Star | ⬜ OPEN (FUT) | future |
| H15 | Microwave-Activated Biorobot | ⬜ OPEN (FUT) | future |

**Reading D (updated 2026-06-25, after R42):** **8 of your 15 are now DONE** (H4, H5, H6, H7, H8, H9, H10,
H11), **1 PARTIAL** (H1 — ferroptosis arena done, metal-ligand delivery is wet), **6 OPEN** (H2 sodium-rush,
H3 mito-sabotage, H12 living drug factory, H13 self-amplifying mRNA, H14 nano-origami, H15 microwave-biorobot).
**The in-silico-testable conceptual set is now EXHAUSTED** — every remaining OPEN hypothesis needs a new
biological pathway (H2/H3), a delivery/synthetic-biology platform (H12/H13), or a physical device (H14/H15):
all future-safe / wet-lab, none answerable on the atlas+simulation tools. The frontier moves OFF the
conceptual catalog and onto the residual list (p_decouple, leak-correlation ρ, the GPU binder, the paper).

---

## Maintenance rule
When a rung finishes: (1) set its row's verdict here (cross it off), (2) add the rung pointer, (3) if it was a
conceptual hypothesis (Section D), update its cross-ref. New hypotheses get a row here FIRST (status ⬜ OPEN),
then a TODO.md entry. `CAPSTONE.md` is the narrative (**refreshed to R32, 2026-06-19 — Part II = the two-key
build-out**); `THESIS.md` carries a SUPERSEDED banner (old DR5-bispecific thesis kept as history; current thesis
= CAPSTONE §8–12).
