# TODO — cancer-recog-apoptosis: next experiments

Living roadmap of what to run next. Every item is a falsifiable, in-silico test that runs on the M2 or free
Colab. Honest negatives are first-class. See `README.md` for the full hypothesis catalog and finished rungs.

**Legend:** `[ ]` open · `[x]` done · **P0** do next · **P1** soon · **P2** later/refinement · **FUT** future-safe (physics/delivery)
**Where:** 💻 M2 laptop (CPU) · ☁️ Colab CPU · ⚡ Colab GPU · 🌐 Protenix/PXDesign webserver (Anshuman runs)

---

## ▶ NEXT SESSION — current frontier (after RUNG-42 → ODesign R30b, 2026-07-02)

> The internal MHC-free **root-kill is end-to-end in-silico** and has now survived **two deliberate red-teams**:
> recognize mutation (R23/27) → AND-gate of **orthogonal modalities** (R40) → cell's own apoptosis (R34) +
> honest robustness envelope (R35/R38) → bystander wave clears from a partial seed (R36) but must be
> **recognition-gated** to stay contained (R37) → **immunogenic** death for whole-body reach (R39) → the
> requirements **compose** (R41 coherence) → and the **evolutionary trap (R42, H10)** closes the coupled escape
> but is dominated by R21's agnostic killer + blind to the new **p_decouple** residual. **The in-silico
> conceptual catalog (Shriya's 15 hypotheses) is now EXHAUSTED** — every remaining open hypothesis is
> wet/delivery/physical. The frontier is now the **residual list** (p_decouple, leak-correlation ρ, the external
> binder) + the GPU run + the paper. **UPDATE 2026-07-02: the external-binder GPU run is now DONE (R30b) —
> ODesign cleared the generation lever PXDesign couldn't (50 binders, 44/50 docked on the G12D Asp), but
> discrimination is UNTESTED → the new #1 frontier is the MUT-vs-WT discrimination scoring of those binders
> (R30c, P0 below).** Live map = `STATUS.md`; verdicts = `docs/HYPOTHESIS_LEDGER.md`; narrative =
> `CAPSTONE.md` (now §1–21). *(The "Done so far" recap below is stale at R20 — trust STATUS/LEDGER/CAPSTONE.)*
>
> - [x] **H10 evolutionary trap** ✅ RUNG-42 (scripts/76, runs/rung42_evolutionary_trap/, ledger H10+A12, CAPSTONE §21) —
>       collateral-sensitivity double-bind closes the COUPLED escape (curable-ceiling ×1/p_decouple, analytic-validated)
>       but blind to the DECOUPLING escape (new residual p_decouple) + efficacy-dominated by R21's agnostic killer
>       (toxicity-sparing edge only); cost alone ≠ lethality. A red-team result: real mechanism, two honest negatives.

- [x] **P0 · KRAS-G12D / A\*11:01 binder v1** ✅ RAN (commit 6cb15a9) — **0/10 on ALL oracles** at batch=10 (best
      af2_iptm 0.37, af2_ipAE 21). Difficulty gauge: ≤5% hardest tier on BOTH → 0/10 is the EXPECTED yield at
      batch=10, NOT a refutation (geometry intact, Asp 30% exposed, presence-vs-absence chemistry). MUT-vs-WT test
      still PENDING (no binder grips MUT yet). `runs/rung30_kras_g12d/design_v1/`, ledger C7.
- [x] **P0 · KRAS-G12D / A\*11:01 binder v2 — 80-design test** ✅ DONE (commits 2f8bf88 + 4e8f453) — 8 seeds ×10 =
      **80 designs, 0 dual-oracle passers** → BOUNDED at PXDesign. Binders engage (af2_iptm 0.70 vs v1 0.37) but no
      design passes AF2's bar (min ipAE 16.1) and AF2 vs Protenix **anti-correlate r=−0.41** (af2>0.5: 16/80,
      ptx>0.8: 5/80, overlap 0) → dual-pass structurally rare, not under-sampled. MUT-vs-WT never triggered =
      discrimination UNTESTED. `design_v2/`, ledger C7. (Same conclusion implies PIK3CA v3 large-batch would likely
      also be 0-dual — both ≤5%-tier; deprioritised.)
- [x] **P1 · External binder via a DIFFERENT generator — ODesign PREPPED, awaiting a GPU run.** ⚡ GPU box / 🌐.
      ODesign chosen (all-atom interaction world-model, NOT AF2-based → escapes the AF2/Protenix anti-correlation
      that bounded PXDesign; epitope-specified). **Validated input + run guide ready:** `runs/rung30_kras_g12d/odesign/`
      (kras_odesign_input.json: target pMHC A/1-108+B/1-10, binder len 80, hotspot B/4-B/8 on the G12D Asp;
      RUN_GUIDE.md: container [recommended] + Colab paths, multi-seed, MUT-vs-WT scoring plan). **To run (Anshuman,
      needs CUDA GPU):** upload cropped PDB → `inference_demo.sh` with seeds [42,123,777,2024,31337] N_sample=10 →
      ~50 designs → fold winners vs MUT+WT on both oracles. Honest: long shot (KRAS ≤5% tier; PXDesign 0/80), but a
      different prior is the one real reason it could co-certify. 0 again = strong 2nd-generator confirmation the
      route is bounded → recognition sits on the internal key (R27/R33/R34-40), already the contribution. Gly→Asp is presence-vs-absence chemistry (the
      strongest case), unlike the failed IDH1 His↔Arg.
      **✅ RAN (R30b, 2026-06-27, commit fe6abc6) — CLEARED THE GENERATION LEVER.** Ran on Colab T4 (not the container),
      full sweep 5 seeds × 10 = **50 designs, exit 0, ~21 min.** Structural audit (all 50 CIFs parsed, rule 5): all
      **80-mer, 50/50 UNIQUE** (no mode collapse), target = MUT (peptide `VVVGADGVGK`, pos6=D), **epitope control
      WORKED — 44/50 dock on the G12D Asp (median 3.9 Å), median 4 hotspot-interface residues, 1/50 missed.**
      Artifacts in `runs/rung30_kras_g12d/odesign/`: `RESULTS.md` + `outputs.zip` (50 CIF complexes) +
      `odesign_binders.fasta` (50 seqs) + `odesign_design_metrics.csv` (ranked by hotspot engagement). Working
      notebook + dep/checkpoint recipe (biotite 1.2.0 via --no-deps around protenix's pin; LigandMPNN from IPD; 3
      exact checkpoints): `notebooks/binder_odesign_kras_colab.ipynb` + memory `cancer-recon-apoptosis-project`.
      **Generation ≠ discrimination — the two REAL bars are UNTESTED → the R30c scoring item below.**

- [~] **P0 · THE REAL TEST — MUT-vs-WT discrimination (R30c). AF2-IG HALF DONE 2026-12-23; PROTENIX HALF IS NOW THE FRONTIER.**
      **✅ AF2-IG half RAN** (Colab T4, 16 folds, commit 021c4a0, ~16 min): **0/8**. Artifacts:
      `runs/rung30_kras_g12d/rung30c_af2/RESULTS.md` + `colab_runs/20261223T171705Z_021c4a0/`.
      **Read it correctly:** nothing binds EITHER state (MUT pae 26–29 vs bar 10, iptm 0.11–0.20, plddt ~60),
      so discrimination is **unmeasurable from this oracle**, NOT refuted. The MUT−WT deltas are noise between
      two non-binding poses. v2's gate (fold WT only if MUT passes) was removed, so WT numbers exist now.
      **Caveat that matters:** TOOLS.md records this ColabDesign no-multimer config under-calls binding →
      the Protenix half matters MORE, not less (AF3-class, proper multimer handling).
      **⚠ protenix-server.com NOW REDIRECTS to Anew Labs' AnewFold server, where Protenix is NOT
      selectable (menu: Auto / AnewFold v1 / AnewFold v1-Constraint). Do NOT file AnewFold output as
      the Protenix half — that silently swaps the oracle.**
      **✅ AnewFold run as a THIRD oracle (2026-12-24):** 4 complete MUT/WT pairs, MSA+templates on.
      **The binder does not engage in either state** — C↔B 0.04–0.09, C↔A 0.08–0.16, against a
      **built-in positive control A↔B (native pMHC) 0.91–0.95 in all 8 folds.** Not oracle blindness.
      Full table: `runs/rung30_kras_g12d/rung30c_anewfold/RESULTS.md`. Quota is 10/24 h, 2 concurrent,
      so 4 binders (seed31337_bb1, seed42_bb3, seed42_bb4, seed777_bb9) need the next window.
      **⚠ TWO VOID ATTEMPTS at the Protenix half, 2026-12-24 — both recorded, neither is a result:**
      1. `colab_runs/20261223T194541Z_88ea485/` — 16/16 folds died in ~9 s: `kalign` is an **apt**
         dependency Protenix shells out to, not a PyPI one. Bundled a `0/0` "verdict". Fixed in Cell 1.
      2. `colab_runs/20261223T200348Z_1529c85/` — 18/18 folds **exit 0**, ~88 min of T4, and **every
         number NaN — including all 2159 atom coordinates of all 5 samples.** Cell 4 printed `0/8`.
         **That `0/8` is arithmetic on NaN. Do not cite it.** Root cause NOT established: plain bf16
         matmul on that T4 is clean (tested), so it is deeper — a reduction or a fused triangle kernel.
         Untested candidates, in order: `--dtype fp32`, `--trimul_kernel/--triatt_kernel torch`,
         `--enable_fusion false`. The runtime hit its max duration before any could be tried.
      **Both runs shared one shape: a gate that checked the wrong thing.** #1's gate checked nothing,
      #2's checked only the exit code. Cell 2 now probes configs cheaply (1 cycle/10 steps/1 sample)
      until one yields **finite coordinates AND a finite i_ptm**, confirms it at full budget, and
      otherwise refuses to let Cell 3 start. Cell 3 refuses to run without that proof.
      **Also found in #2:** `N_msa 1` — hmmsearch found 2323 sequences and the MSA fed to the model
      held exactly 1. `--use_msa true` is accepted but no MSA server is configured, so Protenix ran
      **single-sequence**. Cell 2 now warns loudly and the caveat is written into the summary JSON.
      (AF2-IG was also MSA-free, so the two oracles stay comparable to each other — both weaker than
      the pre-registered design assumed.)
      **⇒ NEXT: re-run `notebooks/protenix_r30c_colab.ipynb` (real Protenix, protenix_base_default_v1.0.0,
      Apache-2.0 weights, no daily quota) for the formal co-certification half. Needs a fresh GPU
      allowance — the free tier was exhausted on 2026-12-24. Report CHAIN-PAIR
      i_ptm, never the whole-complex average — the native A↔B interface inflates it to ~0.65.**
      🌐 Protenix webserver (protenix-server.com — Anshuman runs; see memory `pxdesign-protenix-tool`) + ⚡ AF2-IG (Colab).
      **Why:** ODesign made binders that DOCK on the G12D Asp — but "contacts the Asp" ≠ "reads the Asp": a binder can
      touch pos6 through backbone geometry and grip WT (Gly) just as hard. Discrimination is the bar that actually
      matters — a WT-binder attacks the normal-tissue peptide (R32). ODesign's own complex is NOT an independent
      binding oracle; the KRAS-v2 bar is co-certification by **Protenix AND AF2-IG**.
      **Inputs (all committed):** binder seqs `runs/rung30_kras_g12d/odesign/odesign_binders.fasta`; priority order in
      `odesign_design_metrics.csv` (top: **seed2024/bb7, seed777/bb9** [8 iface res], **seed31337/bb2, seed123/bb1** [7]);
      MUT pMHC `runs/rung30_kras_g12d/staging/kras_g12d_A1101_free_mut_pmhc.pdb`; WT pMHC `..._wt_pmhc.pdb` (peptide
      `VVVGAGGVGK`, Gly at pos6).
      **Method:** for each binder, fold **binder+MUT-pMHC AND binder+WT-pMHC** on BOTH oracles. Metrics = the KRAS-v1/v2
      panel (af2_iptm, af2_ipAE, ptx_iptm) + the two-axis interface filter (interface-pLDDT ≥0.70 AND mean inter-chain
      PAE ≤15). Discrimination = (MUT − WT) per oracle; require MUT above the abs bar AND MUT > WT on BOTH.
      **Scope:** 50 binders × 2 states × 2 oracles = 200 folds — **start with the top-8 by hotspot engagement (32 folds)**
      to gauge, expand only if a discriminator surfaces. *Reuse:* the KRAS scoring path (`notebooks/binder_score_colab.ipynb`
      / `binder_specificity_*`) + `scripts/02` two-axis interface_metrics logic.
      **✅ NOTEBOOK BUILT + LOCALLY VALIDATED (2026-12-23):** `notebooks/binder_score_r30c_colab.ipynb`.
      Rule-7 gates passed on the laptop: AST-check clean; deps resolve (gemmi + ColabDesign v1.1.1, unpinned);
      logic dry-run with `score()` mocked confirms CSV→FASTA join 50/50, top-8 == the pre-registered priority
      order, and — the load-bearing check — the MUT and WT pMHCs differ at **position 6 ONLY**, so any MUT−WT
      delta is attributable to the mutation. GPU-guard + 30 s heartbeat + Drive-resume + AF2-params Drive cache
      + emits `rung30c_run_<UTC>_<sha>.zip` for `archive_colab_run.py`. **Runs the AF2-IG half (16 folds);
      Protenix remains to be run on the same binder × {MUT,WT} set.**
      **KEY FIX — why v2 never tested discrimination:** the KRAS-v2 scorer folded WT *only if* MUT passed
      (pae≤10 ∧ plddt≥80). Nothing passed, so WT never ran — that gate is the reason the ledger records
      "MUT-vs-WT never triggered" across 80 designs. R30c folds **both states unconditionally**.
      **Decision rule:** HIGH-MUT + LOW-WT dual-certified (Protenix **and** AF2-IG) = a discriminating binder = the
      breakthrough artifact. **0 dual-certified discriminators across all 50 = strong 2nd-generator confirmation** the
      external neoantigen binder is in-silico-bounded → recognition rests on the validated **internal key**
      (R27/R33/R34-40), already the contribution. Either outcome is publishable. Honest: in-silico fold ≠ measured
      (binder SPR/cellular = the wet residual); the MUT/WT ΔΔG is the load-bearing unmeasured quantity.
- [ ] **P0 · PIK3CA-E545K v3 — larger batch.** 🌐 PXDesign. v2 (batch=10) gave 1/10 single-oracle passer in the
      ≤5% difficulty tier → statistically under-powered. Re-run **same target + hotspot B4+B6** at the **largest
      batch the webserver allows (100+)**; a ≤5% tier needs hundreds of designs to surface a dual-passer. Decision
      rule: if 0 **dual-oracle** (AF2-IG **and** Protenix) passers at large batch → PIK3CA binder route is bounded
      (the flip is still real, but the binder is intractable at this groove) → lean on KRAS + the internal key.
- [x] **P1 · Couple R35 leak + R36 percolation** ✅ RUNG-37 (commit 426fad3) — coupled them on a two-tissue
      lattice and found the hidden hole: the super-critical wave runs away through normal tissue (boundary spillover
      kills ~99.8% even at zero leak) UNLESS the bystander signal is **recognition-gated** (b_n well below p_c);
      the wave **amplifies** the R35 leak by the normal cluster size. New 2nd load-bearing residual. (ledger A9, CAPSTONE §16.)
- [ ] **P2 · Full mechanistic merge (R35 ODE → R37 lattice).** 💻 M2. R37 used effective `p_ig_n`/`b`; the deeper
      version drives each lattice cell's ignition by the R35 *bistable eARM ODE* under a stochastic recognizer-leak
      burst process (with correlation ρ) → one model from molecular leak-kinetics all the way to tissue containment.
      Refinement, not blocking — R37 already has the key tissue-level result.
- [ ] **P1 · DhdR 2-HG sensor — pocket blueprint + affinity-detuned variants (H6 next step).** ⚡ GPU / 🌐.
      R33 showed the 2-HG metabolite gate is feasible (recovers IDH1). Next: design/repurpose the real D-2-HG
      recognizer **DhdR** — detune Kd to ~0.1–1 mM + verify the α-KG/L-2-HG/succinate non-agonist panel
      (chirality matters). Tooling = ODesign-ligand (R31b) or a docking/occupancy refinement of R33.
- [ ] **WET (cannot do in-silico — document for a lab/collaborator): recognizer-leak CORRELATION ρ in stressed
      normal cells.** This is the **#1 load-bearing residual** of the whole kill-coupling (R35): the AND-gate's
      safety margin lives or dies on whether recognizers mis-fire *independently*. Measure ρ across the chosen
      recognizers in primary normal cells under stress → picks which R35 safety row is real. Also wet: allele-CRISPR
      cutting efficiency + GUIDE-seq off-target; binder SPR/cellular affinity; multi-component delivery.

---

## Done so far (recap — see README for detail)
- [x] RUNG 5–10b — surface logic gates bounded; single + combinatorial surface AND-NOT can't spare vital tissue
- [x] RUNG-11/12 — neoantigen route + AlphaFold pMHC structure (clean handles certified)
- [x] RUNG-13/14 — death wave validated + mechanism arena (quorum leads, ferroptosis/wave close)
- [x] RUNG-15/16/17 — atlas×mechanism map; clonal neoantigen burden (high-TMB broadly seedable); binding-axis immunogenicity (safety↔immunogenicity align)
- [x] RUNG-18/18b — **MHC window status**: genetically intact ~78% / dimmed ~18% / fully-dark ~4%; expression silencing adds ~2× (lung ~13% dark) → window broadly ON, genetics under-counts ~2×
- [x] RUNG-19 — evolutionary escape race: cure collapses at L=μ·N₀≈1; bystander cross-kill shifts curable size ~10×; clinical tumours NEED a resistance-agnostic 2nd mechanism
- [x] RUNG-20 (Boltz 2b) — Boltz confirms mutants present on MHC; can't discriminate mut-vs-WT by binding (saturated confidence) → discrimination is TCR-level, needs pose-RSA

---

## Recognition windows — normal cell vs cancer cell (the candidate handles)

Every row is a way to tell a cancer cell from a normal one — i.e. a potential recognition "window".
Single surface windows leak (proven). Inside windows are richer/more specific. Power = STACKING with AND-logic.

| # | Feature (plain) | Normal cell | Cancer cell | Where read | Status |
|---|---|---|---|---|---|
| 1 | **Mutations** (neoantigens = mutated protein pieces) | almost none | many, unique | inside → shown on MHC window | ✅ main handle (RUNG-11/16/17) |
| 2 | **MHC window** (display shelf) | on | mostly on, sometimes dark | surface | ✅ measured ~85–90% on (RUNG-18/18b) |
| 3 | **Surface marker proteins** (HER2/EGFR/EpCAM) | low | high — but also on organs | surface | ✅ tested → **leaks** (RUNG-15) |
| 4 | **Sugar coating** (glycans: Tn, sialyl-Tn) | normal | abnormal | surface | ❌ leak-test candidate |
| 5 | **Glucose use** (Warburg: guzzles sugar, spits acid) | calm, uses O₂ | fast, makes lactate | inside + environment | ❌ open |
| 6 | **Self-destruct machinery** (apoptosis) | intact | disabled (BCL-2 high) = weakness | inside | listed (BH3 mimetics) |
| 7 | **"Don't eat me" signal** (CD47) | low | high (hides from immune) | surface | ❌ leak-test candidate |
| 8 | **Chromosome count** (DNA amount, aneuploidy) | correct (46) | wrong, unstable | inside | ❌ open |
| 9 | **Telomerase** (immortality enzyme) | off in adult cells | switched on | inside | ❌ open |
| 10 | **Division rate** (Ki-67, replication stress) | rests | always dividing | inside | ❌ open |
| 11 | **Membrane lipid flip** (phosphatidylserine outside) | tucked inside | flipped out (stress) | surface | ❌ leak-test candidate |
| 12 | **Gene dependency** (synthetic-lethal, e.g. MTAP loss) | has both copies | lost one → addicted to partner | inside | ✅ tested (RUNG-14) |
| 13 | **Microenvironment** (pH, oxygen) | normal | acidic, hypoxic | around the cell | listed (Tier F) |
| 14 | **Physical** (stiffness, size, charge) | normal | softer/stiffer, depolarised | physical | FUT (oncotripsy/TTFields) |

---

## P0 — do next (runnable now)

- [~] **DESIGN THE KEY — de novo mutant-specific binder (RUNG-26, the 4-HOUR GPU SWING).** ⚡ Colab GPU.
      `scripts/52_binder_design.py` (selftest 11/11), `notebooks/binder_design_colab.ipynb`. Generate a de novo
      mini-binder that grips the CLEAN neoantigen MUTANT pMHC (IDH1-R132H/HLA-A*01:01) and NOT the WT — hotspot
      forced onto the mutated residue (His@pep-pos-4). BindCraft (AF2-halluc + ProteinMPNN + filters) → fold
      winners vs WT-pMHC for discrimination → rank. Rule-5 safety: SMOKE-test 1 design before the 4-h batch;
      time-boxed + resumable. The molecular-invention frontier — designs the actual recognition molecule the
      whole arc pointed to. (GPU-tool glue = the fragile part; smoke gate catches it before burning the session.)


- [x] **AUTONOMOUS INTRACELLULAR AND-GATE** ✅ RUNG-23 v2 CONFIRMED NEGATIVE (trustworthy): depth-gate lifts coverage (GLYCOLYSIS 69%) but metabolic programs genuinely leak into kidney/endothelium; clean programs cover ~0. v1 artifact (post-mitotic leak) fixed. → expression leaks; mutation is the only clean signal. The groundbreaking swing, Shriya's original concept. ☁️ Colab Census.
      `scripts/49_autonomous_andgate.py` (selftest 10/10), `notebooks/autonomous_andgate_colab.ipynb`. A synthetic
      gene circuit *inside* the cell — signal A AND signal B → self-destruct, NO MHC — for the MHC-dark core the
      immune route can't reach. Tests all pairs of 8 intracellular programs for a tumour-firing, vital-sparing
      (worst-donor) AND-gate. **KEY INSIGHT (operator-goal): AND = specificity (leaky inputs), OR = escape-resistance
      (clean inputs). AND onto the already-clean MHC window is dominated; AND of two INTRACELLULAR signals for the
      MHC-free route is the novel move.** Positive → buildable autonomous gate; negative → bounds the route.


- [ ] **NEW-WINDOW LEAK TEST** (the table → atlas). ☁️ Colab Census. For the top new candidate windows —
      **glycan-synthesis genes (#4)**, **CD47 / "don't eat me" (#7)**, **phosphatidylserine-flip / metabolic
      genes (#11/#5)** — measure normal-organ leakage exactly like RUNG-15 did for surface markers
      (worst-donor vital-tissue expression q_n). Output: which new windows are clean enough to STACK.
      *Reuse:* RUNG-15/34 Census loader (`scripts/40` census mode, `scripts/34` `find_leak_channels`).
      *Answers:* do any inside/surface windows beat the surface-marker leak ceiling? → the new clean handles.

- [ ] **COMBINATORIAL AND-LOGIC RECOGNITION** (stack windows for precision). 💻 M2. Take the windows that
      pass the leak test + the neoantigen window, model 2–3-input AND gates, compute per-patient
      addressability vs false-positive on vital tissue. *Answers:* does stacking windows push normal-cell
      false-positives toward zero while keeping tumour coverage? (the precision multiplier).

- [x] **CROSS-KILL CLEARANCE — T-cell + NK + bystander combined** ✅ RUNG-21 (T+NK+wave cures 100% across measured escapee 4-13%; all 3 layers load-bearing; NK necessity shown by evasion collapse 1.00→0.07) (RUNG-19's required 2nd mechanism). 💻 M2,
      extend the escape-race lattice. Real tumours already carry MHC-dark "escapee" cells (RUNG-18/18b), so a
      T-cell-only therapy *cannot* clear them — RUNG-19 proved the bare wave needs a **resistance-agnostic
      cross-kill**. Model two killers together: **T-cells** kill MHC+ cells (recognition-gated) + **NK cells**
      (*Natural Killer = immune cells that attack cells with LOW/missing MHC — the opposite trigger to T-cells*)
      kill the MHC-dark escapees + bystander death wave. *Answers:* does T-cell + NK + wave together clear the
      tumour INCLUDING the MHC-loss escapees, where T-cell-alone fails? Quantify the cross-kill strength needed
      vs the measured escapee fraction (RUNG-18/18b). **This is the operational answer to "the immune route's ~4–13% blind spot."**

---

- [x] **AUTONOMOUS MUTATION-SENSING circuit** ✅ RUNG-25 RAN — FEASIBLE WITH A CONSTRAINT: RNA sensing good for ~10/12 substitution types (AND-of-2 → ~1e-6 tumour-exclusive) but FAILS for G·U-wobble types (G>A,U>C); KRAS-G12D=G>A poorly sensed at RNA level → use DNA-level (CRISPR) for wobble drivers. The negative says
      expression-program AND-gates leak → an autonomous MHC-free self-destruct must sense the MUTATION itself
      (toehold switch / CRISPR-based mutant-mRNA sensor), AND-gating two clonal driver mutations → apoptosis.
      Combines the ONLY clean signal (mutation) with MHC-independence (covers the dark core). `Test:` model the
      mutant-sensing specificity + the AND of two clonal mutations (ties RUNG-16 clonal burden + RUNG-22 essentiality).

## P1 — soon

- [x] **CAPSTONE SYNTHESIS** ✅ CAPSTONE.md — the honest full story. 💻 M2 / writeup. Assemble the 3-stage chain end-to-end:
      recognition (neoantigen, surface dead) → binding (safety↔immunogenicity align) → apoptosis (wave) +
      window-status (RUNG-18/18b) + escape race (RUNG-19, needs cross-kill at clinical size). Ranked target
      shortlist + named wet-lab residuals. **Fully warranted now** — positive at every stage with stated bounds.

- [ ] **BOLTZ POSE-RSA REFINEMENT** (RUNG-20 done right). ⚡ Colab GPU. Boltz confirmed presentation but
      interface-pLDDT is the wrong ruler for TCR-level discrimination. Parse the Boltz CIF for the mutated
      residue's solvent exposure (RSA) + physicochemical change — the proper structural discrimination metric
      (matches RUNG-12's ESMFold approach, stronger model). *Reuse:* `scripts/37` `analyze_pdb` RSA logic.

- [ ] **RUNG-18b EXTEND to melanoma + bladder**. ⚡ Colab Census. They were absent in Census 2024-07-01 under
      those disease labels → try a newer Census version / specific melanoma & bladder scRNA datasets, or
      epithelial-fallback selection. Completes the route-cancer window-silencing picture (only lung is strong now).

- [ ] **PER-CANCER SURFACE AND-NOT PAIRS**. ☁️ Colab Census. RUNG-15 was pan-cancer pooled; a marker clean+high
      in ONE cancer (e.g. PSMA/prostate) could win per-cancer. Test 2-marker AND-NOT pairs per cancer type.

---

## P1 — the 4 immunotherapy escape obstacles → a runnable test for each

Real tumours fight back four ways. Each maps to an in-silico test with our tools. (No single fix beats all
four — the answer is a LAYERED, multi-target, personalised system; that layered design is the capstone target.)

- [ ] **Obstacle 1 — Tumour turns DOWN its MHC window** (T-cells go blind). *Approaches:* interferon to
      re-light the window; NK cells (kill low-MHC); restore antigen presentation.
      **Our test:** ✅ partly done — RUNG-9 (IFN re-induction in tissue) + RUNG-18/18b (how often dark). **Add:**
      **forced-presentation / re-induction in TUMOUR cells** — does IFN / epigenetic de-repression recover the
      transcriptionally-silenced (reversible) escapees from RUNG-18b? ☁️ Census + model. Plus the **NK arm**
      (see Cross-Kill, P0) for the permanently-dark core.
- [ ] **Obstacle 2 — Tumour stops displaying the target neoantigen** (the flag disappears). *Approaches:*
      target MULTIPLE neoantigens at once; target ESSENTIAL (driver/clonal) mutations that can't be dropped
      without killing the cell; monitor evolution.
      **Our test:** ✅ RUNG-22 DONE — **MULTI-TARGET escape simulation** 💻 — extend RUNG-16/19: P(escape) when targeting 1 vs 3
      vs 5 handles simultaneously (each independent target the tumour must lose ALL of to escape). **+
      ESSENTIALITY ranking** — rank our clean handles by driver-status × clonality (RUNG-16 clonal burden) →
      the "can't-be-lost" targets. *Answers:* how many independent essential targets drive escape probability to ~0?
- [ ] **Obstacle 3 — Immunosuppressive microenvironment** (T-cells arrive but get exhausted/switched off).
      *Approaches:* checkpoint inhibitors (pembrolizumab/nivolumab — *drugs that release the brakes on
      exhausted T-cells*); engineer T-cells to resist suppression; fix the microenvironment.
      **Our test:** 💻 model as a **kill-efficiency / T-cell-exhaustion parameter** in the escape-race & arena —
      how much does suppression have to drop clearance before the wave/cross-kill fails? (bounds how much
      checkpoint-release is "enough"). Microenvironment biology is largely beyond our atlas tools → note honestly.
- [ ] **Obstacle 4 — Tumour evolves NEW escape mutations under pressure** (moving target). *Approaches:*
      attack several independent targets; combine therapies; adaptive/personalised therapy that updates.
      **Our test:** **ADAPTIVE-THERAPY simulation** 💻 — extend RUNG-19: does re-targeting as the tumour evolves
      (vs a fixed single target) beat escape? Compare fixed-1-target vs adaptive-multi-target clearance.

- [ ] **IMMUNOPEPTIDOMICS CONFIRMATION** (is the peptide REALLY on the surface?). ☁️ data lookup. The honest
      gap in RUNG-11/16/17 is *predicted* presentation. Cross-check our top clean handles against **real
      mass-spec-detected peptides** (*immunopeptidomics = directly measuring which peptides sit on MHC*) in the
      public **HLA Ligand Atlas / IEDB**. *Answers:* are any of our predicted handles actually observed on MHC
      in real samples? (turns a prediction into a measurement where data exists).

- [ ] **THE "IDEAL LAYERED SYSTEM"** (the multi-layer defence, as a synthesis) — fold into the **Capstone**:
      sequence tumour → multiple ESSENTIAL neoantigens → multi-target T-cells → **NK cross-kill for MHC-loss
      escapees** → block suppression → monitor evolution & update. Each layer covers another's blind spot;
      our rungs supply the quantitative bound for each layer. *(Cancer is not one disease — solid vs blood differ;
      keep results per-cancer, not "one universal cure".)*

## P2 — catalog tiers not yet tested (from README hypothesis catalog)

- [ ] **C — Alternative death pathway addressability map**. ☁️ Census. Which tumours are wired for
      ferroptosis / pyroptosis / necroptosis / cuproptosis (the brake-free deaths that beat apoptosis-resistance
      & the escape race). Maps RUNG-14 `ferroptosis_wave` onto real per-cancer dependency.
- [ ] **D — BH3-mimetic dependence**. ☁️ Census. Per-tumour BCL-2/MCL-1 reliance → where lowering the
      apoptosis threshold (venetoclax-style) sensitises the recognition-gated wave.
- [ ] **E — Synthetic lethality deeper** (MTAP–PRMT5, ENO1–ENO2 collateral-deletion). ☁️ Census addressability.
- [ ] **F — Metabolic / microenvironment gates** (Warburg, pH, hypoxia as #5/#13 windows). 💻/☁️.
- [ ] **G — p53 refold** (AlphaFold ΔΔG: can a mutant p53 be folded back to active?). ⚡ GPU.
- [ ] **H — Replication-stress / mitotic-catastrophe** gating (#10 window). 💻/☁️.

---

## P2 — DELIVERY & "the medicine" (the BIO half of the syringe / injection / wave-as-medicine ideas — RUNNABLE)

These are the bio-deliverable parts of Anshuman's earlier syringe / AI-injection / "wave in a one-time shot"
hypotheses. The *physics* of delivery (robot, sound, EM) is future-safe below; the *biology* is testable now.

- [x] **WAVE-AS-A-ONE-TIME-INJECTION — delivery threshold** ✅ RUNG-24 (f*<0.05% ≈1 seed at potent trigger; delivery NOT the gate, trigger potency is). 💻 M2, extend RUNG-13/19 wave sim. Anshuman's idea:
      put the death-wave trigger in a single injection (mRNA-LNP / oncolytic virus / peptide) that seeds a few
      cells and lets the wave do the rest. RUNG-13 showed *one* seed can suffice in principle — **quantify it:**
      sweep the SEED FRACTION (what % of tumour cells the injection actually reaches) and find the minimum
      delivery needed for the wave to take over and clear the tumour, vs tumour size & q_n. *Answers:* how good
      does the injection have to be? (decouples "kill mechanism" from "delivery", as Anshuman framed it).
- [ ] **DESIGN THE MEDICINE — personalised neoantigen vaccine construct (in-silico)**. 💻/☁️. For one cancer
      (melanoma), output the actual ranked peptide/mRNA SEQUENCES a lab would synthesise (the thing you'd order
      from Twist/GenScript), built from RUNG-16/17 clean handles + RUNG-20 presentation. *Answers:* produces a
      synthesis-ready blueprint + a publishable proof-of-concept — the closest legitimate "make the medicine"
      step without a wet lab. (NOT synthesize-and-inject — that's the clinical ladder, MAGE-A3 = the warning.)
- [x] **HYBRID: delivery + wave** ✅ RUNG-36 (extends R24). Modelled partial delivery (seed fraction f) + partial
      single-cell kill (p_kill, the R35 regime) + bystander wave as **bond-percolation ignition**. RESULT:
      delivery⊥kill IFF the wave is super-critical (b>p_c=0.5 in 2D, ~0.25 in 3D) — a 5% seed clears ~99% & min
      delivery collapses ~3 orders; partial kill clears ONLY when super-critical (validates R35's escape hatch);
      wave-resistant escapees cap clearance at ~1−r → needs R21's agnostic 2nd killer. Kill & delivery are
      formally separable. (scripts/70, runs/rung36_delivery_wave/, ledger A8, CAPSTONE §15.)

## FUT — future-safe (pure PHYSICS / hardware; need lab, kept — full list in README Tier Z, Z1–Z6)
- [ ] **Soundwave at the cancer cell's frequency** (oncotripsy, Z1) — ultrasound resonance; toy arm in RUNG-14
- [ ] **Electromagnetic-wave attack** (TTFields, Z2) — alternating field disrupts division; toy arm in RUNG-14
- [ ] **Photothermal (gold+laser, Z3) · Magnetic hyperthermia (Z4)** — local heat ablation
- [ ] **Nanorobotic nm-precision delivery** (Z5) — robot carries any payload exactly to each cancer cell
- [ ] **Hybrids** (Z6) — sound/EM softening + bio payload · prime + push + reroute-resistant combos

---

## Standing rules (don't violate)
- Honest negatives are first-class; β / kill% / propensities are PROXIES, never verdicts; state the wet-lab residual.
- Validate (selftest) before spending compute. No subagent swarms — run the experiment.
- Commit validated results to the public repo; keep `memory/` (unpublished collaborator IP) PRIVATE/gitignored.
