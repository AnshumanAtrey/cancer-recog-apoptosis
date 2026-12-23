# TOOLS — computational design/fold/MD arsenal (with HONEST verification status)

Consolidated from Anshuman's mid-2026 cross-check + tools we've actually run. **Rule 5 applies: a tool being on
this list ≠ verified-working for us.** Status column = MY confirmation level, not the source's claim. Verify the
repo installs + runs (or use the webserver) BEFORE any GPU spend (the project has burned sessions on this).

**Status:** 🟢 used/verified by us · 🔵 repo+paper confirmed by me (not yet run) · 🟡 catalog (Anshuman-provided, UNverified by me — check repo before use)

## What we ACTUALLY use (the live pipeline)
| Role | Tool | Status | Notes |
|---|---|---|---|
| Binder generation | **PXDesign** (ByteDance) | 🟢 | webserver protenix-server.com (A100s, free). Made strong pMHC binders R26c/d. Add Prediction = fold; Add Design = binder. |
| Folding / discrimination oracle | **Protenix** (ByteDance, AF3-class) | 🟢 | webserver. Folded IDH1 + BRAF + (queued) PIK3CA/KRAS pMHC. seed-match MUT/WT for specificity. |
| AF2 cross-check scoring | **ColabDesign / AF2** (mk_afdesign_model, binder protocol) | 🟢 | the `score()` in every RUNG-26 run; no-multimer config under-calls binding (within-model specificity still valid). |
| MHC presentation | **MHCflurry 2.x** | 🟢 | local venv `/tmp/mhc`; the RUNG-28 screen + BRAF/PIK3CA presentation calls. |
| Allele-specific CRISPR | own scanner (SpCas9-NGG/NG, Cas12a) | 🟢 | scripts/54–56; + off-target scanner scripts/61/62 (pigeonhole, GRCh38). |
| RFdiffusion + ProteinMPNN | dl_binder_design recipe | 🟢 | runs on a free T4 (R26b, 50 backbones). ProteinMPNN reused for negative design (R26f). |

## Confirmed by me (repo + recent paper), candidate for the fold→design stage
| Role | Tool | Status | Notes |
|---|---|---|---|
| 2nd binder generator (epitope-specified) | **ODesign** | 🔵 | github **The-Institute-for-AI-Molecular-Design/ODesign**, arXiv 2510.22304, Apache-2.0. (Anshuman's list mis-attributed it to "LG AI Research" — corrected.) All-atom, hotspot-specified; FOLD-BOUND (needs the pMHC). Use to cross-check PXDesign on PIK3CA/KRAS once folds land. |
| Phase-2 binder stability / MD | **BioEmu** (Microsoft) | 🔵 | Science 2025; pip, single-GPU, T4-friendly; monomer-native (complex off-rate approximate). Run on a binder once it clears the static bar. |

## Catalog (Anshuman-provided — UNVERIFIED by me; verify repo before spending)
| Tool (claimed origin) | Claimed role | Status |
|---|---|---|
| **SeedProteo** (ByteDance) | all-atom side-chain interface design | 🟡 plausible (same team as PXDesign) — verify repo |
| **BindCraft** (EPFL) | one-shot binder, secondary method | 🟡 real tool, but needs ≥32 GB GPU → webserver/bigger GPU only (not free T4) |
| **Genie 3** (AQLab) | fast backbone gen / screening | 🟡 verify |
| **Protenix-v2** (ByteDance) | AF3-surpassing open fold | 🟡 we use Protenix (webserver); v2 specifics unverified |
| **HelixFold3** (Baidu) / **OpenFold3** (AlQuraishi) | alt AF3-class folders (tertiary cross-check) | 🟡 verify |
| **VibeGen** (MIT/CMU) | dynamics-as-design (loop flexibility) | 🟡 future frontier; verify |
| **OVO** (MSD CZ) | industrial orchestrator (HPC/SLURM, glue) | 🟡 verify repo before relying on it |
| **ProteinDJ** | high-throughput parallel pipeline | 🟡 verify |
| **Mosaic** (Escalante Bio) | multi-objective (bind+stability+expression) | 🟡 verify |
| **SALAD** (EMBL) | ~8M-param fast backbone gen, up to 1000 res | 🟡 verify |

## Status updates (from Anshuman's cross-check — not independently confirmed)
- **Latent-X** → pivoted to an agent platform (Latent-X2 → "Latent-Y"). **BinderFlow** → no active primary repo.
  **Bolt2Design** → conceptual only, no production repo. (Treat as Anshuman-reported until verified.)

---

# Dec-2026 scan — what launched since the June-2026 list

Scanned 2026-12-23 (project had been dormant since 2026-07-02). **Every row below was checked at a PRIMARY
source** (official model card / GitHub repo / preprint), not from a blog. **Nothing here is 🟢 — none has been
installed or run on this project.** Rule 5 still applies: verify the install before any GPU spend.

## The two that actually matter for us

| Role | Tool | Status | Verified facts (primary source) | Why it matters HERE |
|---|---|---|---|---|
| Perturbation / "virtual cell" | **CellGemma** (Google DeepMind, **1 Dec 2026**) | 🔵 | Apache-2.0; weights `google/cellgemma-e4b` on HF. Gemma-4-E4B, 4.5 B effective params, >564 M cell states. Predicts the **residual** DE shift (ranked `+GENE`/`-GENE`) against a mean-shift baseline → per-assay `ExpressionDecoder` MLP → continuous LFC vector. Perturbations: small molecule (name+SMILES+conc), **CRISPR knockdown**, **cytokine (e.g. `IFNG`)**, clinical treatment — **combinations supported** (write each in full). ~18 GB VRAM bf16; 4-bit loads on a 16 GB T4 but accuracy *"has not been formally benchmarked"*. | **Directly answers an OPEN TODO** (P1, Obstacle-1): *does IFN re-induce the MHC window in the R18b expression-dark escapees?* CellGemma takes `IFNG` natively, so this becomes a runnable in-silico test instead of a note. Also a cheap pre-screen for R23-style program leak **under perturbation/stress** (our atlas work was all resting-state). |
| Binder generation (3rd generator) | **BoltzGen** (Boltz team; preprint Nov 2025, v2) | 🔵 | Repo is **`github.com/HannesStark/boltzgen`** — *not* `jwohlwend/boltz` (that one is Boltz-1/2 only). MIT. `pip install boltzgen`, py ≥ 3.11; weights auto-download from HF (`boltzgen1_diverse`, `boltzgen1_adherence`). Wet-lab (v2 preprint): nanobody hits **6/10** novel targets (<30 % id to any bound PDB), miniprotein **5/10**, at ≤15 designs/target. Native **residue-level `binding:` AND `not_binding:`** site control; multi-chain targets via YAML `include: chain:`. | A **third generator with a different prior** — the same lever ODesign was (R30b), after PXDesign bounded at 0/80. The **`not_binding:` field is a native negative-design handle**: the closest thing yet to specifying MUT-vs-WT discrimination *at generation time* instead of only post-hoc scoring (R26f had to bolt negative design on with ProteinMPNN). |

### Honest blockers on those two — read before spending a session
- **CellGemma is Tier B at best, and we must not treat it as ground truth.** No wet-lab validation on the model
  card (benchmarks are held-out computational only; Tahoe unseen-perturbation Pearson Δ 0.56 vs 0.26 mean-shift
  baseline). Independent 2026 work is unkind to this whole model class: an ICML-2026 paper finds virtual-cell
  models **inflate perturbation effect sizes** and undermine causal-GRN recovery, and the Virtual Cell Challenge
  wrap-up reported nearly every submission did **worse than a naive mean-cell baseline on MAE**. There is **no
  independent CellGemma-vs-STATE benchmark yet**. This is consistent with what `EVIDENCE_AND_HANDOFF.md` already
  says (Ahlmann-Eltze 2025) — the position has not changed, the models just got bigger.
- **CellGemma does NOT close the ρ residual.** Tempting, but wrong: ρ (recognizer-leak *correlation* in stressed
  normal cells, R35's #1 load-bearing wet number) is a **joint/covariance** quantity across recognizers in single
  cells. CellGemma emits a **ranked mean-residual DE list**, which is structurally the wrong output for a
  covariance. Its perturbation fine-tuning is also overwhelmingly **cancer cell lines** (Tahoe-100M, SciPlex3,
  LINCS, K562/Jurkat/HepG2/RPE1); **primary normal** appears only in pre-training tissues and PBMCs. ρ stays wet.
- **BoltzGen probably does NOT fit a free Colab T4.** Weights are **~39 GB total** (~6 GB Boltz + ~33 GB ESMFold2);
  ESMFold2 needs a **CUDA-13-compatible driver**; fused kernels need **compute capability ≥ 8** (T4 is 7.5).
  VRAM is **not stated anywhere**. Treat A100-class as the assumption, and dependency-resolve locally first (rule 7).
- **BoltzGen has a memorization failure mode at binder length 73–76** (generation can collapse to ubiquitin).
  **Our ODesign binders are 80-mers** — uncomfortably close to that band. If we run BoltzGen on KRAS, sweep length
  and check for collapse explicitly. Authors **do not** claim zero-shot plug-and-play; **selectivity and
  developability are not addressed** by the model.

## Context finds (don't install, but they change how we run R30c)

- **The 2025 *Science* pMHC trio is the published precedent for our external key** — Householder et al. designed an
  α-helical **TCR-mimic** vs NY-ESO-1/HLA-A\*02 at **Kd 9.5 nM**; Liu et al. designed binders for **11 pMHC-I
  targets across 4 HLA alleles**, including neoantigens. All used **RFdiffusion + ProteinMPNN + AF2** — the stack
  we already have.
  **The actionable nugget:** they **deliberately restricted the design space to α-helical folds**, because
  RFdiffusion/ProteinMPNN are biased that way, *and it improved discovery rates*. Our ODesign 50 were
  unconstrained-fold 80-mers. **A fold constraint is a cheap, untried knob for the next binder round.**
- **Patient-specific neoantigen TCR mimics are still listed as an OPEN problem** in a June-2026 *Immunology &
  Cell Biology* review. Per CLAUDE.md rule 6 that absence is **neutral-to-good** — it is the gap we are working in,
  not evidence we are wrong.
- **Chai-2** — best published de-novo hit rates (**~16 % antibody, ~68 % miniprotein**, 52 antigens, BLI-validated).
  **But access-gated** — Chai-1 had open weights, Chai-2 does not. Not runnable by us; keep as the bar to beat.

## Corrections to the rows above (from this scan)
- **`Protenix-v2` 🟡** — the real release is **Protenix-v1 (ByteDance, Feb 2026)**. No "v2" confirmed; fix that row.
- **No Boltz-3 exists.** Boltz-1 (Nov 2024) → Boltz-2 (Jun 2025) → BoltzGen (Nov 2025). The company launched
  8 Jan 2026 and its newer **BoltzMol-1 / BoltzProt-1 (Jun 2026) are PROPRIETARY and billed by token** — not the
  free webserver pattern we rely on. The open line is Boltz-2 + BoltzGen.
- **AlphaFold3 still reportedly edges Boltz on raw structure**; Boltz's advantage is affinity prediction, which
  AF3 lacks. Nothing here displaces Protenix/AF2-IG as our dual-oracle pair.

## How this maps to our plan
1. **Generate**: PXDesign (primary) + ODesign (epitope-specified cross-check) once PIK3CA/KRAS folds land.
2. **Fold/score**: Protenix + ColabDesign-AF2 (specificity = MUT-vs-WT, seed-matched).
3. **Stability**: BioEmu on any binder that clears pae≤10 / plddt≥80.
4. Orchestrators (OVO/ProteinDJ) only if we scale past hand-driving — verify-repo first; not needed yet.
