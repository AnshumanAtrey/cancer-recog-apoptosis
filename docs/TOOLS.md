# TOOLS — computational design/fold/MD arsenal (with HONEST verification status)

Consolidated from Anshuman's mid-2026 cross-check + tools we've actually run. **Rule 5 applies: a tool being on
this list ≠ verified-working for us.** Status column = MY confirmation level, not the source's claim. Verify the
repo installs + runs (or use the webserver) BEFORE any GPU spend (the project has burned sessions on this).

**Status:** 🟢 used/verified by us · 🔵 repo+paper confirmed by me (not yet run) · 🟡 catalog (Anshuman-provided, UNverified by me — check repo before use)

## What we ACTUALLY use (the live pipeline)
| Role | Tool | Status | Notes |
|---|---|---|---|
| Binder generation | **PXDesign** (ByteDance) | 🟢 | webserver protenix-server.com (A100s, free). Made strong pMHC binders R26c/d. Add Prediction = fold; Add Design = binder. ⚠️ **that server now redirects to AnewFold** (2026-12-23); the design side is unchecked since → see *Protenix access routes* below. |
| Folding / discrimination oracle | **Protenix** (ByteDance, AF3-class) | 🟢 | Folded IDH1 + BRAF + (queued) PIK3CA/KRAS pMHC. seed-match MUT/WT for specificity. ⚠️ **the webserver is GONE** → run it locally or via a wrapper; see *Protenix access routes* below. |
| AF2 cross-check scoring | **ColabDesign / AF2** (mk_afdesign_model, binder protocol) | 🟢 | the `score()` in every RUNG-26 run; no-multimer config under-calls binding (within-model specificity still valid). |
| MHC presentation | **MHCflurry 2.x** | 🟢 | local venv `/tmp/mhc`; the RUNG-28 screen + BRAF/PIK3CA presentation calls. |
| Allele-specific CRISPR | own scanner (SpCas9-NGG/NG, Cas12a) | 🟢 | scripts/54–56; + off-target scanner scripts/61/62 (pigeonhole, GRCh38). |
| RFdiffusion + ProteinMPNN | dl_binder_design recipe | 🟢 | runs on a free T4 (R26b, 50 backbones). ProteinMPNN reused for negative design (R26f). |

### Protenix access routes — the R30c unblocker (checked 2026-12-24)

| Route | Status | Real Protenix? | Cost | Chain-pair i_ptm? | Verdict |
|---|---|---|---|---|---|
| **Local** — `notebooks/protenix_r30c_colab.ipynb` | 🔵 built, 1 failed batch | ✅ `protenix_base_default_v1.0.0`, Apache-2.0 weights | free, no daily quota | ✅ we parse it ourselves | **DEFAULT — run this first** |
| **ProteinIQ** — proteiniq.io/app/protenix | 🟡 unverified by us | ⚠️ official v1/v0.5 **checkpoints**, but on their own accelerated build *"Protenix 2.0.0+IQ"* | credits, ≥50/job | ✅ emits `chain_pair_iptm` | **best paid fallback** |
| **Neurosnap** — neurosnap.ai/service/Protenix | 🟡 unverified, **version unreadable** | ❓ cites `bytedance/Protenix`; no version string readable | credits, numbers not readable | ❓ "interface metrics", unspecified | **last resort** |
| ~~protenix-server.com~~ | ❌ GONE | ❌ redirects to AnewFold; Protenix not selectable | — | — | **never file its output as Protenix** |

- **Why this table exists.** `protenix-server.com` now redirects to Anew Labs' **AnewFold** (menu: Auto / AnewFold v1 /
  AnewFold v1-Constraint). Filing AnewFold output as "the Protenix half" silently **swaps the oracle**. (Running AnewFold
  was still right — as a declared *third* oracle, which is what R30c did.)
- **ProteinIQ — facts from its own page (2026-12-24).** States plainly it is *"not affiliated with ByteDance"* and *"not the
  official service"*. Checkpoints offered: `Protenix v1 base (368M, cutoff 2021-09-30)` **[default]**, `v1 base cutoff
  2025-06-30`, `constraint base`, `mini`, `mini ISM`, `mini default`, `tiny default`; it does **not** run Protenix-v2.
  Pricing by token band (default model, 5 samples/seed, guidance off): ≤150 = 50 credits · 151–500 = 75 · 501–1,000 = 150 ·
  1,001–1,500 = 250 · 1,501–2,000 = 400 · 2,001–2,500 = 600 · 2,501–3,000 = 900 · 3,001–4,000 = 1,250. Multipliers: **MSA ×2**,
  guidance +20 %, constraint +10 %, mini 0.35×. Caps: ≤10 entries per molecule type · 4,000 residues total · seeds 1–5 ×
  samples/seed 1–5 (≤25 structures) · MSA search 15 min then the job fails. Inputs: one entry per molecule — protein
  FASTA/PDB/ENT (≤50 MB) or RCSB ID, `.a3m` MSA attachable per chain. Outputs: `ranking_score, plddt, ptm, iptm, gpde` +
  per-chain **and chain-pair** scores (its page says: with ≥3 chains read `chain_pair_iptm`); per-atom pLDDT in the CIF
  B-factor column; token-pair PAE **only** if "Export atom confidence JSON" is on. Free tier: not stated.
- **Our R30c job sizing** *(my arithmetic off their table, not their quote)*: MHC `A/1-108` + peptide `B/1-10` + binder
  `C/1-80` ≈ **198 residues → the 151–500 band = 75 credits**, ×2 with MSA = 150 → the pre-registered **top-8 × {MUT,WT} =
  16 folds ≈ 1,200 credits (2,400 with MSA)**.
- **Neurosnap — facts from its own page (2026-12-24).** Login required to submit; "Try Free" button + a Pricing link exist;
  says it returns *"local confidence, predicted aligned error, and interface metrics"*. But the model list, version string,
  input formats, credit-usage rate and estimated cost are all **JavaScript-rendered and did not load** — so the one fact
  that decides whether it is usable (*which* model actually runs) cannot be read from the page. Privacy: *"Your research
  remains yours"*; policy not read. **Confirm the version string in its UI before trusting any output.**
- **Decision rule for every route.** Record the exact model/version string in the run log, and report **chain-pair** i_ptm
  — C↔B (binder·peptide) and C↔A (binder·MHC) — with the native **A↔B pMHC pair as the built-in positive control**. The
  whole-complex average is inflated by A↔B to ~0.65 and must never be quoted: that error was made and retracted
  (`318958d` → `954c69c`).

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

| Role | Tool | Status | Notes |
|---|---|---|---|
| Perturbation / "virtual cell" | **CellGemma** (Google DeepMind, **1 Dec 2026**) | 🔵 | Apache-2.0, weights `google/cellgemma-e4b` on HF. **Why it matters here:** turns the open Obstacle-1 item into a runnable test — does `IFNG` re-light the R18b expression-dark MHC window? — plus a cheap pre-screen for R23-style program leak **under stress** (all our atlas work was resting-state). **Does NOT close ρ** (see blockers). |
| Binder generation (3rd generator) | **BoltzGen** (Boltz team; preprint Nov 2025, v2) | 🔵 | MIT; repo **`github.com/HannesStark/boltzgen`** — *not* `jwohlwend/boltz` (that one is Boltz-1/2 only). **Why it matters here:** a 3rd generator with a different prior — the same lever ODesign was (R30b) after PXDesign bounded at 0/80 — and its native `not_binding:` field is the first handle that specifies MUT-vs-WT discrimination **at generation time** instead of only post-hoc (R26f had to bolt negative design on with ProteinMPNN). |

**CellGemma — verified facts (model card).** Gemma-4-E4B, 4.5 B effective params, >564 M cell states · predicts the
**residual** DE shift (ranked `+GENE`/`-GENE`) against a mean-shift baseline → per-assay `ExpressionDecoder` MLP →
continuous LFC vector · perturbations: small molecule (name+SMILES+conc), **CRISPR knockdown**, **cytokine (e.g.
`IFNG`)**, clinical treatment — **combinations supported** (write each in full) · ~18 GB VRAM bf16; 4-bit loads on a
16 GB T4 but accuracy *"has not been formally benchmarked"*.

**BoltzGen — verified facts (repo + preprint).** `pip install boltzgen`, py ≥ 3.11; weights auto-download from HF
(`boltzgen1_diverse`, `boltzgen1_adherence`) · wet-lab (v2 preprint): nanobody hits **6/10** novel targets (<30 % id to
any bound PDB), miniprotein **5/10**, at ≤15 designs/target · residue-level **`binding:` AND `not_binding:`** site
control · multi-chain targets via YAML `include: chain:`.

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
1. **Generate**: ODesign (epitope-specified; the generator that worked, R30b) + BoltzGen (`not_binding:` negative design) — PXDesign is bounded (0/80) **and** its webserver is gone.
2. **Fold/score**: Protenix + ColabDesign-AF2 (specificity = MUT-vs-WT, seed-matched) — for Protenix see **Protenix access routes** above; local notebook first, ProteinIQ as the paid fallback.
3. **Stability**: BioEmu on any binder that clears pae≤10 / plddt≥80.
4. Orchestrators (OVO/ProteinDJ) only if we scale past hand-driving — verify-repo first; not needed yet.
