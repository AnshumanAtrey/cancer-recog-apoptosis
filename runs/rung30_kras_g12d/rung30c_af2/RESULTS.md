# RUNG-30c — MUT-vs-WT discrimination, **AF2-IG half** (2026-12-23)

The test R30b left open. ODesign generated 50 binders that *dock* on the G12D Asp
(44/50 within 5 Å, median 3.9 Å). Docking the Asp is **necessary but not sufficient** —
a binder can touch p6 through backbone geometry and grip WT (Gly) just as hard, and real
mass-spec puts WT KRAS on normal lung and testis (R32). This is the discrimination test.

**Run:** Colab T4, `notebooks/binder_score_r30c_colab.ipynb`, commit `021c4a0`.
Top 8 binders by ODesign hotspot engagement × {MUT, WT} = **16 folds**, ColabDesign/AF2
(`use_multimer=False`, `num_recycles=3`), hotspot pinned to `B6`. Exit clean, ~16 min.
Artifacts: `colab_runs/20261223T171705Z_021c4a0/`, runlog `rung30c_20261223T165649Z_021c4a0.log`.

## The fix this run carried

The KRAS-v2 scorer folded WT **only if** the MUT fold passed (`pae≤10 ∧ plddt≥80`). No
design ever passed, so WT never ran — that gate is the mechanical reason the ledger records
*"MUT-vs-WT never triggered = discrimination UNTESTED"* across 80 designs. **R30c folds both
states unconditionally.** So unlike v2, we now have the WT numbers.

## Result

| binder | MUT pae | WT pae | ΔPAE | MUT iptm | WT iptm | Δiptm | MUT plddt |
|---|---|---|---|---|---|---|---|
| seed31337_bb2 | 26.41 | 27.17 | +0.76 | 0.182 | 0.180 | +0.001 | 60.4 |
| seed123_bb1 | 27.04 | 27.70 | +0.65 | 0.196 | 0.193 | +0.002 | — |
| seed777_bb9 | 28.16 | 28.72 | +0.56 | 0.146 | 0.148 | −0.002 | — |
| seed2024_bb1 | 27.48 | 27.97 | +0.49 | 0.148 | 0.149 | −0.001 | — |
| seed2024_bb7 | 28.60 | 29.02 | +0.42 | 0.111 | 0.118 | −0.007 | — |
| seed42_bb3 | 28.76 | 29.18 | +0.42 | 0.111 | 0.114 | −0.004 | — |
| seed42_bb4 | 28.52 | 28.60 | +0.08 | 0.127 | 0.132 | −0.004 | — |
| seed31337_bb1 | 28.47 | 28.06 | −0.41 | 0.132 | 0.159 | −0.027 | — |

**0/8 pass the AF2 half of the bar.**

## What this does and does NOT say (read before citing)

**It does NOT say the binders fail to discriminate.** Nothing binds *either* state. The bar
is `pae_interaction ≤ 10`; every MUT value is **26–29**, about 3× worse. `i_ptm` is
0.11–0.20 where a real interface wants >0.5. `binder_plddt` is ~60 against a bar of 80 —
these aren't even folding confidently. The ΔPAE spread (+0.08…+0.76, one at −0.41) and
Δiptm (±0.03) are **noise between two non-binding poses**, not weak selectivity.

**The honest claim:** *AF2 (no-multimer) finds no confident binding in either state, so
MUT-vs-WT discrimination is **unmeasurable from this oracle**.* Writing "the ODesign binders
do not discriminate" would overclaim — v2's failure mode has changed shape, not vanished.

## Two caveats that keep this from being a clean negative

1. **This config is known to under-call binding.** `docs/TOOLS.md` records that the
   ColabDesign no-multimer setup "under-calls binding (within-model specificity still
   valid)". Within-model MUT-vs-WT is exactly what we measured, and within-model there is
   no signal — but the **absolute** numbers may be pessimistic. → the **Protenix half
   matters MORE, not less**: it is AF3-class with proper multimer handling and is the
   better absolute-binding read. Staged in `../rung30c_protenix/` (16 jobs).
2. **ODesign and AF2 flatly disagree.** ODesign's own all-atom model placed these binders
   on the Asp (median 3.9 Å, 44/50 in contact); AF2 says no interface at all. This is the
   same generator-vs-evaluator split as the **r = −0.41 AF2/Protenix anti-correlation** that
   bounded PXDesign in v2 — now reproduced with a *different* generator. That pattern is
   itself a finding: the bottleneck may be oracle disagreement, not binder quality.

## UPDATE 2026-12-24 — caveat 1 is now ANSWERED (AnewFold, third oracle)

Caveat 1 above said the absolute numbers here may be pessimistic because this config folds the
binder with no MSA and no template. That is now settled, and **it does not rescue the designs**.

AnewFold v1 was run on the same 8-binder × {MUT, WT} set **with MSA and templates ON**
(`../rung30c_anewfold/RESULTS.md`, 5 complete pairs so far). Reading the **chain-pair** numbers
rather than the whole-complex average:

* binder↔peptide (C↔B) = 0.040–0.091, **mean 0.062**
* binder↔MHC (C↔A) = 0.083–0.158
* **native pMHC (A↔B) = 0.910–0.949, mean 0.930 — a built-in positive control in every fold**

The designed interface is **15× below** the control. So with MSA, with templates, and with a
different model, the binder still does not engage — and the control proves the oracle was not
blind. **Compared like for like, this AF2 half and AnewFold agree.**

One trap worth recording: AnewFold's headline `iptm` is ~0.65 for these complexes, which looks
like success. It is a whole-complex average inflated by the native A↔B interface. An earlier
reading of mine used it and wrongly concluded the AF2 half was a methodology artifact; retracted
in `954c69c`. **Never compare a whole-complex i_ptm against a binder-interface i_ptm.**

Caveat 2 (ODesign vs AF2 disagreement) is likewise resolved in the same direction: two
independent evaluators now disagree with the generator, not with each other.

## Status

- AF2-IG half: **DONE**, 0/8, discrimination unmeasurable (above).
- Protenix half: **PENDING** — `../rung30c_protenix/jobs/` (16 three-chain jobs, verified
  to differ at peptide position 6 only).
- R30c verdict stays **OPEN** until both oracles report. Co-certification by Protenix AND
  AF2-IG is the pre-registered bar; one oracle cannot close it either way.
- Wet residual unchanged: in-silico fold ≠ measured affinity; the MUT/WT ΔΔG is the
  load-bearing unmeasured quantity.
