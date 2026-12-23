# RUNG-30c — AnewFold v1 results (third oracle): **the binder does not engage, in either state**

Run 2026-12-23/24. AnewFold v1, seed 42, 10 recycles, 200 steps, 5 samples, MSA **on**,
templates **on**. Complex = HLA-A\*11:01 groove (A, 182) + 10-mer peptide (B) + ODesign binder
(C, 80). Raw API responses in `raw/`, chain-level confidence in `chainpair/`.

## Read the right number

The server's headline `iptm` is a **whole-complex** average, and this complex contains a real,
native interface: **A↔B, the pMHC itself**. That alone scores ~0.93, which drags the global
number to ~0.65 **even when the designed binder does nothing**. The hypothesis is about the
binder, so the statistics that matter are `chain_pair_iptm[C][B]` (does it read the mutated
peptide?) and `chain_pair_iptm[C][A]` (does it sit on the groove?).

## Result — 5 complete MUT/WT pairs (10 folds)

Reproduce with `python scripts/78_rung30c_anewfold_analysis.py`.

| binder | C↔B MUT | C↔B WT | **Δ(C↔B)** | C↔A MUT | C↔A WT | A↔B MUT | A↔B WT |
|---|---|---|---|---|---|---|---|
| seed123_bb1 | 0.0877 | 0.0914 | −0.0037 | 0.1423 | 0.1575 | 0.9348 | 0.9250 |
| seed2024_bb1 | 0.0606 | 0.0694 | −0.0087 | 0.1293 | 0.1498 | 0.9099 | 0.9172 |
| seed2024_bb7 | 0.0501 | 0.0483 | +0.0018 | 0.0929 | 0.1044 | 0.9144 | 0.9333 |
| seed31337_bb1 | 0.0619 | 0.0602 | +0.0017 | 0.1287 | 0.1278 | 0.9432 | 0.9239 |
| seed31337_bb2 | 0.0403 | 0.0457 | −0.0055 | 0.0888 | 0.0831 | 0.9491 | 0.9460 |

```
POSITIVE CONTROL  A<->B (native pMHC):  0.9099-0.9491   mean 0.9297
DESIGNED INTERFACE C<->B (binder-pep):  0.0403-0.0914   mean 0.0616  -> 15x BELOW the control
  passers at bar 0.80: 0/5
DISCRIMINATION  MUT-WT on C<->B: mean -0.0029  sd 0.0046  positive in 2/5
```

## Why this is a *well-controlled* negative

**Every run carries its own positive control.** A↔B lands at **0.91–0.95 in all eight folds** —
the oracle demonstrably resolves a real interface in this very system, with these very inputs,
in the same forward pass. Against that control, the binder's own interfaces at **0.04–0.16**
cannot be dismissed as model insensitivity or a bad configuration. **The designed binder does
not engage the pMHC.**

This is what the AF2-IG half was missing: AF2 said "no binding" but had no internal control, so
"the config under-calls binding" stayed a live alternative. It no longer is.

## Two oracles now agree — and an earlier reading of mine was wrong

A first pass compared AnewFold's **global** i_ptm (0.661) against AF2's **binder-interface**
i_ptm (0.182) and concluded AnewFold saw 3.6× better binding, i.e. that the AF2 half was a
methodology artifact. **That was an error: the two numbers measure different things.** Compared
like for like — binder interface vs binder interface — AF2 (i_ptm 0.18, pae_interaction 26–29)
and AnewFold (C↔B 0.04–0.09, C↔A 0.08–0.16) **agree: the binder does not bind.** The commit
that carried the wrong reading is `318958d`; this file supersedes it.

## Discrimination

MUT−WT on C↔B is **+0.0018, −0.0088, −0.0021, −0.0054** across the four binders — centred on
zero and inconsistent in sign, with WT marginally *higher* in three of four. There is no
discrimination signal. But the honest statement remains: **discrimination is not directly
testable here, because there is no binding to discriminate with.** What has changed is that the
"maybe the oracle is just blind" escape is now closed by the A↔B control.

## What this does and does not close

* ODesign **cleared generation** (R30b: 44/50 dock the G12D Asp, median 3.9 Å) — that stands.
* Docking the mutated residue in the generator's own model is **necessary but not sufficient**;
  two independent evaluators say the resulting binders do not form an interface.
* Mechanistically unsurprising: one Gly→Asp at p6 of a 10-mer buried in an MHC groove is a tiny
  perturbation of a large surface, and nothing forces a generator's pose to survive an
  independent folder.
* **This is the third oracle, not the pre-registered bar.** Co-certification is Protenix AND
  AF2-IG. The real Protenix run (`notebooks/protenix_r30c_colab.ipynb`,
  `protenix_base_default_v1.0.0`) is what formally closes C7.

## Quota (read from `/api/infer/quota`, not assumed)

`daily_quota: 10 / 24 h`, `max_active_tasks: 2`. 16 folds cannot complete in one day; the
orchestrator therefore submits so that **MUT/WT pairs complete first** — an unpaired fold
wastes one of ten slots. Remaining binders (seed31337_bb1, seed42_bb3, seed42_bb4, seed777_bb9)
need the next quota window.
