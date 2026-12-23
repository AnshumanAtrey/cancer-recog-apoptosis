# This run is VOID. Its `0/8` verdict is NOT a result.

Second attempt at the Protenix half of R30c. It is **not** a negative finding about the
binders. Every number the model emitted is `NaN`. Do not cite it, and do not let the
phrase `0/8` from Cell 4 leak into STATUS, the ledger, or any write-up.

```
[rank ] 18 folds harvested
binder                   MUTiptm   WTiptm   d_iptm  MUTptm   WTptm
seed123_bb1                  nan      nan      nan     nan     nan
...  (all 8 binders, every column)
[VERDICT] Protenix i_ptm >= 0.8 on MUT **and** MUT > WT: 0/8
```

That `0/8` is arithmetic on `NaN`, nothing more.

## What actually happened

All four cells ran to completion. Nothing errored.

- Cell 1: kalign + hmmer installed, Protenix 1.1.0 installed, Drive mounted, T4 present.
- Cell 2: smoke test, `exit=0` in 232 s.
- Cell 3: **18/18 folds, exit 0 each, ~300 s each, 0 failures**, ~88 min of T4 time.
- Cell 4: harvested 18, printed the table above, bundled.

Protenix logged `succeeded. Model forward time: 109.28s` and wrote five `.cif` files and
five `summary_confidence_*.json` per fold. The files are the right size and the right
shape. They are also entirely `NaN`:

```
"plddt": NaN, "gpde": NaN, "ptm": NaN, "iptm": NaN,
"chain_gpde": [NaN, NaN, NaN],
"chain_pair_iptm": [[0.0, NaN, NaN], [NaN, 0.0, NaN], [NaN, NaN, 0.0]]
```

and so are the structures — **2159 of 2159 ATOM lines, in all five samples**:

```
ATOM N N  . SER A 1 1 . 1 SER A N  nan nan nan nan 1 1 1.0
```

So this is not a confidence-head problem. The whole forward pass produced `NaN` and the
writer serialised it without complaint. There is no salvageable structure here.

## Why it was not caught before burning 88 minutes

Cell 2's smoke test exists precisely to stop a broken environment before the batch. It
raised only on `p.returncode != 0`. Protenix **exited 0 while emitting `NaN`**, so the
gate passed. The smoke test even *printed* `iptm: nan` — the evidence was on screen 88
minutes before the batch finished, and the gate was not looking at it.

This is the same failure as the previous run (`../20261223T194541Z_88ea485/`) one level
up: last time the gate checked nothing, this time it checked the wrong thing. Cell 2 now
asserts the smoke fold's coordinates and confidences are **finite**, not merely that the
process exited 0.

## Root cause: NOT established

Ruled out, empirically, in the same kernel right after the batch:

```
cc (7, 5)   name Tesla T4   bf16_supported True
BF16 matmul nan? False      FP32 matmul nan? False      FP16 matmul nan? False
```

"A T4 is Turing and cannot do bf16" is the obvious story and it is **wrong** — plain bf16
matmul on this GPU is clean. Whatever overflows is further in.

Still untested, in priority order (`protenix pred --help` exposes all of them):

1. `--dtype fp32` — default is `bf16`; the failure may be in a reduction, not a matmul.
2. `--trimul_kernel` / `--triatt_kernel` — the fused triangle kernels are the usual
   suspects on SM 75 and can emit garbage rather than erroring.
3. `--enable_fusion false`, `--enable_tf32 false` — TF32 needs Ampere; a T4 is SM 75.

None could be tested: the runtime hit its maximum duration and disconnected
("Your daily free of charge resource allowance has run out"), so there is no GPU left
today. The next run must test #1 on **one** fold before spending the batch.

## Second defect, independent of the NaN

The MSA was empty. Protenix reported:

```
N_asym 3, N_token 272, N_atom 2159, N_msa 1
```

`N_msa 1` is the query and nothing else. On disk, for chain 0 (the 182-aa HLA-A*03:01):

```
hmmsearch.a3m    657012 bytes   2323 sequences   <- template search, fine
non_pairing.a3m     190 bytes      1 sequence    <- the MSA actually fed to the model
pairing.a3m         190 bytes      1 sequence
```

So `--use_msa true` was accepted and the model still ran single-sequence, because no MSA
server was configured. Even had the numerics held, this would not have been the run we
intended, and it is not a like-for-like comparison with anything that used a real MSA.
Fix this before trusting a Protenix number. (AF2-IG was *also* run without an MSA, so the
two oracles remain comparable to each other — but both are then weaker than the
pre-registered design assumed.)

## Also in this run: two phantom folds

Folds 1 and 2 are `seed123_bb1_MUT-update-msa` and `seed123_bb1_MUT-final-updated` —
Protenix's own derived inputs, which it writes back into the input directory. The
executing notebook predates commit `43091bd`, which added the `_DERIVED` filter, so the
glob saw 18 files instead of 16. ~8 minutes of runtime, and two phantom rows that would
have reached the ranking table. Already fixed; recorded here because this run shows the
behaviour.

## About the files in this directory

The real run log (`runs/logs/rung30c_protenix_20261223T200348Z_1529c85.log`) **did not
survive**. It was written to `/content` inside the runtime, not to Drive, and the runtime
was reclaimed. The `cell*_console.txt` files here were captured from the notebook's DOM
over CDP after the fact — they are the same text that was on screen, but they are a
capture, not the original artifact. `diagnostics_postmortem.txt` holds the probes quoted
above.

The 18 `preds/*.done.json` markers (each carrying that fold's five confidence JSONs) are
on Drive at `MyDrive/cancer-recon/rung30c_protenix/preds/`. They are all `NaN` and are not
worth pulling into the repo.

**State of the R30c Protenix half after this run: still not delivered.** Two attempts,
both void, for two unrelated reasons. AF2-IG (0/8) and AnewFold v1 (0/5 on chain-pair
confidence) are unaffected and still stand.
