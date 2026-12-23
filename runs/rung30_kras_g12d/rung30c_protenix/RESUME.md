# How to resume the Protenix batch

The free Colab runtime is time-capped (~1 h 50 min was offered on 2026-12-24, zero compute
units). 16 folds at ~5.2 min each do not fit in one session, so **the batch is designed to be
resumed, and resume has been verified running, not just read in the code.**

## What survives a runtime death

`WORK = /content/drive/MyDrive/cancer-recon/rung30c_protenix` — **on Google Drive.**
Cell 3 writes `preds/<job>.done.json` **immediately after each fold**, not at the end. Each
marker holds every confidence JSON that fold produced (5 files). So a death loses **only the
fold in flight**.

What does NOT survive: the run log. `new_log()` writes into the cloned repo under `/content`,
which dies with the runtime. The fold *data* is safe on Drive; the narrative log is not.
Mitigation: a local watcher captures the notebook's visible output every 3 min, so the log can
be reconstructed (see `colab_runs/` for how the AF2 half was reconstructed once before).

## To resume

1. Open `notebooks/protenix_r30c_colab.ipynb` in Colab on a **T4**.
2. Runtime > Run all. Cell 1 re-installs (~10 min: torch 2.7.1 + cuequivariance, plus
   `apt-get install kalign hmmer`), re-mounts Drive, re-clones the repo.
3. Cell 3 prints `[skip ] <name> (already on Drive)` for every completed fold and continues
   from the first incomplete one. **It is idempotent — re-running costs nothing but the install.**
4. Cell 4 harvests whatever is on Drive and bundles to Downloads, whether or not all 16 are done.

Partial results are still usable: job order interleaves MUT/WT per binder, so what completes
is **complete pairs**, and discrimination needs both states of a binder to score at all.

## Two traps already hit, now guarded

* **Missing `kalign`/`hmmer`** — Protenix shells out to them; they are not in the wheel. The
  first batch lost all 16 folds to this in ~9 s each and still bundled a `0/0` "verdict".
  Cell 1 now apt-installs both and hard-exits if `kalign` is absent, and Cell 2 (the smoke
  test) now RAISES on failure instead of letting Run-all walk into the batch.
* **Protenix writes back into the input directory** — after folding `X.json` it leaves
  `X-update-msa.json` and `X-final-updated.json` beside it. Cell 2 smoke-tests `jobs[0]`, so
  Cell 3's glob saw 18 files and folded two duplicates of `seed123_bb1_MUT` (~8 min wasted,
  and phantom rows in the ranking). Cells 3 and 4 now exclude those suffixes by name and
  assert the canonical count is 16.

## Reading the results

Use **chain-pair** confidence, never the whole-complex `iptm`. Chains are A = HLA-A*03:01
(182 aa), B = peptide (10 aa), C = designed binder. `A<->B` is a built-in positive control:
it is a real pMHC interface and should score ~0.9. The designed interface is `C<->B`.
A whole-complex average is dominated by A<->B and will read ~0.65 even when the binder does
nothing — that mistake was made and retracted on this rung (commit `954c69c`).
