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
This is not hypothetical — on 2026-12-24 the runtime was reclaimed at its maximum duration and
the whole log went with it; the console had to be scraped back out of the browser DOM
(`colab_runs/20261223T200348Z_1529c85/cell*_console.txt` are that capture, not the original).
Mitigated since: the heartbeat thread copies the log to `WORK/run_live.log` on Drive every
30 s, so at most one beat is lost.

## To resume

1. Open `notebooks/protenix_r30c_colab.ipynb` in Colab on a **T4**.
2. Runtime > Run all. Cell 1 re-installs (~10 min: torch 2.7.1 + cuequivariance, plus
   `apt-get install kalign hmmer`), re-mounts Drive, re-clones the repo.
3. Cell 3 prints `[skip ] <name> (already on Drive)` for every completed fold and continues
   from the first incomplete one. **It is idempotent — re-running costs nothing but the install.**
4. Cell 4 harvests whatever is on Drive and bundles to Downloads, whether or not all 16 are done.

Partial results are still usable: job order interleaves MUT/WT per binder, so what completes
is **complete pairs**, and discrimination needs both states of a binder to score at all.

## Three traps already hit, now guarded

* **Missing `kalign`/`hmmer`** — Protenix shells out to them; they are not in the wheel. The
  first batch lost all 16 folds to this in ~9 s each and still bundled a `0/0` "verdict".
  Cell 1 now apt-installs both and hard-exits if `kalign` is absent, and Cell 2 (the smoke
  test) now RAISES on failure instead of letting Run-all walk into the batch.
* **Protenix writes back into the input directory** — after folding `X.json` it leaves
  `X-update-msa.json` and `X-final-updated.json` beside it. Cell 2 smoke-tests `jobs[0]`, so
  Cell 3's glob saw 18 files and folded two duplicates of `seed123_bb1_MUT` (~8 min wasted,
  and phantom rows in the ranking). Cells 3 and 4 now exclude those suffixes by name and
  assert the canonical count is 16. Cell 2 also probes against a **copy** on `/content` now,
  so the canonical `jobs/` directory stays clean.
* **Protenix exits 0 while writing `NaN`** — the 2026-12-24 batch ran 18/18 folds, ~88 min of
  T4, and every number was `NaN`, coordinates included. The smoke-test gate checked only
  `returncode != 0`, so it passed, and Cell 4 printed `0/8` — which reads exactly like a
  negative result. Cell 2 now **probes configs until one yields finite coordinates AND a
  finite i_ptm**, confirms the winner at full budget, and raises otherwise; Cell 3 refuses to
  start without that proof; Cell 4 prints `VOID` rather than a pass count if nothing is finite.
  Full post-mortem: `../colab_runs/20261223T200348Z_1529c85/FAILED_RUN.md`.

## Reading the results

Use **chain-pair** confidence, never the whole-complex `iptm`. Chains are A = HLA-A*03:01
(182 aa), B = peptide (10 aa), C = designed binder. `A<->B` is a built-in positive control:
it is a real pMHC interface and should score ~0.9. The designed interface is `C<->B`.
A whole-complex average is dominated by A<->B and will read ~0.65 even when the binder does
nothing — that mistake was made and retracted on this rung (commit `954c69c`).

**Check `N_msa` before trusting any number.** On 2026-12-24 Protenix accepted `--use_msa true`
and still ran single-sequence: hmmsearch found 2323 sequences for the HLA chain and the MSA
actually fed to the model held exactly 1, because no MSA server is configured. Cell 2 now
prints a loud warning and writes `msa_depth` into the summary JSON. A depth-1 run is not
invalid, but it is **MSA-free** and must be labelled so — AF2-IG was MSA-free too, so the two
oracles stay comparable to each other, but both are weaker than the pre-registered design
assumed.
