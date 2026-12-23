# This run FAILED. Its summary is NOT a result.

`rung30c_protenix_summary.json` in this directory reports `n_folds: 0, n_passers: 0`.
That is an **empty run**, not a negative finding. Do not cite it as evidence about the
binders.

**What happened.** All 16 folds died in ~9 s each:

```
RuntimeError: Kalign binary not found in system PATH
[rank ] 0 folds harvested
[VERDICT] Protenix i_ptm >= 0.8 on MUT **and** MUT > WT: 0/0
```

Protenix shells out to `kalign` (and `hmmer`) for its MSA/template pipeline. Neither ships
in the PyPI wheel, so `pip install protenix` succeeded and the failure only appeared at
fold time. A pip dependency-resolve cannot catch this: it is an **apt** dependency, not a
PyPI one. Fixed by adding `apt-get install -y kalign hmmer` to Cell 1
(Protenix `docs/training_inference_instructions.md`).

**Second defect, worse than the first.** Cell 2 is a smoke test whose entire job is to stop
a broken environment before the batch. It *printed* the failure and did not raise, so
`Run all` walked straight into 16 doomed folds and then bundled a `0/0` verdict that reads
like a result. Cell 2 now raises on a non-zero exit.

The log is kept because the failure mode is the point. See `../../rung30c_protenix/` for
the real run once it exists.
