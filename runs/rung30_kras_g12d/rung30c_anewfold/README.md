# RUNG-30c — AnewFold v1 (**third oracle**, NOT the Protenix half)

## Why this directory exists at all

On 2026-12-23, going to submit the pre-registered Protenix half, `protenix-server.com`
**302-redirected to `https://models.anewlabs.tech/anewfold/`**. TLS on the Protenix domain is
clean (Let's Encrypt, CN=protenix-server.com, valid to 2027-02-14), so this is the domain
holder's own redirect, not a hijack. Anew Labs' research page lists AnewFold, Protenix and
SeedFold as its models; a third-party review says Anew Labs was spun out of ByteDance in
June 2026 — **uncorroborated by either company, so treat that as unverified**.

The decisive detail: on that server the model menu offers only

```
Auto  |  AnewFold v1  |  AnewFold v1 · Constraint
```

**Protenix is no longer selectable.** Submitting here and filing it as "the Protenix half"
would silently swap the oracle and break comparability with the June KRAS folds and with the
0/80 PXDesign dual-oracle bound. So:

* **this directory = AnewFold v1, recorded as a THIRD oracle**, and
* the real Protenix runs from the Apache-2.0 release in `notebooks/protenix_r30c_colab.ipynb`
  (model `protenix_base_default_v1.0.0`; `protenix-v2` weights are proprietary per upstream).

Co-certification still means **Protenix AND AF2-IG**. AnewFold does not satisfy either slot.

## Settings

Seed 42, 10 recycles, 200 diffusion steps, 5 samples, **MSA on, templates on** — the Protenix
notebook is deliberately matched to these, so the two oracles differ in the MODEL, not the
sampling budget.

## Server quota (read from `/api/infer/quota`, not guessed)

```json
{"daily_quota": 10, "max_active_tasks": 2, "max_queued": 50, "api_rate_per_minute": 120}
```

**10 predictions per 24 h, 2 concurrent.** 16 jobs therefore cannot complete in one day. The
orchestrator submits in an order that **completes MUT/WT pairs first** — a lone MUT says
nothing about discrimination, so an unpaired fold is a wasted slot out of only ten.

## The result that matters so far

First fold back, `r30c_seed31337_bb2_MUT` (4 min 21 s):

| metric | AnewFold v1 (MSA+tmpl) | AF2 (no MSA, no template) |
|---|---|---|
| i_ptm | **0.661** | 0.182 |
| pTM | 0.696 | 0.696 |
| binder pLDDT | **80.4** | 60.4 |
| clash | none | — |

**3.6× higher i_ptm and +20 pLDDT on the identical binder and identical complex.** This is
direct evidence for the caveat `docs/TOOLS.md` already carried: the AF2 configuration used in
the AF2-IG half folds the binder from **bare sequence with no MSA and no template**, which is
AF2's weakest regime. The AF2 half's "0/8 — nothing binds either state" is therefore
**substantially a methodology artifact**, not a property of the designs.

**This does NOT yet say the binders discriminate.** i_ptm 0.661 is a confident *interface*,
but discrimination is a MUT-vs-WT comparison and the WT partner of this binder had not been
folded when this was written. A binder that grips MUT at 0.66 and WT at 0.66 is useless — WT
KRAS sits on normal lung and testis (R32). The pair is the experiment; the single number is not.

## Files

* `submissions.json` — task ids, submit times, and harvested metrics per job.
* `raw/<job>.json` — unmodified `/api/infer/detail/task` response per finished job.
