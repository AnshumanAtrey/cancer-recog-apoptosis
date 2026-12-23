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

## The result — see `RESULTS.md` for the full table

**The designed binder does not engage the pMHC, in either state, and both oracles agree.**

A first pass here reported i_ptm 0.661 for `seed31337_bb2_MUT` against AF2's 0.182 and called
the AF2 half a methodology artifact. **That was wrong and is retracted.** The server's headline
`iptm` is a WHOLE-COMPLEX average, and this complex contains the real native pMHC interface
(A↔B), which alone scores ~0.93 and drags the global number to ~0.65 even when the binder does
nothing. Compared like for like — binder interface vs binder interface — AF2 and AnewFold agree.

Chain-pair resolved (A=MHC, B=peptide, C=binder), across 4 complete MUT/WT pairs:

* **C↔B** (binder·peptide) = **0.040–0.091**
* **C↔A** (binder·MHC) = **0.083–0.158**
* **A↔B** (native pMHC) = **0.910–0.949**  ← built-in positive control, every run

The A↔B control is what makes this a well-controlled negative rather than another "maybe the
oracle under-calls" result: the model resolves a real interface in the same forward pass, with
the same inputs, at 0.93. The binder's own interfaces are an order of magnitude below that.

MUT−WT on C↔B is +0.002, −0.009, −0.002, −0.005 — centred on zero, inconsistent in sign. No
discrimination signal, though discrimination remains not *directly* testable while nothing binds.

## Files

* `RESULTS.md` — the full table and what it closes.
* `submissions.json` — task ids, submit times, harvested metrics per job.
* `raw/<job>.json` — unmodified `/api/infer/detail/task` response per finished job.
* `chainpair/<job>.json` — chain-level confidence (`chain_pair_iptm` etc). The full PAE matrix
  is ~2.7 MB per fold and is left on the server; each file records its refetch URL.
