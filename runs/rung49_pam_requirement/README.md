# RUNG-49 — What PAM would a single-AAV nuclease need? (auditing RUNG-44's n=1 negative)

**Script:** `scripts/84_pam_requirement.py` · **Result:** `rung49_pam_requirement.json`
**Log:** `runs/logs/rung49_pam_requirement_20261224T225549Z_6d993b8.log`

---

## Why this rung exists

RUNG-44 closed the single-AAV route on two legs: SpCas9 is too big, and the compact nuclease that
**does** fit — Cas12f1 — addresses **0/7** of the drivers that need a nuclease.

The second leg is a **negative that closes a route, resting on one enzyme**. Rule 5 says verify a
negative at least as hard as a positive, because a false negative is silent — it kills a real
option nobody revisits. RUNG-27d had already flagged this exact gap in writing:
*"enAsCas12a (TTYN) / SpRY (near-PAMless) would relax further — noted, not scanned."*

So the question is not "does *this* enzyme work" but **what PAM permissiveness is required**, and
what it costs. That is enzyme-agnostic: a property of the sequence around the hotspots, computed
from reference CDS, independent of anyone's recall of a published enzyme spec.

**Control:** the generic IUPAC scanner must reproduce RUNG-27d's two published scans before
anything else is believed. It does — **16/16 and 16/16**.

## What the sequence requires

| motif | geom | density | covered | missed |
|---|---|---:|---:|---|
| NGG | 3′ | 0.062 | 5/7 | p53-R175H, R273H |
| **NGN** | 3′ | **0.250** | **7/7** | — none — |
| NRN / NNN | 3′ | 0.50 / 1.00 | 7/7 | — none — |
| NNGRRT | 3′ | 0.016 | 1/7 | 6 drivers |
| NNNRRT | 3′ | 0.062 | 4/7 | KRAS-G12D, p53-R248Q, R273H |
| NNNNCC | 3′ | 0.062 | 5/7 | IDH1-R132H, PIK3CA-E545K |
| TTTV / **TTTR** / TTYN | 5′ | 0.012 / **0.008** / 0.031 | **0/7** | all seven |
| TTN | 5′ | 0.062 | 1/7 | six |

The T-rich 5′ family fails **completely** — not just Cas12f. These are G>A mutations in GC-rich
context; `TTT` simply isn't there. Relaxing to TTYN or TTN doesn't rescue it. **NGN is the
cheapest motif reaching 7/7.**

## The joint test — the one that actually decides

Coverage alone decides nothing: RUNG-44's constraint is size **and** PAM.

| nuclease | aa | PAM | bp | size verdict | coverage | both? |
|---|---:|---|---:|---|---:|---|
| SpCas9 | 1368 | NGG | 7,136 | NO_FIT | 5/7 | no |
| SpCas9-NG | 1368 | NGN | 7,136 | NO_FIT | **7/7** | no |
| SaCas9 | 1053 | NNGRRT | 6,191 | NO_FIT | 1/7 | no |
| SaCas9-KKH | 1053 | NNNRRT | 6,191 | NO_FIT | 4/7 | no |
| Nme2Cas9 | 1082 | NNNNCC | 6,278 | NO_FIT | 5/7 | no |
| **Cas12f1** | 422 | TTTR | **4,502** | **FITS** | **0/7** | no |

**0/6 clear both bars.** The only one that fits covers nothing.

**RUNG-44's conclusion is CONFIRMED and strengthened.** It is not "we picked an unlucky enzyme" —
**size and PAM permissiveness are anti-correlated** across the real landscape. Permissive PAMs ride
on ~1,368-aa proteins; compact proteins carry restrictive T-rich PAMs. My first reading of the
coverage table — that Nme2Cas9's 5/7 rescued the route — was **wrong**: it covers 5/7 but packages
at 6,278 bp, 1,578 bp over the limit.

## The deliverable: a specification, not just a dead end

Solving RUNG-44's size model (non-nuclease cargo = **3,032 bp**, 3.0 bp/aa):

> **An enabling nuclease needs an NGN-class PAM in ≤ 556 aa** (≤ 4,700 bp, FITS),
> **or ≤ 656 aa** at the packaging edge (≤ 5,000 bp).

SpCas9-NG has the right PAM at **2.5× too large**. Cas12f1 has the right size at the wrong PAM.
The gap is a concrete protein-engineering target: a ~550-aa nuclease with NGN-class recognition —
a size class where, today, only T-rich-PAM enzymes are known.

**Dual-AAV (RUNG-44) remains the route that works now**, at the immunogenicity cost RUNG-46 measured.

## CEILING

- PAM presence is **necessary, not sufficient** — it says nothing about cutting efficiency, seed
  stringency, or whether an enzyme with that motif *and* that size exists. This is a spec to shop
  against, not an enzyme.
- The enzyme names on the 6-mer motifs (SaCas9, SaCas9-KKH, Nme2Cas9) are **labels for commonly
  cited PAMs and were not verified against primary literature here**. The scan is a statement about
  the **motif**; check any enzyme's published PAM and length before acting on a pairing.
- Density is a uniform-composition proxy for off-target load. A looser PAM can only make RUNG-31/31b's
  genome-wide off-target picture worse, and that scan would need re-running per candidate enzyme.
- Seed lengths are taken from the Cas9 (10 nt) and Cas12a (6 nt) families; a novel compact enzyme
  may differ, shifting allele-specificity either way.
- Only the reference CDS window around each hotspot is scanned, as in RUNG-27c/d.
- The size model, its graded thresholds and its calibration ceiling are RUNG-44's, inherited whole —
  including that the SaCas9/AsCas12a anchor band was chosen after seeing the model's value.
