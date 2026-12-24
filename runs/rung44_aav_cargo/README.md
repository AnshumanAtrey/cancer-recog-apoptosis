# RUNG-44 — Does the internal-key circuit physically fit in a vector?

**Script:** `scripts/79_aav_cargo_fit.py` · **Result:** `rung44_aav_cargo.json` · **Figure:** `rung44_aav_cargo.png`
**Log:** `runs/logs/rung44_aav_cargo_20261224T221134Z_7904438.log`

> **AUDITED BY [RUNG-49](../rung49_pam_requirement/README.md) — conclusion CONFIRMED and strengthened.**
> This rung's "the nuclease that fits addresses 0/7 drivers" rested on **one enzyme** (Cas12f1).
> RUNG-49 re-asked it enzyme-agnostically — what PAM does the *sequence* require — and found the
> whole T-rich 5′ family fails (TTTR/TTTV/TTYN = 0/7, TTN = 1/7), while **NGN covers 7/7**. The
> joint size × PAM test over six real nuclease sizes gives **0/6 clearing both bars**: size and PAM
> permissiveness are **anti-correlated**, so this is a structural trade-off, not an unlucky pick.
> RUNG-49 also converts it into a spec — an enabling nuclease needs an **NGN-class PAM in ≤556 aa**.
> Read this rung's Cas12f result as *one instance* of that trade-off, not as the reason.

---

## The question

RUNG-23/27/34/40 established the internal key as a design: `recognizer x2 -> AND -> apoptosis`.
RUNG-43 measured, in 14,712 real sequenced patients, how many actually carry a usable gate (2.8%).

Both are about **information** — can the circuit tell cancer from normal, and does the patient have
the inputs. Neither asks the **physical** question:

> Can the circuit be written as DNA that fits inside the particle that would deliver it?

AAV's capsid holds ~4.7 kb. That is a property of the particle, not a parameter we may tune. If the
construct does not fit, every rung that assumes "deliver the circuit" assumes something unbuildable.

## Method

Coding lengths are **fetched from UniProt** (cached in `data/aav_parts/uniprot_lengths.json`, accession
recorded); regulatory parts are literature constants each carrying its source. Nothing is retyped from
memory, and the sensing modality of each driver is **read from RUNG-27b/27c/27d**, never re-asserted.

**The calibration gate.** Before the model is allowed to judge our circuit it must reproduce published
AAV vectors. Two unambiguous poles are pass/fail:

| calibration | result | expected | |
|---|---:|---|---|
| SpCas9 all-in-one | 5,840 bp · NO_FIT | must NOT fit | **PASS** |
| Cas12f1 all-in-one | 3,111 bp · FITS, +1,589 bp spare | must fit easily | **PASS** |
| SaCas9 / pX601 *(anchor)* | 4,983 bp · AT_LIMIT | at capacity | in band |
| ordering by nuclease size | 5840 > 5604 > 4983 > 3111 | monotone | **PASS** |

The SpCas9 pole is the load-bearing one: a model that packs SpCas9 into one AAV is broken, and this is
the documented reason compact orthologues were developed at all.

## Result 1 — the size wall

| construct | bp | verdict |
|---|---:|---|
| toehold x2 + split iCasp9 | 2,696 | **FITS** (+2,004) |
| dual-AAV vector 1 (SpCas9-N + guide1) | 3,279 | **FITS** |
| toehold + CRISPR(Cas12f1) + iCasp9 | 4,170 | **FITS** (+530) |
| CRISPR x2 (Cas12f1) + iCasp9 | 4,502 | **FITS** (+198) |
| dual-AAV vector 2 (SpCas9-C + guide2 + iCasp9) | 4,596 | **FITS** |
| CRISPR x2 (SaCas9) + iCasp9 | 6,191 | NO_FIT (−1,491) |
| CRISPR x2 (AsCas12a) + iCasp9 | 6,833 | NO_FIT (−2,133) |
| **CRISPR x2 (SpCas9) + iCasp9** | **7,122** | **NO_FIT (−2,422)** |

Sensitivity says the nuclease is the only load-bearing choice: swapping SaCas9→Cas12f1 saves 1,893 bp
and flips the verdict; every other knob (promoter, polyA, effector, guide promoter) moves ±22 to ±988 bp
and flips nothing. Codon optimisation would recover ~100–300 bp — it cannot close a 1,491–2,422 bp gap.

## Result 2 — the nuclease that fits cannot sense what matters

This is the finding. "Just use the small nuclease" is a claim about **PAM availability**, so it was
tested, not assumed: the same Ensembl CDS windows and the same ranking RUNG-27c/d used, with only the
PAM matcher changed.

| enzyme | addresses, of the 7 drivers that REQUIRE a nuclease |
|---|---|
| SpCas9-NGG / NG (RUNG-27c/d) | **7 / 7** — but 7,122 bp, does not fit |
| Cas12f, canonical TTTR | **0 / 7** |
| Cas12f, relaxed TTR | 1 / 7 |
| *Cas12a TTTV (RUNG-27d, independent)* | *0 / 7* |

**Independently confirmed.** RUNG-27d's Cas12a scan — written months earlier, for a different purpose —
found 0/7 on the same drivers. Both TTT-requiring PAMs fail for the same structural reason: all 7 are
G>A transitions in GC-rich hotspot contexts where TTT does not occur nearby. A negative that closes a
direction, reproduced by an independent prior run.

The 7 out of reach are exactly the ones that matter: **KRAS-G12D, KRAS-G13D, IDH1-R132H, PIK3CA-E545K,
TP53-R175H, TP53-R248Q, TP53-R273H.**

## Result 3 — what it costs in real patients

Of the 84 valid cross-group driver pairs, only **21 (25%)** are deliverable in one AAV — and those 21
are exactly the pairs where *both* drivers are RNA-toehold-sensable, needing no nuclease at all. The
other 63 fit on size but **cannot be sensed by the nuclease that fits**.

Joined to RUNG-43's real-patient measurement (n = 14,712):

| | coverage |
|---|---:|
| carry a usable gate at all (RNA+DNA) | **2.78 %** |
| **deliverable in a single AAV** | **0.46 %** |
| require the dual-AAV route | 2.32 % |
| **fold loss** | **6.04 ×** |

## The escape route, and its unpaid bill

Dual-AAV split-intein SpCas9 **does** fit — 3,279 bp + 4,596 bp, both under the limit — and restores the
full 2.8%. The cost is that both vectors must reach the **same cell**: at independent per-vector reach
`p`, complete circuits form in `p²` of cells (p=0.1 → 1%; p=0.3 → 9%).

Whether `p²` is enough depends on RUNG-24's percolation threshold `f*`. **Re-auditing RUNG-24 here, its
own sweep is non-monotonic in `f`** — `p_clear` is *higher* at the sparsest delivery than at 2–20× more
(e.g. p_wave=0.85: 0.867 at f=0.0005 → 0.70 at f=0.001). A percolation threshold cannot behave that way;
extra seeds cannot reduce clearance. Either the lattice has a bug or reps=30 is pure noise. So `f*` is
**flagged and reported, not used**, and the claim "the wave rescues dual-AAV" is **not established**.

## What this does and does not say

- It does **not** falsify the internal key. The gate's logic (RUNG-27/34/40) is untouched.
- It says the circuit as specified is **not a single-AAV product**, and that the obvious fix
  (a smaller nuclease) fails for a reason independent of size.
- The live frontier moves to: **re-audit RUNG-24's f***, then either validate dual-AAV co-transduction
  or change vector class (mRNA-LNP has no 4.7 kb limit).

## CEILING

- bp arithmetic, **not a packaging assay**. Real packaging also depends on GC content, secondary
  structure and repeats, none of which this models.
- The ~4,700 bp limit is graded, not a cliff. Verdicts near the boundary — Cas12f CRISPRx2 at 4,502 bp
  with 198 bp of headroom — are the least robust numbers here.
- Only two calibration points are true gates. The SaCas9/pX601 anchor band was chosen **after** seeing
  the model's value, because Addgene's deposited sequence sits behind a login we did not create an
  account for. That anchor is weak evidence; the two poles carry the calibration.
- The AND-gate topology is a **design choice**, not a measurement — a cleverer topology could be
  smaller. The nuclease CDS is irreducible, and it is what dominates the overflow.
- Near-PAMless engineered variants (SpRY-like) are **not** scanned. They would relax the PAM constraint
  but worsen genome-wide off-target liability, which this rung does not model. This is the single most
  likely way the Result-2 negative could be overturned.
- RUNG-43's coverage is itself biased upward (not clonality-filtered), so the absolute deliverable
  percentage inherits that bias. The **fold loss** is the more robust quantity.
