# RUNG-46 — Does the circuit's own protein betray it to the immune system?

**Script:** `scripts/81_circuit_immunogenicity.py` · **Result:** `rung46_circuit_immunogenicity.json`
**Figure:** `rung46_circuit_immunogenicity.png` · **Log:** `runs/logs/rung46_circuit_immunogenicity_20261224T223921Z_f5c30d7.log`

---

## Why this question, and why the stake is higher than usual

RUNG-44 left two delivery routes standing:

| | reach (RUNG-43, n=14,712) | carries |
|---|---|---|
| **Route A** single AAV, toehold ×2, no nuclease | 0.46 % of patients | human iCasp9 only |
| **Route B** dual AAV, split-intein SpCas9 | 2.78 % of patients | + 1,368 aa of *S. pyogenes* protein |

The usual worry about Cas9 immunogenicity is **efficacy** — T cells clear transduced cells, the
therapy fades. Here the stake is sharper. This therapy's whole value is **selectivity**: kill the
cancer cell, spare the normal one, let the cell's own AND-gate decide. A CTL response against the
circuit's own protein kills every transduced cell **indiscriminately** — cancer and normal alike.

An AND-gate with 10⁻¹¹ false-death (RUNG-34) is worth nothing if a T cell kills the cell anyway.
Immunogenicity does not blunt this design; it **deletes its reason to exist**.

## Method

Real sequences from UniProt. Every 9-mer enumerated, then an **exact self-filter** against the
20,414-protein reviewed human proteome — self peptides are tolerized by negative selection, so
only non-self peptides can drive a response. Survivors scored with MHCflurry over the project's
existing 20-allele panel with carrier frequencies (imported from RUNG-11/33, never retyped).

**Controls — both ends anchored before any comparison is reported:**

| control | result | |
|---|---|---|
| human serum albumin (should be entirely self) | **0 / 601** foreign 9-mers | **PASS** |
| GFP (foreign, documented immune clearance in gene therapy) | **230 / 230** foreign (100 %) | **PASS** |

## Result 1 — the two routes are not remotely equivalent

| | Route A (toehold) | Route B (SpCas9) |
|---|---:|---:|
| protein length | 405 aa | 1,391 aa |
| non-self 9-mers | **24** | **1,407** |
| of which predicted presented (rank ≤ 2 %) | **4** | **633** |
| HLA alleles presenting ≥1 | 9 / 20 | **20 / 20** |
| % of people with a presenting allele | **76 %** | **98 %** |

Every one of SpCas9's 1,383 unique 9-mers is non-self. Not most — all of them.

**Read the population figures carefully.** 76 % vs 98 % looks like a small gap, but that metric
*saturates*: it asks only whether a person has ≥1 presenting allele. The quantity that scales a
T-cell response is **epitope breadth**, and there the gap is **4 vs 633 — a 158× difference**.
The population percentage is the wrong number to compare routes on, and is reported here only so
it cannot be quoted out of context.

## Result 2 — "Route A is all human" is false, and provably so

iCasp9 is built from two human parents, so it is routinely described as non-immunogenic. It is
not. It is a **fusion carrying a point mutation**:

```
FKBP12(1-108, F36V) + (G4S)×3 linker + caspase-9(135-416)
```

That yields **24 non-self 9-mers**: **9 from the F36V mutation**, **15 from the fusion junctions**.

### The F36V detail

F36V is not an arbitrary substitution — it swaps phenylalanine for **valine**, and valine is a
canonical **HLA-A\*02:01 C-terminal anchor**. A\*02:01 is the most common allele in the panel
(43 % carrier frequency). Testing it the way RUNG-17 tests agretopicity — score the mutant *and*
its wild-type counterpart, since a peptide already presented in WT is tolerized self:

| peptide | WT counterpart | allele | rank MUT | rank WT | |
|---|---|---|---:|---:|---|
| `GMLEDGKKV` | `GMLEDGKKF` | **HLA-A\*02:01** | **0.392** | 2.457 | **6.3× — created by the mutation** |
| `GMLEDGKKV` | `GMLEDGKKF` | HLA-C\*05:01 | 1.003 | 2.398 | **2.4× — created** |
| `GMLEDGKKV` | `GMLEDGKKF` | HLA-B\*15:01 | 3.830 | 0.276 | 0.07× — mutation *destroys* it |
| `DGKKVDSSR` | `DGKKFDSSR` | HLA-A\*68:01 | 0.968 | 1.049 | 1.08× — already self |

**2 genuine neo-epitopes**, presented as mutant while the wild-type is not. The engineering
choice that makes iCasp9 drug-inducible also manufactures an A\*02:01 epitope in ~43 % of people.
The effect is allele-specific, not uniform — on B\*15:01 and A\*24:02 the mutation *reduces*
binding — which is why it had to be measured per allele rather than asserted.

## What this changes

- It does **not** say Route B is impossible. It says Route B's immunological cost is large,
  concrete, and falls on ~98 % of people with 633 presented epitopes.
- It **removes the free lunch** from Route A. The toehold route is far cleaner (4 vs 633) but it
  is not zero, and its epitopes come from parts we chose and could change.
- Two of Route A's epitopes are **design-dependent, therefore fixable in silico**: the (G4S)×3
  linker and the F36V anchor are our choices. A different linker and a different chemically-induced
  dimerisation domain would be the obvious next test.

## CEILING

- MHCflurry predicts **presentation, not immunogenicity**. A presented foreign peptide is
  necessary but not sufficient for a T-cell response. These counts **bound** the risk; they do not
  measure it.
- The self-filter is **exact** 9-mer matching. Near-self peptides (1–2 mismatches) can be tolerized
  too, so foreign counts are an **upper** bound.
- The reference is SwissProt canonical sequences only — **splice isoforms and TrEMBL are excluded**,
  so a peptide present only in a human isoform is miscounted as foreign. Same conservative direction.
- **Only 9-mers** are scored; 8-, 10- and 11-mers are presented too, so absolute counts are
  underestimates. The **route comparison** is the robust quantity, not the totals.
- **Pre-existing immunity is not modelled.** Most adults have been exposed to *S. pyogenes* and
  *S. aureus*, so memory T cells against Cas9 epitopes plausibly already exist — which would make
  Route B's real risk **higher** than this presentation-only analysis shows.
- HLA carrier frequencies are European-weighted; population percentages shift with ancestry.
- **MHC class II is not modelled at all** (CD4 help, antibody responses).

---

## Cutoff sensitivity (RUNG-46b/47b — project rule 3)

The numbers above use one MHCflurry %rank cutoff. Rule 3 requires threshold-sensitive numbers as
ranges, so `scripts/85_immunogenicity_sensitivity.py` sweeps 0.5–3.0
(`rung46b_cutoff_sensitivity.json`, log `runs/logs/rung46b_cutoff_sensitivity_20261224T230619Z_67d56f8.log`).

| cutoff | Route A ep. | Route B ep. | breadth | A pop. | B pop. | incumbent linker | best linker |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 1 | 282 | 282× | 43.0% | 97.5% | 0.0% | 0.0% |
| 1.0 | 3 | 435 | 145× | 57.5% | 97.5% | 10.0% | 0.0% |
| 1.5 | 3 | 547 | 182× | 64.9% | 97.5% | 15.4% | 10.0% |
| 2.0 | 4 | 629 | 157× | 76.1% | 97.5% | 49.4% | 10.0% |
| 3.0 | 4 | 762 | 190× | 90.1% | 97.5% | 80.7% | 38.4% |

**All four load-bearing claims are ROBUST across the whole band:**

1. Route B's epitope breadth stays **145–282×** Route A's — never close.
2. Route A is **never epitope-free** — "all human, therefore invisible" is false at every cutoff.
3. F36V **gains ≥1 allele its wild type does not reach** at every cutoff.
4. RUNG-47's best linker **never loses** to the incumbent.

**What is NOT robust is the population percentage.** Route A moves 43% → 90% across the band while
the breadth ratio barely moves. So the population figure must be quoted as a **range, not a point**,
and the **comparison (breadth) is what carries the finding** — which is what this rung said from
the start about the metric saturating.

One honest nuance the sweep exposes: F36V's gain/lose pattern runs 1/1, 1/1, 2/2, 2/2, **1/5**. At
loose cutoffs it *removes* more alleles than it adds. F36V does not uniformly raise immunogenicity —
it **shifts which alleles present the region**, always creating at least one the wild type lacks.
That matches this rung's own "2 created, 2 destroyed" finding rather than contradicting it.
