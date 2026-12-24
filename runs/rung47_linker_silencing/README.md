# RUNG-47 — Can Route A be made immuno-silent by design?

**Script:** `scripts/82_linker_immunosilencing.py` · **Result:** `rung47_linker_silencing.json`
**Log:** `runs/logs/rung47_linker_silencing_20261224T224415Z_4d4f2f9.log`

---

## The question

RUNG-46 found Route A — the only circuit that fits in a single AAV — is not the "all human,
therefore invisible" construct it is usually called. Its iCasp9 effector carries 24 non-self
9-mers: **9 from the F36V mutation, 15 from the fusion junctions.**

Those two sources are not equal, and that asymmetry is the whole point of this rung:

- **F36V is functional.** It is what makes iCasp9 dimerise on its small molecule. Change it and
  the drug stops working, so its epitopes are a cost of the *mechanism*.
- **The linker is structural.** It exists only to let two domains fold independently. Nothing
  requires `(G4S)×3`. If another linker is silent, that is a **free fix**.

So: a design question, not a measurement one.

**Control:** the incumbent `(G4S)×3` must reproduce RUNG-46's junction count. It does — **15 = 15**.

## Stage 1 — twelve real linkers from the literature

| linker | len | foreign 9-mers | presented | % people |
|---|---:|---:|---:|---:|
| `(GS)×6` | 12 | 13 | **1** | **30.5 %** |
| `(G4S)×3` *(incumbent)* | 15 | 15 | 2 | 49.4 % |
| `(G4S)×2` / `(G4S)×4` | 10 / 20 | 15 | 2 | 49.4 % |
| `(GGS)×5` | 15 | 15 | 2 | 52.5 % |
| XTEN-like | 16 | 24 | 7 | 62.6 % |
| `A(EAAAK)₂A` | 12 | 20 | 7 | 75.3 % |
| `(EAAAK)×3` *(rigid)* | 15 | 21 | 8 | 83.0 % |
| `(PA)×6` *(rigid)* | 12 | 16 | **10** | **91.2 %** |

**Rigid linkers are much worse** — `(PA)×6` exposes 91 % of people. Charged/structured linkers
supply exactly the anchor residues MHC-I likes. That alone is worth knowing before anyone picks
a rigid linker for stability reasons.

## Stage 2 — reading the output told us what to search

`SGFGDVGAL` is presented for **every** G/S-family linker and absent only from the rigid `EAAAK`
one. Look at the peptide: it is the linker's **last residue** (S, in every G/S linker) followed by
caspase-9's own `GFGDVGAL`.

So the junction epitope is controlled by the **terminal residue**, not the linker family. That
converts an open-ended design question into one small enough to search **exhaustively**: the two
junction-adjacent residues, 20 × 20 = 400 linkers.

## Stage 3 — the exhaustive scan, and the floor

| | presented | % people |
|---|---:|---:|
| incumbent `(G4S)×3` | 2 | 49.4 % |
| **best of 400** (`X` + `(GS)×5` + `G`) | **1** | **10.0 %** |
| zero-epitope options found | **0 / 400** | — |

**A 5× reduction in population exposure is available for free** — same length, same flexibility,
same chemistry, just a different terminal residue. But **zero is not reachable**, and the reason
is precise:

The surviving peptide in every best-case linker is **`GSGSGSGGF`**. Its C-terminal anchor is **F —
caspase-9's own Phe136**. HLA-B\*15:01 prefers F at that position, and B\*15:01's carrier frequency
is 0.10, which is exactly the 10 % floor observed.

**The floor is set by the effector's own sequence, not by our assembly.** No linker can remove it,
because removing it would mean changing caspase-9 itself.

## What this says

1. The junction contribution is **reducible 5×, not removable** — and we now know the exact
   residue responsible for the remainder.
2. **Rigid linkers are an immunological mistake** here, by a wide margin.
3. **F36V's 2 neo-epitopes (RUNG-46) remain**, since they are the mechanism, not the assembly.
4. Combining the best linker with RUNG-46's accounting, Route A's floor is ~1 junction epitope
   (10 % of people) + 2 F36V epitopes — against Route B's **633 epitopes in 98 % of people**.
   The gap between the two routes widens, it does not close.

## CEILING

- Only **junction-spanning** 9-mers are scored. F36V's epitopes and the rest of the construct are
  unchanged and are **not** counted here.
- A linker is scored for **epitopes only**. Flexibility, length, protease sensitivity and effect on
  caspase-9 dimerisation are **not modelled** — an immuno-silent but rigid linker could impair the
  effector. Rigid candidates are included precisely so that trade-off is visible, and any pick
  needs a folding/function check before use.
- Same presentation-≠-immunogenicity ceiling as RUNG-46: predicted presentation **bounds** the
  risk, it does not measure a T-cell response.
- MHC class II is not modelled; linkers can carry CD4 epitopes too.
- The exhaustive scan fixes a `(GS)` core and varies only the two junction-adjacent residues. A
  search over the full 8-residue junction window is 20⁸ and was not attempted — so "0/400" means
  *no such terminal-residue pair*, not *no such linker anywhere in sequence space*.
