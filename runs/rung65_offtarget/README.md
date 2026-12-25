# RUNG-65 — the first off-target screen the RNA arm has ever had: 13/15 clean, 2 dangerous

**Script:** `scripts/101_transcriptome_offtarget.py` · **Result:** `rung65_offtarget.json`
**Log:** `runs/logs/rung65_offtarget_20261225T053951Z_6389327.log`

---

## The gap this closes

R31b scanned the genome for the CRISPR arm's guides. **Nothing equivalent had ever been run for
the RNA switch sensors.** Every rung from R53 to R64 asked only whether a sensor tells the mutant
allele from the wild-type allele *of its own gene*. None asked the question that decides whether
the device is safe in a human:

> does this sensor open on some **other** transcript, anywhere in the transcriptome?

An off-target hit fires the apoptosis gate in a cell with no cancer mutation at all, and **no
amount of allele discrimination protects against it**.

## Why this is not R31b's screen

Cas9 needs near-perfect complementarity plus a PAM, so "≤1 mismatch" is the right scope there. A
toehold switch has no such cliff — it opens if the invading duplex **out-competes its own stem**.
So the screen is energetic, and the sensor's own hairpin is the natural threshold. It is used as
one.

**Substrate:** Ensembl GRCh38 release-113 CDS — **123,845 transcripts, 148.8 Mnt**.

## Positive control first

| | |
|---|---|
| every sensor finds its **own** gene | **15/15 ✅** |

Without this a clean result would be worthless — it would mean the screen sees nothing, not that
there is nothing to see. This is what makes the 13 negatives believable.

## Result — 13 clean, 2 not

| | |
|---|---:|
| sensors screened | 15 |
| distinct candidate sites examined | 8,177 |
| sites passing the energetic filter | 4,369 |
| **off-target transcripts that open a gate** | **34** |

| sensor | opens | worst example |
|---|---:|---|
| **NRAS Q61K** | **32** | TRAF3IP3, ΔG −31.90, invasion 0.634 |
| **NRAS Q61R** | **2** | **TBX10, ΔG −33.60, invasion 0.999** |
| the other 13 | **0** | — |

TBX10 at **invasion 0.999** is a fully opened apoptosis gate on an unrelated transcript.

## The cause is one number, and it unifies with R63

| | hairpin ΔG | margin (hairpin − worst off-target) | openers |
|---|---:|---:|---:|
| NRAS Q61K | **−16.70** | **+15.20** | 32 |
| NRAS Q61R | **−22.20** | **+11.40** | 2 |
| median of the other 13 | **−53.80** | −9.10 | 0 |

The two failures have by far the weakest hairpins, and are the **only two** whose hairpin is
weaker than their own best off-target duplex. Both are 25-nt sensors with a 15-nt toehold —
a **10-nt stem** — the extreme corner of R62's grid, where affinity is maximal.

**R63 showed that weakening the stem destroys ALLELE discrimination. R65 shows it also destroys
TRANSCRIPT specificity. One element, both roles: the stem is the specificity element.**

And the deeper cause is the objective function. **R62 ranked by Kd, and Kd rewards a weak stem**,
because a weak stem is cheap to open. The liability was selected for.

## Consequence for the coverage number

Dropping the two sensors: **0.0219 → 0.0203**, gap closed 64.5% → **55.2%**. R66 attempts a rescue.

## Honest ceiling

* **CDS only** — 5′/3′ UTRs and non-coding RNA are not screened, and a sensor could find a site in
  either.
* A 12-nt seed catches every site of length ≥24 with ≤1 mismatch and every ≥12-nt contiguous
  complementary run. Weaker, more heavily mismatched sites are out of scope — and cannot beat a
  stem anyway.
* Off-target windows are scored **excised**, without the real transcript's local structure. That
  makes the screen **conservative**: it over-counts reachable sites.
* **Expression is not weighted** — a site in a transcript never expressed in the target tissue
  counts the same as one in a housekeeping gene.
* Only the top 40 energetic candidates per sensor go through the device test.
