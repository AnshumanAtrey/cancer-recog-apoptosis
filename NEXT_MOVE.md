# NEXT MOVE — where we go from here (written 2026-12-25)

A six-scout literature sweep (2025–2026) plus a verification pass on the four load-bearing claims.
**Everything below is published work or our own in-silico state. No wet lab, no new experiment ran for this doc.**

> **Read this first.** The scan changed our position in three ways, in descending order of importance:
> 1. **We are no longer first.** Two groups built autonomous mutation-sensing self-destructs in 2026. Neither built
>    our AND gate, and neither measured immunogenic death, bystander spread or abscopal reach. The white space is
>    now *narrow and precisely defined* instead of wide open.
> 2. **Five numbers we swept as free parameters have been measured by somebody.** The models can stop guessing.
> 3. **A wet-lab benchmark on our EXACT external-key target publishes in ~2 weeks**, and we can pre-register
>    against it for free. This is time-critical and it expires.

**Evidence grades used below:** `[V]` verified by me at the primary source · `[S]` scout-reported, primary source NOT
re-checked · `[S-CORR]` scout-reported and corrected on verification. Rule 5: `[S]` claims are not yet load-bearing.

---

## 1. Pre-emption — what is already built, and what is left

| System | What it does | Delivery | Built an AND gate? | Measured ICD / bystander / abscopal? |
|---|---|---|---|---|
| **Elowitz/Zhu protein circuit** `[V]` | 12VC1/12D4 monobody + **split-TEV** senses mutant RAS at the membrane → engineered caspase-3 **or** TEV-activatable **GSDMA** (pyroptosis) | **mRNA-LNP, systemic** (4A3-SC8, 1.5 mg/kg ×3) | **NO** — single sensor; Discussion does not propose one | **NO — none of the three** |
| **Doudna Cas12a2 shredding** `[V]` | SuCas12a2 guide reads **mutant TP53 mRNA** (mutant base = PFS) → trans-cleavage of chromatin → mitotic catastrophe | LNP, 2 mg/kg tail vein | NO | NO |
| **Benenson RAS classifier** (*eLife* 2026) `[S]` | RAS-GTP binding **AND** MAPK-responsive promoter → HSV-TK | 4 plasmids, no in vivo | **YES — but both inputs are the same pathway** | NO |
| **Ours (design, unbuilt)** | Allele-specific CRISPR reads the **mutation in DNA** → N-input AND → the cell's own death | undecided | planned, N≥3, **orthogonal modalities** | required by design (R37/R39) |

**Verified detail that matters.** Elowitz's headline survival (42 → 145 d) is from **hydrodynamic DNA injection, not
the LNP arm** `[S-CORR]`; the systemic LNP result is "near-complete tumour clearance", group sizes not stated. The
Cas12a2 paper carries an honest negative the scout omitted: **"p53 R248Q-targeting LNPs did not reduce lung tumor
burden in this advanced setting"** `[V]`, and its "7–18% in-tumour delivery" is a **Cre-reporter** readout, not a
measure of Cas12a2 delivery `[V]`. It is a **bioRxiv preprint** — the scout's "*Nature* 656:199–206" citation is
**unverified; the page states no journal publication** `[S-CORR]`.

### What is still unclaimed — our actual contribution, now sharply bounded
1. **A multi-input AND gate across genuinely ORTHOGONAL modalities.** Everyone who built a gate used correlated
   inputs. Benenson's two inputs sit on the same pathway and the circuit **throws a false positive in HT-29**
   (BRAF-mutant, RAS-WT) `[S]` — a published instance of exactly the failure R40 predicted.
2. **A recognition-GATED bystander wave.** Nobody has coupled a cancer sensor to a spreading death signal.
3. **A sensor wired to a DEMONSTRATED immunogenic death** (with an abscopal readout). Sensor + lytic effector now
   exists; sensor + *measured* systemic immunity does not, as of today `[S]`.

**Three of our seven drivers are now somebody's active programme:** TP53-R248Q (Cas12a2) `[V]`, TP53-R273H (CASP,
*Nat Commun* 2024) `[S]`, TP53-R175H (NT-175 TCR-T, ORR 40.9%, ASCO 2026) `[S]`, plus KRAS-G12C/G12D (Elowitz
monobodies, HiFi-Cas9) `[V]/[S]`.

---

## 2. Five beliefs the literature corrects

**2.1 — "0 cutting-competent off-targets genome-wide" may be the wrong metric.** `[V]`
The most important ≤1-mismatch site is the one R31/R31b **excluded as a sanity check: the wild-type allele**, present
in every normal cell at 1–2 copies. ARROW (Bioengineering 12:1237, 12 Nov 2025) measured a perfectly-matched mutant
guide still cutting WT at **11% (EGFR-L858R)** and **66% (KRAS-G12V)**.
*Verification tempered this considerably:* those are **surrogate-reporter numbers in HEK293T**, not endogenous loci;
the paper has real internal inconsistencies (position sets `−9/−12/−15` vs "11 (or 12)"; "five positions" with six
listed); and it contains **no data on any of our seven drivers**. It also does **not** establish a PAM-distal rule —
it numbers from the PAM, and its own best guides split both ways (EGFR best = PAM-distal P9-H; KRAS best =
PAM-proximal P3-H/P6-H). Counter-evidence exists: HiFi-Cas9 reportedly showed no detectable editing in KRAS-WT
cells `[S]`.
**Conclusion: not a refutation — an untested assumption.** Our seed-position-1 claim has never been checked against
measured cleavage data. See action **T1-2**.

**2.2 — A deliberate SECOND mismatch is the standard fix, and we don't use it.** `[V]/[S]`
Three independent systems converge: ARROW (8% mutant vs 0.28% WT) `[V]`; CASP dual-nucleotide crRNA went from
1.5-fold ("undetectable") to **94-fold** `[S]`; Cas13 needed dual guides `[S]`. All seven of our guides are
single-mismatch discriminators.

**2.3 — Our escape model may have the dominant failure mode backwards.** `[S]`
Pooling four multi-target CAR-T trials, **≈82/115 relapses (71%) occurred with every target still expressed** —
attributed to killer exhaustion, not antigen loss. And real antigen loss, when it happens, is dominated by **focal
biallelic deletion and chromatin silencing** (68.4% of talquetamab relapses had GPRC5D mutational events), which run
orders of magnitude faster than the SNVs our `L = μ·N₀` threshold assumes.

**2.4 — iCasp9 is the wrong effector, twice.** `[S]`
No published in-cell **basal leak rate** exists — and leak `L` is the parameter the entire R34–R38 safety case rests
on. It is also clean apoptosis, i.e. tolerogenic, which R39 says fails to reach metastases. **VIPA** (*Cell* 2026)
is the de-risked alternative: gasdermin with its native cleavage site swapped for a protease site, achieving lytic
pyroptotic death **without elevating systemic IL-6/IL-1β/TNF-α** while still expanding CD8/CD4 — an existence proof
for R41's "immunogenic but contained" window.

**2.5 — Delivery is not a scalar, and our 5% seed is optimistic.** `[S]`
Real nanomedicine delivery is **perivascular-clustered**, not uniform-random, which fragments the wave network at
the same `f`. And an N-component AND gate needs all N components **in the same cell**: at 30% each, independent,
f_eff ≈ 0.027. Benchmark LNPs carry ~2.8 mRNA copies/particle with 40–80% of particles empty.

---

## 3. THE MOVE — ranked

### TIER 0 — this week. Nearly free. Two are time-critical.

**T0-1 · PRE-REGISTER our KRAS predictions before Adaptyv publishes. ⏰ EXPIRES ~1st week Jan 2027.** `[V]`
Anthropic × Adaptyv **Challenge 05** is our exact target *and our exact staging*: `VVVGADGVGK` / HLA-A\*11:01 /
**7OW6 chains A–C, TCR removed**. **1,500 designs from 7,816 submissions, 411 participants.** Scored on precisely our
three objectives (bind G12D · not WT · not empty MHC), ranked by WT:G12D K_D ratio. Published under **ODC-BY,
failures included**, per terms §5.3: **first week of January 2027**. *Verified not yet released, four ways.*
**DONE 2026-12-25 → `prereg/adaptyv_challenge05/`** (README.md + predictions.json, committed and pushed;
the public-repo commit timestamp is the proof of date).

**One correction to this item as originally written.** "Freeze our 50 binders' predicted rankings" is not
literally testable: **we never entered, so our 50 are not in their dataset and will never be measured.**
Submissions closed 8–9 Nov 2026; we found the competition on 24 Dec. What the pre-registration therefore
freezes is strictly more useful — eight numbered predictions with falsifiers and six decision rules, in two
tiers: **Tier A** (A1–A5) needs only their published CSV, and **Tier B** (B1–B3) runs our pipeline over
*their* sequences to ask whether our oracle stack predicts *their* measured binding at all. B1 carries an
explicit kill rule: **Spearman ρ ≤ 0.10 and every external-key negative we hold (R26, R30b, R30c) downgrades
from "does not bind" to "cannot tell."** A3 puts our own mechanistic claim at risk on 1,500 attempts where we
had 50. *Cost: an hour, laptop — spent.*

**T0-2 · Prior-art collision check.** Run `adaptyvbio/binder-prescreen` v0.5 `--target kras-pmhc` over our 50 binders:
51 known TCRs from IEDB/VDJdb/PDB + patent sequence listings. *Minutes, free.* `[V]`

**T0-3 · Map SpCas9's own immunogenicity.** We have MHCflurry already. Tile SpCas9 into 8–11mers across common
HLA-A/B/C. Ground truth to validate against: the two known immunodominant SpCas9 epitopes. Context: **58% of people
carry anti-SpCas9 antibodies, 78% anti-SaCas9** `[S]`. *Minutes, CPU. Feeds the §4 fork.*

### TIER 1 — the three runs that can kill or save the design

**T1-1 · ρ / AND-gate independence audit. ← START HERE after Tier 0.**
*Two scouts converged on this independently — the strongest signal in the whole sweep.*
Parse Biosciences **10M-cell PBMC atlas** (12 healthy primary donors, 90 cytokines, 24 h, CC BY-NC). Score each cell
for the programmes our sensors read (p53/DDR, NF-κB, HIF, HSF1, ATF4); compute within-donor, within-cell-type,
within-condition **upper-tail lift `P(both high)/[P(A)·P(B)]`** — not ρ — against a **count-split / binomial-thinning
null with expression-matched random gene sets** (library size and ambient RNA manufacture spurious correlation).
**Decision rule: if programme-level correlation in stressed primary cells is already 0.4–0.7, the AND gate is dead
regardless of device details — and we learn that for free.**
*Free Colab T4 on a 100k-cell slab; 1–2 days including the null.*

**T1-2 · Does our seed rule survive measured cleavage data?**
**CRISPR-Bulge** (MIT licence) bundles **202,040 CHANGE-seq off-targets / 110 sgRNAs** plus reprocessed GUIDE-seq,
**indexed by mismatch position**. Regress measured cleavage on mismatch position/identity → read off the achievable
discrimination ratio for a single-nucleotide SNV at each seed position. **Then re-run our genome scan with the WT
allele as target #1**, and sweep ARROW-style second mismatches (20 positions × 3 bases × 7 guides = 420).
*Resolves 2.1 and 2.2 together. M2 CPU, ~1 day.*

**T1-3 · Can our escape model even produce the clinic's failure mode?**
Fit the layered T+NK+wave model to the observed 115-relapse split (~71% all-targets-retained / ~25% single loss /
~3% double loss), then read off its predictions at 3 targets with NK on. Replace the single SNV rate with three
mechanisms — SNV, **focal biallelic deletion**, **epigenetic silencing**.
**If the model cannot generate a 71% target-retained failure, R21's "100% cure" is an artefact of omitting effector
attrition** and the headline must be downgraded. *Hours, existing code.*

### TIER 2 — the architecture fork (see §4)

**T2-1 · Cargo-budget calculator.** Enumerate every variant (SpCas9 / SaCas9 / hpCasMINI / NanoCas × 1–3 sensors ×
iCasp9 / split-casp3 / gasdermin × single-vector / dual-intein / 3-mRNA), sum real part sizes, overlay the 4.7 kb AAV
ceiling and lentiviral titre decay. **Our current circuit is ~9.4–10.5 kb ≈ 2.1× the AAV limit** `[S]`.
*Hours, laptop. May kill the single-vector design outright — do it before designing anything.*

**T2-2 · Model the protein-sensor arm as a real alternative.** Elowitz's monobody→split-protease sensor is **~2 kb**,
LNP-deliverable, Cas9-free, and already clears tumours in mice. Score both architectures on cargo, immunogenicity,
and **which of our seven drivers each can actually address** (monobodies exist for G12C/G12D; what about TP53 and
IDH1?). *Days, CPU.*

**T2-3 · Swap the effector to a protease-gated gasdermin (VIPA recipe).** Solves ICD (2.4) and plausibly containment
in one move, and VIPA's own motif-optimisation hit 7/25 designs >2× WT cleavage. *Design campaign; start with the
in-silico motif swap.*

### TIER 3 — replace swept knobs with measured values (all cheap, all existing code)

| Model | Swept knob today | Measured replacement | Source |
|---|---|---|---|
| R37 wave containment | `b_n` guessed | **Fas receiver gate 54% vs 2% ≈ 27×**; diffusible:contact ≈ 0.36:0.64; latency 8.2 h vs 16.3 h; half-falloff 30–110 µm | `[S]` *Blood Cancer Discov* 2026 |
| R39 ICD threshold | `i* ≈ 0.26` swept | **≤15% pyroptotic fraction cleared a whole 4T1 graft**; abscopal 19–26% human / 43–67% mouse | `[S]` *Nature* 2020; *Nat Rev Cancer* 2026 |
| R36 delivery | uniform-random `f` | **perivascular-clustered** seeding + co-delivery `P(all N in one cell)` | `[S]` |
| R19/R42 escape | single SNV rate | SNV + **deletion** + **silencing**; `p_decouple` bounds **19–40% floor, 71% ceiling** | `[S]` |

Free containment lever worth modelling: **membrane-tethered TRAIL kills, secreted TRAIL does nothing** `[S]`.

### TIER 4 — finally design the wiring

**T4-1 · BioCRNpyler → SBML → Tellurium** ODE of the actual sensor → AND → effector circuit, then reduce to Boolean
and drop into **PhysiBoSS** for a 3D tumour. *~1 day for the ODE, +2–3 days for the 3D coupling.* *This ends the
state of having never designed our circuit's molecular wiring.**

---

## 4. The fork we now have to face

Our DNA-level CRISPR sensor is what forces the ~10 kb cargo, the AAV overflow, and the Cas9 immunogenicity exposure.
The protein-level route avoids all three and is already published working in mice. But DNA-level sensing is what
reaches the drivers monobodies can't, and the **mutation in DNA is present at a fixed 1–2 copies regardless of
expression** — where RNA-level sensing (Cas12a2, CASP) depends on transcript abundance and **visibly weakens at low
counts** (~25 copies/cell in WT RPE1 vs ~400 in the mutant) `[V]`.

**Do not decide this on vibes.** T0-3 + T2-1 + T2-2 decide it on numbers. Keep both arms alive until then.

---

## 5. External key — the decision

**Do not close it. Do not spend on it either. Wait ~2 weeks.** `[V]/[S]`
- Our 80-design PXDesign and 50-design ODesign batches are **~2 orders of magnitude below every published campaign
  that achieved MUT/WT discrimination** (Liu et al. screened pools of 200–12,000 with tetramer counter-selection).
  **"0 passers at n=80" is an under-powering result, not a physics result.**
- Single-residue discrimination **has** been achieved twice: CTNNb1-S45F/A\*03:01 (*Science* 2025) and
  KRAS-G12V/A\*11:01 (Latent-X3, gated model). Both substitutions are **bulky at up-facing positions**. Ours is
  Gly→Asp at **position 6, which the Adaptyv organisers note "sits in the mobile middle of the peptide"** — and
  **7OW4 has no coordinates for positions 5 and 6 at all** `[V]`. That is a structural reason our designs struggle.
- **Retire the dual/triple-oracle AND gate.** Published benchmarks find cross-predictor pooling "only introduces
  noise" and agreement-recall collapses as verifiers are added `[S]`. Use one calibrated metric plus the MUT−WT Δ.
- **AnewFold's 0.04–0.09 against a 0.91–0.95 in-pass positive control stands** as a strong interpretable negative,
  and ODesign's "44/50 dock the Asp" does not override it — ODesign has **no published wet-lab hit rate** `[S]`.

**Adaptyv's January data answers, with measured K_D over 1,500 designs, what another 80 of ours never could.**

---

## 6. What I verified, and what I did not

**Verified at primary source `[V]`:** the Elowitz circuit (identity, sensor, both effectors, LNP route, **no AND
gate**, **no ICD/bystander/abscopal**, the hydrodynamic-vs-LNP correction); the Cas12a2 paper (identity, mechanism,
R248Q/R280K/E285K/M246I, R175H's actual role, competition ratio 0.62→4.5, transcript counts, the advanced-model
negative, **no Nature citation on the page**); ARROW (all four numbers, reporter-not-endogenous, the inconsistencies,
**no PAM-distal rule**, no data on our drivers); Adaptyv Challenge 05 (target, staging, objectives, counts, and that
**results are not yet released** — checked four ways).

**NOT re-checked `[S]`** — treat as leads, not foundations: every number in Tier 3's table; the 115-relapse pooling;
the GPRC5D 68.4%; iCasp9's missing leak rate; VIPA; the Fas receiver gate; the 15% ICD threshold; CASP's 94-fold;
HiFi-Cas9; all cargo-size arithmetic. **Verify before any of these becomes load-bearing.**

---

## 7. What still genuinely stays wet

Unchanged by this scan: allele-specific **cutting efficiency** and GUIDE-seq off-target profile; binder SPR/cellular
affinity; multi-component delivery in an animal; and — per the tooling scout — the transfer function from
*transcriptional programme* correlation to *synthetic device* correlation, plus ρ's far tail (a 1-in-10⁴ joint
misfire cannot be estimated from 10⁶ cells without an unvalidatable copula assumption).

**But ρ's floor, sign and order of magnitude are computable this month.** That is the single biggest change in our
position today, and T1-1 is how we collect it.
