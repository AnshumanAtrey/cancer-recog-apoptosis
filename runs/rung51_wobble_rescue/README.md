# RUNG-51 — the wobble that broke the circuit, used as the tool that fixes it

**Script:** `scripts/87_wobble_rescue.py` · **Result:** `rung51_wobble_rescue.json`
**Log:** `runs/logs/rung51_wobble_rescue_20261225T004020Z_3614ac0.log`
**Backend:** ViennaRNA 2.8.0 `duplexfold` — the same backend R27b used

---

## Why this was the highest-value question left

The whole physical layer fails because of **one fact**. R27b found 7 of 16 drivers are **G>A**
transitions. A sensor complementary to the mutant carries **U** where the wild type has **G**, and
**G:U is a wobble pair** that still stacks — so the wild type is barely destabilised, ΔΔG ≈ 0.4
against a 2.0 bar, and RNA cannot read those seven.

That single fact forces a CRISPR nuclease into the vector, and the nuclease breaks everything
downstream:

| rung | consequence of needing a nuclease |
|---|---|
| R44 | SpCas9 circuit = **7,122 bp** vs a 4,700 bp AAV budget → single-AAV route dies (6.04× collapse) |
| R46 | the SpCas9 cassette contributes **633** presented epitopes across **20/20** alleles (97.5%) |
| R49 | size and PAM are **anti-correlated** — 0 of 6 nucleases clear both bars |

If RNA could read those seven, the toehold-only circuit is **2,696 bp**, fits one AAV, and carries
none of SpCas9's immunogenicity.

## Why R27b's "no" was not the last word

R27b's no is **real** — and all 16 of its ΔΔG values reproduce **exactly** here (control, 16/16).
But it is a no about **one sensor design**. Its code hard-codes `sensor = rc(mut_window)`, then ANDs
the energy test with a **categorical veto**:

```python
rna_sensable = (not is_wobble) and (ddg >= DDG_SENSABLE)
```

The veto's premise is that discrimination rests on the G:U pair at the interrogated base. A
deliberately mismatched sensor **defeats that premise** — so the energy becomes the arbiter, not the
label. Nothing here lowers R27b's bar: 2.0 kcal/mol, RT and the windows are all inherited unchanged.

## The mechanism — one position, and it is the wobble itself

Scanning every single substitution position-by-position shows the effect is **not diffuse**. It
lives at exactly **one** position — the sensor base pairing with the target base immediately 3′ of
the mutation:

| driver | baseline | −3 | −2 | **−1** | +1 | +2 | +3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| KRAS G12D | 0.60 | 0.60 | 0.60 | **3.60** | 0.50 | 0.60 | – |
| IDH1 R132H | 0.40 | 0.40 | – | **3.40** | – | 0.40 | 0.40 |
| TP53 R273H | 0.40 | 0.40 | 0.40 | **3.40** | – | 0.40 | 0.40 |

And it works by **installing a second G:U wobble** there:

```
MUTANT  duplex :  Watson-Crick at the site  +  one cheap G:U next door   (costs 0.4–0.6 kcal/mol)
WILD-TYPE      :  G:U at the site           +  G:U next door  =  TANDEM WOBBLES
```

Tandem G:U wobbles are markedly less stable than two isolated ones, so the wild type is punished far
more than the mutant. **The wobble that caused the problem becomes the tool that solves it.**

## The design rule — pre-registered, and it predicts 7/7

> A G>A driver is rescuable by a single adjacent substitution **iff the target base immediately 3′
> of the mutation is U** — only then is the compensating wobble cheap enough to install.

| driver | context | 3′ base | predicted | ΔΔG@−1 | actual |
|---|---:|:---:|:---:|---:|:---:|
| KRAS G12D | UGA**U**G | U | rescuable | **3.60** | ✅ |
| IDH1 R132H | UCA**U**C | U | rescuable | **3.40** | ✅ |
| TP53 R273H | GCA**U**G | U | rescuable | **3.40** | ✅ |
| KRAS G13D | UGA**C**G | C | no | 0.90 | ❌ |
| PIK3CA E545K | CUA**A**G | A | no | 0.30 | ❌ |
| TP53 R175H | GCA**C**U | C | no | – | ❌ |
| TP53 R248Q | CCA**G**A | G | no | 0.80 | ❌ |

**7/7 correct.** The failures are explained exactly: the other four carry C, A, C, G there, where
the same substitution is a **true mismatch costing 2.6–6.2 kcal/mol** instead of a 0.4–0.6 wobble.

## The limit is chemical, not a search failure

Three independent negatives, each of which would have rescued the other four had the limit been one
of search effort:

- **Exhaustive double substitutions add nothing.** Max gain +0.70 (KRAS G13D, to 1.60 — still under
  the bar). In every winning pair the partner **parks at the duplex terminus**, where it is free.
- **The budget sweep is flat.** 3/7 at every budget from 2 to 10 kcal/mol. More energy does not help.
- **Window length does nothing at all.** Perfectly flat across **9–29 nt** for all seven — ΔΔG from a
  local mismatch is length-independent, exactly as nearest-neighbour theory predicts. This was the
  one axis R27b fixed (WIN=11), and it is **not** a lever. Control: WIN=11 rebuilds R27b's exact
  windows ✅

## What it buys

False-fire rate in a **normal** cell (budget 6 kcal/mol):

| driver | before | after | fold |
|---|---:|---:|---:|
| KRAS G12D | 37.8% | **0.29%** | **130×** |
| IDH1 R132H | 52.2% | **0.40%** | **130×** |
| TP53 R273H | 52.2% | **0.40%** | **130×** |
| KRAS G13D | 37.8% | 23.2% | 2× |
| PIK3CA E545K | 100% | 23.2% | 4× |
| TP53 R175H | 52.2% | 52.2% | 1× |
| TP53 R248Q | 32.1% | 27.3% | 1× |

All **9/9** already-sensable drivers stay sensable — the method breaks nothing. And the scan
independently rediscovered that the interrogated base must remain **U** (every alternative gives
ΔΔG ≤ 0), which is a control it was not told about.

## Net

**RNA-sensable drivers: 9 → 12 of 16.** Three of the seven "impossible" drivers — including
**KRAS G12D**, the single most common oncogenic driver in human cancer — are now readable by RNA
alone.

The single-AAV route is **not yet unblocked**: 4 drivers still need a nuclease. But the blocker has
changed character — from *a whole class of mutation* to *four specific sequence contexts*.

## CEILING

- This is a two-state **duplex** calculation, the **same abstraction R27b used** (chosen so the
  comparison is like-for-like) — **not a toehold-switch design**. A real switch must also open a
  hairpin, and a mismatched sensor changes the switch's own secondary structure. **NUPACK-level
  design of the complete switch is the necessary next step and is not done here.** Until then every
  rescue is a hypothesis about sensor chemistry.
- The triggering constraint is a **proxy**. The true requirement is out-competing a hairpin stem that
  does not exist yet — hence the sweep. *The flatness of that sweep is what makes the negative
  trustworthy, not the choice of 6.*
- ΔΔG ≥ 2.0 and RT are inherited unchanged; the bar is a modelling threshold, not a measured
  cell-level discrimination. `false_fire = exp(−ΔΔG/RT)` is an equilibrium two-state idealisation
  that ignores kinetics, which for a toehold switch may dominate.
- Only A/C/G/U were scanned, correctly, because the circuit is **genetically encoded**. A chemically
  synthesised ASO could use modified bases (inosine, 2-aminopurine, LNA) that would likely rescue all
  seven — irrelevant to an AAV circuit, but a real route if delivery ever moves to oligos.
- Windows are R27b's MANE CDS windows, so this inherits its transcript choice and ignores cellular
  RNA context entirely: full-mRNA structure and RNA-binding proteins can dominate real accessibility.
- **The design rule is derived from and tested on the same 7 drivers (n=7, 3 positives).** It is
  mechanistically motivated rather than fitted, but it is **not validated out-of-sample**; applying
  it to new drivers is a prediction, not a result.
- The vector arithmetic assumes rescued sensors drop into R44's toehold circuit unchanged. A
  mismatched sensor is the same length, so this holds arithmetically, but the toehold module was not
  re-validated after the substitution.
