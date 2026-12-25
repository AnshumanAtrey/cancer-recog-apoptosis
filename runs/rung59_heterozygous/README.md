# RUNG-59 — wild-type mRNA is a competitor, and the mammalian port is ~2000× off-concentration

**Script:** `scripts/95_heterozygous_competition.py` · **Result:** `rung59_heterozygous.json`
**Log:** `runs/logs/rung59_heterozygous_20261225T035813Z_2515c89.log`

---

## The gap this closes

R53–R61 all measure the switch against **one trigger at a time**. Driver hotspots are overwhelmingly
**heterozygous** — the cell keeps a wild-type allele and transcribes it. The switch is never
presented with mutant alone; both mRNAs compete for the same binding site.

"invade(WT) = 0.03 when WT is alone" does not say what happens when WT molecules outnumber mutant
ones and are constantly sampling the toehold. Competition redistributes a **finite** amount of
switch between two ligands.

Solved here as a proper three-species equilibrium (S + M ⇌ SM, S + W ⇌ SW, with mass balance),
swept over allele ratio and switch abundance.

## Finding 1 — the occupancy screen, invisible to every rung before it

**11 of 15 designs have Kd(MUT) > 100 nM against a target present at ~83 pM.** They never load.

This filter cannot be seen by R53–R61: the invasion probability is **conditioned on the complex
having formed**. It measures selectivity *given* binding and is structurally unable to ask whether
binding happens.

### Why so many — a unit conversion nobody in the arc had done

| | volume | 100 transcript copies |
|---|---:|---:|
| *E. coli* | ~1 fL | **~166 nM** |
| mammalian cell | ~2 pL | **~83 pM** |

**~2000×.** Toehold switches were invented and tuned in bacteria. Ported into a mammalian cell
unchanged, the same sequence sits about three orders of magnitude below the concentration regime it
was designed for. That is a property of the **port**, not of any sequence — and it points directly
at longer, tighter sensors (**R62**).

## Finding 2 — wild-type competition really does titrate the device

C3, on the tightest binder, is unambiguous. ON across W:M = 0 → 0.33 → 1 → 3 → 10:

**0.624 → 0.488 → 0.217 → 0.047 → 0.012**

Monotone, and an order of magnitude lost by 10:1 wild-type excess. This part is robust.

## Two of my own errors, both corrected here

1. **Conflating binding with firing.** `binding_dG` scores binding **anywhere** on the switch,
   including non-productive pairing to the loop or b-region that never opens the stem. Taken alone
   it says the switch prefers *wild type* for KRAS (ΔΔG −1.54) — an artifact of counting harmless
   binding as if it fired the gate. Fixed by composing the two layers:
   **ON = occupancy × invasion probability.**
2. **A fixed-fraction bar.** The first cut used `ON ≥ 0.50` and reported **0/15**. An apoptosis gate
   does not need half of all switch molecules loaded; it needs enough switches **opened in absolute
   terms** and a good **ON/LEAK ratio**. Switch abundance is a *design parameter* (AAV dose,
   promoter), so the honest measure is the best ratio achievable over dose.

   Re-cut on that: **4/15** reach ≥ 5:1 — the four KRAS drivers, at ~6:1 with ~99 switches opened.

   *(This was the third uncalibrated absolute threshold in this arc — see also R56. The pattern is
   worth naming: an absolute bar on a quantity whose natural scale has not been measured first.)*

## Controls

| control | result |
|---|---|
| C1 W_tot = 0 gives zero leak | ✅ |
| C2 mass balance | err 0.00e+00 ✅ |
| C3 ON monotone decreasing in W_tot | ✅ (probe chosen as the tightest binder, so the control has teeth) |

## Ceiling

* Equilibrium occupancy, **not kinetics** (R57 is the separate barrier question).
* Homodimers (SS, MM, WW, MW) neglected in the mass balance.
* Copy numbers are order-of-magnitude, hence swept rather than assumed.
* The **absolute apoptotic threshold is a wet-lab quantity and is deliberately not invented here** —
  the opened-switch count is reported so a real number can be applied later.
