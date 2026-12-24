# RUNG-50 — R36 / R37 / R38 re-derived on a tumour that is not one mass

**Script:** `scripts/86_rederive_wave_safety.py` · **Result:** `rung50_fragmented_safety.json`
**Log:** `runs/logs/rung50_fragmented_safety_20261224T234113Z_b696ebe.log`

---

## Scope correction, stated first

I originally said these three rungs "rest on f\*, which R45/R48 showed isn't a real quantity."
**That was too strong.** RUNG-24 has **regrowth**, and R45's flat P(clear) came from regrowth
re-merging the tumour. **R36 has no regrowth** and is a clean percolation model, so its threshold in
the coupling `b` (p_c = 0.5, 2D bond) is a genuine percolation threshold and R45's verdict does
**not** transfer to it.

What R48 actually exposes in all three is a different axis: **focus count F**, which none of them
varied. R36 simulates a full lattice; R37 and R38 use a **single centred disk** (`frac=0.126`).

## Two predictions, derived before running

With total tumour area **A** split into F equal disks:

- **(P1) Delivery cost.** Each focus needs its own ignition — the wave cannot jump between them.
  With q = f·p_kill and n = A/F cells per focus, curing needs n·q ≳ ln F, so **f\* should rise with F.**
- **(P2) Safety cost.** One disk has perimeter 2√(πA); F disks of area A/F have total perimeter
  **2√(πAF) = √F ×** the single disk's. The R37 rim is a thin boundary layer, so **rim(F)/rim(1) ≈ √F.**

## Controls — all pass before anything new is believed

| control | published | reproduced |
|---|---|---|
| C1 R36 min-delivery, b=0.35 / 0.6 / 0.8 | 1.0 / 0.7 / 0.002 | **1.0 / 0.7 / 0.002** ✅ |
| C2 R37 rim, b_n=0.2 / 0.35 / 0.45 | 0.0031 / 0.0121 / 0.0625 | 0.0034 / 0.0122 / 0.0528 ✅ |
| C3 my F=1 mask vs R37's disk | 5,040 cells | 5,049 cells ✅ |
| C4 R38 leak (L=0.05, N=3, ρ=0, transience=1.5) | 4.6296e-06 | **4.6296e-06** ✅ |
| C4 R38 amplification at b_n=0.2 | 3.27× | 2.82× ✅ |

**Geometry check — the √F derivation is exact:**

| F | tumour cells | perimeter | P/P₁ | √F |
|---:|---:|---:|---:|---:|
| 1 | 5,049 | 224 | 1.00 | 1.00 |
| 4 | 5,060 | 448 | 2.00 | 2.00 |
| 9 | 5,049 | 660 | 2.95 | 3.00 |
| 16 | 5,072 | 896 | 4.00 | 4.00 |

## S1 — R36 re-derived: **(P1) CONFIRMED**

Minimum delivery for 99% tumour clearance (total area constant, so only geometry changes):

| b_t | F=1 | F=4 | F=9 | F=16 |
|---|---:|---:|---:|---:|
| 0.35 (sub-critical) | 1.000 | 1.000 | 1.000 | 1.000 |
| 0.60 | 0.700 | 0.900 | 0.900 | 0.900 |
| **0.80 (super-critical)** | **0.002** | 0.002 | 0.010 | **0.020** |
| 0.90 | 0.002 | 0.002 | 0.010 | 0.020 |

**f\* rises 10× from one mass to 16 foci.** R36's "delivery stops being the bottleneck" is an
**F=1 statement**. Note also that the collapse to "a few percent" only happens well above p_c — at
b=0.6, just above threshold, f\* is still 70–90%.

## S2 — R37 re-derived: **(P2) CONFIRMED, and the mechanism verified**

Collateral rim of a **perfectly contained** wave (p_ig_n = 0, i.e. *zero* normal leak):

| b_n | F=1 | F=4 | F=9 | F=16 | rim(16)/rim(1) |
|---|---:|---:|---:|---:|---:|
| 0.10 | 0.00115 | 0.00222 | 0.00336 | 0.00426 | **3.70×** |
| 0.20 | 0.00345 | 0.00626 | 0.00932 | 0.01225 | **3.55×** |
| 0.35 | 0.01230 | 0.02474 | 0.03733 | 0.04832 | **3.93×** |
| 0.45 | 0.05911 | 0.13906 | 0.18131 | 0.26422 | **4.47×** |

Against the predicted √16 = **4.00**. And the mechanism is confirmed, not merely correlated — the
**rim depth is constant across F**:

| b_n | F=1 depth | F=16 depth |
|---|---:|---:|
| 0.20 | 0.5 cells | 0.5 cells |
| 0.45 | 9.2 cells | 10.3 cells |

The layer thickness doesn't change; only the amount of boundary does. At b_n=0.45 with 16 foci the
"rim" reaches **26% of normal tissue**.

## S3 — R38 re-derived: the composition law optimises the wrong term

R38's law is `normal false-death ≈ molecular_leak(N,L,ρ,transience) × wave_amplification(b_n)`,
giving 1.5e-5 at its best point. Adding the F-dependent delivery footprint and R37's rim:

| gate | F | f\* | leak × amp × footprint | rim | total |
|---|---:|---:|---:|---:|---:|
| b_n=0.2 | 1 | 0.002 | 2.6e-08 | **3.45e-03** | 3.45e-03 |
| | 16 | 0.020 | 2.6e-07 | **1.23e-02** | 1.23e-02 |
| b_n=0.35 | 1 | 0.002 | 1.3e-07 | **1.23e-02** | 1.23e-02 |
| | 16 | 0.020 | 1.3e-06 | **4.83e-02** | 4.83e-02 |

**The rim exceeds the leak term by four to five orders of magnitude.** R38's whole lever ranking —
N, ρ, transience, gate tightness — moves a term that is ~1e-7 while an unoptimised ~1e-2 term sits
beside it.

**This is not simply an error in R38, and should not be reported as one.** R37 explicitly named the
rim an *intrinsic surgical margin*, and a margin at a tumour boundary is clinically different from
scattered body-wide false-death: R38's law is about **leak-driven** death among circuit-carrying
cells, which is genuinely body-wide. The new result is about how the two **scale**:

- the leak term is **F-independent** (leak and amplification don't care about tumour geometry),
- the rim grows as **√F**,
- and the footprint grows ~10×,

so **on a fragmented tumour the rim becomes the binding constraint**, and the "surgical margin"
defence weakens badly — a margin distributed around 16 scattered deposits is not excisable the way
one margin around one mass is.

## What this changes

1. **R36's separability is an F=1 result.** "Delivery ⊥ kill" holds for one mass; at 16 foci the
   delivery requirement is 10× higher.
2. **R37's rim is not a fixed cost.** It scales with boundary, so it scales with √F.
3. **R38's safe design region is an F=1 region**, and it optimises a term 4–5 orders below the
   dominant one. Its three levers are nearly irrelevant next to gate tightness *and* focus count.
4. **Efficacy and safety come apart.** R38 unified them — localised delivery was both a cure
   enabler and a safety lever. On a fragmented tumour you must deliver **more broadly** (P1) *and*
   you inherit **more boundary** (P2), so both move the wrong way together. **Metastatic disease,
   the case the systemic-delivery argument exists for, is exactly where the envelope is weakest.**
5. This is **distinct from R39**, which covers *distant* metastases that never received the circuit
   and need ICD-driven immunity. R50 is about foci *inside* the delivered region.

## CEILING

- 2D lattice CA throughout, inherited from R36/37/38 unchanged — this rung varies **only**
  fragmentation and re-runs their own code, so all their other ceilings still apply, including the
  **sharp tumour/normal boundary** (real tumours are infiltrative, which would blur the rim in both
  directions).
- Foci are **equal-sized, circular, on a regular grid**. Real metastatic burden is heavy-tailed in
  focus size, which makes the delivery requirement **harder** — so P1 is a lower bound.
- **Total tumour area is held constant** so F isolates geometry. Real metastatic progression *adds*
  burden rather than redistributing it; that is an additional cost not modelled here.
- R36's 3D correction (p_c ≈ 0.25, more forgiving) is not re-run across F. In 3D small foci have an
  even worse surface-to-volume ratio, so P2 is unlikely to soften.
- S3 **composes** S1's f\* and S2's rim arithmetically, exactly as R38 composed its factors; it is
  not an independent simulation of the composed system.
- The delivery footprint assumes **systemic delivery at the curing dose**, so normal cells carry the
  circuit at the same fraction f\*. A genuinely tumour-targeted delivery route would decouple these —
  that is the obvious way out and is **not modelled here**.
- f\* is read off a coarse ladder (0.002, 0.005, 0.01, 0.02, …), so the 10× rise is resolution-limited
  and should be read as "rises about an order of magnitude", not as a precise ratio.
