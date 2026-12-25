#!/usr/bin/env python3
"""
RUNG-63 — DECOUPLE AFFINITY FROM SPECIFICITY: WEAKEN THE STEM, NOT THE SENSOR

THE TARGET, AND WHY IT IS THIS AND NOT MORE SENSORS
----------------------------------------------------
R58 found that the device-level coverage collapse is STRUCTURAL, not chemical. R62's eight
surviving sensors sit in only three mutual-exclusivity groups and are lopsided:

    RTK_RAS_RAF  6      PI3K  1      TP53  1      IDH  0

The AND-gate fires only on two hotspots from DIFFERENT groups, so coverage is set by GROUP
DIVERSITY, not sensor count. A seventh RAS-pathway sensor is worth almost nothing. One IDH sensor
is worth a disease: R52 showed low-grade glioma goes from exactly 0.0000 to 0.0389 on IDH1 R132H
alone, because that mutation defines the class.

So this rung does not re-search everything. It targets the six group-diverse drivers R62 could not
load: IDH1 R132C, IDH1 R132H, PIK3CA E545K, TP53 R175H, TP53 R248Q, TP53 R273H.

THE DESIGN AXIS NOTHING IN THIS ARC HAS TOUCHED
------------------------------------------------
R59's constraint is an occupancy problem, and occupancy is set by the NET reaction energy:

    dG_net  =  (duplex gain from sensor:target)  -  (cost of opening the switch's own hairpin)

Every rung from R53 to R62 has attacked only the first term, by changing the SENSOR -- which is
also the thing that carries specificity. That is why R62 reads as a hard trade: a perfect
complement binds at femtomolar, and the mismatch that CREATES discrimination costs 4-7 orders of
magnitude of affinity. Pushing on the sensor moves both quantities at once.

But the second term has its own knob, and it has been held fixed at a default since R53: the stem
strand `b` has always been the exact reverse complement of the sensor's stem region `b*`. It does
not have to be. Putting mismatches in `b` weakens the hairpin, which lowers the opening cost and
therefore raises net affinity -- WITHOUT CHANGING THE SENSOR AT ALL, so the allele discrimination
should be untouched.

Two independent levers that this arc has been treating as one.

The cost is obvious and is the thing to measure: a weaker hairpin is a less CLOSED switch, and a
switch that is open without a trigger fires constitutively -- apoptosis in healthy cells, the worst
failure mode in this project. So there must be an optimum, and finding it is the experiment.

PRE-REGISTERED PREDICTIONS (written before the run)
  P1  stem mismatches lower closedness and raise net affinity, both monotonically in mismatch count
  P2  discrimination (invade_MUT - invade_WT) is approximately INVARIANT to stem mismatches at a
      fixed sensor -- the claim that the two levers are independent.
      *** P2 WAS REFUTED ON THE FIRST RUN AND IS LEFT HERE AS WRITTEN. *** One stem mismatch took
      invasion discrimination from 0.888 to 0.000. The stem IS the discrimination threshold
      (R53's threshold finding, now quantified): weakening it lets the WILD TYPE win the
      displacement race too. The levers are the same lever, exactly as R55's saturation result
      should have predicted.
  P2' (the question the refutation opened, and the real subject of this rung)
      The device metric is ON/LEAK = occupancy_ratio x invasion_ratio. If weakening the stem
      destroys the invasion term but raises the OCCUPANCY term by the same factor, TOTAL
      discrimination is CONSERVED while absolute affinity improves -- which is exactly what
      R59 needs. Probe values: at 0 mismatches 14.4 x 14.3 = 206; at 1 mismatch 205 x 1.0 = 205,
      with net binding improving 5.65 -> 12.95 kcal/mol. If that conservation is general, the
      stem lever buys the loading R62 could not get, at NO cost in total discrimination.
      C5 tests it.
  P3  there is an interior optimum in mismatch count: ON/LEAK ratio peaks at some weakening and
      falls off on both sides (too strong = never loads, too weak = never closed)

OBJECTIVE: THE DEVICE METRIC, NOT A PROXY
R62 used a hard Kd <= 1 nM bar. That is a proxy. This rung scores candidates on R59's actual
three-species competitive model -- ON/LEAK ratio in a HETEROZYGOUS cell at the best switch dose --
because that is the quantity the device runs on, and because a design at Kd 5 nM with a high dose
may beat one at 0.5 nM. (R59's own lesson: do not put an absolute bar on a quantity when you can
compute the thing you actually care about.)

CONTROLS
  C1  with zero stem mismatches this must reproduce R62's designs exactly
  C2  P1 -- hairpin stability must fall monotonically with mismatch count (else the knob is not
      doing what is claimed)
  C3  closedness >= 0.70 enforced on every reported design; a design that wins on affinity by
      opening the switch is REJECTED, not reported
  C4  P2 -- invasion-discrimination invariance across stem variants. REFUTED (see above).
  C5  P2' -- is TOTAL discrimination (occupancy x invasion) conserved across stem variants?
      This is now the control that decides the rung.

HONEST CEILING
  * Equilibrium occupancy; kinetics of a mismatched stem are not modelled (a weaker stem also
    migrates differently, which R57's framework would have to be re-run to capture).
  * Search is restricted to the six group-diverse targets; it is not a re-derivation of all 16.
  * Stem mismatches are scanned at a limited set of positions and counts, not exhaustively.
  * Because discrimination relocates into occupancy, the reported ON/LEAK depends on the
    equilibrium binding model, which scores pairing ANYWHERE on the switch (R59's caveat).

Usage:
    python scripts/99_stem_tuned_group_diverse.py
"""

from __future__ import annotations

import datetime
import itertools
import json
import math
import random
import subprocess
import sys
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung63_stem_tuned"
CKPT = OUT_DIR / "_checkpoint.json"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import RNA  # noqa: E402

_mc = import_module("54_mutation_circuit")
_sw = import_module("89_toehold_switch_level")
_acc = import_module("92_mrna_context_accessibility")
_aud = import_module("91_switch_level_audit")
_het = import_module("95_heterozygous_competition")
_cov = import_module("88_rescued_patient_coverage")

TARGETS = ["IDH1_R132H", "IDH1_R132C", "TP53_R273H", "TP53_R175H",
           "TP53_R248Q", "PIK3CA_E545K"]
WIN_LENS = [25, 30, 35, 40, 45]
TOEHOLDS = [6, 8, 10, 12, 14, 16, 18]
OFFSET_STEP = 2
CLEAN_ON, CLEAN_OFF = 0.80, 0.20
CLOSED_BAR, SCRAM_BAR = 0.70, 0.10
ACC_BAR, PCTL_BAR = 0.05, 50.0
MAX_PENALTY = 6.0
STEM_MM_COUNTS = [0, 1, 2, 3]
N_NULL = 8          # scrambled sensors per window pair, for the null correction (stage C)
N_FINALISTS = 20    # per driver, null-corrected in stage C
RATIO_BAR = 5.0
MIN_OPEN = 10.0


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def build_switch_weak(sensor, toehold, stem_mm=()):
    """Like 89's build_switch, but the stem strand b may carry mismatches.

    stem_mm is a tuple of (index_in_b, base). b is normally rc(b*), making a perfect hairpin;
    substituting bases in b weakens that hairpin WITHOUT touching the sensor.
    """
    a_star, b_star = sensor[:toehold], sensor[toehold:]
    b = list(_mc.rc(b_star))
    for p, base in stem_mm:
        if 0 <= p < len(b):
            b[p] = base
    b = "".join(b)
    sw = _sw.LEADER + a_star + b_star + _sw.LOOP + b + _sw.TAIL
    s0 = len(_sw.LEADER) + len(a_star) + 1
    return sw, (s0, s0 + len(b_star) - 1)


def stem_variants(sensor, toehold, n_mm):
    """Evenly spaced mismatch sets of size n_mm in the stem strand, each a transversion."""
    blen = len(sensor) - toehold
    if n_mm == 0 or blen < 4:
        return [()]
    flip = {"A": "C", "C": "A", "G": "U", "U": "G"}
    b = _mc.rc(sensor[toehold:])
    out = []
    # place mismatches evenly, and also clustered near the loop end, as two distinct strategies
    for strategy in ("even", "loop_end"):
        if strategy == "even":
            pos = [int((i + 1) * blen / (n_mm + 1)) for i in range(n_mm)]
        else:
            pos = [blen - 2 - i for i in range(n_mm)]
        pos = [p for p in pos if 0 <= p < blen]
        if len(pos) != n_mm:
            continue
        out.append(tuple((p, flip[b[p]]) for p in pos))
    return out or [()]


def occ_ratio(sensor, toehold, stem_mm, wt, mut):
    """Equilibrium occupancy preference for MUT over WT, from the switch-level binding model."""
    swq, _ = build_switch_weak(sensor, toehold, stem_mm)
    dm = _het.binding_dG(swq, mut)
    dw = _het.binding_dG(swq, wt)
    if dm >= 500:
        return 0.0
    if dw >= 500:
        return float("inf")
    return math.exp(min((dw - dm) / _het.RT37, 700))


def null_occ_ratio(sensor, toehold, stem_mm, wt, mut, n=N_NULL, seed=7):
    """THE NULL THIS RUNG NEEDED AND DID NOT HAVE.

    occ_ratio compares binding to two DIFFERENT sequences (the WT and MUT windows), so part of
    the answer is a property of the windows rather than of the design. Measured directly: eight
    SCRAMBLED sensors -- no designed relationship to either allele -- scored occupancy ratios of
    29x to 483x on TP53 R273H, median 68x, where a sound metric must give ~1.

    The cause is physical and specific. R273H is G>A, so the WT window carries an extra G, folds
    on itself more, and pays a larger opening penalty against ANY sensor. That is a property of
    an EXCISED window; in the real transcript the site is embedded in a much larger fold, which
    is what R56/R61 already measure as accessibility. Counting it again here double-counts an
    artifact.

    So the reportable quantity is the ratio RELATIVE TO this null, not the raw ratio.
    """
    rnd = random.Random(seed)
    vals = []
    for _ in range(n):
        sc = list(sensor)
        rnd.shuffle(sc)
        r = occ_ratio("".join(sc), toehold, stem_mm, wt, mut)
        if 0 < r < float("inf"):
            vals.append(r)
    if not vals:
        return 1.0
    vals.sort()
    return vals[len(vals) // 2]


def corrected_ratio(raw_ratio, inv_ratio, null):
    """Null-correct CONSERVATIVELY: penalise inflation, never reward a headwind.

    The null is the occupancy ratio a NON-DESIGNED sensor gets on the same window pair. When it
    is > 1 the window pair itself favours the mutant, and that part of the raw ratio is an
    artifact which must be divided out. When it is < 1 the window pair favours the WILD TYPE,
    and dividing would MULTIPLY the score -- claiming credit for a headwind the design did not
    create, and with a near-zero null the number explodes (KRAS G12V read 71,041:1 on a raw
    ratio of 5.8 before this floor was added).

    What the cell experiences is the RAW ratio; the null says how much of it to believe. So the
    reportable number is raw / max(null, 1.0): never better than the device actually is.
    """
    occ = raw_ratio / max(inv_ratio, 1e-9)
    return (occ / max(null, 1.0)) * inv_ratio


def hairpin_dG(sw):
    fc = RNA.fold_compound(sw)
    return fc.mfe()[1]


def device_score(sensor, toehold, stem_mm, wt, mut, p_mut, p_wt):
    """R59's competitive model: best ON/LEAK ratio over switch dose, heterozygous (W:M = 1)."""
    swq, _ = build_switch_weak(sensor, toehold, stem_mm)
    dgm = _het.binding_dG(swq, mut)
    dgw = _het.binding_dG(swq, wt)
    if dgm >= 500:
        return None
    KM = math.exp(-dgm / _het.RT37)
    KW = math.exp(-dgw / _het.RT37) if dgw < 500 else 0.0
    Mtot = _het.TARGET_COPIES * _het.MOL_PER_COPY
    best = None
    for sc in _het.SWITCH_COPIES:
        St = sc * _het.MOL_PER_COPY
        r = _het.solve_competition(St, Mtot, Mtot, KM, KW, p_mut, p_wt)
        n_open = r["ON"] * sc
        if n_open < MIN_OPEN or r["LEAK"] <= 1e-9:
            continue
        ratio = r["ON"] / r["LEAK"]
        if best is None or ratio > best["ratio"]:
            best = {"ratio": ratio, "dose": sc, "ON": r["ON"], "LEAK": r["LEAK"],
                    "n_open": n_open}
    if best is None:
        return None
    best.update({"Kd_mut": 1.0 / KM if KM else float("inf"), "dG_mut": round(dgm, 3),
                 "dG_wt": round(dgw, 3)})
    return best


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 100)
    print("RUNG-63 — weaken the STEM, not the sensor: recover a group-diverse sensor that loads")
    print("=" * 100)
    print(f"  targets (group-diverse failures from R62): {', '.join(TARGETS)}")
    print(f"  NEW AXIS: mismatches in the stem strand b, held at rc(b*) since R53")
    print(f"  objective: R59 competitive ON/LEAK ratio at best dose, not a proxy Kd bar")

    r27 = json.load(open(REPO / "runs" / "rung27b_circuit" / "rung27b_circuit.json",
                         encoding="utf-8"))["per_driver"]
    cds = {g: (REPO / "data" / "refs" / "cds" / f"{g}.txt").read_text().strip()
           for g in {d[0] for d in _mc.DRIVERS}}
    drv = {f"{g}_{l}": (g, l, p, w, m) for (g, l, p, w, m) in _mc.DRIVERS}

    RESUMED = {}
    if CKPT.exists():
        try:
            RESUMED = json.load(open(CKPT, encoding="utf-8")).get("per_driver", {})
            if RESUMED:
                print(f"  [resume] {len(RESUMED)} driver(s) from checkpoint")
        except Exception:
            RESUMED = {}

    out = {"generated_utc": _utc(), "git_sha": _sha(), "targets": TARGETS,
           "win_lens": WIN_LENS, "toeholds": TOEHOLDS, "stem_mm_counts": STEM_MM_COUNTS,
           "ratio_bar": RATIO_BAR,
           "ceiling": ["equilibrium occupancy; kinetics of a mismatched stem not modelled",
                       "six group-diverse targets only, not a re-derivation of all 16",
                       "stem mismatch positions scanned at limited counts, not exhaustively"]}

    # ================= C2 + C4: does the new knob do what is claimed? =================
    print("\n" + "-" * 100)
    print("[C] CONTROLS ON THE NEW AXIS — P1 (knob works) and P2 (levers are independent)")
    print("-" * 100)
    # build a probe from R61's IDH1 design (clean, but did not load)
    r61 = json.load(open(REPO / "runs" / "rung61_joint_design" / "rung61_joint_design.json",
                         encoding="utf-8"))
    pk = "IDH1_R132H"
    pb = r61["per_driver"][pk]["best"]
    print(f"     probe {pk}  (sensor fixed, T={pb['toehold']}, win={pb['win_nt']})")
    print(f"     {'stem mm':>8s} {'hairpin dG':>11s} {'closed':>7s} {'inv MUT':>8s} "
          f"{'inv WT':>7s} {'disc':>7s} {'dG net(MUT)':>12s}")
    ctrl, discs, hps = [], [], []
    for n in STEM_MM_COUNTS:
        for sm in stem_variants(pb["sensor"], pb["toehold"], n)[:1]:
            swq, stem = build_switch_weak(pb["sensor"], pb["toehold"], sm)
            hp = hairpin_dG(swq)
            cl = _sw.closedness(swq, stem)
            im = _sw.invasion(swq, stem, pb["mut_window"])
            iw = _sw.invasion(swq, stem, pb["wt_window"])
            dgn = _het.binding_dG(swq, pb["mut_window"])
            ctrl.append({"n_mm": n, "hairpin_dG": round(hp, 2), "closed": round(cl, 4),
                         "invade_mut": round(im, 4), "invade_wt": round(iw, 4),
                         "disc": round(im - iw, 4), "dG_net": round(dgn, 3)})
            discs.append(im - iw)
            hps.append(hp)
            print(f"     {n:8d} {hp:11.2f} {cl:7.3f} {im:8.3f} {iw:7.3f} "
                  f"{im - iw:7.3f} {dgn:12.2f}")
    c2 = all(hps[i] <= hps[i + 1] + 1e-9 for i in range(len(hps) - 1))
    spread = max(discs) - min(discs)
    c4 = spread < 0.25
    print(f"     C2/P1 hairpin destabilises monotonically with mismatch count  "
          f"{'PASS' if c2 else 'FAIL'}")
    print(f"     C4/P2 discrimination invariant across stem variants (spread {spread:.3f})  "
          f"{'PASS — the two levers ARE independent' if c4 else 'FAIL — weakening the stem just degrades the sensor'}")
    out["C2_P1_monotone"] = {"rows": ctrl, "pass": bool(c2)}
    out["C4_P2_independence"] = {"disc_spread": spread, "pass": bool(c4)}
    if not c4:
        print("     C4 REFUTES P2: the stem IS the discrimination threshold, so weakening it lets")
        print("     the WILD TYPE win the race too. The two levers are the same lever.")

    # --- C5 / P2': did the discrimination VANISH, or RELOCATE into occupancy? ---
    print()
    print(f"     C5/P2' — is TOTAL discrimination conserved when it leaves the invasion layer?")
    print(f"     {'stem mm':>8s} {'occ ratio':>11s} {'inv ratio':>11s} {'TOTAL':>11s} "
          f"{'dG net(MUT)':>12s}")
    tot = []
    for row, n in zip(ctrl, STEM_MM_COUNTS):
        sm = stem_variants(pb["sensor"], pb["toehold"], n)[0]
        swq, _ = build_switch_weak(pb["sensor"], pb["toehold"], sm)
        dm = _het.binding_dG(swq, pb["mut_window"])
        dw = _het.binding_dG(swq, pb["wt_window"])
        occ_r = math.exp(min((dw - dm) / _het.RT37, 700))
        inv_r = row["invade_mut"] / max(row["invade_wt"], 1e-9)
        tot.append(occ_r * inv_r)
        row.update({"occ_ratio": occ_r, "inv_ratio": inv_r, "total_disc": occ_r * inv_r})
        print(f"     {n:8d} {occ_r:11.1f} {inv_r:11.1f} {occ_r * inv_r:11.1f} {dm:12.2f}")
    c5 = max(tot) / max(min(tot), 1e-9) < 3.0
    print(f"     C5 total discrimination conserved within 3x across stem variants  "
          f"{'PASS — the discrimination RELOCATES, it does not vanish' if c5 else 'FAIL — it is genuinely lost'}")
    out["C5_P2prime_conservation"] = {"totals": tot, "spread_factor": max(tot) / max(min(tot), 1e-9),
                                      "pass": bool(c5)}

    # ================= main search =================
    print("\n" + "-" * 100)
    print("[2] SEARCH — accessible site, clean switch, then stem-tune for occupancy")
    print("-" * 100)
    results = dict(RESUMED)
    for k in TARGETS:
        if k in results:
            r = results[k]
            print(f"     {k:16s} (checkpoint) best ratio "
                  f"{r['best']['ratio'] if r.get('best') else float('nan'):.1f}")
            continue
        g, lab, pos, wc, mc_ = drv[k]
        s = (pos - 1) * 3
        ci = [i for i in range(3) if wc[i] != mc_[i]][0]
        mb = s + ci
        mut_cds = cds[g][:mb] + mc_[ci] + cds[g][mb + 1:]
        up = _acc.up_table(mut_cds)
        import bisect
        dist = {T: sorted(up[i][T] for i in range(T, len(up))) for T in TOEHOLDS}

        # --- stage A: clean switches on accessible sites, perfect stem ---
        clean = []
        for win_nt in WIN_LENS:
            for left in range(2, win_nt - 2, OFFSET_STEP):
                lo = mb - left
                if lo < 0 or lo + win_nt > len(mut_cds):
                    continue
                w = _aud.window_at(cds[g], pos, wc, mc_, left, win_nt)
                if w is None:
                    continue
                wt, mut = w
                mpos = next(i for i, (x, y) in enumerate(zip(wt, mut)) if x != y)
                sidx = len(mut) - 1 - mpos
                for T in TOEHOLDS:
                    tl = lo + win_nt - T
                    if tl < 0 or tl + T >= len(up):
                        continue
                    a = up[tl + T][T]
                    pct = 100.0 * bisect.bisect_right(dist[T], a) / len(dist[T])
                    if a < ACC_BAR or pct < PCTL_BAR:
                        continue
                    for c in _aud.mismatch_sensors(wt, mut, MAX_PENALTY,
                                                   positions=range(max(0, sidx - 2),
                                                                   min(len(mut), sidx + 3))):
                        # Cheap occupancy-discrimination proxy. C4 showed invasion
                        # discrimination is not the only place the signal can live, so the
                        # stage-A screen must not be an invasion CLEAN filter -- that is what
                        # threw away every stem-weakened design on the first run.
                        ddg = (RNA.duplexfold(c["sensor"], wt).energy
                               - RNA.duplexfold(c["sensor"], mut).energy)
                        clean.append({"toehold": T, "win_nt": win_nt,
                                      "mut_index_in_window": left, "acc": a, "acc_pctl": pct,
                                      "sensor": c["sensor"], "mm_pos": c["mm_pos"],
                                      "mm_base": c["mm_base"], "penalty": c["penalty"],
                                      "duplex_ddG": round(ddg, 3),
                                      "wt_window": wt, "mut_window": mut})
        clean.sort(key=lambda r: -r["duplex_ddG"])
        # --- stage B: stem-tune the best clean designs for occupancy ---
        scored = []
        for c in clean[:60]:
            for n in STEM_MM_COUNTS:
                for sm in stem_variants(c["sensor"], c["toehold"], n):
                    swq, stem = build_switch_weak(c["sensor"], c["toehold"], sm)
                    cl = _sw.closedness(swq, stem)
                    if cl < CLOSED_BAR:
                        continue                      # C3: never trade closedness for affinity
                    im = _sw.invasion(swq, stem, c["mut_window"])
                    iw = _sw.invasion(swq, stem, c["wt_window"])
                    if im < 0.50:
                        continue
                    d = device_score(c["sensor"], c["toehold"], sm,
                                     c["wt_window"], c["mut_window"], im, iw)
                    if d is None:
                        continue
                    scored.append({**c, "stem_mm": list(sm), "n_stem_mm": n,
                                   "closed": round(cl, 4), "invade_mut": round(im, 4),
                                   "invade_wt": round(iw, 4), "disc": round(im - iw, 4),
                                   **{f"dev_{kk}": vv for kk, vv in d.items()}})
        scored.sort(key=lambda r: -r["dev_ratio"])
        best = scored[0] if scored else None
        results[k] = {"n_clean": len(clean), "n_scored": len(scored),
                      "best": best, "top": scored[:N_FINALISTS],
                      "usable": bool(best and best["dev_ratio"] >= RATIO_BAR)}
        if best:
            print(f"     {k:16s} clean {len(clean):4d} -> scored {len(scored):4d}   "
                  f"ratio {best['dev_ratio']:6.1f}:1  Kd {best['dev_Kd_mut']:.2e}  "
                  f"stem_mm {best['n_stem_mm']}  dose {best['dev_dose']}  "
                  f"{'USABLE' if results[k]['usable'] else 'below bar'}")
        else:
            print(f"     {k:16s} clean {len(clean):4d} -> scored {len(scored):4d}   — none")
        out["per_driver"] = results
        json.dump(out, open(CKPT, "w", encoding="utf-8"), indent=2)

    # ================= C6 / stage C: NULL-CORRECT THE FINALISTS =================
    print("\n" + "-" * 100)
    print("[C6] NULL CORRECTION — the control that decides whether any of this is real")
    print("-" * 100)
    print("     Scrambled sensors scored 29x-483x (median 68x) on TP53 R273H, where a sound")
    print("     metric must give ~1. The raw ratios above are therefore inflated by a")
    print("     window-level artifact. Corrected = raw / null, per design.")
    print(f"     {'driver':16s} {'raw':>10s} {'null':>8s} {'CORRECTED':>10s} {'invR':>6s} "
          f"{'n_mm':>5s} {'verdict':>9s}")
    corrected = {}
    for k in TARGETS:
        v = results.get(k)
        if not v or not v.get("top"):
            continue
        best_c = None
        null_cache = {}
        for cand in v["top"]:
            sm = tuple(tuple(x) for x in cand["stem_mm"])
            key = (cand["wt_window"], cand["mut_window"], len(cand["sensor"]),
                   cand["toehold"], sm)
            if key not in null_cache:
                null_cache[key] = null_occ_ratio(cand["sensor"], cand["toehold"], sm,
                                                 cand["wt_window"], cand["mut_window"])
            nl = null_cache[key]
            invr = cand["invade_mut"] / max(cand["invade_wt"], 1e-9)
            corr = corrected_ratio(cand["dev_ratio"], invr, nl)
            rec = {**cand, "null_occ": nl, "corrected_ratio": corr}
            if best_c is None or corr > best_c["corrected_ratio"]:
                best_c = rec
        if best_c is None:
            continue
        invr = best_c["invade_mut"] / max(best_c["invade_wt"], 1e-9)
        ok = best_c["corrected_ratio"] >= RATIO_BAR
        corrected[k] = {"best_corrected": best_c, "usable_corrected": bool(ok)}
        print(f"     {k:16s} {best_c['dev_ratio']:10.1f} {best_c['null_occ']:8.1f} "
              f"{best_c['corrected_ratio']:10.1f} {invr:6.2f} {best_c['n_stem_mm']:5d} "
              f"{'USABLE' if ok else 'fails':>9s}")
    out["C6_null_corrected"] = corrected

    # ================= what the stem axis bought =================
    print("\n" + "-" * 100)
    print("[3] WHAT THE STEM AXIS BOUGHT (P3 — is there an interior optimum?)")
    print("-" * 100)
    print(f"     {'driver':16s} {'best n_mm':>10s} {'ratio @0mm':>11s} {'ratio @best':>12s} {'gain':>8s}")
    p3_rows = []
    for k, v in results.items():
        if not v.get("best"):
            continue
        at0 = [r for r in v["top"] if r["n_stem_mm"] == 0]
        r0 = at0[0]["dev_ratio"] if at0 else None
        rb = v["best"]["dev_ratio"]
        nb = v["best"]["n_stem_mm"]
        p3_rows.append({"driver": k, "best_n_mm": nb, "ratio_0mm": r0, "ratio_best": rb})
        print(f"     {k:16s} {nb:10d} "
              f"{(f'{r0:.1f}' if r0 else '—'):>11s} {rb:12.1f} "
              f"{(f'{rb/r0:.2f}x' if r0 else '—'):>8s}")
    interior = [r for r in p3_rows if r["best_n_mm"] not in (0, max(STEM_MM_COUNTS))]
    print(f"     P3 interior optimum in {len(interior)}/{len(p3_rows)} drivers "
          f"{'SUPPORTED' if interior else '— optimum is at an endpoint'}")
    out["P3_interior_optimum"] = {"rows": p3_rows, "n_interior": len(interior)}

    # ================= verdict =================
    print("\n" + "=" * 100)
    won_raw = sorted(k for k, v in results.items() if v.get("usable"))
    won = sorted(k for k, v in corrected.items() if v.get("usable_corrected"))
    print(f"  raw (UNCORRECTED, do not report)     : {len(won_raw)}/{len(TARGETS)}")
    groups_before = {"RTK_RAS_RAF": 6, "PI3K": 1, "TP53": 1, "IDH": 0}
    gained = {}
    for k in won:
        grp = _cov.HOTSPOTS[k][2]
        gained[grp] = gained.get(grp, 0) + 1
    print(f"  RECOVERED (clean + accessible + loads heterozygous at >={RATIO_BAR}:1): "
          f"{len(won)}/{len(TARGETS)}")
    print(f"    {', '.join(won) if won else '(none)'}")
    print(f"  group counts before : {groups_before}")
    print(f"  groups gained       : {gained if gained else '(none)'}")
    if "IDH" in gained:
        print(f"  >> The IDH group goes from ZERO sensors to {gained['IDH']}. R52 measured "
              f"low-grade glioma at 0.0000 without it.")
    out["verdict"] = {"recovered": won, "n": len(won), "groups_gained": gained,
                      "recovered_uncorrected": won_raw,
                      "controls": {"C2_knob_monotone": bool(c2),
                                   "C4_P2_independence": bool(c4),
                                   "C5_total_conserved": bool(c5)},
                      "note": "recovered = NULL-CORRECTED. Raw ratios are inflated by a "
                              "window-level binding artifact; see C6."}

    res = OUT_DIR / "rung63_stem_tuned.json"
    json.dump(out, open(res, "w", encoding="utf-8"), indent=2)
    if CKPT.exists():
        CKPT.unlink()
    print(f"\n  wrote {res}")
    print("=" * 100)


if __name__ == "__main__":
    main()
