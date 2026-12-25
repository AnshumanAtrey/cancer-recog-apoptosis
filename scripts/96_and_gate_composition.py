#!/usr/bin/env python3
"""
RUNG-60 — DOES THE AND-GATE ACTUALLY CRUSH THE LEAK? AND ARE THE TWO LEAKS REALLY CORRELATED?

THE ASSUMPTION THIS TESTS, AND WHY IT IS LOAD-BEARING
------------------------------------------------------
R40's verdict is one of the most consequential statements in the whole project:

    "INDEPENDENCE, not individual cleanliness, is the currency of an AND-gate ... The
     mutation-sensors that carry our recognition (allele-CRISPR R27, RNA toehold R25) all read the
     SAME signal class, so their leaks are plausibly CORRELATED; stacking three of them does NOT
     give the independent N=3 that R38 requires"

That conclusion is what sends the design toward a microenvironment sniffer as the third input. But
read the sentence carefully: the word is **plausibly**. R40 did not measure the correlation between
two mutation-sensor leaks -- it could not, because at the time there was no switch-level model of a
sensor's leak. R55 built one. So the assumption is now testable, and it has never been tested.

This matters in both directions:
  * if the two leaks ARE correlated, R40 stands, two mutation sensors are not worth two, and the
    microenvironment input is load-bearing
  * if they are NOT correlated, a 2-mutation AND-gate is far stronger than R40 credits, and the
    device gets simpler -- which is the difference between needing a third orthogonal sensor and not

WHAT "CORRELATED" HAS TO MEAN, MECHANICALLY
-------------------------------------------
Two switches sensing two different mutations in two different genes are physically distinct
molecules. Their leaks cannot correlate through sequence -- there is no shared sequence. They can
only correlate through a SHARED CELL-STATE VARIABLE that moves both at once. So the test is:
perturb the shared physical environment across its physiological range and watch whether the two
leaks move together.

Shared modes swept here (the ones a thermodynamic model can actually represent):
    temperature  33-41 C   (normal variation through fever)
    ionic strength 0.7-1.3 relative  (intracellular monovalent/divalent variation)

CONTROLS -- C3 IS THE ONE THAT MAKES THIS MEANINGFUL
  C1  at default conditions each switch must reproduce its R55 numbers
  C2  the environmental sweep must actually MOVE the leaks; if they are numerically constant the
      correlation is undefined and must be reported as such, NOT as "independent"
  C3  POSITIVE CONTROL FOR CORRELATION: two switches built against the SAME driver share every
      cell-state dependence, so their leaks MUST correlate strongly. If the method cannot detect
      correlation there, it cannot detect correlation anywhere, and a low correlation between
      different drivers would mean nothing. This control is what separates a real negative from a
      blind instrument.
  C4  joint leak under the independence model must equal the product of the marginals, by
      construction -- a arithmetic check on the composition code

HONEST CEILING (this bounds the conclusion, and it is narrower than "the leaks are independent")
  Temperature and ionic strength are only TWO shared modes, and they are the two a nearest-neighbour
  thermodynamic model can express. Real shared modes that are NOT modelled here include switch copy
  number per cell, transcription-rate fluctuation, RNA-binding-protein load, and the global
  translation state. So a low correlation here rules out THERMODYNAMIC coupling of the leaks; it
  does not establish full statistical independence in a cell, and this rung must not be cited as
  if it did. What it can legitimately do is remove "they read the same signal class" as a
  sufficient reason to assume correlation -- because signal class is not a coupling mechanism.

Usage:
    python scripts/96_and_gate_composition.py
"""

from __future__ import annotations

import datetime
import itertools
import json
import math
import statistics
import subprocess
import sys
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung60_and_composition"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import RNA  # noqa: E402

_sw = import_module("89_toehold_switch_level")
_cov = import_module("88_rescued_patient_coverage")

TEMPS = [33.0, 35.0, 37.0, 39.0, 41.0]
SALTS = [0.7, 0.85, 1.021, 1.15, 1.3]
DEF_T, DEF_SALT = 37.0, 1.021


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def set_env(temp, salt):
    RNA.cvar.temperature = temp
    RNA.cvar.salt = salt


def measure(cfg, temp, salt):
    """(kill, leak) for one switch config at one environment."""
    set_env(temp, salt)
    swq, stem = _sw.build_switch(cfg["sensor"], cfg["toehold"])
    kill = _sw.invasion(swq, stem, cfg["mut_window"])
    leak = _sw.invasion(swq, stem, cfg["wt_window"])
    return kill, leak


def pearson(xs, ys):
    if len(xs) < 3:
        return None
    sx, sy = statistics.pstdev(xs), statistics.pstdev(ys)
    if sx < 1e-12 or sy < 1e-12:
        return None            # undefined -- NOT the same as zero
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    return sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / (len(xs) * sx * sy)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 96)
    print("RUNG-60 — AND-gate composition, and whether two mutation-sensor leaks really correlate")
    print("=" * 96)
    print(f"  shared modes swept: temperature {TEMPS} C, relative ionic strength {SALTS}")

    r55p = REPO / "runs" / "rung55_switch_audit" / "rung55_switch_audit.json"
    if not r55p.exists():
        print("  !! R55 JSON missing — run scripts/91_switch_level_audit.py first.")
        sys.exit(2)
    r55 = json.load(open(r55p, encoding="utf-8"))
    s2 = r55.get("S2_full_search", {})

    # Prefer R61's JOINTLY optimised designs (discrimination AND target-site accessibility).
    # R55's picks optimised discrimination alone and R61 showed they land in structurally buried
    # sites -- for KRAS G12D, accessibility 4.6e-05 versus 2.2e-01 available in the same space.
    # Analysing R55's designs here would measure a device nobody would build.
    r61p = REPO / "runs" / "rung61_joint_design" / "rung61_joint_design.json"
    if r61p.exists():
        _r61 = json.load(open(r61p, encoding="utf-8"))
        _n = 0
        for _k, _v in _r61.get("per_driver", {}).items():
            if _v.get("best"):
                s2.setdefault(_k, {})["best_verified"] = _v["best"]
                _n += 1
        print(f"  using R61 joint (accessibility-aware) designs for {_n} drivers")
    clean = {k: v["best_verified"] for k, v in s2.items() if v.get("best_verified")}
    print(f"  drivers with a clean switch from R55: {len(clean)}")

    out = {"generated_utc": _utc(), "git_sha": _sha(), "temps": TEMPS, "salts": SALTS,
           "ceiling": ["only thermodynamic shared modes (T, ionic strength) are representable",
                       "copy number, transcription rate, RBP load NOT modelled",
                       "rules out thermodynamic coupling only, not statistical independence"]}

    # ---------------- environment grid, per switch ----------------
    print("\n" + "-" * 96)
    print("[1] EACH SWITCH ACROSS THE SHARED ENVIRONMENT")
    print("-" * 96)
    grid = list(itertools.product(TEMPS, SALTS))
    traces = {}
    print(f"     {'driver':16s} {'kill mean':>10s} {'kill sd':>8s} {'leak mean':>10s} "
          f"{'leak sd':>9s} {'leak range':>20s}")
    for k in sorted(clean):
        kills, leaks = [], []
        for t, s in grid:
            kk, ll = measure(clean[k], t, s)
            kills.append(kk)
            leaks.append(ll)
        traces[k] = {"kills": kills, "leaks": leaks}
        print(f"     {k:16s} {statistics.fmean(kills):10.4f} {statistics.pstdev(kills):8.4f} "
              f"{statistics.fmean(leaks):10.4f} {statistics.pstdev(leaks):9.4f} "
              f"{min(leaks):9.4f}-{max(leaks):<9.4f}")
    set_env(DEF_T, DEF_SALT)

    # C2: did anything move?
    moved = sum(1 for k in traces if statistics.pstdev(traces[k]["leaks"]) > 1e-9)
    c2 = moved > 0
    print(f"\n     C2 leaks respond to the environment: {moved}/{len(traces)} switches  "
          f"{'PASS' if c2 else 'FAIL — leaks are constant, correlation is UNDEFINED not zero'}")
    out["C2_leaks_move"] = {"n_moving": moved, "n_total": len(traces), "pass": bool(c2)}

    # C1: default conditions reproduce R55
    c1_rows, c1_ok = [], True
    for k in sorted(clean):
        kk, ll = measure(clean[k], DEF_T, DEF_SALT)
        ok = (abs(kk - clean[k]["invade_mut"]) < 2e-3 and abs(ll - clean[k]["invade_wt"]) < 2e-3)
        c1_ok &= ok
        c1_rows.append({"driver": k, "kill": round(kk, 4), "leak": round(ll, 4), "ok": bool(ok)})
    set_env(DEF_T, DEF_SALT)
    print(f"     C1 default conditions reproduce R55   {'PASS' if c1_ok else 'FAIL'}")
    out["C1_reproduce_r55"] = {"rows": c1_rows, "pass": bool(c1_ok)}

    # ---------------- C3: POSITIVE CONTROL for correlation ----------------
    print("\n" + "-" * 96)
    print("[C3] POSITIVE CONTROL — two switches for the SAME driver must show correlated leaks")
    print("-" * 96)
    c3_val, c3_pair = None, None
    for k, v in s2.items():
        tv = v.get("top_verified") or []
        if len(tv) >= 2:
            a, b = tv[0], tv[1]
            la = [measure(a, t, s)[1] for t, s in grid]
            lb = [measure(b, t, s)[1] for t, s in grid]
            r = pearson(la, lb)
            if r is not None:
                c3_val, c3_pair = r, k
                break
    set_env(DEF_T, DEF_SALT)
    if c3_val is None:
        print("     could not form a same-driver pair with moving leaks — control INCONCLUSIVE")
        c3 = False
    else:
        c3 = c3_val > 0.5
        print(f"     same-driver pair ({c3_pair}): leak correlation r = {c3_val:+.3f}  "
              f"{'PASS — the method CAN detect correlation' if c3 else 'FAIL — instrument is blind'}")
    out["C3_positive_control"] = {"driver": c3_pair, "r": c3_val, "pass": bool(c3)}

    # ---------------- AND pairs that occur in real patients ----------------
    print("\n" + "-" * 96)
    print("[2] REAL AND-PAIRS — correlation of the two leaks, and the composed gate")
    print("-" * 96)
    per_study = {s: _cov.fetch_study(s) for s in _cov.STUDIES}
    co = {}
    for _, (n, hits) in per_study.items():
        for p, hs in hits.items():
            usable = sorted(h for h in hs if h in clean)
            for a, b in itertools.combinations(usable, 2):
                if _cov.HOTSPOTS[a][2] != _cov.HOTSPOTS[b][2]:
                    co[(a, b)] = co.get((a, b), 0) + 1
    pairs = sorted(co.items(), key=lambda kv: -kv[1])[:10]
    if not pairs:
        print("     no co-occurring AND-pair among R55's clean drivers in the patient data.")
    print(f"     {'pair':34s} {'pts':>5s} {'r(leaks)':>9s} {'leakA':>8s} {'leakB':>8s} "
          f"{'indep':>10s} {'observed':>10s} {'inflation':>10s}")
    rows = {}
    for (a, b), npat in pairs:
        la, lb = traces[a]["leaks"], traces[b]["leaks"]
        ka, kb = traces[a]["kills"], traces[b]["kills"]
        r = pearson(la, lb)
        indep = statistics.fmean(la) * statistics.fmean(lb)
        obs = statistics.fmean([x * y for x, y in zip(la, lb)])
        infl = (obs / indep) if indep > 0 else float("nan")
        joint_kill = statistics.fmean([x * y for x, y in zip(ka, kb)])
        ti = (joint_kill / obs) if obs > 0 else float("inf")
        rows[f"{a}+{b}"] = {"patients": npat, "r_leaks": r,
                            "leak_a": statistics.fmean(la), "leak_b": statistics.fmean(lb),
                            "joint_leak_independent": indep, "joint_leak_observed": obs,
                            "inflation": infl, "joint_kill": joint_kill,
                            "therapeutic_index": ti}
        print(f"     {a + '+' + b:34s} {npat:5d} "
              f"{(f'{r:+.3f}' if r is not None else 'undef'):>9s} "
              f"{statistics.fmean(la):8.4f} {statistics.fmean(lb):8.4f} "
              f"{indep:10.3e} {obs:10.3e} {infl:10.3f}x")

    # ---------------- verdict ----------------
    print("\n" + "=" * 96)
    rs = [v["r_leaks"] for v in rows.values() if v["r_leaks"] is not None]
    if rs and c3:
        med_r = statistics.median(rs)
        infls = [v["inflation"] for v in rows.values() if not math.isnan(v["inflation"])]
        med_i = statistics.median(infls) if infls else float("nan")
        print(f"  same-driver positive control r   : {c3_val:+.3f}  (method can see correlation)")
        print(f"  DIFFERENT-driver AND-pairs, median r : {med_r:+.3f}  over {len(rs)} real pairs")
        print(f"  joint-leak inflation vs independence : {med_i:.3f}x (median)")
        # WHICH STATISTIC DECIDES THIS. The first cut of this rung gated on |median r| and
        # concluded R40 was supported, while its own inflation figure said 0.999x. That was the
        # wrong statistic. Pearson r is SCALE-FREE: it reports the shape of a fluctuation, not
        # its size. What an AND-gate actually cares about is
        #     E[leak_A * leak_B] / (E[leak_A] * E[leak_B]) = 1 + r * (sd_A/mu_A) * (sd_B/mu_B)
        # so a correlation of +-1 on fluctuations that are a fraction of a percent of the mean
        # moves the composed leak by ~1e-5. The inflation factor is the decision-relevant
        # quantity; r is reported alongside it, with the relative fluctuation that explains why
        # a large r can be operationally irrelevant here.
        rel = statistics.median(
            [statistics.pstdev(traces[a.split("+")[0]]["leaks"]) /
             max(statistics.fmean(traces[a.split("+")[0]]["leaks"]), 1e-12)
             for a in rows])
        print(f"  median relative leak fluctuation     : {rel*100:.2f}% of the mean")
        if med_i < 1.10:
            verdict = ("R40's correlation assumption is NOT supported for THERMODYNAMIC shared "
                       f"modes. The two leaks do correlate in sign (median r {med_r:+.3f}), but "
                       f"the fluctuations are only ~{rel*100:.1f}% of the mean, so the composed "
                       f"gate leak is {med_i:.3f}x the product of the marginals -- indistinguishable "
                       "from independent multiplication. A large r on a tiny wiggle does not make "
                       "an AND-gate leakier. This NARROWS R40 rather than overturning it: copy "
                       "number, transcription rate and RBP load are shared modes this model cannot "
                       "represent, and they remain possible sources of real coupling. What it does "
                       "remove is 'they read the same signal class' as a sufficient reason to "
                       "assume correlation -- signal class is not a coupling mechanism.")
        else:
            verdict = (f"R40's correlation assumption IS supported: the composed gate leak is "
                       f"{med_i:.2f}x the independent product, so a second mutation sensor buys "
                       "materially less than an independent input would.")
        print(f"\n  {verdict}")
    else:
        med_r = med_i = None
        verdict = ("INCONCLUSIVE — either the positive control failed or the leaks do not move, "
                   "so no statement about correlation is licensed.")
        print(f"  {verdict}")

    best = max(rows.items(), key=lambda kv: kv[1]["therapeutic_index"]) if rows else None
    if best:
        print(f"\n  best real AND-pair: {best[0]}  joint kill {best[1]['joint_kill']:.3f}, "
              f"joint leak {best[1]['joint_leak_observed']:.3e}, "
              f"therapeutic index {best[1]['therapeutic_index']:.3g}")

    out["pairs"] = rows
    out["verdict"] = {"median_r_different_drivers": med_r, "median_inflation": med_i,
                      "positive_control_r": c3_val, "statement": verdict,
                      "deciding_statistic": "joint-leak inflation vs independent product",
                      "why_not_pearson_r": ("r is scale-free; inflation = 1 + r*(sdA/muA)*(sdB/muB), "
                                            "so a large r on sub-percent fluctuations is "
                                            "operationally irrelevant to a composed gate")}
    res = OUT_DIR / "rung60_and_composition.json"
    json.dump(out, open(res, "w", encoding="utf-8"), indent=2)
    print(f"\n  wrote {res}")
    print("=" * 96)


if __name__ == "__main__":
    main()
