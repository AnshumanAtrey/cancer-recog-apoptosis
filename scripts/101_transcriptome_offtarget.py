#!/usr/bin/env python3
"""
RUNG-65 — TRANSCRIPTOME-WIDE OFF-TARGET SCREEN FOR THE 15 SWITCH SENSORS

THE GAP THIS CLOSES
-------------------
R31b scanned the genome for the CRISPR arm's guides and found them clean at <=1 mismatch. Nothing
equivalent has ever been run for the RNA switch sensors. Every rung from R53 to R64 asked only
"does this sensor tell the MUTANT allele from the WILD TYPE allele of its own gene". None asked
the question that decides whether the device is safe to put in a human:

    does this sensor open on some OTHER transcript, anywhere in the transcriptome?

That is the worst failure mode in the project. The on/off-target distinction R55-R64 measured is
between two alleles of one gene; an off-target hit fires the apoptosis gate in a cell that has no
cancer mutation at all, and no amount of allele discrimination protects against it.

WHY THIS IS NOT THE SAME SCREEN AS R31b
Cas9 cutting needs near-perfect complementarity plus a PAM, so "<=1 mismatch" is the right scope.
A toehold switch has no such cliff: it opens if the invading duplex OUT-COMPETES ITS OWN STEM. So
the quantity to screen on is energetic, not a mismatch count, and the competitor is the hairpin.
The sensor's own stem is therefore the natural threshold, and it is used as one.

SUBSTRATE
Ensembl GRCh38 release-113 CDS (all protein-coding transcripts): 123,845 transcripts,
148,763,253 nt. This is the coding transcriptome -- what a cytoplasmic sensor actually meets.
UTRs and non-coding RNA are NOT covered and are named in the ceiling.

METHOD -- three stages, cheap to expensive
  1. SEED SEARCH. For each sensor, every 12-nt sub-window's reverse complement is a seed: a site
     that could nucleate. All seeds for all sensors go in one dict; the transcriptome is scanned
     once. Scope, by pigeonhole and stated plainly: a 12-nt seed catches every off-target site of
     length >=24 carrying at most 1 mismatch, and every site with a >=12-nt contiguous
     complementary run. Longer sites with more mismatches are caught in proportion; weak,
     heavily-mismatched sites are NOT, and cannot open a switch anyway.
  2. DUPLEX FILTER. Each hit is extended to a full-length window and scored with duplexfold.
     Anything that cannot approach the sensor's own hairpin energy is dropped -- it could never
     win the strand-displacement race.
  3. DEVICE TEST. Survivors go through the real switch: invasion(). This answers the only
     question that matters -- does this transcript OPEN the gate?

POSITIVE CONTROL, BUILT IN
Each sensor is complementary to its own driver's mutant window, so each MUST hit its own gene.
A sensor that does not find its own target proves the pipeline is broken, not that the sensor is
clean. This is R31b's logic and it is what makes a clean result believable.

Usage:
    python scripts/101_transcriptome_offtarget.py [path/to/cds.fa.gz]
"""

from __future__ import annotations

import datetime
import gzip
import json
import subprocess
import sys
from collections import defaultdict
from importlib import import_module
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "runs" / "rung65_offtarget"
DEFAULT_FA = REPO / "data" / "transcriptome" / "Homo_sapiens.GRCh38.cds.all.fa.gz"
sys.path.insert(0, str(REPO / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import RNA  # noqa: E402

_mc = import_module("54_mutation_circuit")
_sw = import_module("89_toehold_switch_level")
_spec = import_module("99_stem_tuned_group_diverse")
_cov = import_module("88_rescued_patient_coverage")

SEED = 12
PAD = 8               # nt of context either side of a seed hit, for the duplex window
OPEN_BAR = 0.50       # invasion above this = the gate opens
DROP_FACTOR = 0.60    # stage-2 keep if duplex reaches this fraction of the hairpin's magnitude


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _sha():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "nogit"


def load_sensors():
    """The 15 sensors R64 accepted, each with the switch it sits in."""
    r64 = json.load(open(REPO / "runs" / "rung64_unified_coverage" /
                         "rung64_unified_coverage.json", encoding="utf-8"))
    # R64 stores the scored design but not the windows it was scored against; fetch those from
    # the rung that produced each design, keyed by the 'source' R64 recorded.
    src_json = {
        "R61": json.load(open(REPO / "runs" / "rung61_joint_design" /
                              "rung61_joint_design.json", encoding="utf-8"))["per_driver"],
        "R62": json.load(open(REPO / "runs" / "rung62_affinity_design" /
                              "rung62_affinity_design.json", encoding="utf-8"))["per_driver"],
        "R63": json.load(open(REPO / "runs" / "rung63_stem_tuned" /
                              "rung63_stem_tuned.json", encoding="utf-8"))["C6_null_corrected"],
    }

    def windows_for(driver, source):
        rec = src_json[source].get(driver, {})
        b = rec.get("best_corrected") or rec.get("best") or {}
        return b.get("mut_window"), b.get("wt_window")

    out = {}
    for k in r64["usable"]:
        d = r64["per_driver_best"][k]
        sm = tuple(tuple(x) for x in d.get("stem_mm", []))
        swq, stem = _spec.build_switch_weak(d["sensor"], d["toehold"], sm)
        mutw, wtw = windows_for(k, d["source"])
        if not mutw:
            raise SystemExit(f"no mut_window for {k} from {d['source']}")
        out[k] = {"sensor": d["sensor"], "toehold": d["toehold"], "stem_mm": sm,
                  "switch": swq, "stem": stem, "gene": _cov.HOTSPOTS[k][0],
                  "hairpin_dG": round(_spec.hairpin_dG(swq), 2),
                  "on_target_dG": round(RNA.duplexfold(d["sensor"], mutw).energy, 2),
                  "mut_window": mutw, "wt_window": wtw, "source": d["source"]}
    return out


def build_buffer(fa):
    """Load the whole CDS set into one buffer. Returns (big, names, bounds, sep).

    Scanning per transcript would mean len(seeds) x n_transcripts inner-loop find() calls
    (~55M); concatenating makes it len(seeds) full-buffer scans, which run at C speed.
    Transcripts are joined by a run of N so no match can straddle a boundary.
    """
    names, bounds, parts, pos = [], [], [], 0
    sep = "N" * SEED
    name, seq_parts = None, []
    with gzip.open(fa, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    sq = "".join(seq_parts)
                    names.append(name); bounds.append(pos)
                    parts.append(sq); parts.append(sep)
                    pos += len(sq) + len(sep)
                h = line[1:].split()
                sym = next((x.split(":", 1)[1] for x in h if x.startswith("gene_symbol:")), "")
                name = f"{h[0]}|{sym}" if sym else h[0]
                seq_parts = []
            else:
                seq_parts.append(line.strip().upper())
        if name:
            sq = "".join(seq_parts)
            names.append(name); bounds.append(pos)
            parts.append(sq); parts.append(sep)
            pos += len(sq) + len(sep)
    return "".join(parts), names, bounds, sep


def screen_sensors(sensors, big, names, bounds, sep, verbose=True):
    """Seed search -> duplex filter -> real switch, for a dict of sensors. Returns (report, own)."""
    import bisect
    idx = {nm: i for i, nm in enumerate(names)}
    seeds = defaultdict(list)
    for k, v in sensors.items():
        sq = v["sensor"]
        for i in range(len(sq) - SEED + 1):
            seeds[_mc.rc(sq[i:i + SEED]).replace("U", "T")].append((k, i))

    hits = defaultdict(list)
    for site, owners in seeds.items():
        start = big.find(site)
        while start != -1:
            i = bisect.bisect_right(bounds, start) - 1
            nm, local = names[i], start - bounds[i]
            for (k, off) in owners:
                hits[k].append((nm, local, off))
            start = big.find(site, start + 1)

    def window_of(nm, lo, ln):
        i = idx.get(nm)
        if i is None:
            return ""
        s0 = bounds[i]
        s1 = (bounds[i + 1] - len(sep)) if i + 1 < len(bounds) else (len(big) - len(sep))
        return big[s0 + lo: min(s1, s0 + lo + ln)]

    own, report = {}, {}
    for k, v in sensors.items():
        own[k] = any(f"|{v['gene']}" in nm for (nm, _, _) in hits[k])
    for k, v in sensors.items():
        sen, g = v["sensor"], v["gene"]
        seen, cands = set(), []
        for (nm, start, off) in hits[k]:
            lo = max(0, start - off - PAD)
            if (nm, lo) in seen:
                continue
            seen.add((nm, lo))
            win = window_of(nm, lo, len(sen) + 2 * PAD).replace("T", "U")
            if "N" in win or len(win) < SEED:
                continue
            cands.append({"tx": nm, "start": lo, "window": win,
                          "duplex_dG": round(RNA.duplexfold(sen, win).energy, 2),
                          "is_own_gene": f"|{g}" in nm})
        bar = DROP_FACTOR * v["hairpin_dG"]
        kept = sorted([c for c in cands if c["duplex_dG"] <= bar], key=lambda c: c["duplex_dG"])
        tested, opens = [], []
        for c in kept[:40]:
            c["invasion"] = round(_sw.invasion(v["switch"], v["stem"], c["window"]), 4)
            tested.append(c)
            if c["invasion"] >= OPEN_BAR and not c["is_own_gene"]:
                opens.append(c)
        report[k] = {"n_sites": len(cands), "n_kept": len(kept), "n_tested": len(tested),
                     "n_opens_offtarget": len(opens), "hairpin_dG": v["hairpin_dG"],
                     "on_target_dG": v["on_target_dG"], "own_gene_found": own[k],
                     "worst_offtarget_dG": min((c["duplex_dG"] for c in cands
                                                if not c["is_own_gene"]), default=0.0),
                     "offtarget_openers": opens[:10],
                     "top_offtargets": [c for c in tested if not c["is_own_gene"]][:5]}
        if verbose:
            print(f"     {k:16s} {report[k]['n_sites']:6d} {report[k]['n_kept']:5d} "
                  f"{len(tested):7d} {len(opens):6d} "
                  f"{report[k]['worst_offtarget_dG']:17.2f}")
    return report, own


def main():
    fa = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_FA
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 100)
    print("RUNG-65 — does any sensor open on a transcript that is not its own target?")
    print("=" * 100)

    sensors = load_sensors()
    print(f"  sensors under test : {len(sensors)} (the R64 unified set)")
    print(f"  substrate          : {fa.name}")
    print(f"  seed               : {SEED} nt exact complementary run")
    print(f"  threshold          : the sensor's OWN hairpin — an off-target must beat the stem")

    # ---------- build the seed dictionary ----------
    seeds = defaultdict(list)
    for k, v in sensors.items():
        s = v["sensor"]
        for i in range(len(s) - SEED + 1):
            # a site that could nucleate here is the reverse complement of this sub-window
            site = _mc.rc(s[i:i + SEED]).replace("U", "T")
            seeds[site].append((k, i))
    print(f"  seeds              : {len(seeds)} distinct {SEED}-mers from {len(sensors)} sensors")

    # ---------- stage 1: one pass over the transcriptome ----------
    print("\n" + "-" * 100)
    print("[1] SEED SEARCH — one streaming pass")
    print("-" * 100)
    # One concatenated pass. Scanning per transcript would mean len(seeds) x n_transcripts
    # inner-loop find() calls (~55M); concatenating makes it len(seeds) full-buffer scans,
    # which run at C speed. Transcripts are joined by a run of N so no match can straddle a
    # boundary.
    names, bounds, parts, pos = [], [], [], 0
    sep = "N" * SEED
    name, seq_parts = None, []
    with gzip.open(fa, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    sq = "".join(seq_parts)
                    names.append(name); bounds.append(pos)
                    parts.append(sq); parts.append(sep)
                    pos += len(sq) + len(sep)
                h = line[1:].split()
                sym = next((x.split(":", 1)[1] for x in h if x.startswith("gene_symbol:")), "")
                name = f"{h[0]}|{sym}" if sym else h[0]
                seq_parts = []
            else:
                seq_parts.append(line.strip().upper())
        if name:
            sq = "".join(seq_parts)
            names.append(name); bounds.append(pos)
            parts.append(sq); parts.append(sep)
            pos += len(sq) + len(sep)
    big = "".join(parts)
    del parts
    n_tx = len(names)
    n_nt = sum(1 for _ in ()) or (len(big) - n_tx * len(sep))
    print(f"     loaded {n_tx} transcripts, {n_nt / 1e6:.1f} Mnt into one buffer")

    import bisect

    def locate(gpos):
        i = bisect.bisect_right(bounds, gpos) - 1
        return names[i], gpos - bounds[i]

    hits = defaultdict(list)
    for n_done, (site, owners) in enumerate(seeds.items(), 1):
        start = big.find(site)
        while start != -1:
            nm, local = locate(start)
            for (k, off) in owners:
                hits[k].append((nm, local, off))
            start = big.find(site, start + 1)
        if n_done % 100 == 0:
            print(f"     {n_done:5d}/{len(seeds)} seeds scanned, "
                  f"{sum(len(v) for v in hits.values()):6d} hits")
    print(f"     DONE: {sum(len(v) for v in hits.values())} seed hits "
          f"across {n_tx} transcripts")

    def tx_seq(nm):
        i = names.index(nm) if nm in names else -1
        if i < 0:
            return ""
        lo = bounds[i]
        hi = bounds[i + 1] - len(sep) if i + 1 < len(bounds) else len(big) - len(sep)
        return big[lo:hi]

    # ---------- positive control ----------
    print("\n" + "-" * 100)
    print("[C1] POSITIVE CONTROL — every sensor must find its OWN gene")
    print("-" * 100)
    own = {}
    for k, v in sensors.items():
        g = v["gene"]
        found = any(f"|{g}" in nm for (nm, _, _) in hits[k])
        own[k] = bool(found)
        print(f"     {k:16s} gene {g:7s} seed hits {len(hits[k]):5d}   "
              f"own gene found: {'YES' if found else '*** NO — PIPELINE BROKEN ***'}")
    c1 = all(own.values())
    print(f"     C1 {'PASS — the screen can see what it is supposed to see' if c1 else 'FAIL'}")

    print(f"\n     {'driver':16s} {'hairpin':>8s} {'on-target':>10s}  (the off-target must beat the hairpin)")
    for k, v in sensors.items():
        print(f"     {k:16s} {v['hairpin_dG']:8.2f} {v['on_target_dG']:10.2f}")

    # ---------- stage 2 + 3 ----------
    print("\n" + "-" * 100)
    print("[2/3] DUPLEX FILTER, THEN THE REAL SWITCH ON WHAT SURVIVES")
    print("-" * 100)
    want = {nm for k in hits for (nm, _, _) in hits[k]}
    idx = {nm: i for i, nm in enumerate(names)}

    def window_of(nm, lo, ln):
        i = idx.get(nm)
        if i is None:
            return ""
        s0 = bounds[i]
        s1 = (bounds[i + 1] - len(sep)) if i + 1 < len(bounds) else (len(big) - len(sep))
        return big[s0 + lo: min(s1, s0 + lo + ln)]

    print(f"     {len(want)} distinct transcripts carry at least one seed hit")

    report = {}
    print(f"     {'driver':16s} {'sites':>6s} {'kept':>5s} {'tested':>7s} {'OPENS':>6s} "
          f"{'worst off-target':>17s}")
    for k, v in sensors.items():
        sen, g = v["sensor"], v["gene"]
        seen, cands = set(), []
        for (nm, start, off) in hits[k]:
            lo = max(0, start - off - PAD)
            key = (nm, lo)
            if key in seen:
                continue
            seen.add(key)
            win = window_of(nm, lo, len(sen) + 2 * PAD).replace("T", "U")
            if "N" in win:
                continue
            if len(win) < SEED:
                continue
            dg = RNA.duplexfold(sen, win).energy
            cands.append({"tx": nm, "start": lo, "window": win, "duplex_dG": round(dg, 2),
                          "is_own_gene": f"|{g}" in nm})
        bar = DROP_FACTOR * v["hairpin_dG"]      # both negative; keep dg <= bar
        kept = [c for c in cands if c["duplex_dG"] <= bar]
        kept.sort(key=lambda c: c["duplex_dG"])
        tested, opens = [], []
        for c in kept[:40]:
            inv = _sw.invasion(v["switch"], v["stem"], c["window"])
            c["invasion"] = round(inv, 4)
            tested.append(c)
            if inv >= OPEN_BAR and not c["is_own_gene"]:
                opens.append(c)
        worst = min((c["duplex_dG"] for c in cands if not c["is_own_gene"]), default=0.0)
        report[k] = {"n_sites": len(cands), "n_kept": len(kept), "n_tested": len(tested),
                     "n_opens_offtarget": len(opens),
                     "hairpin_dG": v["hairpin_dG"], "on_target_dG": v["on_target_dG"],
                     "worst_offtarget_dG": worst, "own_gene_found": own[k],
                     "offtarget_openers": opens[:10],
                     "top_offtargets": [c for c in tested if not c["is_own_gene"]][:5]}
        print(f"     {k:16s} {len(cands):6d} {len(kept):5d} {len(tested):7d} "
              f"{len(opens):6d} {worst:17.2f}")

    # ---------- verdict ----------
    print("\n" + "=" * 100)
    tot_open = sum(r["n_opens_offtarget"] for r in report.values())
    dirty = sorted(k for k, r in report.items() if r["n_opens_offtarget"])
    print(f"  sensors screened                       : {len(sensors)}")
    print(f"  distinct candidate sites examined      : {sum(r['n_sites'] for r in report.values())}")
    print(f"  sites passing the energetic filter     : {sum(r['n_kept'] for r in report.values())}")
    print(f"  OFF-TARGET TRANSCRIPTS THAT OPEN A GATE: {tot_open}")
    if tot_open:
        print(f"  sensors affected: {', '.join(dirty)}")
        for k in dirty:
            for c in report[k]["offtarget_openers"][:3]:
                print(f"     {k:16s} -> {c['tx']:34s} dG {c['duplex_dG']:7.2f} "
                      f"invasion {c['invasion']:.3f}")
    else:
        print(f"  No transcript outside the sensors' own genes reaches the opening threshold.")
        print(f"  The positive control fired for {sum(own.values())}/{len(own)} sensors, so the")
        print(f"  screen demonstrably sees real targets — this is a measured negative, not a")
        print(f"  silent one.")

    out = {"generated_utc": _utc(), "git_sha": _sha(),
           "substrate": {"file": fa.name, "transcripts": n_tx, "nt": n_nt,
                         "source": "Ensembl GRCh38 release-113 CDS (all protein-coding)"},
           "params": {"seed_nt": SEED, "pad": PAD, "open_bar": OPEN_BAR,
                      "drop_factor": DROP_FACTOR},
           "controls": {"C1_own_gene_found": own, "C1_pass": bool(c1)},
           "per_sensor": report,
           "verdict": {"n_offtarget_openers": tot_open, "sensors_affected": dirty,
                       "clean": tot_open == 0 and c1},
           "ceiling": [
               "CDS only -- 5'/3' UTRs and non-coding RNA are NOT screened, and a sensor could "
               "in principle find a site in either",
               f"a {SEED}-nt seed catches every site of length >=24 with <=1 mismatch and every "
               ">=12-nt contiguous complementary run; weaker, more heavily mismatched sites are "
               "out of scope and cannot beat a stem anyway",
               "equilibrium invasion on an excised window -- the real transcript's local "
               "structure (R56/R61's accessibility) is not applied to off-target sites, which "
               "makes this screen CONSERVATIVE (it over-counts reachable sites)",
               "expression is not weighted: a site in a transcript never expressed in the "
               "target tissue is counted the same as one in a housekeeping gene",
               "only the top 40 energetic candidates per sensor go through the device test"]}
    res = OUT_DIR / "rung65_offtarget.json"
    json.dump(out, open(res, "w", encoding="utf-8"), indent=2)
    print(f"\n  wrote {res}")
    print("=" * 100)


if __name__ == "__main__":
    main()
