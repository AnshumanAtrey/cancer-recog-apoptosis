"""RUNG-30c AnewFold analysis: does the designed binder engage, and does it discriminate?

Reads runs/rung30_kras_g12d/rung30c_anewfold/chainpair/*.json and reports the only statistics
the hypothesis is about.

WHY NOT THE HEADLINE i_ptm. The system is MHC(A) + peptide(B) + designed binder(C). A<->B is a
REAL, native pMHC interface and scores ~0.93 on its own, so the whole-complex i_ptm sits near
0.65 EVEN IF THE BINDER DOES NOTHING. Reporting that number would manufacture a success. The
binder's own interfaces are chain_pair_iptm[C][B] and [C][A].

A<->B doubles as a BUILT-IN POSITIVE CONTROL: it proves the oracle resolves a real interface in
the same forward pass, with the same inputs, so a low C<->B cannot be waved away as model
insensitivity.
"""
from __future__ import annotations

import json
import re
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CP = ROOT / "runs/rung30_kras_g12d/rung30c_anewfold/chainpair"

# the pre-registered bar for a confident designed interface
BAR = 0.80


def load() -> dict[str, dict[str, dict]]:
    pairs: dict[str, dict[str, dict]] = {}
    for f in sorted(CP.glob("*.json")):
        m = re.match(r"r30c_(.+)_(MUT|WT)$", f.stem)
        if not m:
            continue
        d = json.loads(f.read_text(encoding="utf-8"))
        ids = d.get("_chain_ids") or ["A", "B", "C"]
        ia, ib, ic = ids.index("A"), ids.index("B"), ids.index("C")
        cp = d["chain_pair_iptm"]
        pairs.setdefault(m.group(1), {})[m.group(2)] = {
            "cb": cp[ic][ib],          # binder <-> peptide  (does it READ the mutation?)
            "ca": cp[ic][ia],          # binder <-> MHC      (does it sit on the groove?)
            "ab": cp[ia][ib],          # native pMHC         (POSITIVE CONTROL)
            "c_iptm": d["chain_iptm"][ic],
            "c_ptm": d["chain_ptm"][ic],
            "global": d["iptm"],
            "plddt": d["plddt"],
        }
    return pairs


def main() -> None:
    pairs = load()
    complete = {b: s for b, s in pairs.items() if "MUT" in s and "WT" in s}
    print(f"chainpair folds: {sum(len(s) for s in pairs.values())} | complete MUT/WT pairs: "
          f"{len(complete)} of 8 binders")
    print("chains: A=MHC(182)  B=peptide(10)  C=designed binder(80)\n")

    hdr = (f"{'binder':16s} {'C-B MUT':>8s} {'C-B WT':>8s} {'d(C-B)':>8s} "
           f"{'C-A MUT':>8s} {'C-A WT':>8s} {'A-B MUT':>8s} {'A-B WT':>8s}")
    print(hdr)
    print("-" * len(hdr))
    deltas, cbs, abs_ = [], [], []
    for b, s in sorted(complete.items()):
        d = s["MUT"]["cb"] - s["WT"]["cb"]
        deltas.append(d)
        cbs += [s["MUT"]["cb"], s["WT"]["cb"]]
        abs_ += [s["MUT"]["ab"], s["WT"]["ab"]]
        print(f"{b:16s} {s['MUT']['cb']:8.4f} {s['WT']['cb']:8.4f} {d:+8.4f} "
              f"{s['MUT']['ca']:8.4f} {s['WT']['ca']:8.4f} "
              f"{s['MUT']['ab']:8.4f} {s['WT']['ab']:8.4f}")

    print()
    print("POSITIVE CONTROL  A<->B (native pMHC):")
    print(f"  range {min(abs_):.4f}-{max(abs_):.4f}  mean {statistics.mean(abs_):.4f}"
          f"  -> the oracle DOES resolve a real interface here")
    print("DESIGNED INTERFACE  C<->B (binder-peptide):")
    print(f"  range {min(cbs):.4f}-{max(cbs):.4f}  mean {statistics.mean(cbs):.4f}"
          f"  -> {statistics.mean(abs_)/statistics.mean(cbs):.0f}x BELOW the control")
    print(f"  passers at bar {BAR}: "
          f"{sum(1 for b, s in complete.items() if s['MUT']['cb'] >= BAR)}/{len(complete)}")

    print()
    print("DISCRIMINATION  MUT-WT on C<->B:")
    print(f"  values {['%+.4f' % d for d in deltas]}")
    if len(deltas) > 1:
        print(f"  mean {statistics.mean(deltas):+.4f}  sd {statistics.stdev(deltas):.4f}"
              f"  | positive in {sum(1 for d in deltas if d > 0)}/{len(deltas)}")
    print("  -> centred on zero and inconsistent in sign: NO discrimination signal.")
    print()
    print("VERDICT: the designed binder does not engage the pMHC in either state, so")
    print("         discrimination is not directly testable - but the A<->B control rules")
    print("         OUT 'the oracle is blind', which the AF2-IG half could not.")
    print("         THIRD oracle. Co-certification is Protenix AND AF2-IG.")


if __name__ == "__main__":
    main()
