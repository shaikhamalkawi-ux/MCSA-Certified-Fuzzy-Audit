"""Exact width, calibration and response-radius audit of the engineering archive.

Run after the solver-free study/independent.py --windows certificate replay.
This extra pass reads the already checked rational certificates directly and
uses no rounded table entries, project imports or optimization solver.
Run with python check_erosion.py PATH_TO_RESULTS and capture standard output.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import argparse
import json
import numpy as np


def bounds(cert):
    lo, hi = F(cert["lower_exact"]), F(cert["upper_exact"])
    assert 0 <= lo <= hi
    return lo, hi


def effect(q, beta, d):
    return sum((F(y)-F(x))*(F(b)+F(v)) for x, y, b, v in
               zip(q["phi0"], q["phi1"], beta, d, strict=True)) / F(q["h"])


def calculate(root):
    files = sorted((root / "audits").glob("*.json"))
    assert len(files) == 45
    radii = ["0", "0.001", "0.005", "0.01", "0.025", "0.05"]
    out = {}
    for group in ["operating", "reference", "pooled"]:
        out[group] = dict(baseline=Counter(),
                          finite_loss_radius={r: Counter() for r in radii},
                          calibrated={k: Counter() for k in ["q95", "maximum"]})
    largest = F(0)
    for file in files:
        data = json.loads(file.read_text())
        report = data["report"]
        threshold, = [x["certificate"] for x in data["certificates"]
                      if x["scope"] == "full" and x["kind"] == "threshold"]
        lf, uf = bounds(threshold)
        # f>0 alone suffices for sharp erosion. The row count also implies rank<N.
        assert lf > 0 and report["p"] < report["audit_rows"]
        with np.load(file.with_suffix(".npz"), allow_pickle=False) as z:
            b = z["b"]
        queries = json.loads((root / "windows" / file.name).read_text())
        assert len(queries) == 29
        for q in queries:
            key = "reference" if q["anchor_type"] == "reference" else "operating"
            groups = (out[key], out["pooled"])
            if not q["supported"]:
                for g in groups:
                    g["baseline"]["unsupported"] += 1
                continue
            losses = q["loss"]
            assert set(losses) == {"1", "-1"}
            infinite = [s for s, loss in losses.items() if loss["kind"] == "infinite"]
            assert len(infinite) <= 1
            if infinite:
                tag = "inherited"
                assert int(infinite[0])*effect(q, b, threshold["delta"]) > 0
            else:
                assert all(v["kind"] == "finite" for v in losses.values())
                # At most one sign can have positive width. Bracket the larger width.
                lo = max(F(0), max(bounds(v)[0] for v in losses.values())-uf)
                hi = max(bounds(v)[1] for v in losses.values())-lf
                assert 0 <= lo <= hi
                tag = "finite_inner" if lo > 0 else "no_inner"
                if not lo:
                    largest = max(largest, hi)
                for r in radii:
                    cutoff = 2*F(r)
                    label = "positive" if lo > cutoff else "zero" if hi <= cutoff else "undecided"
                    for g in groups:
                        g["finite_loss_radius"][r][label] += 1
            for g in groups:
                g["baseline"][tag] += 1
            for envelope, value in zip(["q95", "maximum"], report["tau"], strict=True):
                tau = F(str(value))
                if tau < lf:
                    label = "incompatible"
                else:
                    assert tau >= uf
                    if infinite:
                        label = "protected"
                    else:
                        # A loss upper bound implies only a nonpositive signed witness.
                        # Check both signs strictly before claiming reversibility.
                        assert all(bounds(v)[1] <= tau for v in losses.values())
                        assert all(int(s)*effect(q, b, v["delta"]) < 0
                                   for s, v in losses.items())
                        label = "reversible"
                for g in groups:
                    g["calibrated"][envelope][tag+"_"+label] += 1
    assert largest <= F("0.001539")
    out["no_inner_max_width_upper_exact"] = str(largest)
    out["no_inner_max_width_upper_conservative"] = "0.001539"
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    result = calculate(parser.parse_args().root)
    print(json.dumps(result, indent=2, sort_keys=True))
