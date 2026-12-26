"""Run python check_pv_variants.py PATH_TO_RESULTS PATH_TO_REPOSITORY.
Use the study's second, solver-free implementation to check the matched inverter,
matched meter and alternative irradiance fits against their prepared input CSVs.
"""
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
import json
import sys
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
root = Path(sys.argv[1])
sys.path.insert(0, str(Path(sys.argv[2]) / "study"))
from independent import Replay, check_fit, gate, dot

out = {}
for label in ["pv_paired_inverter", "solar_meter_diagnostic", "pv_pad2"]:
    folder = root / ("pv_matched" if label != "pv_pad2" else "pv_sensitivity")
    cases = sorted(folder.glob(label+"_*.json"))
    assert len(cases) == 15
    hits = Counter()
    err = 0
    for file in cases:
        d = json.loads(file.read_text())
        r = d["report"]
        assert r["domain"] == label
        with np.load(file.with_suffix(".npz"), allow_pickle=False) as f:
            z = dict(f)
        err = max(err, check_fit(root if label != "pv_pad2" else folder, d, z, None))
        taus = [F(str(t)) for t in r["tau"]]
        for scope, ids in [("full", slice(None)), ("grid", z["grid"])]:
            m = Replay(z["P"], z["Q"][ids], z["b"], z["y"], z["a"][ids])
            gate_cert, = [x["certificate"] for x in d["certificates"]
                          if x["scope"] == scope and x["kind"] == "threshold"]
            bounds = m.replay(gate_cert)
            assert [gate(t, bounds) for t in taus] == r["states"][scope]["gates"]
            hits["thresholds"] += 1
            hits["gate_decisions"] += len(taus)
            for name in (r["features"][0], r["features"][-1]):
                q, = [x for x in d["certificates"]
                      if x["scope"] == scope and x.get("feature") == name]
                effect, = [x for x in r["effects"] if x["scope"] == scope and x["feature"] == name]
                assert F(str(q["tau"])) == taus[-1]
                c, _, _ = m.effect(q, taus[-1], (gate_cert, bounds))
                assert abs(effect["nominal"]-float(dot(c, m.b))) < 1e-10
                for key in ("status", "lower", "upper", "min_witness_upper", "max_witness_lower"):
                    assert q["result"].get(key) == effect.get(key)
                hits["effect_decisions"] += 1
    out[label] = dict(fits=len(cases), max_reconstruction_error=err, **hits)
print(json.dumps(out, indent=2))
