# Paired split-conformal / MCSA comparison

Use the existing private/regenerated archive with `results/` and `results_C15/` (prepared CSVs, audit NPZ/JSON, query certificates). The comparative analysis is retrospective and uses all 105 frozen fits; it never refits or reselects endpoints. The level grid is 80/90/95%, and the 90% test-permutation interval score uses 20 repetitions. NIST CT, shunt and breaker-panel paths reuse source hours; no causal directions or exchangeability of held-out groups are asserted.

From this repository checkout, with the numerical dependencies recorded in `study/environment.txt`:

```bash
export PYTHONPATH="$PWD:$PWD/benchmark:$PWD/study"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python study/c18/compare_conformal.py /path/to/archive /path/to/results_C18
python study/c18/check_conformal.py /path/to/archive /path/to/results_C18
python study/c18/render_results.py /path/to/results_C18 /path/to/figures
```

The exact row-level score ranks are calculated from the represented binary64 model and calibration features. The independent code reconstructs the calibration features numerically, replays integer-scaled audit and query values, and verifies the aggregate table. The nominal predictive bands require exchangeability of calibration and future endpoint scores. At fixed hypothetical one-feature endpoints, their signs are merely numerical screening calls. MCSA uses the finite radius as a candidate tolerance conditional on the entire record, not a deterministic uncertainty radius. Pairwise observed-response evaluation is distinct from the hypothetical feature-direction screen.

Public `docs/conformal.json` contains only response-level aggregates and mean permutation scores. The underlying provider datasets retain source rights and are not posted in this addition. The scientific core wheel remains v0.8.1.
