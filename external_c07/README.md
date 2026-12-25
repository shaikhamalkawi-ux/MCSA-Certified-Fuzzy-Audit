# Sampling and full-record audits (C07)

This study checks how admissible models change when a fixed measurement grid is expanded to every eligible audit row. Original study code is CC0, subject to the repository license. Rights to measurements belong to their sources. No raw measurements, private certificates, fitted parameters or manuscripts are in the public release.

## Inputs

Prepare an inputs directory with these subdirectories. Do not convert the original numeric files. See PROTOCOL.md, SILVERBOX_PROTOCOL.md and DIAGNOSTICS.md for the staged analysis plan. No public preregistration is claimed.

* transfer/airfoil_self_noise.dat from [NASA/UCI](https://doi.org/10.24432/C5VW2C), retaining frequency, angle, chord, free-stream velocity and response. The private replay uses the four-input workbook in transfer/airfoil_original.xlsx. UCI attributes its dataset under CC BY 4.0.
* transfer/EMPS.zip from the [EMPS benchmark](https://www.nonlinearbenchmark.org/benchmarks/emps), [author ZIP](https://drive.google.com/file/d/1zwoXYa9-3f8NQ0ohzmjpF7UxbNgRTHkS/view). SHA-256 in transfer_manifest.json.
* lyon/ contains nine MAT records from [Colas et al.](https://doi.org/10.1103/PhysRevE.100.032803), pinned by source_manifest.json. Use python external_c07/fetch_external.py --inputs inputs/lyon to fetch the named Git blobs.
* darus/ contains the 26 sweep_F_add_s_*.mat files of [Hinze and Zeh, DaRUS V1](https://doi.org/10.18419/DARUS-3003). For each entry in darus_manifest.json the DaRUS datafile URL is https://darus.uni-stuttgart.de/api/access/datafile/ followed by its id. Save as filename or filename with an extra .bin suffix. The reader checks publisher size, MD5 and time/channel alignment. Keep other data files out of this folder.
* silver/SilverboxFiles.zip from [Wigren and Schoukens](https://www.nonlinearbenchmark.org/benchmarks/silverbox), [author ZIP](https://drive.google.com/file/d/17iS-6oBUUgrmiAcrZoG9S5sOaljZnDSy/view). The two MAT records are checked against the pinned source archive.

## Reproduction

From repository root, use Python 3.12 with assertions enabled. NumPy, pandas and numerical library versions can influence the last bits of a refit. Install the parent package before executing the study. Use the same NumPy version and environment to replay certificates.

    python -m pip install . -r external_c07/requirements.txt
    python external_c07/run.py --inputs inputs --out results --workers 2
    python external_c07/portfolio.py --inputs inputs --out results
    python external_c07/verify.py --inputs inputs --out results --workers 2
    python external_c07/summary.py --evidence results --out my_aggregates
    PYTHONPATH=external_c07 python -m unittest discover -s external_c07/tests -v
    cd docs && node test_math.mjs && node test_c07.mjs && node test_c06_ui.mjs

For a single family, pass --family Silverbox (or DaRUS, Lyon, NASA, EMPS) to run.py and verify.py. Only Silverbox needs portfolio.py. summary.py expects all five families. In the author archive code/ replaces external_c07/ and contains mcsa/ locally. Set PYTHONPATH=code for the archive.

The default public workflow fits the models from source records. Private reproduction with inputs/models/model_*.npz instead preserves the exact legacy binary64 arrays on the embedded grids, after checking independent refits. The two paths agreed on 180/180 grid, expanded and recalibrated decisions, 60/60 per-stratum exclusion-count vectors and 198/198 paired sign outcomes for the four legacy families. Silverbox uses raw source inputs in both workflows. This checks decisions, without claiming byte-identical model reconstructions across platforms.

## Interpreting the outputs

The 22 audits cover 45 sampling strata and 2,846,045 distinct eligible audit rows, with 66 paired fold-budget comparisons. The full set is a subset of the grid set only at fixed calibration. There are 50 feasible grids, 30 feasible full audits and 54 feasible full audits under a separate training-only recalibration. The 216 sign comparisons at epsilon .05 yield 27 protected and 18 reversible grid results newly withheld. These are dependent comparisons across finite records.

The aggregate CSV and JSON under docs/ use NONEMPTY for a verified feasible set and EMPTY for a contradiction. Mandatory rows individually exclude every candidate under the tested budgets. witness_hi is an upper bound on the minimum number of entire audit rows to omit for compatibility. It does not authorize deleting measurements. A measured row is not labeled faulty. srs_lo/hi and phase_lo/hi describe sample-feasibility probabilities for two hypothetical sampling designs. They quantify a missed conflict only when full is EMPTY. Display endpoints round exact fractions. sample95 concerns the chance of observing at least one mandatory row. The app never uses a calibrated noise claim.

For Silverbox at .05, use portfolio_S0.json and portfolio_S1.json for the stronger union lower bound. A decision record stores proof ingredients, while verify.py recomputes the gate and sign conclusions, exact row counts, design probabilities, materialized model fingerprint, sample-size boundaries and phase counts. Verification refits calibration regressions and needs no optimization for the archived certificates. An exact check refers to the serialized finite model, not measuring instruments.

See [C07 extension](extension/README.md) for the independent raw/filtered robot checks, matched NASA feature comparison and certified exchange brackets.
