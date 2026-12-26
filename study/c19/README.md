# MCSA-Bench and reusable Audit Card (v0.9.0)

[Interactive benchmark](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/benchmark.html) · [Open Colab](https://colab.research.google.com/github/shaikhamalkawi-ux/MCSA-Certified-Fuzzy-Audit/blob/main/study/c19/MCSA_Bench.ipynb) · [Protocol](PROTOCOL.md)

This is a finite controlled benchmark of fixed-feature direction certificates, not a measure of general predictive or causal accuracy. The known latent coefficient is a useful correctness check **only when** the latent model is inside the constrained class and passes the measured cap. Distinguish signed loss (including a zero touch) from reversal. The user chooses the tolerance and independent response radius; neither is automatically a metrological or statistical bound.

## Run the public experiment (no provider files)
From repository root using Python 3.10+ and the dependencies in the project:
```bash
python -m pip install .
export PYTHONPATH="$PWD:$PWD/study/c19"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python study/c19/run_bench.py ./mcsa-bench-results
python study/c19/check_bench.py ./mcsa-bench-results
```
The first script independently enumerates exact 3D LP vertices for the prespecified polyhedral subclass, obtains certified windows and checks all reported decisions. The second replays every window certificate and independently clips 2D rational polygons for the entire decision grid. See all 240 generated proof bundles, 720 endpoint checks, 1,440 nominal and 4,320 radius choices (includes radius zero) in the output. Explicitly record unresolved choices: not an error unless a conclusive assertion is unsound. No benchmark tuning to the result.

## Use your own data locally
A CSV with numeric fixed-feature columns and **explicit** roles `fit` and `audit`, and a `response` column (see [example.csv](example.csv)). Transform inputs and units beforehand. Use optional `--intercept` to prepend an intercept; the ridge penalty applies to all supplied coefficients. The reference fit uses only fit-role responses; the audit response is never used to fit it. No automatic group independence, support, uncertainty calibration or causal identification is asserted. The endpoint vectors are already mapped features, not necessarily raw features; define the common map outside the adapter. Coordinate-box inclusion is only a descriptive extrapolation flag, not joint support. Matrices and existing reference coefficients can also be passed through the Python Model API. Complex arbitrary jointly trained nonlinear models are outside this scope.

```bash
python -m mcsa.audit_card audit study/c19/example.csv my_audit.json \
 --lambda .01 --epsilon .25 --eta .25 --tau .5 --xi .1 \
 --phi0 '[0,1]' --phi1 '[1,1]' --step 1
python -m mcsa.audit_card verify my_audit.json
```

The bundle stores raw represented arrays, the certificate and the card; keep it private if data are sensitive. The card binds the model hash, query, budgets, exact threshold brackets, decisions, units and limitations. Python verification reconstructs the fields and checks proof arithmetic without re-solving. Textual units/labels are user declarations, not verified physical facts. The benchmark application can calculate reports from verified included synthetic bounds, and previews an imported local card; that preview **does not verify the model or proof**. Use the Python verify command. Colab is a cloud environment: do not upload restricted data; use local Python for them.

## Engineering transfer
For the original private/regenerated archive with C18 results, run
```bash
python study/c19/replay_engineering.py /path/to/archive /path/to/new_output
```
Each fit contributes its first supported operating contrast, or none if unsupported. The existing nominal C18 90% candidate tolerance is reused; xi=0.01 SD is only a scenario. This is a report-portability test, not a new fit or independent metrological data source. Individual real-data cards remain in the private archive. Counts are in [engineering aggregate](../../docs/benchmark_engineering.json).

## Citation
Cite the research paper when published and the immutable software snapshot using CITATION.cff. A Zenodo deposit staging description accompanies the private release; no DOI is assumed until a real deposit is confirmed. Original software/synthetic records CC0-1.0; provider records retain their rights.
