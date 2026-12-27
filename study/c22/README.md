# Practical engineering audit (C22 presentation extension, core v0.9.1)
[Open practical workspace](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/practical.html)

The three archived cases are replayed from the frozen C20 evidence: hydraulic forward split affine pressure (reference query, index 0); PVDAQ split 1 affine irradiance (operating query, index 2); NIST CT split 4 TSK module temperature (operating query, index 9). The exported JSON contains only derived threshold bounds and scenario decisions, no model arrays, raw measurements or private proof vectors. These are illustrations of existing results, not additional independent experiments. Exact fractions drive comparisons; physical-unit displays are rounded.

## Browser quick screen
Open the practical workspace. Upload CSV or XLSX (first worksheet, plain values). Use headers `measured,predicted` with optional `id`. Enter tolerance, prediction-change budget and response-error radius in the **same response units**. Keep every audit row. The screen applies the reference-residual bound in the paper; it does not fit a model or certify a direction. If it cannot settle the gate, run the full audit. Browser data are processed locally, not transmitted by this page. Use .xlsx or CSV rather than older .xls. Formula cells are rejected; export values.

## Full directional audit: own CSV or Excel table
The simple Python adapter accommodates numeric affine fixed-feature models, with an intercept (also ridge-penalized). Provide a table with columns `role,response,<numeric features>`. Assign complete independent fit/audit groups **before fitting**. All remaining feature columns are numeric in the intended units/scaling. Pick an existing fitting row (1-based among fit rows), one feature and a positive step. The adapter holds the other supplied features constant. It declines obvious coordinate extrapolation; joint operating support remains the user's responsibility, particularly for derived features. Choose ridge, objective allowance, prediction-change budget, tolerance and uncertainty radius independently; do not tune them to secure the desired direction. The model is fit exclusively on fit-role responses and every audit response enters the full gate.

Install with `python -m pip install . openpyxl` from the repository root. Run the teaching example (synthetic numbers only):
```
python study/c22/practical_audit.py study/c22/example_affine_SYNTHETIC.csv \
 --feature x1 --anchor 1 --step 1 --ridge .01 --epsilon .25 --eta .25 \
 --tau .75 --xi .1 --units "teaching response units" --output my_private_proof.json
python -m mcsa.audit_card verify my_private_proof.json
```
Substitute an .xlsx workbook with the same schema. The full proof bundle is private because it stores the supplied matrices and responses. Never upload restricted data to the public repository. The notebook is optional; cloud runtimes receive files you upload. The original fixed-feature API remains available for arbitrary represented feature maps with supplied endpoints. This convenience adapter does not certify a jointly trained nonlinear network, establish causality, validate sensor accuracy or approve equipment actions.

The public app has a CSV upload, local XLSX import, and exact comparison teaching views. The solver and rational verifier remain the unchanged scientific core (0.9.1). No DOI deposit before acceptance.
