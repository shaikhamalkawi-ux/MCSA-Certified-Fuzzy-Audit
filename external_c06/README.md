# MCSA C06 — cross-domain and measurement-center robustness
Original CC0 code. C06 retains the C05 Lyon experiment and adds two measured-data audits plus a box-scenario calculus. NASA uses the existing 4-input original-project workbook (1,503 rows), verified value-for-value against the UCI mirror (four retained inputs and target); source DOI 10.24432/C5VW2C. EMPS source: https://www.nonlinearbenchmark.org/benchmarks/emps and official archive https://drive.google.com/file/d/1zwoXYa9-3f8NQ0ohzmjpF7UxbNgRTHkS/view. Obtain the two original input files separately, with exact SHA-256 listed in run_c06.py. NASA raw source has CC BY 4.0, but the workbook is held in the author-controlled archive; EMPS archive redistribution terms have not been confirmed. No measurement arrays, modeled arrays, individual certificates, manuscripts, or private evidence are republished here.

From the repository root, install the package and pandas/scikit-learn/openpyxl. Run:
```sh
python -m pip install -e . pandas scikit-learn openpyxl
python external_c06/run_c06.py --inputs private_inputs --out private_c06 --workers 4
python external_c06/verify_c06.py --out private_c06
# Optional --lyon private_c05 applies the retrospective scenario audit to C05.
python -m unittest discover -s tests -v
```
The input archive names are airfoil_original.xlsx and EMPS.zip. For exact reproducibility, use the checksummed author-controlled archive. All budgets and splits were fixed before model fitting. The new `mcsa.measurement_box.box_decision` function uses exact rational threshold enclosures. Robust common and possible/no common use different quantifiers. The radius is a hypothetical center shift, not an estimated or calibrated uncertainty. The app exposes aggregate results using the three fixed scenario radii.
