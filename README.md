# MCSA — Measurement-Conditioned Sign Auditing
Original Python implementation for mathematically certified measurement-compatibility margins and coefficient-sign decisions in finite, fixed-basis, linear-in-parameter models (including TSK fuzzy consequents). Version 0.1.0.

## Install and run
Python 3.10+; NumPy and SciPy.
pip install .
python example.py
python -m unittest discover -s tests -v

## API
- Model(P, Q, beta, y, a, lam): training design P and outputs y; measurement design Q and outputs a; nominal coefficients beta; positive ridge parameter lam. All input arrays use binary64.
- compatibility_margin(model, epsilon, eta, tau): returns certified lower/upper bounds for the minimum envelope tau_star and margin MCM = tau - tau_star. eta is fractional objective degradation. tau is an independently chosen envelope.
- check_feasibility(model, epsilon, eta, tau): NONEMPTY / EMPTY / UNRESOLVED. No tolerance-based assertion of feasibility.
- audit_sign(model, epsilon, eta, j, tau=None, gamma=0.001): PROTECTED / REVERSIBLE / WITHHELD / UNRESOLVED. A specified tau adds the measurement constraint. Coefficient j is zero-based. Protected requires strict positive lower margin; reversal requires opposite sign with gamma relative margin. Withheld on certified empty joint set.
- verify_certificate(model, certificate): checks exact rational arithmetic against the represented inputs and model fingerprint, without calling a numerical optimizer. This verifies the certified interval, not an independent experimental measurement.

## Mathematical contract
C consists of delta such that ||P delta||_inf and ||Q delta||_inf <= epsilon and J(beta+delta) <= (1+eta) J(beta), where J(w)=||Pw-y||_2^2/n + lam ||w||_2^2.
D adds ||Q(beta+delta)-a||_inf <= tau.
For nonnegative epsilon, eta and positive lam, C is compact and contains zero. tau_star is the minimum residual over C. MCM >= 0 iff D is nonempty. The implementation uses valid primal witnesses and rational corrected dual bounds; an unresolved interval is not a proof. Floats in model arrays and lambda are treated as exact represented binary64; budgets passed as floats are interpreted through their decimal strings, or pass Fraction for exact rational values. For measurement quantities already represented in binary64 and requiring exact binary interpretation, pass Fraction(float(tau)).
The bound certifies the finite model and constraints only. It is not a statistical confidence interval, metrological calibration, causal effect or safety clearance.

## Reuse
example.py is an invented mathematical example where a reversible coefficient becomes protected upon measurement conditioning. No experimental measurements, unpublished paper, historical project arrays or raw data are included. Dependencies retain their respective licenses.
Original code: CC0-1.0 (see LICENSE).
When citing the software, cite the version/commit using CITATION.cff.


## Interactive browser application
[Open MCSA](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/) — an exact-rational scalar explorer and solver-free multivariate certificate verifier. The full multivariate optimizer remains in the Python package. No measurement arrays or manuscript are published here.


## C05: independent Lyon experimental benchmark
The new [external study and reproduction instructions](external_c05/README.md) use nine publicly documented paper-paper pulling-force recordings (Colas et al., 2019, DOI 10.1103/PhysRevE.100.032803). The grouped analysis gives 21 nonempty and 6 empty gates across 27, 18 withheld signs across 81, and 219 exact certificate replays plus nine checked saturation ceilings. New modules: `mcsa.row_bound` and `mcsa.budget_ceiling`. The [live application](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/) now includes an independent-benchmark panel with aggregate results and a fixed-objective repair diagnostic. No raw or processed measurement arrays or manuscript have been uploaded. The original v0.1.0 core and its certificate format remain unchanged.


## C06: original NASA data, independent EMPS and measurement-center robustness
[Reproduction and protocol](external_c06/README.md): 24 new primary gates (19 nonempty, five empty), 90 central-budget sign requests (24 withheld), 284 checked certificate replays and 153 measurement-box classifications (72 new, 81 retrospective Lyon). The exact robust-common/possible-union calculus is implemented in `mcsa.measurement_box`. The application exposes dataset, prediction-budget and scenario-radius controls, with aggregate results only. The hypothetical radius is not a calibrated sensor error. C05 remains available at its pinned commit.

## C07 · When sampled measurements hide incompatibility

[Study code and reproduction guide](external_c07/README.md) · [Full-record audit](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/) · [Aggregate CSV](docs/audit_summary.csv)

Five experimental sources, including a new Silverbox one-step audit, provide 2,846,045 eligible audit rows. Holding the trained model and envelope fixed, 20 of 50 feasible grids become incompatible on the full record. At the central budget, 45 of 216 sign statements are newly withheld. We bound the chance of missing a contradiction under random subsets and randomly shifted grids. The bounds coincide for 22 of 36 incompatible comparisons. Expanding calibration separately changes the question and restores feasibility in 24 cases. The original C06 experiment remains available at commit 9fa96d1ca0d27f2c61032c6a68d17240cea09a54.

## C08 temporal acquisition extension
See [C08 grouped engineering audits](external_c08/README.md) and the [aggregate summary](docs/c08_summary.json). The preceding C07 and earlier results remain in the application. C08 reports 15 audit models and 7,958,408 eligible held-out row appearances; overlapping PAMY2 pilot runs are excluded.

## C09 · Model and budget sensitivity

See [C09 protocol implementation and source requirements](external_c09/README.md) and the [interactive model sensitivity + historical Hannover aggregate](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/). Same 15 C08 audit cohorts, affine versus fixed Gaussian TSK widths and objective caps, separately checked calibration. The six locked sensitivity cohorts and all nine remaining exploratory coverage cases are explicitly identified in the aggregate. The Hannover native-record extension is retrospective, not another independent measurement cohort. The code, verification scripts and aggregate JSON are public; original native records and private evidence are not duplicated here.

## C10: stronger targeted audit
The frozen C09 results stay intact. C10 evaluates seven envelope positions on all 15 previously audited engineering cohorts, 24 rule-count/ridge variants on six designated cohorts and four retrospective joint-conflict cases from two real apparatus sources. The 261 new compatibility decisions are exactly verified, independently replayed, and 45 previously verified endpoint decisions are reused rather than recomputed. All individual rows in each of four conflict cases are feasible independently; exact joint certificates remain empty. ARTS has cardinality-minimal two-row conflict support at three budgets, F16 has a six-row support (not asserted minimal). Neither larger budgets nor changing rule count proves causal/physical validity. See [C10 reproducibility instructions](external_c10/README.md), [public aggregates](docs/c10_summary.json), and the [application](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/). This is a secondary sensitivity analysis of existing records, not new independent acquisition.

## Fixed-basis feature-effect audits (version 0.6.0)
The original package now supports finite contrast extrema through
`mcsa.audit_effect(model, epsilon, eta, phi0, phi1, h, tau=...)` and solver-free
`mcsa.verify_effect`. The returned effect is a contrast of the represented
fixed-feature endpoint arrays, not a certified causal effect or analytic
derivative. The exact rational check encloses contrast-vector rounding. The
old coordinate-sign and threshold certificate schema remains supported.
Use `mcsa.core_sampling` for exact known-core coverage, stratified draws,
contiguous windows, shifted phases and fractional-packing repair bounds.
`mcsa.decision.decision` is a conservative reporting policy, not operational
equipment control.

### Independent engineering benchmark
45 fixed-model/split cases (five maps; battery, hydraulic, PV), with all
eligible audit records used in each gate. The accompanying web app is
[Engineering feature effects](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/engineering.html).

From a clean source checkout, Python 3.12 tested:
```sh
python -m pip install '.[benchmark]'
python benchmark/download.py native
python benchmark/prepare.py native work/task
python benchmark/solar.py native work/task/solar.csv
python benchmark/run.py work/task work/audits --fold-list 0 1 4
python benchmark/run.py work/task work/audits --verify
python benchmark/compare.py work/audits work/compare
python benchmark/summarize.py work work/summary.json
python benchmark/scaling.py work/audits work/scaling.csv
python benchmark/synthetic_cores.py work/gold_cores.json
```
See `benchmark/PROTOCOL.md`, source hashes in `benchmark/source_manifest.csv`,
and aggregate outcome JSON in `docs/engineering_summary.json`. Native data
remain with their providers; the download script validates exact hashes.
Benchmark aggregate release does not include private manuscript, raw data,
private fitted arrays or per-case private exact certificates. The research
archive contains certificates for local replay. The source package can be
built as a wheel and installed locally; PyPI publication is not claimed.
