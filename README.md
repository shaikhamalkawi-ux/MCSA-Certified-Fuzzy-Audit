# Measurement-Conditioned Sign Auditing of Feature Directions in Engineering Regression Models

## MCSA-Bench and Audit Card · v0.9.1

[Interactive benchmark](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/benchmark.html) · [Colab](https://colab.research.google.com/github/shaikhamalkawi-ux/MCSA-Certified-Fuzzy-Audit/blob/main/study/c19/MCSA_Bench.ipynb) · [Quick start and reproduction](study/c19/README.md) · [Protocol](study/c19/PROTOCOL.md)

A reusable finite controlled benchmark: 120 synthetic reference problems, 240 verified query windows, 720 threshold entries, 1,440 nominal decisions and 4,320 radius-specific choices. Independent exact vertex enumeration and rational polygon clipping agree with every conclusive claim. Of 580 nominal strict calls, 244 include the latent model and agree with its true sign; 156 of 336 calls outside inclusion disagree. These are conditional model claims, not causal or physical truth. Portability replay produces 95/105 supported engineering report cards; all 95 match prior nominal decisions, with ten WHUT fits explicitly unsupported for operating queries.

The fixed-feature CSV adapter and solver-free Python verification can be used locally:

```bash
python -m pip install .
python -m mcsa.audit_card audit study/c19/example.csv my_audit.json --lambda .01 --epsilon .25 --eta .25 --tau .5 --xi .1 --phi0 '[0,1]' --phi1 '[1,1]' --step 1
python -m mcsa.audit_card verify my_audit.json
python -m mcsa.audit_card reissue my_audit.json revised.json --tau .75 --xi .15
python -m mcsa.audit_card verify revised.json
```

Version 0.9.1 adds solver-free reissuance at a new tolerance/radius, exact represented ridge penalty, query/proof/report SHA-256 identities and backward verification of 1.0 cards. These hashes identify content; they are not authenticated signatures. See [offline replay](study/c20/README.md). The private bundle includes represented arrays and proofs. The browser previews a local bundle; it does not verify its arithmetic. Cite the fixed release using CITATION.cff; no new DOI is claimed until archived. Existing science and core algorithms are unchanged. Public files are code, synthetic inputs/results and aggregate engineering counts.


## Matched split-conformal validation

[Interactive comparison](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/conformal.html) · [Reproduction](study/c18/README.md) · [Aggregate results](docs/conformal.json)

All 105 archived fits are compared at three nominal levels with frozen calibration groups, actual measured-pair coverage, strict predictive calls, full-record compatibility, and MCSA-protected directions. A test-permutation interval-score adaptation adds 6,900 perturbations. No new fitting, raw provider data, or changes to the scientific core. Marginal coverage is not a record-wide hard uncertainty bound, and numerical hypothetical-contrast screens are not causal labels.

## Targeted paired budget and common-bias sensitivity · 0.8.1
All five families on split 4 of the three primary tasks, all 45 supported middle-anchor 0.25 SD queries. Eight single-factor alternatives produce 120 new fit/scenario records (30 coefficient refits and 90 other audits); 15 baseline records are replayed. Independent integer/rational checks cover all 135 records and 405 queries. The broad benchmark is unchanged. Widening epsilon to 0.25 changes five category/sign labels, high ridge changes seven, and two fixed common audit offsets ±0.05 SD change none on this subset. See [paired audit](docs/budget_sensitivity.json), [reproduction](study/c16/README.md), and [viewer](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/validation.html#budget16).

## Independent installation and metrology extension · 0.8.0
[C15 independent validation viewer](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/validation.html) · [Reproduction](study/c15/README.md) · [Provider manifest](study/c15/source_manifest.csv) · [Verified aggregate statistics](study/aggregates/c15_validation.json)

The extension adds a distinct NIST rooftop PV installation (3,170 common hourly records with three power response definitions) and WHUT water-pipeline pressure (337 windows from five pump configurations). Sixty additional fits use the existing MCSA budgets and coverage criteria. All five finite CT-meter operating intervals lose their positive inner width under the measured calibration-group 95th percentile CT/shunt discrepancies. Two PV paths record zeros with positive breaker-panel power in 22 hours; all 22 fall on dates documented by the provider's instrument maintenance log. The separate, matched source-log sensitivity refits 45 cases and changes 27 of 90 full-record gate decisions. No output-based exclusions enter the primary cohort. Published expanded instrument uncertainties are tested as scenarios, not presumed simultaneous hard bounds. The WHUT task predicts measured later pressure and does not reproduce electrical power.

The 45 original benchmark fits and all earlier artifacts below remain frozen. C15 adds data preparation, exact replay, independent numerical reconstruction, calibration comparisons and the dedicated public viewer.

## Reliability windows and corrected engineering benchmark · 0.7.0

[Explore the measured cases](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/engineering.html) · [Protocol](study/PROTOCOL.md) · [Aggregate tables](study/aggregates) · [Sources](benchmark/source_manifest.csv)

Given a fitted map and finite endpoints, compute the smallest compatible measurement tolerance and the first tolerance allowing loss of each strict direction. Use `mcsa.reliability_window`, verify with `mcsa.verify_window`, then call `mcsa.inner_window(record, sign, xi)` for a guaranteed half-open interval under a fixed-scale response change. Absence of an inner interval does not prove an exact zero width. Infinite protection comes from the input-only class. Neither a zero touch nor a small solver residual demonstrates reversal.

**Correction.** The previous photovoltaic task mixed an unusable temperature channel with module temperatures and used a signed meter as its target. Its pooled results are superseded. Site 9068 now uses two inverter outputs and 3,984 hours. A separate 3,565-hour matched study retains the meter as a distinct response. All five maps were refit for PV. The battery and hydraulic fits were frozen. The reference point is nearest the training mean. Three local regimes per fold have explicit endpoint coverage checks.

Of 1,215 operating queries, 35 fail coverage, 1,060 inherit a sign, 52 admit a positive certified finite interval and 68 have no positive inner width. For the 90 separate center queries the corresponding counts are 0, 82, 5 and 3. The [exact follow-up](study/aggregates/refined.json) distinguishes 66 zero operating widths from [two positive ones below binary64 resolution](study/aggregates/tiny.json), and settles the three reference widths at zero. In total 54 operating windows and five reference windows have positive finite width. None contains either calibrated tolerance. For the 69 zeros two admissible effects of opposite signs occur at minimum feasibility. Exact proofs use the frozen representation, and the two extremely small intervals offer no actionable measurement margin.

The wide envelope yields 41 protected, 44 withheld, four reversible and one unresolved initially. Exact post hoc witness transfer resolves the last as reversible. The stored first-pass outputs remain unchanged. These are repeated contrasts on 45 fits. No general adaptive advantage was established.

A separate irradiance sensitivity restored 809 of the 810 hours excluded by the constant-channel filter. Four of 30 full gate decisions changed. The wide-envelope reference labels did not change. See [the retrospective specification](study/PV_SENSITIVITY.md) and [results](study/aggregates/pv_pad2.json).

### Reproduction

Use Python 3.12 and a source checkout for experiments. A wheel installs the core library. The small example is independent of the engineering files.

```sh
python -m pip install -r study/environment.txt
python -m pip install '.[benchmark]'
python -m unittest discover -s tests -v
python study/window_example.py
(cd docs && npm test)
# Generate from seven provider files in a new directory, including alternative solver runs
bash study/reproduce.sh ../new-results rebuild ../native
# Alternatively, verify a working copy of the private study evidence without downloads or fitting
bash study/reproduce.sh ../results-copy replay
```

Use the recorded source versions. Source changes trigger a checksum failure. Do not disable Python assertions. Use an empty output path for a new experiment. Scripts replaying existing records refresh derived summaries and timings. The accepted solver proposals are checked against their own stored arrays. Different hardware and dependency versions can alter numerical candidates. The exact counts condition on the supplied representations.

### Public pressure certificate

For a small real-data replay, use the public UCI hydraulic archive and the [pressure proof](study/pressure_certificate.json). It contains fitted coefficients and proof records only. The checker reconstructs both endpoint features, checks the archived fit against a new ridge solve, then verifies the window and both signs at maximum calibration without calling an optimization routine for the audit.

```sh
export PYTHONPATH="$PWD:$PWD/study:$PWD/benchmark"
python study/prepare_pressure.py ../uci
python study/check_pressure.py ../uci/hydraulic.csv
```

Use Python 3.12 and the pinned environment above. A difference in the exact stored arrays causes verification to stop. The two-row synthetic certificate can also be checked offline. Run the standalone pressure example separately from a full rebuild.

### Extra checks

- [Sensitivity and both calibrated envelopes](study/aggregates/erosion.json). The operating map has 1,180 supported contrasts. At maximum calibration, 531 are protected, 68 are reversible and 581 are withheld. All protected effects inherit their sign from the class with held-out inputs alone.
- [Descriptive comparators](study/aggregates/descriptive.csv). Of 79 center contrasts with at least 95% agreement over 1,000 cluster resamples per fit, 40 correspond to an incompatible record. Partial dependence and the local ALE bin average different sets of inputs.
- [Simulated stress test](study/aggregates/stream_stress.csv). Run `python study/stream_stress.py ../results-copy` with the paths exported above. The seed uses 441 real cycles, plus up to 999,559 generated, nonbinding rows. This measures exact witness replay after extending the record. It excludes a fresh million-row solve.

The study tables and viewer retain the first-pass brackets and display the post hoc classifications separately. The exact optimizers for the two tiny widths are specific to the supplied data version. See `study/check_faces.py`, `study/check_tiny.py` and `study/summarize_refinements.py`. The rebuild mode checks the exact proofs against reconstructed models and fails on incompatible feature rounding. The primary calculator keeps its original conservative inner bounds.

The distribution includes public code, site-level diagnostics, aggregate model results, and synthetic proof examples. The public-data providers retain the source rights. The manuscript and private arrays are excluded. For the browser, serve docs by HTTP. The viewer reads windows.json, engineering_summary.json, pv_diagnostic.json, pv_pad2.json, cascade_summary.json and sampling_exact_summary.json generated in the output directory. To update the viewer after an independent rebuild, copy those six JSON files together after verification.

### Earlier compatible functionality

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


## Practical engineering workspace (presentation extension)

[Open the CSV / Excel workspace](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/practical.html) · [Simple local full-audit adapter](study/c22/README.md) · [Practical notebook](study/c22/Practical_Audit.ipynb). Three archived real-data cases illustrate when to report or withhold a direction. The browser screen imports measured/predicted records locally; full sign certification still uses the unchanged v0.9.1 Python engine. No manuscript, private inputs or new experimental data are released.
