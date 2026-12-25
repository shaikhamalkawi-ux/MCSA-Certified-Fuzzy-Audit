# C09 — Model sensitivity and historical Hannover audit

C09 adds paired model compatibility experiments to C08, not fresh independent measurements. Same source rows, train/audit grouping, 128 training rows/group and audit grid per stratum, lambda=.001. Affine ridge and Gaussian TSK widths .5, 1, 2; every model gets its own nested train-only empirical envelope. Six locked width/eta cohorts first, then exhaustive nine-case exploratory coverage (all remaining cases, unchanged settings). The original TSK objective degradation is varied at epsilon=.05 (eta=.001, .01, .10). For every model, epsilon=.01, .05, .10 and eta=.01; sparse/full/wider envelope gates. A model basis change is not evidence of sign invariance across parameterizations. Not physical measurement calibration.

Every result is checked by exact stored-array scalar/ellipsoid/dual certificate or feasible witness. Interval masks use directed outward rounding and exact dyadic fallback; test_interval_masks.py compares to the original exact masks. Zero/witness validity requires all relevant rows, not merely a sparse subset. test_budget_contraction.py checks the analytic inequality using exact rational test problems (not experimental evidence). The independent no-optimization replay re-creates fitted designs and checks archived fingerprints, certificates, and full-scope witnesses.

Source layout and manifests: see external_c08/README.md, external_c07/README.md, external_c07/extension/README.md. C08 model baseline evidence JSONs (not raw) and C09 per-case certificates are maintained in the private research evidence archive; public JSON contains aggregates only. For the source acquisition/archive verification and model preparation, obtain data from originating repositories under their terms, or from the author-authorized archived research package. No raw rows, private certificates, frozen state arrays, unpublished manuscript, or credentials are hosted here.

Example commands (from repo root, dependencies of C07/C08 installed):

    python external_c09/model_sensitivity.py --root /path/raw --arts-registry /path/ARTS_registry.csv --parents /path/PAMY2_Parent_Registry.csv --segments /path/PAMY2_Segment_Registry.csv --base /path/C08_evidence --out /path/C09_model --all-models --interval
    python external_c09/model_sensitivity.py --root /path/raw --arts-registry /path/ARTS_registry.csv --parents /path/PAMY2_Parent_Registry.csv --segments /path/PAMY2_Segment_Registry.csv --base /path/C08_evidence --out /path/C09_model --pamy --interval
    # Add --verify with matching flags to replay existing outputs without optimization.
    python external_c09/test_budget_contraction.py
    python external_c09/test_interval_masks.py
    python external_c09/hannover_retro.py --r5 /path/historical_R5 --r7 /path/historical_R7 --volumes /path/canonical_recovered_volumes --out /path/C09_hannover
    python external_c09/legacy_replay.py --inputs /path/C07_inputs --evidence /path/C07_extension_records
    python external_c09/legacy_replay.py --inputs /path/C07_inputs --evidence /path/C07_extension_records --raw-only
    python external_c09/public_summary.py --base /path/C08_evidence --results /path/C09_model --hannover /path/C09_hannover --out /path/aggregates

Hannover publisher: M. Wangenheim, *Friction hystereses of metallic frictional dampers with surface texture variation*, LUH, 14 Feb 2025, DOI 10.25835/66r5bbkq, CC BY 4.0. The R5 canonical source registry and R7 frozen sample models are historical author-held evidence. C09 reproduces native rows and frozen sample designs exactly before adding the full measurement residual constraints; R5 already evaluated prediction-only native density. No independent new Hannover source or physical calibration claim. The 23 textures rotate through three dependent folds.

Do not treat repeated models, budgets, rotations, or segments as independent samples. Predictions, feasible-set nonemptiness, and nonvacuous sign certificates are distinct; compatibility is conditional on the declared model/budget/envelope. No diagnostic, safety, causality, actual acquisition saving or generalization guarantee.
