# Targeted paired window sensitivity (0.8.1)

A focused, balanced post hoc extension of the frozen primary benchmark. The protocol fixes all five families and split 4 of battery, solar and hydraulic data. It compares the three supported middle-anchor 0.25 SD contrasts per map, using the original maximum calibration tolerance. The eight alternatives are one-factor-at-a-time, not a factorial robustness claim. The original benchmark results are left untouched. Only lambda changes require reference coefficient refits; eta and epsilon change the admissible class and ±0.05 SD offsets shift all audit responses together without recalibrating. Exact checking is conditional on represented arrays; this is not instrument calibration or proof of invariance to drift.

From the repository root on Linux:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    export PYTHONPATH=.:study:benchmark
    python study/c16/sensitivity.py /path/to/primary_results /path/to/new_sensitivity 6
    python study/c16/check_sensitivity.py /path/to/primary_results /path/to/new_sensitivity 6
    python study/c16/figures.py /path/to/primary_results /path/to/independent_results /path/to/vector_figures

The latter command regenerates the new workflow, width, sampling and combined measurement-path figures; hydraulic and operating-map figures retain the earlier generator. No private native observations, training matrices or manuscript are included in the public repository. Aggregate results are in docs/budget_sensitivity.json. The independent checker is parameterized while preserving the original defaults and checks the alternative ridge estimates against augmented least squares.
