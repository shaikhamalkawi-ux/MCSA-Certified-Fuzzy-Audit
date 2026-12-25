# C10: envelope, rule count, penalty and genuine joint-only conflict
C10 uses the exact frozen C09 cohorts; it does not reproduce all earlier experiments or acquire additional independent measurements. Run from the repository root with the authorized source files and C09 proof JSON directory. C09 and C08 source instructions are in external_c09 and external_c08 README files. The C10 private research bundle holds source indexes, input hashes, complete per-case certificates and replay logs. Only original CC0 code and aggregate statistics are public. Do not upload underlying restricted records or private fit arrays.

The baseline curve interpolates/extrapolates between the two train-only residual envelopes at seven locked levels, with both sparse-grid and native-scope gates, central epsilon=.05 and eta=.01. Forty-five existing endpoints are reused after array hashes and fitted-model fingerprint match. All other outcomes have independently checked new proofs. The 24 fitted variants across the six representative cohorts change rule count (2 or 5) or ridge penalty (.0001 or .01) one factor at a time. Each variant has its own train-only calibration and an additional common-baseline-tau full gate. Other widths and eta are covered in C09. These results are empirical sensitivity, not metrological calibration. The six cases were already known to be incompatible at baseline; they are not a prevalence sample.

The individual-row coverage experiment uses four C09 subset-EMPTY gates selected retrospectively. A C0-feasible direction can cover a missed row if its projection reaches the needed opposite residual magnitude, and a rational scaling toward zero gives a row-specific witness. Exact training/objective and exact row-projection checks follow. A compatible classification for every individual row and a verified empty joint set prove a joint-only conflict. Compress the sparse dual onto its implicated row bundles without optimization; verify exact bounds on the reduced model. A strict two-row conflict is minimal because every individual row was shown compatible. No physical causality or diagnostic claim.

## Reproduce new results
Set paths below to authorized sources and previous private evidence (see C09 handoff). Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, h5py 3.16.0 used. From repository root:
```sh
python external_c10/sensitivity_c10.py --root /path/raw --arts-registry /path/ARTS_registry.csv --parents /path/PAMY2_Parent_Registry.csv --segments /path/PAMY2_Segment_Registry.csv --base /path/C09_model_results --out /path/C10_results/sensitivity --workers 3
# same command with --pamy for both PAMY2 cohorts, then --verify for optimizer-free replay (both small and PAMY commands).
python external_c10/joint_conflict.py --root /path/raw --arts-registry /path/ARTS_registry.csv --base /path/C09_model_results --out /path/C10_results/joint
# repeat with --verify for solver-free replay
python external_c10/compress_joint.py --root /path/raw --arts-registry /path/ARTS_registry.csv --base /path/C09_model_results --joint /path/C10_results/joint --out /path/C10_results/compressed
# repeat with --verify
python external_c10/test_joint_coverage.py
python external_c10/public_summary_c10.py --results /path/C10_results --base /path/C09_model_results --out /path/aggregate
node docs/test_sensitivity_c10.mjs
```
Original raw and historical model arrays are not included in this public repository. Public JSON contains counts, compatibility states, standardized envelope values and aggregate NRMSEs, not directions, row indices or private certificates.
