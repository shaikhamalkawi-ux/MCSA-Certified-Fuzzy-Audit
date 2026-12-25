# C07 extension: threshold brackets, repeated sampling, extra input and robot
See PLAN.md and ../README.md. Frozen C07 primary protocol remains unchanged. This extension uses the same input layout as the parent README. Additional official archives for robot DOI 10.26204/DATA/5 (archive terms MIT and CC BY-SA 4.0 as specified by the publisher):
- https://fdm-fallback.uni-kl.de/TUK/FB/MV/WSKL/0001/Robot_Identification_Benchmark_Without_Raw_Data.rar — SHA-256 909523da90cc341257059faa6dd1fa18ffc64245df3191ea0014da0fb3c19bca (12,717,003 bytes).
- https://fdm-fallback.uni-kl.de/TUK/FB/MV/WSKL/0001/Robot_Identification_Benchmark_With_Raw_Data.rar — SHA-256 9011509cf901dcb50a8de1e4a5a0fcf6cb8bed2f64945ba0fbbfb8e0b54886fe (227,384,738 bytes).
- NASA UCI official six-column file: https://archive.ics.uci.edu/static/public/291/airfoil+self-noise.zip (extract airfoil_self_noise.dat), SHA-256 74c75fd71783f1e6b71f8a622b993dc592897a97cd689c5090a07147a1b097b3. The matched specification check additionally requires the original four-input workbook from the project; it is not redistributed publicly.

Place the prepared inverse_identification_without_raw_data.mat under inputs/robot/ and raw recordings under inputs/robot/raw/raw_data/. Use an archive extractor supporting RAR (e.g. unrar or supplied extract_rar.py with Linux libarchive.so.13; inspect directory layout). Verify the SHA-256 above before extracting. No external data are redistributed here. Each raw file has a saved manifest hash, timestamp interval, native/eligible row counts and boundary-drop count from the analysis.

From repo root, install . and external_c07/requirements.txt, then:
```sh
export PYTHONPATH=.:external_c07:external_c07/extension
python external_c07/extension/run_extension.py inputs extension_results
python external_c07/extension/robot_raw.py inputs extension_results
python external_c07/extension/exchange.py --mode exchange --inputs inputs --out exchange_results --workers 2
python external_c07/extension/exchange.py --mode direct --inputs inputs --out exchange_results --workers 2
python external_c07/extension/check_exchange.py inputs exchange_results compressed
python external_c07/run.py --inputs inputs --out evidence --workers 2
python external_c07/portfolio.py --inputs inputs --out evidence
python external_c07/verify.py --inputs inputs --out evidence --workers 2
python external_c07/extension/repeat.py inputs evidence repeat_results
python external_c07/extension/make_figures.py inputs docs/c07_summary.json figures
python -m unittest discover -s external_c07/extension -p 'test_*.py' -v
cd docs && node test_extension.mjs
```
Use the same Python and NumPy environment for exact replay of represented array fingerprints. Full-record checks can take significant time. Direct solve skips n>40,000. The private archive includes exact witness/dual ingredients and original frozen model arrays; run against those arrays to reproduce the private certificates. Refits can differ by a few floating-point bits. The public app displays only aggregates, no measurements or witness vectors. From the artifact root, report.py . src repo/docs generates the corresponding TeX table fragments and aggregate JSON from evidence, extension_results, exchange_results, compressed, repeat_results and repo/docs/c07_summary.json. The manuscript itself remains in Drive.

Reported timing is empirical, includes portions of verification and depends on available CPUs and concurrent load; peak RSS includes input transport/interpreter. No method claims physical causality, confidence coverage, or equipment safety.
