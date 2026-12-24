# MCSA C05 — independent Lyon friction benchmark
Original scripts only, no measurement arrays or manuscript. Source: J. Colas et al., Phys. Rev. E 100, 032803 (2019), doi:10.1103/PhysRevE.100.032803; data github.com/npusteln/stickslip (pinned commit 84acb9815970600307a3edb4758b1594fb7f2e1c). The repository describes the CeCILL-B toolbox license; the original raw data are fetched from the authors, not redistributed here.
From repository root (Python 3.10+, numpy, scipy, pandas, scikit-learn):
```sh
python external_c05/fetch_external.py --inputs private_input
python external_c05/run_external.py --inputs private_input --out private_output --workers 4
python external_c05/ceiling_replay.py --out private_output
python -m unittest discover -s tests -v
```
Install original MCSA package first with `pip install -e .`. The primary protocol is locked before measurement inspection and distinguishes training, audit and test recordings. The separate saturation diagnostic is explicitly retrospective. The source MAT files, derived arrays and exact certificates are private unless their terms allow redistribution. The public application shows aggregate results only.
