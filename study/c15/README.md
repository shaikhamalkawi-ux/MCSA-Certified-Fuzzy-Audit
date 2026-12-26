# Independent installations and measurement validation
C15 extends the frozen C14 results. No original results were rerun. Use the versions in ../environment.txt plus xlrd 2.0.1 to parse the NIST XLS event log.

    python -m pip install -r study/environment.txt xlrd==2.0.1
    bash study/c15/reproduce.sh ../c15-new ../native rebuild
    # Verify the archived results from privately retained source files:
    bash study/c15/reproduce.sh ../c15-results ../native replay

Keep assertions enabled. These scripts are written for Linux source checkouts with process forking. The primary calibration is the fitting-model affine error envelope; separate measured discrepancies are calculated on calibration rows only. The 95% expanded metrology uncertainties are scenario parameters. The source operations log is used for a clearly marked post hoc sensitivity; full records remain in the main analysis. See PROTOCOL.md, source_manifest.csv, and [the independent viewer](https://shaikhamalkawi-ux.github.io/MCSA-Certified-Fuzzy-Audit/validation.html). Files downloaded from providers retain provider rights. Do not redistribute original measurement files as original project software. The public aggregate includes window bounds, support status and verified conditional decisions, not source measurements, training matrices or private manuscripts.
