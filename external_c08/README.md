# C08 temporal sampling and independent engineering audits
Research companion extension; no raw experimental data or manuscript is included. Source families are related experimental data per apparatus, not independent draws from populations.
   
## Reproduction
Run from repository root, Python 3.12 with NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3. See existing external_c07 requirements for remaining dependencies. The C07 certified optimization and verifier are reused. The runtime patch defers h5py import until the DaRUS reader is called; it does not alter arithmetic or source decoding.
   
Stage A accepts the extracted publisher archives and their original layouts:
- FSM: https://github.com/merijnfloren/fsm-benchmark-data at 9389f33c0ee83d549c8c3a82fcb330ca706ab9e0. Individual NPYs, official six/three realizations (combined NPZ not duplicated). Cite Floren et al., ISMA-USD 2024, pp. 2042–2052. CC BY 4.0.
- NanoDrone: https://github.com/idsia-robotics/nanodrone-sysid-benchmark at 2d921b57d166fe2debe08a5d39bd07297c5abc39. Source CSV and associated Git LFS pointer text; source SHA and file size checked. DOI 10.1016/j.conengprac.2026.106871.
- F16 GVT: DOI 10.4121/12954911.v1, publisher archive MD5 56708cabb01c39f24722d297a48891e8, SHA-256 2278429b1f15f15448e6f101d395a5587d58ac23d32052fd42f8b33a894c0afa. Original MAT data, author splits; no duplicate rounded CSV usage. CC BY-SA 4.0.
   
Set PYTHONPATH to repository root plus external_c07 and external_c07/extension. Run:
    python external_c08/window.py
    python external_c08/stage_a.py --root PATH_TO_EXTRACTED_DATA --out RESULTS/stage_a
   
Stage B uses source-derived archive containers with SHA-registered unchanged source bytes. ARTS: Coble et al., Dataset-Friction-Damper-with-Backlash, 2022, https://github.com/ARTS-Laboratory/Dataset-Friction-Damper-with-Backlash at 0e09aa9d950760277e31c08cd93fd01f39a5af09 (CC BY-SA 4.0). The registry specifies source dataset paths, SHA and container member; source data README documents six channel columns. All 24 Dataset 1 characterization records (four rates × six tension levels); no pooling of distinct Dataset 2–4 protocols. PAMY2: Guist et al., RSS 2024, motion dataset DOI 10.17617/3.OMM0JP. Pilot selection and full selection are deterministic. Native segment NPZ files with ordered source-row indices and original numeric arrays plus parent and segment registries are required (registry column names in the scripts). The verified archival extraction is not redistributed here; those containers are research working files, not independent data sources. Use original publisher data and corresponding native extraction/registration to recreate them. Stage B commands:
    python external_c08/stage_b_arts.py --archive ARTS_036.zip --registry INVENTORY.csv --out RESULTS/stage_b
    python external_c08/stage_b_arts_rates.py --root ARCHIVE_DIRECTORY --registry INVENTORY.csv --out RESULTS/stage_b_rates
    python external_c08/stage_b_pamy.py --root PAMY_SEGMENT_ARCHIVE_DIRECTORY --parents PARENT_REGISTRY.csv --segments SEGMENT_REGISTRY.csv --out RESULTS/stage_b_pamy_full --full
    python external_c08/public_summary.py --results RESULTS --out docs/c08_summary.json
    cd docs && node test_temporal.mjs
Raw data rights remain with their originators; where access terms or prepared extraction registries are not supplied, results can be examined and the mathematical code reused, but a raw-to-summary reproduction needs those inputs. No scientific manuscript or private certificate rows published.
   
## Scope
Use conditional one-step scalar models, not official free-running identification leaderboard tasks. Group by source realization, flight, recording, or parent; exclude overlapping PAMY2 pilot from final aggregation. A mandatory-row detection bound describes a randomized index design conditional on a fixed finite record; not a future population guarantee. The exact checker certifies the represented model and measurements, not metrological accuracy or causal signs. See aggregate results and app. C08 is a validated cohort development release; manuscript finalization and additional retrospective archival work remain separate.
