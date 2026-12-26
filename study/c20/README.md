# Offline Audit Card reissuance (v0.9.1)
Changing only the tolerance or independent response radius does not change the represented model, contrast, or loss/feasibility brackets. The Python reissue command accepts a full verified 1.0 or 1.1 bundle and produces a new 1.1 report. A changed fit, feature map, epsilon, eta or endpoint requires a new proof.
```bash
python -m mcsa.audit_card reissue my_audit.json revised.json --tau .75 --xi .15
python -m mcsa.audit_card verify revised.json
```
The exact ridge penalty is the fraction of its represented binary64 value. Query SHA-256 binds the model fingerprint, fixed endpoints and step, epsilon, eta and represented ridge penalty. Proof SHA-256 binds the window; report SHA-256 binds all card fields except itself, including user-entered metadata. The serialization uses Python JSON sorted keys, compact separators, ASCII escapes and no nonfinite values. These hashes are content identifiers, not a signature or proof of metrological accuracy. Reissue independently checks the old certificate and checks the new card; it cannot authenticate a user's statement of units or data ownership. The browser is only a preview. Keep bundles containing restricted input arrays private.
## Reproduce
Run the C19 benchmark according to study/c19/README.md, then:
```bash
python study/c20/replay_cards.py ./mcsa-bench-results ./offline-replay
python -m unittest discover -s tests -v
(cd docs && npm test)
```
The replay prohibits calls to the certificate solver, reissues every query/tolerance/radius combination, verifies every resulting bundle and compares decisions to the previously generated benchmark grid. In the archived release, 4,320 of 4,320 reissued cards verified and matched all four decisions; 240 proof identities were reused and no solver was invoked. See [machine-readable results](offline_reissue_summary.json). The result is an implementation regression test, not extra independent scientific observations. All original scientific models and certificates remain unchanged.
