"""Table-based front end to the frozen MCSA 0.9.1 proof engine.

CSV/XLSX: role,response,<numeric affine features>. No automatic group split or
choice of engineering limits; the user supplies these. All processing is local.
"""
from pathlib import Path
import argparse
import csv
import json
import math
from fractions import Fraction
import numpy as np
from mcsa.audit_card import fit_reference, make_bundle, verify_bundle

MAX_ROWS = 100_000
MAX_BYTES = 10 * 1024 * 1024

def read_table(path):
    path = Path(path)
    if path.stat().st_size > MAX_BYTES:
        raise ValueError("Use a table of at most 10 MB.")
    suffix = path.suffix.lower()
    if suffix == ".csv":
        with path.open(encoding="utf-8-sig", newline="") as f:
            rows = list(csv.reader(f, strict=True))
    elif suffix == ".xlsx":
        from openpyxl import load_workbook
        book = load_workbook(path, read_only=True, data_only=False, keep_links=False)
        try:
            sheet = book.worksheets[0]
            if sheet.max_row and sheet.max_row > MAX_ROWS + 1:
                raise ValueError("Workbook exceeds row limit.")
            if sheet.max_column and sheet.max_column > 256:
                raise ValueError("Workbook exceeds column limit.")
            rows = []
            for cells in sheet.iter_rows():
                if any(c.data_type in ("f", "e") for c in cells):
                    raise ValueError("Formula/error cells are unsupported. Paste values first.")
                rows.append([c.value for c in cells])
        finally:
            book.close()
    else:
        raise ValueError("Select CSV or XLSX.")
    rows = [row for row in rows if any(v is not None and str(v).strip() for v in row)]
    if not 2 <= len(rows) <= MAX_ROWS + 1:
        raise ValueError("Expected a header and 1–100,000 data rows.")
    names = [str(s).strip() if s is not None else "" for s in rows[0]]
    while names and not names[-1]:
        names.pop()
    if (not all(names) or len(names) != len(set(names)) or
        not {"role", "response"} <= set(names) or "intercept" in names):
        raise ValueError("Use unique column names role,response,<features>, without intercept.")
    features = [c for c in names if c not in ("role", "response")]
    if not features:
        raise ValueError("Include at least one numeric feature.")
    X = {"fit": [], "audit": []}; Y = {"fit": [], "audit": []}
    for i, row in enumerate(rows[1:], start=2):
        if len(row) > len(names) and any(x is not None and str(x).strip() for x in row[len(names):]):
            raise ValueError(f"Unexpected data beyond the header at row {i}.")
        if len(row) < len(names):
            raise ValueError(f"Missing value at row {i}.")
        record = dict(zip(names, row))
        role = str(record["role"]).strip()
        if role not in X:
            raise ValueError(f"Row {i}: role must be fit or audit.")
        try:
            vals = [record[x] for x in features]; y = record["response"]
            if any(isinstance(v, bool) or v is None for v in [*vals, y]):
                raise ValueError
            vals, y = [float(v) for v in vals], float(y)
            if not all(math.isfinite(v) for v in [*vals, y]):
                raise ValueError
        except (ValueError, TypeError, OverflowError):
            raise ValueError(f"Row {i}: missing or nonfinite numeric value.") from None
        X[role].append(vals); Y[role].append(y)
    if not X["fit"] or not X["audit"]:
        raise ValueError("Both fit and independent audit roles are required.")
    return features, X, Y

def audit_table(path, *, feature, anchor, step, lam, epsilon, eta, tau, xi, units, output=None):
    """Fit on fit rows only and audit one affine forward contrast. Anchor is 1-based fit row."""
    names, X, Y = read_table(path)
    if feature not in names:
        raise ValueError(f"Unknown feature. Choose from {', '.join(names)}.")
    if isinstance(anchor, bool) or not isinstance(anchor, int) or not 1 <= anchor <= len(X["fit"]):
        raise ValueError("Anchor must be a 1-based fitting-row number.")
    step, lam = float(step), float(lam)
    if not math.isfinite(step) or step <= 0 or not math.isfinite(lam) or lam <= 0:
        raise ValueError("Step and ridge penalty must be finite and positive.")
    # User-facing budgets are explicitly supplied, not automatically tuned.
    budgets = [Fraction(str(v)) for v in (epsilon, eta, tau, xi)]
    if any(v < 0 for v in budgets):
        raise ValueError("All budgets and radii must be nonnegative.")
    F = np.asarray(X["fit"], dtype=float); A = np.asarray(X["audit"], dtype=float)
    P = np.column_stack((np.ones(len(F)), F)); Q = np.column_stack((np.ones(len(A)), A))
    model = fit_reference(P, Q, Y["fit"], Y["audit"], lam)
    p0 = P[anchor-1].copy(); p1 = p0.copy(); j = names.index(feature)+1
    p1[j] += step
    if not np.isfinite(p1).all() or p1[j] <= p0[j]:
        raise ValueError("The step is not representable as a positive change.")
    # This simple front end declines obvious extrapolation; this does not prove joint support.
    if np.any(p1 < P.min(axis=0)) or np.any(p1 > P.max(axis=0)):
        raise ValueError("Endpoint is outside the fitting coordinate ranges. Choose a supported contrast.")
    bundle = make_bundle(model, budgets[0], budgets[1], p0, p1, step, budgets[2], budgets[3],
                         feature_names=["intercept", *names], label=feature, units=units)
    if not verify_bundle(bundle):
        raise RuntimeError("Certificate replay failed; do not report a direction.")
    if output is not None:
        out = Path(output)
        if out.resolve() == Path(path).resolve() or out.exists():
            raise ValueError("Choose a new separate proof filename; existing files are not overwritten.")
        out.write_text(json.dumps(bundle, indent=2, allow_nan=False)+"\n")
    c = bundle["card"]
    print(f"Verified stored proof. Fit rows: {c['fit_rows']}; complete audit rows: {c['audit_rows']}.")
    print(f"Feature: {feature}; anchor fit row: {anchor}; step: {step:g}.")
    print(f"Nominal compatibility: {c['decisions']['gate']}; direction: {c['decisions']['sign']}.")
    print(f"All-response compatibility: {c['decisions']['robust_gate']}; direction: {c['decisions']['robust_sign']}.")
    for side, label in (("1", "Positive"), ("-1", "Negative")):
        q = c["bounds"]["loss"][side]
        print(label + " loss threshold: " + (f"{float(Fraction(q['lower'])):.9g} (certified lower)" if q["kind"] == "finite" else q["kind"]))
    print("Interpretation only for the represented fixed-feature class. Not a causal, metrological or safety clearance.")
    return bundle

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("table")
    p.add_argument("--feature", required=True)
    p.add_argument("--anchor", type=int, required=True, help="1-based fitting-row number")
    p.add_argument("--step", required=True); p.add_argument("--ridge", required=True)
    for key in ("epsilon", "eta", "tau", "xi", "units", "output"):
        p.add_argument("--"+key, required=True)
    a = p.parse_args()
    audit_table(a.table, feature=a.feature, anchor=a.anchor, step=a.step, lam=a.ridge,
                epsilon=a.epsilon, eta=a.eta, tau=a.tau, xi=a.xi, units=a.units, output=a.output)

if __name__ == "__main__":
    main()
