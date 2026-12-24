"""Synthetic one-coefficient example; no measured data."""
from mcsa import Model, check_feasibility, audit_sign, verify_certificate

model = Model(P=[[1], [1]], Q=[[1]], beta=[0.125],
              y=[4.25, -3.75], a=[0.125], lam=1.0)
f = check_feasibility(model, epsilon=0.25, eta=0.01, tau=0.0625)
c = audit_sign(model, epsilon=0.25, eta=0.01, j=0)
d = audit_sign(model, epsilon=0.25, eta=0.01, j=0, tau=0.0625, feasibility=f)
assert verify_certificate(model, f["threshold_certificate"])
assert verify_certificate(model, c["certificate"])
assert verify_certificate(model, d["certificate"])
print("MCM enclosure:", f["margin_lower"], f["margin_upper"])
print("Prediction-only:", c["status"], c["lower"], c["upper"])
print("Measurement-conditioned:", d["status"], d["lower"], d["upper"])
