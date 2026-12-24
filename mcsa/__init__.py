"""Measurement-Conditioned Sign Auditing (MCSA).
Certified intervals for represented finite arrays, not physical uncertainty.
NumPy/SciPy propose candidates; Fraction-based checks verify certificates.
"""
from .core import Model, compatibility_margin, check_feasibility, audit_sign, verify_certificate
__all__ = ["Model", "compatibility_margin", "check_feasibility", "audit_sign", "verify_certificate"]
__version__ = "0.1.0"
