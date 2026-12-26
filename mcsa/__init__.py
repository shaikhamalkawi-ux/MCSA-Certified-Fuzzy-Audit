"""Measurement-Conditioned Sign Auditing (MCSA).
Certified intervals for represented finite arrays, not physical uncertainty.
NumPy/SciPy propose candidates; Fraction-based checks verify certificates.
"""
from .core import Model, compatibility_margin, check_feasibility, audit_sign, verify_certificate
__all__ = ["Model", "compatibility_margin", "check_feasibility", "audit_sign", "verify_certificate"]
__version__ = "0.9.0"
from .effects import audit_effect, verify_effect, contrast_vector
__all__ += ["audit_effect","verify_effect","contrast_vector"]
from .windows import reliability_window, verify_window
__all__ += ["reliability_window","verify_window"]
from .windows import inner_window
__all__.append("inner_window")
