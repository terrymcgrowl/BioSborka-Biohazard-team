"""Concentration units -> nM (used by registry ordering and by binning, A4)."""
from __future__ import annotations

from typing import Optional

_TO_NM = {"fM": 1e-6, "pM": 1e-3, "nM": 1.0, "uM": 1e3, "mM": 1e6, "M": 1e9}


def to_nM(value: Optional[float], unit: Optional[str]) -> Optional[float]:
    """Value in nM, or None when the value or the unit is missing/unknown (never assumes a unit)."""
    if value is None or unit not in _TO_NM:
        return None
    return value * _TO_NM[unit]
