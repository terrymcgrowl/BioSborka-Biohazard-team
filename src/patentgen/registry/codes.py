"""Compound-code normalisation: case, spaces, generic prefixes ('Example', 'Cmpd', ...), leading zeros."""
from __future__ import annotations

import re

_GENERIC = (r"examples?|ex|compound|compd|cmpd|cpd|comp|соединение|соед|пример|no|number|№|#")
_PREFIX_RE = re.compile(rf"^(?:{_GENERIC})(?=[\s\-_.:#№0-9])[\s\-_.:#№]*", re.I)


def norm_code(code: str) -> str:
    """'CPD-007', 'cmpd 7', 'Example 7', 'Соединение 7' -> '7'; vendor prefixes are kept ('ISM-007' -> 'ism7')."""
    s = code.strip().lower()
    s = _PREFIX_RE.sub("", s, count=1)
    s = re.sub(r"[\s\-_.:#№]+", "", s)
    return re.sub(r"(?<![0-9])0+(?=[0-9])", "", s)


def is_code_like(ref: str) -> bool:
    """A short identifier with a digit (after removing a generic prefix) - as opposed to a chemical name."""
    rest = _PREFIX_RE.sub("", ref.strip().lower(), count=1)
    return len(rest) <= 12 and " " not in rest.strip() and any(ch.isdigit() for ch in rest) or \
        bool(re.fullmatch(r"intermediate\s+\w{1,3}", ref.strip(), re.I))


def is_digits_only(code: str) -> bool:
    """A bare number ('12'): indistinguishable from ordinary numbers in running text."""
    return re.fullmatch(r"\d+", code.strip()) is not None
