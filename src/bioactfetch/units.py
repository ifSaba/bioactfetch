"""Unit conversion to nM, conversion to pX, and handling of censored values.

Author: Saba Iftkhar. Created 2026-12-11.

pX is -log10(molar concentration), so pX = 9 - log10(value in nM).

A censored concentration flips direction when it becomes a pX: "IC50 > 10000 nM"
means "pIC50 < 5". `px_relation` holds the relation that applies to the pX.
"""

from __future__ import annotations

import math

# Endpoints that are concentrations and can be expressed as pX.
CONCENTRATION_TYPES = {"IC50", "EC50", "KI", "KD", "AC50", "GI50", "XC50", "POTENCY", "ED50"}

# Canonical spelling used in output tables.
CANONICAL_TYPE = {
    "IC50": "IC50", "EC50": "EC50", "KI": "Ki", "KD": "Kd", "AC50": "AC50",
    "GI50": "GI50", "XC50": "XC50", "POTENCY": "Potency", "ED50": "ED50",
}

_TO_NM = {
    "fm": 1e-6, "pm": 1e-3, "nm": 1.0, "um": 1e3, "µm": 1e3, "μm": 1e3,
    "mm": 1e6, "m": 1e9, "nmol/l": 1.0, "umol/l": 1e3, "µmol/l": 1e3,
    "mmol/l": 1e6, "mol/l": 1e9,
}

# Mass concentrations need a molecular weight. Factor gives nM when divided by MW.
# 1 ug/mL = 1e-3 g/L, so nM = 1e-3 / MW * 1e9 = 1e6 / MW.
_MASS_TO_NM_TIMES_MW = {
    "ug/ml": 1e6, "ug.ml-1": 1e6, "µg/ml": 1e6, "μg/ml": 1e6, "mg/l": 1e6,
    "ng/ml": 1e3, "ng.ml-1": 1e3, "ug/l": 1e3,
}

# ChEMBL standard_relation values and how they are read.
# '~' is read as '=', with a note, because ChEMBL uses it for approximate values.
_RELATION = {
    "=": "=", "~": "=", ">": ">", ">=": ">", ">>": ">", "<": "<", "<=": "<", "<<": "<",
}
_FLIP = {"=": "=", ">": "<", "<": ">"}


def endpoint_of(activity_type: str | None) -> tuple[str | None, bool]:
    """Return (canonical endpoint, already_log) for an activity type.

    'IC50' -> ('IC50', False); 'pIC50' -> ('IC50', True); 'Inhibition' -> (None, False).
    """
    if not activity_type:
        return None, False
    t = activity_type.strip().replace(" ", "")
    up = t.upper()
    if up in CONCENTRATION_TYPES:
        return CANONICAL_TYPE[up], False
    if up.startswith("P") and up[1:] in CONCENTRATION_TYPES:
        return CANONICAL_TYPE[up[1:]], True
    if up.startswith("LOG") and up[3:] in CONCENTRATION_TYPES:
        return None, False  # sign conventions for log values vary between depositors
    return None, False


def normalise_relation(rel: str | None) -> str | None:
    if rel is None or (isinstance(rel, float) and math.isnan(rel)):
        return "="
    return _RELATION.get(str(rel).strip())


def to_nm(value: float, units: str | None, mw: float | None = None) -> float | None:
    """Convert a concentration to nM. Returns None when it cannot be done."""
    if value is None or units is None:
        return None
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    if math.isnan(v) or v <= 0:
        return None
    u = str(units).strip().lower().replace(" ", "")
    if u in _TO_NM:
        return v * _TO_NM[u]
    if u in _MASS_TO_NM_TIMES_MW and mw:
        return v * _MASS_TO_NM_TIMES_MW[u] / mw
    return None


def px_from_nm(value_nm: float | None) -> float | None:
    if value_nm is None or value_nm <= 0:
        return None
    return 9.0 - math.log10(value_nm)


def convert(activity_type, relation, value, units, mw=None) -> dict:
    """Convert one raw measurement.

    Returns a dict with endpoint, relation, value_nm, px, px_relation and note.
    px is None when the record is not a convertible concentration.
    """
    out = {"endpoint": None, "relation": None, "value_nm": None, "px": None,
           "px_relation": None, "note": ""}
    endpoint, is_log = endpoint_of(activity_type)
    out["endpoint"] = endpoint
    rel = normalise_relation(relation)
    out["relation"] = rel
    if endpoint is None:
        out["note"] = "not_a_concentration_endpoint"
        return out
    if rel is None:
        out["note"] = f"unknown_relation:{relation}"
        return out
    if relation is not None and str(relation).strip() == "~":
        out["note"] = "approximate_read_as_equal"

    if is_log:
        try:
            px = float(value)
        except (TypeError, ValueError):
            out["note"] = "missing_value"
            return out
        if math.isnan(px):
            out["note"] = "missing_value"
            return out
        out["px"] = px
        out["px_relation"] = rel  # already on the log scale, direction unchanged
        out["value_nm"] = 10 ** (9.0 - px)
        out["relation"] = _FLIP[rel]
        return out

    nm = to_nm(value, units, mw)
    if nm is None:
        out["note"] = f"unconvertible_units:{units}"
        return out
    out["value_nm"] = nm
    out["px"] = px_from_nm(nm)
    out["px_relation"] = _FLIP[rel]
    return out
