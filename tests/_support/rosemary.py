"""The newest OpenFF Rosemary candidate installed, for tests that build on it.

OpenFF publishes Rosemary candidates as ``openff_no_water-3.0.0-alpha*``; the
tests take the newest one installed instead of naming a file, so a new
candidate needs no test changes.
"""

from __future__ import annotations

import re

from polyzymd.config.schema import is_rosemary

#: The oldest candidate, which PolyzyMD keeps accepting.
ROSEMARY_ALPHA0 = "openff_no_water-3.0.0-alpha0.offxml"


def _order(name: str) -> tuple:
    """Sort key of a candidate: final (2) > rc (1) > alpha (0), then number and letter suffix."""
    if re.search(r"-3\.0\.0\.offxml$", name):
        return (2, 0, "")
    rc_match = re.search(r"-rc(\d+)([a-z]*)\.offxml$", name)
    if rc_match:
        return (1, int(rc_match.group(1)), rc_match.group(2))
    alpha_match = re.search(r"-alpha(\d+)([a-z]*)\.offxml$", name)
    if alpha_match:
        return (0, int(alpha_match.group(1)), alpha_match.group(2))
    return (-1, 0, "")


def newest_rosemary() -> str:
    """File name of the newest installed constrained Rosemary force field."""
    from openff.toolkit.typing.engines.smirnoff.forcefield import get_available_force_fields

    candidates = [
        name
        for name in get_available_force_fields()
        if is_rosemary([name]) and "unconstrained" not in name
    ]
    if not candidates:
        raise RuntimeError("no OpenFF Rosemary candidate is installed")
    return max(candidates, key=_order)
