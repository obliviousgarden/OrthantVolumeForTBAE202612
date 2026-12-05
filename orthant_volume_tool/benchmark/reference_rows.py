# Purpose: Format de Hoog and Talbot references as separate GUI results.
# Paper: Main Sec. 11; Eq. \ref{eq:tool-reference-laplace}.
"""Presentation records for separately evaluated numerical reference inversions.

These are NOT additional solver runs and NOT extra independent mathematical
formulations: de Hoog and Talbot invert the same Laplace transform using
different numerical inversion methods. The high-dps decimal results are kept
verbatim so tiny differences are not hidden by float64 serialization.
"""
from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, localcontext, InvalidOperation
import math

from ..core.reference import ReferenceResult


@dataclass(frozen=True)
class ReferenceDisplayRow:
    method: str
    volume: float | None
    physical_volume: float | None
    full_volume: str
    full_physical_volume: str
    status: str
    digits: int | None


def reference_status_label(status: str) -> str:
    """Human-facing label for the two high-dps numerical reference candidates.

    The internal status codes remain stable for machine-readable exports.
    REF. PASS means cross-check agreement, NOT interval certification.
    """
    return {'reference_agreed': 'REF. PASS',
            'reference_disagreed': 'REF. FAIL'}.get(status, status)


# Paper note: Present separate de Hoog and Talbot reference results; main Sec. 11.
def reference_display_rows(reference: ReferenceResult, scale: float) -> tuple[ReferenceDisplayRow, ...]:
    """Make two REF rows when both inverse-Laplace inversion results exist.

    Do not fabricate a second reference for QMC or low-support quadrature.
    The REF prefix identifies provenance, not error certification.
    """
    entries = reference.reference_methods
    if not entries:
        return ()
    status = 'reference_agreed' if reference.eligible_for_target_check else 'reference_disagreed'
    out = []
    for name, decimal_text in entries:
        try:
            number = Decimal(decimal_text)
            with localcontext() as ctx:
                ctx.prec = max(50, len(decimal_text) + 8)
                physical = number * Decimal(str(scale))
            volume = float(number)
            scaled = float(physical)
            if not (math.isfinite(volume) and math.isfinite(scaled)) or volume <= 0 or scaled <= 0:
                volume = scaled = None
            physical_text = str(physical)
        except (InvalidOperation, ValueError, OverflowError):
            volume = scaled = None
            physical_text = '—'
        out.append(ReferenceDisplayRow(
            method=f'REF {name}', volume=volume, physical_volume=scaled,
            full_volume=decimal_text, full_physical_volume=physical_text,
            status=status if volume is not None else 'reference_disagreed',
            digits=reference.precision_digits))
    return tuple(out)
