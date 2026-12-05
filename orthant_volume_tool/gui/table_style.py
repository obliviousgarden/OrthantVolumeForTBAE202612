# Purpose: Present status, method names, and runtime comparisons in the GUI.
# Paper: Main Sec. 11; Fig. 13.
"""GUI presentation rules separated from solver and Qt dependencies.

The palette of a method row indicates verified relative speed, while the
Status cell always indicates validation or availability, never speed.
"""
from __future__ import annotations



COLUMN_WIDTHS = (118, 170, 146, 90, 94, 128, 128, 72)


STATUS_PALETTE = {
    'reference_pass': ('#16864C', 'Reference-checked result meets target.'),
    'reference_agreed': ('#16864C', 'REF. PASS: de Hoog and Talbot agree with each other and with their lower-precision repeats within the cross-check threshold. This is not a rigorous error bound.'),
    'reference_disagreed': ('#C03636', 'REF. FAIL: the numerical inversion cross-check did not satisfy the threshold or physical validity checks; do not use this as an eligible target reference.'),
    'reference_fail': ('#C03636', 'Reference-checked result misses target.'),
    'unverified': ('#AA721D', 'No eligible reference; relative error not verified.'),
    'unavailable': ('#AA721D', 'This algorithm is unavailable for these inputs or budgets; not a failed result.'),
    'invalid': ('#C03636', 'Result failed the numerical or physical validity check.'),
    'nonconverged': ('#C03636', 'Required internal convergence was not achieved.'),
    'error': ('#C03636', 'Calculation raised an error; see the diagnostics report.'),
    'not_run': ('#77818F', 'This method was not executed.'),
}

# Paper note: Color REF/PASS/FAIL and compared solver speeds; main Sec. 11.
def status_appearance(status: str) -> tuple[str, str]:
    return STATUS_PALETTE.get(status, ('#AA721D', 'Unrecognized status; inspect diagnostic report.'))

def method_short_name(name: str) -> str:
    if name == 'Aono Fourier-Fresnel':
        return 'Aono'
    if name == 'Hybrid float64':
        return 'Hybrid float64'
    if name.startswith('Hybrid grouped '):
        return name.replace('Hybrid grouped ', 'Grouped ')
    if name.startswith('Raw-subset mpmath '):
        return name.replace('Raw-subset mpmath ', 'Raw MP ')
    return name


def presentation_status(method: str, solver_status: str, *, independent_reference_eligible: bool) -> str:
    """Show the actual solver status; REF is reserved for reference METHOD names.

    In particular, a grouped Hybrid PASS is not renamed REF. The independent
    reference inversion algorithms are explicitly listed as REF de Hoog and
    REF Talbot, and their agreement is a separate status.
    """
    return solver_status
