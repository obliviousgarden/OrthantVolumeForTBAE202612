# Purpose: Assess reported accuracy and subset cancellation exposure.
# Paper: Main Sec. 10; Supplementary Secs. S4, S9.
"""Cancellation and convergence diagnostics, not error certificates."""
from __future__ import annotations
import math
from .hybrid import hybrid_value,HybridOptions
from .engines.utils import valid_orthant_volume

# Paper note: Subset cancellation exposure; Supplementary Eq. (S32).
def cancellation_indicator(beta, observed_volume, opts:HybridOptions):
    """Estimate ideal signed-subset chi using identity sum|T_I|=U(|beta|).

    The numerator is evaluated through *another Hybrid solve*, not by
    enumerating raw FA subset terms. If the denominator suffers cancellation,
    the estimate can be unreliable. It is NOT the condition number of the
    stabilized implementation and does not certify forward error.
    """
    if not (math.isfinite(observed_volume) and observed_volume!=0):
        return {'chi_ideal_est':math.inf,'log10_chi_ideal_est':math.inf,
                'chi_valid':False,'chi_note':'nonfinite or zero denominator'}
    numerator=hybrid_value([abs(v) for v in beta],opts)
    chi=abs(numerator/observed_volume)
    usable=math.isfinite(chi) and valid_orthant_volume(numerator,len(beta))
    return {
        'chi_ideal_est':max(1.0,chi) if usable else math.nan,
        'log10_chi_ideal_est':max(0.0,math.log10(chi)) if usable and chi>0 else math.nan,
        'chi_valid':usable,
        'chi_note':'Ideal subset absolute-sum ratio, computed numerically; not a certified forward-error bound',
    }


# Paper note: Classify solver numerical results against independent reference; main Sec. 11.
def accuracy_assessment(value, reference, tolerance, internal_ok:bool):
    """Reference comparison status; no independent source -> unverified."""
    if not math.isfinite(value) or value <= 0:
        return {'status':'invalid','relative_error':None}
    if not internal_ok:
        return {'status':'nonconverged','relative_error':None}
    if reference is None:
        return {'status':'unverified','relative_error':None}
    error=abs(value-reference)/abs(reference) if reference!=0 else math.inf
    return {'status':'reference_pass' if error<=tolerance else 'reference_fail',
            'relative_error':error}
