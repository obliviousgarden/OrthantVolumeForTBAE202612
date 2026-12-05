# Purpose: Dispatch float64 and high-precision Hybrid implementations.
# Paper: Main Secs. 6-7, 10; Figs. 4-5, 12.
"""Thin adapters to the unchanged numerical routes from app.rar."""
from __future__ import annotations
from dataclasses import dataclass
from .engines.config import NumericalConfig
from .engines.proposed_hybrid import (
    unit_ball_orthant_hybrid, HYBRID_ROUTE_PROTOCOL,
)
from .engines.high_precision_fallback import (
    evaluate_high_precision_volume, HighPrecisionLimit,
)

@dataclass(frozen=True)
class HybridOptions:
    fa_rtol: float = 1e-12
    fa_atol: float = 1e-14
    fa_max_order: int = 16384
    quad_epsabs: float = 1e-12
    quad_epsrel: float = 1e-11

    def config(self) -> NumericalConfig:
        return NumericalConfig(
            fa_rtol=self.fa_rtol, fa_atol=self.fa_atol,
            fa_max_order=self.fa_max_order,
            quad_epsabs=self.quad_epsabs,quad_epsrel=self.quad_epsrel,
        )

# Paper note: Compute reduced float64 Hybrid volume; main Fig. 5.
def hybrid_value(beta, opts: HybridOptions) -> float:
    return float(unit_ball_orthant_hybrid(beta, config=opts.config()))

def hybrid_detailed(beta, opts: HybridOptions):
    return unit_ball_orthant_hybrid(beta, config=opts.config(), return_info=True)

def high_precision_raw_value(beta, target_rel=1e-10, digits=50, max_support=8, max_order=384):
    """Research-only raw-subset mpmath fallback, NOT Fig.12 grouped Hybrid.

    The source limits are intentional: unconstrained raw FA may be expensive.
    """
    return evaluate_high_precision_volume(
        beta, target_rel=target_rel, dps_min=digits, dps_max=digits,
        max_support=max_support, max_order=max_order,
    )


# Paper note: Evaluate equal-magnitude grouped multiprecision Hybrid; main Fig. 12.
def grouped_high_precision_value(beta, *, digits=32, reference=None,
                  tail_relative='1e-55', max_order=16384, max_groups=128):
    """Fig.12 symmetry-grouped high-precision route, equal active magnitudes only."""
    from .engines.grouped_precision import grouped_high_precision
    return grouped_high_precision(beta,digits=digits,reference=reference,
        tail_relative=tail_relative,max_order=max_order,max_groups=max_groups)
