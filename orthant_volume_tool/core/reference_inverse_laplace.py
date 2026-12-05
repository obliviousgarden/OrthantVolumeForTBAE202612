# Purpose: Cross-check reference volumes using de Hoog and Talbot inversions.
# Paper: Main Sec. 11; Eq. \ref{eq:tool-reference-laplace}; Supplementary Eq. (S39).
"""Independent inverse-Laplace reference for arbitrary displacement geometry.

Adapted from the researcher's supplementary negative-equal reference and
precision-recovery scripts.  This is an optional cross-check, not a rigorous
interval enclosure.  Two inversion methods at two precisions must agree.
"""
from __future__ import annotations
from dataclasses import dataclass
import math
import mpmath as mp

@dataclass(frozen=True)
class LaplaceCheck:
    value:float | None
    agreed:bool
    disagreement:float | None
    details:str
    high_precision_results:tuple[tuple[str,str], ...]=()


# Paper note: Cross-check de Hoog and Talbot at two dps settings; main Sec. 11; Eq. \ref{eq:tool-reference-laplace}.
def inverse_laplace_reference(beta,*,target_rel=1e-10,low_dps=40,high_dps=60):
    if not 0<target_rel<1:raise ValueError('target_rel must lie in (0,1)')
    if not (25<=low_dps<high_dps<=150):
        raise ValueError('Require 25<=low_dps<high_dps<=150')
    n=len(beta)
    
    bs=tuple(mp.mpf(str(float(x))) for x in beta)
    def inversion(dps,method):
        with mp.workdps(dps):
            inv_const=mp.power(mp.pi,mp.mpf(n)/2)/mp.power(2,n)
            power=mp.mpf(n)/2+1
            def transformed(p):
                z=inv_const/(p**power)
                root=mp.sqrt(p)
                for b in bs:
                    if b: z*=mp.erfc(-b*root)
                return z
            ans=mp.invertlaplace(transformed,mp.mpf(1),method=method)
            if not mp.isfinite(ans):raise ArithmeticError('Non-finite inverse-Laplace result')
            return +ans
    try:
        dl=inversion(low_dps,'dehoog')
        tl=inversion(low_dps,'talbot')
        dh=inversion(high_dps,'dehoog')
        th=inversion(high_dps,'talbot')
    except (ArithmeticError,ValueError,OverflowError,ZeroDivisionError) as exc:
        return LaplaceCheck(None,False,None,f'Inverse-Laplace inversion failed: {exc}')
    
    
    
    high_results=(('de Hoog', mp.nstr(dh, high_dps)),
                  ('Talbot', mp.nstr(th, high_dps)))
    with mp.workdps(high_dps+12):
        upper=mp.pi**(mp.mpf(n)/2)/mp.gamma(1+mp.mpf(n)/2)
        if dh <= 0 or th <= 0 or dh>upper or th>upper:
            return LaplaceCheck(None,False,None,'Nonphysical high-precision inverse-Laplace reference', high_results)
        disagreements=[abs(dl-dh)/abs(dh),abs(tl-th)/abs(th),abs(th-dh)/abs(dh)]
        discrepancy=max(disagreements)
        
        
        threshold=mp.mpf(str(target_rel))/10
        accepted=bool(discrepancy<=threshold)
        val=float(dh)
        if not (math.isfinite(val) and val>0):
            accepted=False
        d=float(discrepancy) if mp.isfinite(discrepancy) else math.inf
        msg=('dehoog/talbot and dps cross-check; max relative disagreement='
             f'{d:.4g}; target threshold={float(threshold):.3g}; '
             'not an interval-certified error bound')
        return LaplaceCheck(val if math.isfinite(val) and val>0 else None,
                             accepted,d,msg,high_results)
