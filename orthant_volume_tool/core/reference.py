# Purpose: Select independent multiprecision, low-support, or QMC references.
# Paper: Main Sec. 11; Eq. \ref{eq:tool-reference-laplace}.
"""Independent reference and approximate verification adapters.

app.rar contains QMC checks and numerical formulae but NOT the manuscript's
independent inverse-Laplace reference or Fig.12 grouped-dps evaluator.  We
provide a separate mpmath conditional-probability quadrature for s<=2; for
s>=3 an optional randomized Sobol QMC check has a non-rigorous stderr and
MUST NOT be called a certified high-precision reference.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence
import math
import numpy as np
import mpmath as mp
from .engines.qmc import unit_ball_orthant_qmc

@dataclass(frozen=True)
class ReferenceResult:
    value: float | None
    kind: str
    notes: str
    stderr: float | None = None
    precision_digits: int | None = None
    eligible_for_target_check: bool = False
    reference_disagreement: float | None = None
    
    
    reference_methods: tuple[tuple[str, str], ...] = ()


def _kap(n):
    return mp.pi**(mp.mpf(n)/2)/mp.gamma(1+mp.mpf(n)/2)


def _half_prob(b,dimension):
    if b >= 1: return mp.mpf(1)
    if b <= -1:return mp.mpf(0)
    if b==0:return mp.mpf('0.5')
    z=b*b
    a=mp.mpf('0.5'); c=mp.mpf(dimension+1)/2
    if b>0:
        return mp.mpf('0.5')*(1+mp.betainc(a,c,0,z,regularized=True))
    return mp.mpf('0.5')*mp.betainc(c,a,0,1-z,regularized=True)


# Paper note: Independent low-support probability reference; main Sec. 7.5.
def high_precision_low_support_reference(beta: Sequence[float],dps=50) -> ReferenceResult:
    """Independent-of-Hybrid 0/1/2-support probability quadrature.

    Different mathematical representation from the elementary signed subset
    routes, computed at configurable mpmath precision; not interval-certified.
    """
    b=tuple(float(v) for v in beta)
    n=len(b)
    active=[v for v in b if v!=0]
    if len(active)>2:
        return ReferenceResult(None,'not_available',
            'No independent high-precision inverse-Laplace reference shipped for s>=3.')
    dps=int(dps)
    if not 25<=dps<=150: raise ValueError('reference dps must be within 25..150')
    with mp.workdps(dps):
        kn=_kap(n)
        if not active:
            v=kn/(2**n)
        elif len(active)==1:
            v=kn*_half_prob(mp.mpf(active[0]),n)/(2**(n-1))
        else:
            u,w=map(mp.mpf,active)
            lo=-u
            exponent=mp.mpf(n-1)/2
            coeff=_kap(n-1)/kn
            def integrand(x):
                q=1-x*x
                if q<=0:return mp.mpf(0)
                cprob=_half_prob(w/mp.sqrt(q),n-1)
                return coeff*q**exponent*cprob
            
            
            cut=mp.sqrt(1-w*w)
            points=[lo,mp.mpf(1)]
            for xx in (-cut,cut):
                if lo<xx<1:points.append(xx)
            points=sorted(set(points))
            prob=mp.fsum(mp.quad(integrand,[x0,x1])
                         for x0,x1 in zip(points,points[1:]))
            v=kn*prob/(2**(n-2))
        ans=float(v)
    if not (math.isfinite(ans) and ans>0):
        return ReferenceResult(None,'failed','mpmath reference yielded an invalid float64 value')
    return ReferenceResult(ans,'mpmath_low_support',
        'Independent numerical representation and mpmath arithmetic; not interval-certified.',
        precision_digits=dps,eligible_for_target_check=True)


def qmc_check(beta,power=13,scrambles=8,seed=12345):
    if not (8<=int(power)<=21):raise ValueError('QMC power must be 8..21')
    v,se=unit_ball_orthant_qmc(beta,power=power,scrambles=scrambles,seed=seed)
    return ReferenceResult(v,'qmc_approximate',
        'Randomized Sobol QMC: stochastic cross-check only. Its standard error '
        'does not certify a 1e-10 relative error.',stderr=se,
        eligible_for_target_check=False)


# Paper note: Select applicable independent reference path; main Sec. 11.
def get_reference(beta,policy='auto',*,dps=50,qmc_power=13,qmc_scrambles=8,
                  target_rel=1e-10):
    policy=str(policy).lower()
    if policy=='off':
        return ReferenceResult(None,'disabled','Reference evaluation disabled')
    if policy not in ('auto','required','qmc','inverse_laplace'):
        raise ValueError('reference policy must be auto, off, required, qmc or inverse_laplace')
    if policy=='qmc':return qmc_check(beta,power=qmc_power,scrambles=qmc_scrambles)
    if policy in ('inverse_laplace','auto','required') and (policy=='inverse_laplace' or len(beta)<=20):
        from .reference_inverse_laplace import inverse_laplace_reference
        checked=inverse_laplace_reference(beta,target_rel=target_rel,
                                          low_dps=max(25,dps-15),high_dps=dps)
        return ReferenceResult(checked.value,
            'inverse_laplace_crosschecked' if checked.agreed else 'inverse_laplace_unresolved',
            checked.details,precision_digits=dps,
            eligible_for_target_check=checked.agreed,
            reference_disagreement=checked.disagreement,
            reference_methods=checked.high_precision_results)
    ref=high_precision_low_support_reference(beta,dps=dps)
    if ref.value is None and policy in ('auto','required'):
        return ReferenceResult(None,'not_available',
            ref.notes+' Select the explicit slow inverse-Laplace mode for N>20.')
    return ref
