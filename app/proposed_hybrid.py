# Purpose: Support-first Hybrid evaluator, including stable low-support routes and guards.
# Paper: Main Fig. 4 (subset routes), Fig. 5 (complete-volume routes); Eqs. \ref{eq:hybrid_reduced_sum}, \ref{eq:Gmp_recurrence}.
from __future__ import annotations

"""
Hybrid evaluator for the translated-ball orthant volume.

This module implements the analytic hierarchy developed in the manuscript:

1. N <= 3:
   complete elementary formulas.

2. N = 4:
   s=1: elementary closed form (Main Eqs. 45--46),
        with cancellation-triggered incomplete-beta fallback;
   s=2: elementary complete-volume formula (Main Eqs. 45--47),
        with cancellation-triggered stable 1D probability fallback;
   s>=3: Appendix-C one-dimensional J reduction.

3. N >= 5:
   s=1: stable incomplete-beta half-space formula;
   s=2: elementary two-coordinate recurrence (Psi-based for odd N),
        with cancellation-triggered stable 1D probability fallback;
   s>=3: subset decomposition; for N>=6 even, s=3, a guarded fast
          iterative G2 replaces the three terminating m=2 terms when
          at most one displacement is negative.
          Original route is retained for harder signs/high cancellation.
          |I|=1               -> elementary one-coordinate integral,
          N-|I| even          -> terminating polynomial,
          |I|=2, N-|I| odd    -> elementary Psi reduction,
          |I|=3, N-|I| odd    -> J plus elementary E_k remainder,
          |I|>=4, N-|I| odd  -> generic nonterminating F_A series.

The N=4,s=2 elementary route uses compensated final summation (math.fsum)
and a heuristic cancellation guard. The guard is not a certified forward-error
bound. A stable 1D probability fallback handles ill-conditioned cases.
For all N>=5,s=2 the existing fast_two_support_volume helper is used;
the stable 1D route is selected only when the cancellation guard fires.
"""

import itertools
import math
from typing import Sequence

import numpy as np
from scipy import integrate, special

HYBRID_ROUTE_PROTOCOL = "MainV7_S3_even_G2_guarded_candidate_20261124_v1"

from config import DEFAULT, NumericalConfig
from elementary import (
    Phi3, Psi3,
    unit_ball_orthant_N1,
    unit_ball_orthant_N2,
    unit_ball_orthant_N3,
)
from lauricella import lauricella_FA_half_parameters
from n4 import A4, B4, unit_ball_orthant_N4_1D
from utils import (
    kappa,
    validate_beta,
    valid_orthant_volume,
)


def _zero_tol(config: NumericalConfig) -> float:
    return float(
        getattr(
            config,
            "zero_tol",
            0.0,
        )
    )






# Paper note: Stable incomplete-beta half-space probability; main Eq. \ref{eq:hybrid_halfspace_probability}.
def _halfspace_probability(
    beta: float,
    dimension: int,
) -> float:
    r"""
    Probability that the first coordinate X of a point uniformly distributed
    in the unit ``dimension``-ball satisfies

        X >= -beta.

    Stable incomplete-beta forms are used on the two sides of beta=0.
    """
    b = float(beta)

    if dimension < 1:
        raise ValueError("dimension must be >= 1.")

    if b >= 1.0:
        return 1.0

    if b <= -1.0:
        return 0.0

    if b == 0.0:
        return 0.5

    x = b * b
    a = 0.5
    c = (dimension + 1.0) / 2.0

    if b > 0.0:
        return 0.5 * (
            1.0
            + special.betainc(
                a,
                c,
                x,
            )
        )

    
    
    return 0.5 * special.betainc(
        c,
        a,
        1.0 - x,
    )


# Paper note: Direct s=1 complete volume; main Eq. \ref{eq:s1_reduction}; Fig. 5.
def stable_single_support_volume(
    beta: float,
    N: int,
) -> float:
    r"""
    Stable complete orthant volume for exactly one active threshold.

    The inactive N-1 coordinates contribute a sign-symmetry factor
    2^{-(N-1)}.  Hence

        U
        =
        kappa_N / 2^{N-1}
        * Pr(X_1 >= -beta),

    where X is uniform in the N-ball.
    """
    probability = _halfspace_probability(
        beta,
        N,
    )

    return (
        math.ldexp(
            kappa(N),
            -(N - 1),
        )
        * probability
    )


# Paper note: Nonnegative s=2 probability route; main Eq. \ref{eq:hybrid_s2_probability}; Fig. 5.
def stable_two_support_volume(
    beta1: float,
    beta2: float,
    N: int,
    *,
    config: NumericalConfig = DEFAULT,
) -> float:
    r"""
    Stable complete orthant volume for exactly two active thresholds.

    Instead of summing centered + singleton + pair corrections, compute the
    full two-coordinate probability directly:

        P_2
        =
        int_{x >= -beta1}
            f_{X_1}(x)
            Pr(
                X_2 >= -beta2 | X_1=x
            )
        dx.

    Conditional on X_1=x, the remaining coordinates are uniform in an
    (N-1)-ball of radius sqrt(1-x^2), so the inner probability is another
    stable incomplete-beta half-space probability.

    Finally,

        U = kappa_N / 2^{N-2} * P_2.

    This route is a one-dimensional semi-analytic quadrature and avoids the
    high-dimensional cancellation observed when the mathematically
    terminating subset polynomial is accumulated directly in float64.
    """
    b1 = float(beta1)
    b2 = float(beta2)

    if b1 * b1 + b2 * b2 >= 1.0:
        raise ValueError(
            "Need beta1^2 + beta2^2 < 1."
        )

    marginal_constant = (
        kappa(N - 1)
        / kappa(N)
    )

    power = (N - 1.0) / 2.0
    lower = -b1

    def integrand(x: float) -> float:
        q = 1.0 - x * x

        if q <= 0.0:
            return 0.0

        radius = math.sqrt(q)

        conditional = _halfspace_probability(
            b2 / radius,
            N - 1,
        )

        return (
            marginal_constant
            * q ** power
            * conditional
        )

    
    
    points = []

    if abs(b2) < 1.0:
        critical = math.sqrt(
            max(
                0.0,
                1.0 - b2 * b2,
            )
        )

        for x in (-critical, critical):
            if lower < x < 1.0:
                points.append(x)

    epsrel = max(
        float(config.quad_epsrel),
        2e-14,
    )

    probability, _ = integrate.quad(
        integrand,
        lower,
        1.0,
        epsabs=0.0,
        epsrel=epsrel,
        limit=getattr(
            config,
            "quad_limit",
            300,
        ),
        points=points if points else None,
    )

    return (
        math.ldexp(
            kappa(N),
            -(N - 2),
        )
        * probability
    )






# Paper note: Guarded terminating two-coordinate recurrence; main Eq. \ref{eq:Gmp_recurrence}.
def _G2_elementary_iterative(b1: float, b2: float, power: float) -> float:
    """Oriented double integral of (1-u²-v²)^power for integer/half-integer
    power. Finite forward recurrences only; never enters the cached G functions.

    For integer power, G2(p=0)=b1*b2. For half-integer power,
    G2(p=1/2)=Psi3(b1,b2). The two G1 boundary integrals and G2 are
    advanced together, with no recursive calls or FA series.
    """
    x=float(b1); y=float(b2)
    ax=1.0-x*x; ay=1.0-y*y
    q=1.0-x*x-y*y
    if q <= 0.0:
        raise ValueError("Need b1² + b2² < 1")
    is_integer=abs(power-round(power))<1e-12
    if is_integer:
        start=0.0
        pair=x*y
        
        edge_y=y; edge_x=x
    else:
        start=0.5
        pair=Psi3(x,y)
        qroot=math.sqrt(q)
        edge_y=0.5*(y*qroot+ax*math.asin(y/math.sqrt(ax)))
        edge_x=0.5*(x*qroot+ay*math.asin(x/math.sqrt(ay)))
    p=start+1.0
    while p <= power+1e-10:
        qp=q**p
        edge_y_next=(2*p*ax*edge_y + y*qp)/(2*p+1.0)
        edge_x_next=(2*p*ay*edge_x + x*qp)/(2*p+1.0)
        pair=(2*p*pair+x*edge_y_next+y*edge_x_next)/(2*p+2.0)
        edge_y,edge_x=edge_y_next,edge_x_next
        p+=1.0
    return pair


# Paper note: Low-support elementary G2 evaluation; main Sec. 6.3.
def fast_two_support_volume(
    beta1:float, beta2:float, N:int, *,
    config:NumericalConfig=DEFAULT,
    return_route:bool=False,
):
    """Fast exact-form s=2 subset result with stability-aware fallback.

    The absolute-term condition number limits cancellation in the sum of four
    elementary contributions. If it exceeds the conservative limit, use the
    original stable 1D probability quadrature (needed for rare small tails).
    Route selection is part of the numerical algorithm, not its diagnostics.
    """
    a=float(beta1); b=float(beta2)
    t0=math.ldexp(kappa(N),-N)
    t1=one_coordinate_subset_term(a,N)
    t2=one_coordinate_subset_term(b,N)
    d=N-2
    t12=math.ldexp(kappa(d),-d)*_G2_elementary_iterative(a,b,d/2.0)
    value=math.fsum((t0,t1,t2,t12))
    magnitude=abs(t0)+abs(t1)+abs(t2)+abs(t12)
    
    
    if (not math.isfinite(value) or value <= 0.0 or
            magnitude > S2_ELEMENTARY_CHI_LIMIT * value):
        value=stable_two_support_volume(a,b,N,config=config)
        route='s2_stable_1D_probability'
    else:
        route='s2_elementary_iterative'
    return (value,route) if return_route else value



S2_ELEMENTARY_CHI_LIMIT = 2000.0

N5_S2_ELEMENTARY_CHI_LIMIT = S2_ELEMENTARY_CHI_LIMIT





N4_S2_ELEMENTARY_CHI_LIMIT = 2000.0



S3_PAIR_FAST_CHI_LIMIT = 2000.0


def n4_two_support_volume(a: float, b: float, *,
                          config: NumericalConfig = DEFAULT,
                          return_route: bool = False):
    """N=4, s=2 complete volume from Eq. (45)--(47), with stability fallback.

    U4 = pi^2/32 + A4(a) + A4(b) + B4(a,b).

    This is the analytic N=4 formula, NOT an unreduced Lauricella evaluation.
    A simple condition-number guard switches to Eq. (106) when cancellation
    could compromise the floating-point result.  The guard is heuristic and
    does not certify the requested error tolerance.
    """
    a, b = float(a), float(b)
    terms = (math.pi**2 / 32.0, A4(a), A4(b), B4(a, b))
    value = math.fsum(terms)
    magnitude = math.fsum(abs(t) for t in terms)
    if (not math.isfinite(value) or value <= 0.0 or
            magnitude > N4_S2_ELEMENTARY_CHI_LIMIT * value):
        value = stable_two_support_volume(a, b, 4, config=config)
        route = 'N4_s2_stable_1D_fallback'
    else:
        route = 'N4_s2_elementary'
    return (value, route) if return_route else value





N4_S1_ELEMENTARY_CHI_LIMIT = 2000.0


def n4_single_support_volume(a: float, *,
                             return_route: bool = False):
    a = float(a)
    t0 = math.pi**2 / 32.0
    t1 = A4(a)
    value = math.fsum((t0, t1))
    magnitude = abs(t0) + abs(t1)
    if (not math.isfinite(value) or value <= 0.0 or
            magnitude > N4_S1_ELEMENTARY_CHI_LIMIT * value):
        value = stable_single_support_volume(a, 4)
        route = 'N4_s1_incomplete_beta_fallback'
    else:
        route = 'N4_s1_elementary'
    return (value, route) if return_route else value


# Paper note: Support-first complete-volume routes; main Fig. 5.
def _low_support_evaluate(b, N:int, active, s:int,
                          config:NumericalConfig):
    """Direct low-dimensional/low-support exact formulas, no G recursion.

    Returns (volume, actual_route) and is used by BOTH timing and diagnostics.
    """
    if s==0:
        return math.ldexp(kappa(N),-N), 'centered_exact'
    if N==1:
        return unit_ball_orthant_N1(b),'N1_elementary'
    if N==2:
        return unit_ball_orthant_N2(b),'N2_elementary'
    if N==3 and s==1:
        return (math.pi/6.0+Phi3(float(b[active[0]]))), 'N3_elementary_s1'
    if N==3 and s==2:
        a=float(b[active[0]]); c=float(b[active[1]])
        return (math.pi/6.0+Phi3(a)+Phi3(c)+Psi3(a,c)), 'N3_elementary_s2'
    if N==3:
        return unit_ball_orthant_N3(b),'N3_elementary'
    
    if N==4 and s==1:
        return n4_single_support_volume(float(b[active[0]]),return_route=True)
    
    if N==4 and s==2:
        return n4_two_support_volume(float(b[active[0]]),
                                     float(b[active[1]]),
                                     config=config,return_route=True)
    if s==1:
        return stable_single_support_volume(float(b[active[0]]),N), 's1_incomplete_beta'
    
    
    
    if s==2:
        val,branch=fast_two_support_volume(float(b[active[0]]),
                                           float(b[active[1]]),N,
                                           config=config,return_route=True)
        if N==5:
            route=('N5_s2_elementary_Psi' if branch=='s2_elementary_iterative'
                   else 'N5_s2_stable_1D_fallback')
        else:
            route=branch  
        return val,route
    if N==4:
        return unit_ball_orthant_N4_1D(b,config=config), 'N4_1D_reduction'
    raise AssertionError('Only s<=2 or N<=4 accepted')






# Paper note: Elementary single-coordinate integral; main Eq. \ref{eq:one_coordinate_term}.
def one_coordinate_integral(
    beta: float,
    N: int,
) -> float:
    r"""
    I_N(beta)
    =
    int_0^beta (1-u^2)^((N-1)/2) du.

    This helper is still useful inside the generic s>=3 Hybrid decomposition.
    """
    x = float(beta)

    if not abs(x) < 1.0:
        raise ValueError("Need |beta| < 1.")

    if N < 1:
        raise ValueError("N must be positive.")

    if N % 2 == 1:
        q = (N - 1) // 2

        return math.fsum(
            ((-1.0) ** k)
            * math.comb(q, k)
            * x ** (2 * k + 1)
            / (2 * k + 1)
            for k in range(q + 1)
        )

    root = math.sqrt(
        max(
            0.0,
            1.0 - x * x,
        )
    )

    value = 0.5 * (
        x * root
        + math.asin(x)
    )

    p = 0.5
    target = (N - 1) / 2.0

    while p < target - 1e-15:
        p_next = p + 1.0

        value = (
            x
            * (1.0 - x * x) ** p_next
            / (2.0 * p_next + 1.0)
            + (2.0 * p_next)
            / (2.0 * p_next + 1.0)
            * value
        )

        p = p_next

    return value


def one_coordinate_subset_term(
    beta: float,
    N: int,
) -> float:
    return (
        math.ldexp(
            kappa(N - 1),
            -(N - 1),
        )
        * one_coordinate_integral(
            beta,
            N,
        )
    )









def analytic_structure_counts(N: int, support: int) -> dict:
    """Analytic terms in the subset hierarchy, prior to Route(U) shortcuts."""
    if not 0 <= support <= N:
        raise ValueError("Need 0<=support<=N")
    term = sum(math.comb(support,m) for m in range(2,support+1)
               if (N-m)%2==0)
    jcount = math.comb(support,3) if (support>=3 and N%2==0) else 0
    fa = sum(math.comb(support,m) for m in range(4,support+1)
             if (N-m)%2==1)
    psi = math.comb(support,2) if (support>=2 and N%2==1) else 0
    return {
        "empty_terms":1,
        "singleton_elementary_terms":support,
        "terminating_polynomial_terms":term,
        "elementary_Psi_terms":psi,
        "J_terms":jcount,
        "generic_FA_terms":fa,
        "nu_FA":fa,
        "nu_J":jcount,
        "total_surviving_terms":2**support,
    }


# Paper note: Maximum nonterminating Hybrid subset radius; main Eq. \ref{eq:validation-rhoNT}.
def rho_FA(beta:Sequence[float],N:int,zero_tol:float=0.0)->float:
    """Maximum radius among retained generic F_A terms, m>=4 and N-m odd."""
    squared=sorted((float(x)**2 for x in beta if abs(x)>zero_tol),reverse=True)
    s=len(squared)
    choices=[m for m in range(4,s+1) if (N-m)%2==1]
    return math.sqrt(sum(squared[:max(choices)])) if choices else 0.0


# Paper note: Classify nonterminating subsets; main Sec. 7.4.
def rho_nonterminating(beta,N,zero_tol=0.0):
    """Historical field alias; now refers to final Route(T) FA subsets."""
    return rho_FA(beta,N,zero_tol)


def is_fully_structured_exact(N:int,support:int)->bool:
    return analytic_structure_counts(N,support)['generic_FA_terms']==0


# Paper note: Hybrid subset accumulation; main Eqs. \ref{eq:hybrid_reduced_sum}-\ref{eq:hybrid_G_scaled_FA}.
def unit_ball_orthant_hybrid(beta:Sequence[float],*,
                             config:NumericalConfig=DEFAULT,
                             return_info:bool=False):
    """Route(U)->Route(T)->Route(G) evaluator with bounded F_A doubling.

    No chi-adaptive controller, tail-bound stopping, or high-precision fallback.
    Nonconverged raw F_A values are flagged in return_info.  Those are NOT
    accuracy-validated results; benchmark callers must reject them.
    """
    b=validate_beta(beta)
    N=len(b)
    active=[i for i,v in enumerate(b) if abs(v)>_zero_tol(config)]
    s=len(active)
    fa_details=[] if return_info else None
    count_psi=count_j=count_poly=count_fa=count_single=0
    total_terms=0
    if N<=4 or s<=2:
        val,route=_low_support_evaluate(b,N,active,s,config)
        if not return_info:
            
            
            return val
        if N==4 and s>=3:
            count_j=math.comb(s,3)
    else:
        from hybrid_reductions import G2,G3,clear_reduction_caches
        
        clear_reduction_caches()
        route='hybrid_subset'
        
        
        
        s3_fast_pair = (N >= 6 and N % 2 == 0 and s == 3 and
                        sum(float(b[i]) < 0.0 for i in active) <= 1)
        s3_pair_indices = []
        s3_pair_coordinates = []
        s3_pair_fallback = False
        terms=[math.ldexp(kappa(N),-N)]
        for m in range(1,s+1):
            for I in itertools.combinations(active,m):
                q=[float(b[i]) for i in I]
                d=N-m
                p=d/2.0
                if m==1:
                    term=one_coordinate_subset_term(q[0],N)
                    if return_info: count_single+=1
                elif d==0:
                    term=math.prod(q)  
                    if return_info: count_poly+=1
                elif s3_fast_pair and m == 2:
                    
                    
                    
                    term=(math.ldexp(kappa(d),-d)
                          *_G2_elementary_iterative(q[0],q[1],p))
                    s3_pair_indices.append(len(terms))
                    s3_pair_coordinates.append(tuple(q))
                    if return_info: count_poly+=1
                elif d%2==0:  
                    fa_result=lauricella_FA_half_parameters(
                        -p,[z*z for z in q],rtol=config.fa_rtol,
                        atol=config.fa_atol,initial_order=config.fa_initial_order,
                        max_order=config.fa_max_order,return_info=return_info)
                    fa=fa_result[0] if return_info else fa_result
                    term=math.ldexp(kappa(d),-d)*math.prod(q)*fa
                    if return_info: count_poly+=1
                elif m==2:
                    term=math.ldexp(kappa(d),-d)*G2(1.0,q[0],q[1],p)
                    if return_info: count_psi+=1
                elif m==3:
                    term=math.ldexp(kappa(d),-d)*G3(
                        1.0,*q,p,config.quad_epsrel,config.quad_epsabs)
                    if return_info: count_j+=1
                else:
                    fa_result=lauricella_FA_half_parameters(
                        -p,[z*z for z in q],rtol=config.fa_rtol,
                        atol=config.fa_atol,initial_order=config.fa_initial_order,
                        max_order=config.fa_max_order,return_info=return_info)
                    fa=fa_result[0] if return_info else fa_result
                    term=math.ldexp(kappa(d),-d)*math.prod(q)*fa
                    if return_info:
                        count_fa+=1
                        fa_details.append(fa_result[1])
                terms.append(term)
        val=math.fsum(terms)
        if s3_fast_pair:
            
            
            
            
            term_magnitude=math.fsum(abs(t) for t in terms)
            if (not math.isfinite(val) or val <= 0.0 or
                    term_magnitude > S3_PAIR_FAST_CHI_LIMIT*val):
                for term_idx, pair in zip(s3_pair_indices,s3_pair_coordinates):
                    d=N-2
                    fa_result=lauricella_FA_half_parameters(
                        -(d/2.0),[z*z for z in pair],
                        rtol=config.fa_rtol,atol=config.fa_atol,
                        initial_order=config.fa_initial_order,
                        max_order=config.fa_max_order,return_info=False)
                    terms[term_idx]=(math.ldexp(kappa(d),-d)
                                     *math.prod(pair)*fa_result)
                val=math.fsum(terms)
                s3_pair_fallback=True
        if return_info: total_terms=len(terms)
    if not return_info:
        return val
    counts=analytic_structure_counts(N,s)
    all_conv=all(x['converged'] for x in fa_details)
    order=max((x['order'] for x in fa_details),default=0)
    
    info={
        'N':N,'support':s,'route':route,
        'all_FA_converged':all_conv,
        'max_FA_order':order,'FA_max_order_allowed':int(config.fa_max_order),
        'evaluated_singleton_terms':count_single,
        'evaluated_terminating_terms':count_poly,
        'evaluated_Psi_terms':count_psi,
        'evaluated_J_terms':count_j,
        'evaluated_generic_FA_terms':count_fa,
        'evaluated_FA':count_fa,'evaluated_J':count_j,
        'evaluated_subset_terms':total_terms,
        'rho_FA':rho_FA(b,N,_zero_tol(config)),
        'rho_NT':rho_FA(b,N,_zero_tol(config)),
        'cancellation_indicator':math.nan,
        's3_fast_G2_pairs': 3 if (N>4 and s==3 and s3_fast_pair and
                                   not s3_pair_fallback) else 0,
        's3_G2_fallback_to_FA': bool(N>4 and s==3 and s3_pair_fallback),
        'valid_volume':valid_orthant_volume(val,N),
        'numerically_usable':all_conv and valid_orthant_volume(val,N),
        **counts,
    }
    return val,info
