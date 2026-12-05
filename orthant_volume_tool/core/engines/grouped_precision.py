# Purpose: Symmetry-grouped multiprecision Hybrid for equal-magnitude active coordinates.
# Paper: Main Sec. 10.4; Fig. 12; Eq. \ref{eq:precision-recovery-cost-ratio}.
"""Symmetry-grouped mpmath Hybrid from JCS Fig.12 experiment.

Low-order G1/G2/G3, terminating FA and nonterminating tail bound use the
previously validated simulation_fig9_JCS_precision_recovery_FIXED source.
Grouping is mathematically valid ONLY for equal absolute active beta values,
with arbitrary signs. This is not a general anisotropic high-precision solver.
"""
from __future__ import annotations
import math
from functools import lru_cache
from types import SimpleNamespace
import mpmath as mp

class GroupedPrecisionLimit(RuntimeError):
    pass

def kappa(d):
    return mp.power(mp.pi,mp.mpf(d)/2)/mp.gamma(1+mp.mpf(d)/2)

def psi(a,b):
    """Elementary signed G_{2,1/2}(1;a,b) from Section 5.2."""
    if not a or not b:return mp.mpf(0)
    sign=1 if a*b>0 else -1
    a,b=abs(a),abs(b)
    D=mp.sqrt(1-a*a-b*b)
    res=(a*b*D/3
         + b*(3-b*b)*mp.asin(a/mp.sqrt(1-b*b))/6
         + a*(3-a*a)*mp.asin(b/mp.sqrt(1-a*a))/6
         - mp.atan(a*b/D)/3)
    return sign*res

def Jbase(a,b,c):
    """One-dimensional Appendix-C J(a,b,c) (signed oriented version)."""
    if not a or not b or not c:return mp.mpf(0)
    sign=1 if a*b*c>0 else -1
    a,b,c=abs(a),abs(b),abs(c)
    D=mp.sqrt(1-a*a-b*b-c*c)
    S=(a*(1-a*a)**mp.mpf('1.5')*psi(b/mp.sqrt(1-a*a),c/mp.sqrt(1-a*a))
       +b*(1-b*b)**mp.mpf('1.5')*psi(a/mp.sqrt(1-b*b),c/mp.sqrt(1-b*b))
       +c*(1-c*c)**mp.mpf('1.5')*psi(a/mp.sqrt(1-c*c),b/mp.sqrt(1-c*c)))
    E=(a*c*mp.asin(b/mp.sqrt(1-a*a-c*c))
      +b*c*mp.asin(a/mp.sqrt(1-b*b-c*c))
      +a*b*mp.asin(c/mp.sqrt(1-a*a-b*b))
      -a*mp.sqrt(1-a*a)*mp.atan(b*c/(mp.sqrt(1-a*a)*D))/2
      -b*mp.sqrt(1-b*b)*mp.atan(a*c/(mp.sqrt(1-b*b)*D))/2
      -c*mp.sqrt(1-c*c)*mp.atan(a*b/(mp.sqrt(1-c*c)*D))/2)
    def f(theta):
        return mp.atan(a*b/(mp.cos(theta)*mp.sqrt(1-a*a-b*b-mp.sin(theta)**2)))
    L=mp.quad(f,[0,mp.asin(c)])
    return sign*(S/4+E/4-L/8)

def finite_FA(x,p):
    """F_A(-p;1/2;3/2;x) for nonnegative INTEGER p, without float64."""
    P=int(p)
    coeff=[mp.mpf(1)]+[mp.mpf(0)]*P
    for xi in x:
        seq=[mp.mpf(1)]
        for j in range(1,P+1): seq.append(seq[-1]*xi*(2*j-1)/(j*(2*j+1)))
        coeff=[mp.fsum(coeff[n-j]*seq[j] for j in range(n+1)) for n in range(P+1)]
    total=mp.mpf(1)
    poch=mp.mpf(1)
    for n in range(1,P+1):
        poch*=(-P+n-1)
        total+=poch*coeff[n]
    return total

class LowRoutes:
    def __init__(self): self.memo={}
    def G1(self,A,b,p):
        key=('G1',A,b,p)
        if key not in self.memo:
            s=1 if b>=0 else -1
            self.memo[key]=mp.mpf(s)*A**(p+mp.mpf('0.5'))/2*mp.betainc(mp.mpf('0.5'),p+1,0,b*b/A)
        return self.memo[key]
    def G2(self,A,a,b,p):
        key=('G2',A,a,b,p)
        if key not in self.memo:
            if int(p)==p:
                out=A**p*a*b*finite_FA([a*a/A,b*b/A],p)
            elif p==mp.mpf('0.5'):
                out=A**mp.mpf('1.5')*psi(a/mp.sqrt(A),b/mp.sqrt(A))
            else:
                out=(2*p*A*self.G2(A,a,b,p-1)+
                     a*self.G1(A-a*a,b,p)+b*self.G1(A-b*b,a,p))/(2+2*p)
            self.memo[key]=out
        return self.memo[key]
    def G3(self,A,a,b,c,p):
        key=('G3',A,a,b,c,p)
        if key not in self.memo:
            if int(p)==p:
                out=A**p*a*b*c*finite_FA([a*a/A,b*b/A,c*c/A],p)
            elif p==mp.mpf('0.5'):
                t=mp.sqrt(A)
                out=A**2*Jbase(a/t,b/t,c/t)
            else:
                out=(2*p*A*self.G3(A,a,b,c,p-1)
                    +a*self.G2(A-a*a,b,c,p)
                    +b*self.G2(A-b*b,a,c,p)
                    +c*self.G2(A-c*c,a,b,p))/(3+2*p)
            self.memo[key]=out
        return self.memo[key]



# Paper note: Symmetry-grouped equal-magnitude coefficient reuse; main Fig. 12.
@lru_cache(maxsize=200)
def equal_coefficients(m,K,dps):
    """Coefficients of [1F1(1/2;3/2;z)]^m; positive convolutions.

    Computing once per (m,K,dps) isolates digit effects and permits reuse
    across all negative-equal radii with that precision. No float64 involved.
    """
    with mp.workdps(dps):
        seq=[mp.mpf(1)]
        for j in range(1,K+1):seq.append(seq[-1]*(2*j-1)/(j*(2*j+1)))
        coeff=[mp.mpf(1)]+[mp.mpf(0)]*K
        for _ in range(m):
            
            arr=[mp.fsum(coeff[n-j]*seq[j] for j in range(n+1)) for n in range(K+1)]
            coeff=arr
        return tuple(coeff)

def coeffs_general(x,K):
    coeff=[mp.mpf(1)]+[mp.mpf(0)]*K
    for xi in x:
        seq=[mp.mpf(1)]
        for j in range(1,K+1):seq.append(seq[-1]*xi*(2*j-1)/(j*(2*j+1)))
        coeff=[mp.fsum(coeff[n-j]*seq[j] for j in range(n+1)) for n in range(K+1)]
    return coeff

def fa_value(x,p,K,group_equal=False):
    if group_equal:
        coeff=equal_coefficients(len(x),K,mp.mp.dps)
        scale=x[0]
    else:
        coeff=coeffs_general(x,K)
        scale=None
    total=mp.mpf(1)
    poch=mp.mpf(1)
    powx=mp.mpf(1)
    for n in range(1,K+1):
        poch*=(-p+n-1)
        if scale is not None:powx*=scale
        total+=poch*coeff[n]*(powx if scale is not None else 1)
    return total

# Paper note: Multiprecision F_A tail control; Supplementary Eq. (S29).
def fa_tail_bound(K,p,r2):
    if r2<=0:return mp.mpf(0)
    M=K+1
    if M<=p:return mp.inf
    bm=abs(mp.rf(-p,M))/mp.factorial(M)
    return bm*r2**M*min(1/(1-r2),mp.mpf(M)/p)

def choose_K(m,p,amp_sq,term_factor,ref,args,term_count):
    """Bisection over a monotone exact-arithmetic Lauricella tail majorant."""
    r2=amp_sq*m
    share=mp.mpf(args.tail_relative)/(max(1,term_count)*max(1,args.support_tail_divisor))
    with mp.workdps(max(40,args.ref_high+10)):
        lo=max(8,int(mp.ceil(p))+1)
        def good(K):
            return term_factor*fa_tail_bound(K,p,r2)/abs(ref)<=share
        if not good(args.kmax):return args.kmax,False
        hi=args.kmax
        while lo<hi:
            mid=(lo+hi)//2
            if good(mid):hi=mid
            else:lo=mid+1
        return lo,True

def mp_subset_term(N,bvals,p,low,group_equal,K):
    m=len(bvals)
    if m==0:return kappa(N)/mp.power(2,N)
    if m==1:sub=low.G1(mp.mpf(1),bvals[0],p)
    elif m==2:sub=low.G2(mp.mpf(1),*bvals,p)
    elif m==3:sub=low.G3(mp.mpf(1),*bvals,p)
    else:
        fb=finite_FA([b*b for b in bvals],p) if int(p)==p else fa_value([b*b for b in bvals],p,K,group_equal)
        sub=mp.fprod(bvals)*fb
    return kappa(N-m)/mp.power(2,N-m)*sub

# Paper note: Group signed subset terms by multiplicity; main Fig. 12.
def grouped_signed_multiplicity(s,negative_count,m):
    positive_count=s-negative_count
    return sum(((-1)**j)*math.comb(negative_count,j)*math.comb(positive_count,m-j)
               for j in range(max(0,m-positive_count),min(m,negative_count)+1))



# Paper note: Restrict grouped method to equal absolute active displacement; Fig. 12.
def is_equal_magnitude(beta):
    nonzero=[abs(float(x)) for x in beta if float(x)!=0.0]
    
    return not nonzero or all(v==nonzero[0] for v in nonzero)


def grouped_high_precision(beta, *, digits=32, reference=None,
        tail_relative='1e-55', max_order=16384, max_groups=128):
    """Evaluate a constant-|beta_i| signed displacement using mpmath.

    Uses exactly the same multiplicity and G/FA machinery as Fig.12, with a
    budget-selected FA order. An eligible independent reference (when supplied)
    helps choose the order. Without one, a preliminary volume-scale estimate
    is refined with the computed U and checked against the final tail bound.
    A tail bound from exact arithmetic does NOT certify overall floating-point
    forward error from mpmath summation; use independent reference separately.
    """
    b=[float(x) for x in beta]
    n=len(b); active=[x for x in b if x!=0.0];s=len(active)
    digits=int(digits)
    if digits not in (16,24,32,50,75):
        raise ValueError('Supported grouped working precisions: 16,24,32,50,75')
    if not is_equal_magnitude(b):
        raise GroupedPrecisionLimit('Symmetry grouping requires exactly equal |active beta_i|')
    if s+1>max_groups:
        raise GroupedPrecisionLimit(f'{s+1} cardinality groups exceed max_groups={max_groups}')
    if max_order<16:raise ValueError('max_order must be at least 16')
    if not (mp.mpf('0')<mp.mpf(tail_relative)<1):
        raise ValueError('tail_relative must be in (0,1)')
    
    
    estimate=mp.mpf(str(reference)) if reference is not None and float(reference)>0 else None
    total_structural=2**s
    with mp.workdps(digits):
        amp=mp.mpf(str(abs(active[0]))) if active else mp.mpf(0)
        negative_count=sum(v<0 for v in active)
        if not s:
            val=kappa(n)/mp.power(2,n)
            return float(val),{'precision_digits':digits,'value_mpmath':mp.nstr(val,digits),
               'mode':'symmetry_grouped','max_FA_order':0,'FA_tail_abs_bound':'0',
               'FA_tail_rel_bound':'0','FA_tail_budget_met':True,
               'term_count_structural':1,'evaluated_term_groups':1,'log10_chi_exact_terms':0.0,
               'reference_guided_tail':estimate is not None}
        
        
        if estimate is None:
            from .utils import kappa as float_kappa
            est=float_kappa(n)/(2**n)
            estimate=mp.mpf(str(max(est,1e-250)))
        
        args=SimpleNamespace(tail_relative=str(tail_relative),ref_high=max(75,digits),
              support_tail_divisor=1,kmax=int(max_order))
        best=None
        for attempt in range(3):
            
            equal_coefficients.cache_clear()
            low=LowRoutes();terms=[kappa(n)/mp.power(2,n)];absterms=[abs(terms[0])]
            maxK=0;total_tail=mp.mpf(0);precheck=True
            for m in range(1,s+1):
                p=mp.mpf(n-m)/2
                mult=grouped_signed_multiplicity(s,negative_count,m)
                reps=[amp]*m
                K=0
                if m>=4 and int(p)!=p:
                    factor=mp.mpf(math.comb(s,m))*kappa(n-m)/mp.power(2,n-m)*amp**m
                    K,ok=choose_K(m,p,amp*amp,factor,estimate,args,max(1,s-3))
                    precheck &= ok
                    total_tail+=factor*fa_tail_bound(K,p,m*amp*amp)
                    maxK=max(K,maxK)
                rep=mp_subset_term(n,reps,p,low,True,K)
                terms.append(mult*rep)
                
                absterms.append(math.comb(s,m)*abs(rep))
            val=mp.fsum(terms)
            rel=total_tail/abs(val) if val else mp.inf
            finalok=bool(precheck and mp.isfinite(val) and val>0 and rel<=mp.mpf(tail_relative))
            best=(val,total_tail,rel,maxK,finalok,absterms,attempt+1)
            if finalok or reference is not None:break
            if not (mp.isfinite(val) and val>0):
                
                break
            estimate=abs(val)
        val,total_tail,rel,maxK,tailok,absterms,attempts=best
        chi=mp.fsum(absterms)/abs(val) if val else mp.inf
        info={'precision_digits':digits,'value_mpmath':mp.nstr(val,digits),
              'mode':'symmetry_grouped','max_FA_order':maxK,
              'FA_tail_abs_bound':mp.nstr(total_tail,12),
              'FA_tail_rel_bound':mp.nstr(rel,12),
              'FA_tail_budget_met':bool(tailok),
              'term_count_structural':total_structural,
              'evaluated_term_groups':s+1,'log10_chi_exact_terms':float(mp.log10(chi)) if chi>0 and mp.isfinite(chi) else None,
              'reference_guided_tail':reference is not None,
              'tail_budget_attempts':attempts,
              'warning':'Only exact equal-|beta| grouping; tail bound does not certify rounding error.'}
        return float(val),info
