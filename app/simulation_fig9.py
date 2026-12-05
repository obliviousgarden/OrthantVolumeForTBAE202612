#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Purpose: Reproduce symmetry-grouped working-precision recovery.
# Paper: Main Fig. 12; Eqs. \ref{eq:precision-recovery-grid}-\ref{eq:precision-recovery-cost-ratio}.
"""JCS Fig. 9 supplementary precision-recovery experiment; run directly in IDE.

Full, fixed Supplementary S8 negative-equal grid:
    N = 5,...,18; support s = 3,...,N; r = 0.50,0.55,...,0.90
    1,197 unique geometries, each evaluated at every value in DIGITS.

No command-line arguments, test-scale flags or separate runner are required.
Edit only the numerical/protocol settings below when necessary.

If a validated fig8_s9_raw.csv is available, its independent Laplace reference
will be reused; otherwise independent de Hoog/Talbot references are generated
for each geometry (potentially VERY slow). All outputs are written to a NEW
folder, so existing Fig. 8 and Supplementary S8 CSVs are never modified.

The GROUPED evaluator computes exactly signed, symmetry-aggregated
subset contributions; it is not a timing-equivalent drop-in replacement for
the original ungrouped float64 Hybrid solver. See README.
"""
from __future__ import annotations

import csv
import hashlib
import itertools
import json
import math
import statistics
import time
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp




BASE_DIR = Path(__file__).resolve().parent
RESULTS = BASE_DIR / "results_fig9_V20261124"




S8_REFERENCE_CSV: Path | None = None

DIGITS = (16, 24, 32, 50, 75)
EVALUATION_MODE = "grouped"            
REFERENCE_SOURCE = "csv"              
REFERENCE_DPS_LOW = 50
REFERENCE_DPS_HIGH = 75
REFERENCE_AGREEMENT_TOL = "1e-22"
FA_TAIL_RELATIVE_BUDGET = "1e-55"      
FA_MAX_TOTAL_DEGREE = 16384
SUPPORT_TAIL_DIVISOR = 1



FRESH = False
EXPORT_ONLY = False  
TIMING_REPEATS = 3  

VERSION = 'JCS_Fig9_PrecisionRecovery_V1_20261130'
TARGETS = (('1e-6', mp.mpf('1e-6')), ('1e-8', mp.mpf('1e-8')), ('1e-10', mp.mpf('1e-10')))
RAW_COLUMNS = [
    'protocol','case_id','N','support','r','kind','beta','digits','mode',
    'reference','reference_status','reference_max_disagreement','reference_resolution_limited',
    'float64_value_archived','float64_rel_error_archived',
    'volume','rel_error','log10_rel_error','log10_rel_error_plot_floor','abs_error',
    'target_1e-6','target_1e-8','target_1e-10',
    'elapsed_seconds','positive_reference','log10_cancellation_condition',
    'log10_eps64_times_condition','heuristic_digits_for_1e-10',
    'max_FA_order','FA_tail_abs_bound','FA_tail_rel_bound',
    'FA_tail_budget_met','term_count_structural','evaluated_term_groups',
    'precision_recovery_status','error'
]
SUMMARY_COLUMNS = [
    'N','support','kind','digits','mode','n_cases','n_reference_pass','n_success',
    'n_target_1e-6','n_target_1e-8','n_target_1e-10',
    'median_relative_error','max_relative_error',
    'median_log10_relative_error','median_seconds','median_max_FA_order',
    'n_tail_budget_unmet','n_nonphysical','n_nonfinite_or_failed'
]
def fmt(x, digits=45):
    if x is None or x == '': return ''
    if isinstance(x, str): return x
    if isinstance(x, (int,bool)): return str(int(x)) if isinstance(x,bool) else str(x)
    if isinstance(x, float): return format(x,'.12g')
    return mp.nstr(x, digits, min_fixed=-7, max_fixed=12)

def number(s):
    try: return mp.mpf(str(s))
    except (ValueError,TypeError): return mp.nan

def boolish(s):
    return str(s).strip().lower() in ('true','1','yes','pass','ok')

def log10_positive(x):
    if not x or not mp.isfinite(x) or x<=0: return ''
    return fmt(mp.log10(x),16)

def sha256_file(file):
    h=hashlib.sha256()
    with open(file,'rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
    return h.hexdigest()

# Paper note: Construct exact negative-equal beta; main Sec. 10.4.
def make_beta(n,s,r,kind):
    """Reconstruct analytic family from decimal radius; don't reuse rounded CSV beta."""
    r=mp.mpf(str(r))
    if kind=='anisotropic':
        weights=[mp.power(2,s-1-i) for i in range(s)]
        norm=mp.sqrt(mp.fsum(w*w for w in weights))
        v=[r*w/norm for w in weights]
    elif kind in ('equal','negative_equal','mixed_equal'):
        a=r/mp.sqrt(s)
        v=[-a if kind=='negative_equal' or (kind=='mixed_equal' and i%2) else a for i in range(s)]
    else: raise ValueError(f'Unrecognized family {kind}')
    return v+[mp.mpf(0)]*(n-s)

def case_key(c):
    return f"N{int(c['N']):02d}_s{int(c['support']):02d}_r{float(c['r']):.8f}_{c['kind']}"

def new_case(n,s,r,kind,original=None):
    if not(1<=s<=n and 0<r<1): raise ValueError((n,s,r))
    c={'N':int(n),'support':int(s),'r':str(r),'kind':kind, 'original':original or {}}
    c['case_id']=case_key(c)
    return c

def load_cases(filename):
    cases={}
    with open(filename,'r',encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        need={'N','support','r','kind'}
        if not need.issubset(reader.fieldnames or []):
            raise ValueError('Input CSV requires N,support,r,kind')
        for row in reader:
            n,s=int(row['N']),int(row['support'])
            r=float(row['r']); kind=row['kind']
            if not (0<r<1 and 1<=s<=n): continue
            c=new_case(n,s,r,kind,row)
            old=cases.get(c['case_id'])
            if old is None:
                cases[c['case_id']]=c
            else:
                
                if str(row.get('epsilon_rel_target','')).strip() in ('1e-10','1E-10','1.0e-10'):
                    cases[c['case_id']]=c
    return sorted(cases.values(),key=lambda c:(c['N'],c['support'],float(c['r']),c['kind']))


# Paper note: Construct 1197 negative-equal geometries; main Eq. \ref{eq:precision-recovery-grid}.
def build_complete_s8_grid(s8_path: Path | None):
    archived = {c['case_id']: c for c in load_cases(s8_path)} if s8_path else {}
    cases = []
    for n in range(5, 19):
        for support in range(3, n + 1):
            for j in range(9):
                r = round(0.50 + 0.05 * j, 2)
                case = new_case(n, support, r, 'negative_equal')
                old = archived.get(case['case_id'])
                if old:
                    case['original'] = old['original']
                cases.append(case)
    assert len(cases) == 1197, len(cases)
    return cases, sum(bool(c['original']) for c in cases)


def find_s8_reference_file():
    if S8_REFERENCE_CSV is not None:
        path = Path(S8_REFERENCE_CSV).expanduser().resolve()
        if not path.is_file():
            raise FileNotFoundError('S8_REFERENCE_CSV does not exist: ' + str(path))
        return path
    parents = (BASE_DIR, BASE_DIR.parent, BASE_DIR.parent.parent)
    relative = (
        'results_fig8_S9_V20261124/fig8_s9_raw.csv',
        'app/results_fig8_S9_V20261124/fig8_s9_raw.csv',
        'results_fig8_S9_MainV7_route_aligned/fig8_s9_raw.csv',
        'app/results_fig8_S9_MainV7_route_aligned/fig8_s9_raw.csv',
        'fig8_s9_raw.csv',
        'fig8_s9_raw(2).csv',
        'results_fig8_S9/fig8_s9_raw.csv',
        'results_fig8_S9/fig8_s9_raw(2).csv',
        'app/results_fig8_S9/fig8_s9_raw.csv',
        'results_fig8_V20261108/fig8_s9_raw.csv',
    )
    for folder in parents:
        for name in relative:
            candidate = folder / name
            if candidate.is_file():
                return candidate.resolve()
    return None

def laplace_transform(z,N,beta):
    val=mp.power(mp.pi,mp.mpf(N)/2)/(mp.power(2,N)*z**(mp.mpf(N)/2+1))
    zroot=mp.sqrt(z)
    for b in beta:
        if b: val*=mp.erfc(-b*zroot)
    return val

def inverse_laplace(c,dps,method,abs_beta=False):
    with mp.workdps(dps):
        b=make_beta(c['N'],c['support'],c['r'],c['kind'])
        if abs_beta: b=[abs(x) for x in b]
        val=mp.invertlaplace(lambda z:laplace_transform(z,c['N'],b),mp.mpf(1),method=method)
        if not mp.isfinite(val): raise ArithmeticError('nonfinite inverse-Laplace result')
        return +val

def read_reference(c,args):
    old=c['original']
    ref=old.get('independent_reference') or old.get('independent_volume')
    status=old.get('independent_reference_status') or old.get('reference_status')
    disagreement=old.get('ref_internal_max_rel') or old.get('max_internal_rel_disagreement') or old.get('ref_internal_max_rel_disagreement')
    
    if args.reference_source!='recompute' and ref and status and boolish(status):
        with mp.workdps(args.ref_high+10):
            val=number(ref)
            if val>0 and mp.isfinite(val):
                return val,'PASS_CSV',fmt(number(disagreement),22) if disagreement else ''
    if args.reference_source=='csv':
        return mp.nan,'UNVERIFIED_NO_CSV_REFERENCE',''
    de_low=inverse_laplace(c,args.ref_low,'dehoog')
    ta_low=inverse_laplace(c,args.ref_low,'talbot')
    de_high=inverse_laplace(c,args.ref_high,'dehoog')
    ta_high=inverse_laplace(c,args.ref_high,'talbot')
    with mp.workdps(args.ref_high+12):
        if de_high<=0 or ta_high<=0: return de_high,'UNVERIFIED_NONPOSITIVE',''
        ds=[abs(de_low-de_high)/abs(de_high),abs(ta_low-ta_high)/abs(ta_high),abs(de_high-ta_high)/abs(de_high)]
        bound=mp.pi**(mp.mpf(c['N'])/2)/mp.gamma(1+mp.mpf(c['N'])/2)
        passed=max(ds)<mp.mpf(args.reference_tol) and 0<de_high<bound and 0<ta_high<bound
        return +de_high,'PASS_RECOMPUTED' if passed else 'UNVERIFIED_DISAGREE',fmt(max(ds),25)

def get_float64_archive(c):
    old=c['original']
    for k in ('strict_Hybrid_value','hybrid_strict_value','Hybrid_strict_stability_checked',
              'strict_Hybrid_value','Hybrid_value','original_Hybrid_value'):
        if str(old.get(k,'')).strip(): return old[k]
    return ''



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

def grouped_signed_multiplicity(s,negative_count,m):
    positive_count=s-negative_count
    return sum(((-1)**j)*math.comb(negative_count,j)*math.comb(positive_count,m-j)
               for j in range(max(0,m-positive_count),min(m,negative_count)+1))

def evaluate_high_precision(c,dps,ref,args):
    start=time.perf_counter()
    N,s=c['N'],c['support']
    mode='grouped'  
    equal_coefficients.cache_clear()  
    with mp.workdps(dps):
        beta=make_beta(N,s,c['r'],c['kind'])
        low=LowRoutes()
        terms=[kappa(N)/mp.power(2,N)]
        maxK=0
        total_tail=mp.mpf(0)
        tailok=True
        n_groups=1
        amp=abs(beta[0])
        negative_count=sum(1 for v in beta[:s] if v<0)
        for m in range(1,s+1):
            p=mp.mpf(N-m)/2
            mult=grouped_signed_multiplicity(s,negative_count,m)
            
            
            unsigned_beta=[amp]*m
            K=0
            if m>=4 and int(p)!=p:
                factor=mp.mpf(math.comb(s,m))*kappa(N-m)/mp.power(2,N-m)*amp**m
                K,ok=choose_K(m,p,amp*amp,factor,ref,args,max(1,s-3))
                tailok &= ok
                total_tail += factor*fa_tail_bound(K,p,m*amp*amp)
                maxK=max(maxK,K)
            representative=mp_subset_term(N,unsigned_beta,p,low,True,K)
            terms.append(mult*representative)
            n_groups+=1
        
        
        tailok=bool(tailok and total_tail/abs(ref)<=mp.mpf(args.tail_relative))
        U=mp.fsum(terms)
        elapsed=time.perf_counter()-start
        return {'value':+U,'time':elapsed,'mode':mode,'maxK':maxK,
                'tail_abs':+total_tail,'tail_rel':+total_tail/abs(ref),
                'tail_ok':tailok,'term_count':2**s,'groups':n_groups}

def append_csv(path,headers,rows):
    with open(path,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=headers,extrasaction='ignore');w.writeheader();w.writerows(rows)

def parse_rows(path):
    if not path.exists():return {}
    with open(path,encoding='utf-8-sig',newline='') as f:
        return {(x['case_id'],int(x['digits'])):x for x in csv.DictReader(f)}

def describe_ref(c,ref,status,args):
    if not status.startswith('PASS'):return mp.nan,mp.nan
    if c['kind'] in ('equal','anisotropic'):
        return mp.mpf(1),mp.mpf(0)
    old=c['original']
    prior=old.get('positive_displacement_volume_HP') or old.get('positive_displacement_hybrid_value')
    
    
    if old.get('positive_displacement_volume_HP'):
        with mp.workdps(args.ref_high+8):
            pos=number(old['positive_displacement_volume_HP'])
            if pos>0 and mp.isfinite(pos):return +pos,+mp.log10(pos/abs(ref))
    with mp.workdps(args.ref_high):
        pos=inverse_laplace(c,args.ref_high,'dehoog',abs_beta=True)
        return +pos,+mp.log10(pos/abs(ref))

def evaluate_case(c,args):
    ref,status,disagree=read_reference(c,args)
    if not status.startswith('PASS'):
        return ref,status,disagree,mp.nan,mp.nan
    pos,logchi=describe_ref(c,ref,status,args)
    return ref,status,disagree,pos,logchi

def generate_summary(rows):
    groups=defaultdict(list)
    for x in rows:
        groups[(int(x['N']),int(x['support']),x['kind'],int(x['digits']),x['mode'])].append(x)
    out=[]
    for key,v in sorted(groups.items()):
        n,s,kind,dps,mode=key
        completed=[r for r in v if r['precision_recovery_status']=='PASS']
        
        
        valid=[r for r in v if r['reference_status'].startswith('PASS')
               and r['rel_error']!=''
               and r['precision_recovery_status'] in ('PASS','NONPHYSICAL','TAIL_BUDGET_UNMET')]
        errs=[float(x['rel_error']) for x in valid if x['rel_error']!='']
        seconds=[float(x['elapsed_seconds']) for x in completed if x['elapsed_seconds']!='']
        orders=[int(x['max_FA_order']) for x in completed if x['max_FA_order']!='']
        out.append(dict(N=n,support=s,kind=kind,digits=dps,mode=mode,
            n_cases=len(v),n_reference_pass=sum(x['reference_status'].startswith('PASS') for x in v),
            n_success=len(completed),
            **{'n_target_'+q:sum(boolish(x['target_'+q]) for x in valid) for q in ('1e-6','1e-8','1e-10')},
            median_relative_error=fmt(statistics.median(errs),18) if errs else '',
            max_relative_error=fmt(max(errs),18) if errs else '',
            median_log10_relative_error=fmt(statistics.median(math.log10(max(e,1e-300)) for e in errs),12) if errs else '',
            median_seconds=fmt(statistics.median(seconds),12) if seconds else '',
            median_max_FA_order=fmt(statistics.median(orders),12) if orders else '',
            n_tail_budget_unmet=sum(x['precision_recovery_status']=='TAIL_BUDGET_UNMET' for x in v),
            n_nonphysical=sum(x['precision_recovery_status']=='NONPHYSICAL' for x in v),
            n_nonfinite_or_failed=sum(x['precision_recovery_status']=='ERROR' for x in v)))
    return out

def generate_wide(rows,digits):
    groups=defaultdict(dict)
    for r in rows:
        groups[r['case_id']][int(r['digits'])]=r
    out=[]
    for cid,vals in sorted(groups.items()):
        first=next(iter(vals.values()))
        x={k:first.get(k,'') for k in ('case_id','N','support','r','kind','reference','reference_status',
                                        'float64_value_archived','float64_rel_error_archived',
                                        'log10_cancellation_condition','heuristic_digits_for_1e-10')}
        for d in digits:
            v=vals.get(d,{})
            for src,target in [('volume','volume'),('rel_error','relerr'),('log10_rel_error','log10err'),('log10_rel_error_plot_floor','log10err_floor'),
                               ('elapsed_seconds','seconds'),('max_FA_order','Kfa'),
                               ('FA_tail_rel_bound','tailrel'),('target_1e-10','reach1e10'),
                               ('precision_recovery_status','status')]:
                x[f'{target}_d{d}']=v.get(src,'')
        out.append(x)
    return out

def mp_beta_display(c,args):
    with mp.workdps(max(args.ref_high,max(int(x) for x in args.digits.split(',') if x.strip()))):
        return make_beta(c['N'],c['support'],c['r'],c['kind'])

def evaluate_repeated(c,dps,ref,args):
    """Repeated *same-mode* work precision measurements, median elapsed time.

    Each evaluation invokes equal_coefficients.cache_clear(), so a call includes
    rebuilding the series coefficient table at the requested digits.  It does
    NOT time the historical double-precision Hybrid implementation.
    """
    trials=[evaluate_high_precision(c,dps,ref,args) for _ in range(TIMING_REPEATS)]
    first=trials[0].copy()
    first['time']=statistics.median(t['time'] for t in trials)
    for test in trials[1:]:
        if (test['value'] != first['value'] or
            test['tail_ok'] != first['tail_ok'] or
            test['maxK'] != first['maxK']):
            raise ArithmeticError('Nonrepeatable same-mode high-precision evaluation')
    return first


def _safe_number(value):
    try:
        number_value=float(value)
        return number_value if math.isfinite(number_value) else None
    except (TypeError,ValueError,OverflowError):
        return None


def _verified(row):
    return str(row.get('reference_status','')).startswith('PASS')


def _valid(row):
    """Strict target attainment: independent ref + tail + positive volume."""
    return (_verified(row) and
            row.get('precision_recovery_status','')=='PASS' and
            _safe_number(row.get('rel_error')) is not None)


def _median(values):
    xs=[x for x in values if x is not None and math.isfinite(x)]
    return statistics.median(xs) if xs else ''


def generate_jcs_tables(rows,digits,output_dir):
    """Origin-ready diagnostics; no numerical evaluations and no benchmark mutation.

    Denominators are explicit; target success requires independent reference
    and the FA exact-arithmetic tail-budget condition. No failed/censored case
    is silently assigned finite speedup or a fictitious relative error.
    """
    rows=list(rows)
    bycase=defaultdict(dict)
    for item in rows:
        bycase[item['case_id']][int(item['digits'])]=item
    baseline=digits[0]
    methods={
        '1e-6':'target_1e-6',
        '1e-8':'target_1e-8',
        '1e-10':'target_1e-10',
    }

    
    sweep=[]
    for d in digits:
        v=[z[d] for z in bycase.values() if d in z]
        paired=[(z[baseline],z[d]) for z in bycase.values()
                if baseline in z and d in z and _valid(z[baseline]) and _valid(z[d])]
        overhead=[]
        for a,b in paired:
            ta,tb=_safe_number(a.get('elapsed_seconds')),_safe_number(b.get('elapsed_seconds'))
            if ta is not None and tb is not None and ta>0:overhead.append(tb/ta)
        valid=[r for r in v if _valid(r)]
        rec=dict(digits=d, mode=EVALUATION_MODE,
                 n_expected=len(bycase),n_recorded=len(v),
                 n_reference_pass=sum(_verified(r) for r in v),
                 n_valid=len(valid),
                 n_tail_unmet=sum(r.get('precision_recovery_status')=='TAIL_BUDGET_UNMET' for r in v),
                 n_computation_errors=sum(r.get('precision_recovery_status')=='ERROR' for r in v),
                 median_log10_error=_median([_safe_number(r.get('log10_rel_error')) for r in valid]),
                 median_log10_error_ref_floor=_median([_safe_number(r.get('log10_rel_error_plot_floor')) for r in valid]),
                 median_seconds=_median([_safe_number(r.get('elapsed_seconds')) for r in valid]),
                 n_paired_baseline=len(overhead),
                 median_same_mode_time_ratio_vs_d16=_median(overhead),
                 n_reference_resolution_limited=sum(boolish(r.get('reference_resolution_limited')) for r in valid))
        for target,field in methods.items():
            n=sum(boolish(r.get(field)) for r in valid)
            short=target.replace('1e-','e')
            rec['n_reaching_'+short]=n
            rec['success_fraction_of_all_'+short]=n/len(bycase) if bycase else ''
            rec['success_fraction_of_verified_'+short]=n/sum(_verified(r) for r in v) if sum(_verified(r) for r in v) else ''
        sweep.append(rec)

    
    by_radius=defaultdict(list)
    for records in bycase.values():
        for d,r in records.items():by_radius[(round(float(r['r']),8),d)].append(r)
    radius=[]
    for (r,d),v in sorted(by_radius.items()):
        valid=[row for row in v if _valid(row)]
        rec=dict(r=r,digits=d,n_expected=len({z['case_id'] for z in v}),
                 n_reference_pass=sum(_verified(row) for row in v),n_valid=len(valid),
                 median_log10_error_ref_floor=_median([_safe_number(x.get('log10_rel_error_plot_floor')) for x in valid]))
        for target,field in methods.items():
            short=target.replace('1e-','e')
            reached=sum(boolish(x.get(field)) for x in valid)
            rec['n_reaching_'+short]=reached
            rec['success_fraction_all_'+short]=reached/rec['n_expected'] if rec['n_expected'] else ''
        radius.append(rec)

    
    min_dps=[]
    for cid,recs in sorted(bycase.items()):
        refrow=recs.get(baseline) or next(iter(recs.values()))
        rec=dict(case_id=cid,N=refrow['N'],support=refrow['support'],r=refrow['r'],
                 kind=refrow['kind'],log10_cancellation_condition=refrow.get('log10_cancellation_condition',''),
                 n_precisions_measured=len(recs),reference_status=refrow.get('reference_status',''),
                 mode=EVALUATION_MODE)
        for target,field in methods.items():
            short=target.replace('1e-','e')
            reached=[d for d,x in recs.items() if _valid(x) and boolish(x.get(field))]
            rec['minimum_tested_digits_'+short]=min(reached) if reached else ''
            rec['reached_by_max_digits_'+short]=int(bool(reached)) if len(recs)==len(digits) else ''
        min_dps.append(rec)

    
    by_support=defaultdict(list)
    for records in bycase.values():
        for d,r in records.items():by_support[(int(r['N']),int(r['support']),d)].append(r)
    support=[]
    for (n,s,d),v in sorted(by_support.items()):
        valid=[z for z in v if _valid(z)]
        rec=dict(N=n,support=s,digits=d,n_radius=len(v),n_verified=sum(_verified(z) for z in v),
                 n_valid=len(valid),median_log10_error_ref_floor=_median([_safe_number(z.get('log10_rel_error_plot_floor')) for z in valid]))
        for target,field in methods.items():
            short=target.replace('1e-','e')
            k=sum(boolish(z.get(field)) for z in valid)
            rec['n_reaching_'+short]=k
            rec['fraction_reaching_'+short]=k/len(v) if v else ''
        support.append(rec)

    for name,data in (
        ('fig9_jcs_precision_by_digits.csv',sweep),
        ('fig9_jcs_precision_by_radius.csv',radius),
        ('fig9_jcs_min_digits_per_geometry.csv',min_dps),
        ('fig9_jcs_precision_by_support.csv',support),
    ):
        if data:
            append_csv(output_dir/name,list(data[0].keys()),data)
    print('Fig9 JCS Origin tables:',len(sweep),'digit rows,',
          len(radius),'radius-by-digit rows,',len(min_dps),'geometries,',
          len(support),'support-by-digit rows',flush=True)


# Paper note: Perform symmetry-grouped multiprecision study; main Fig. 12.
def main():
    if TIMING_REPEATS < 1:raise ValueError('TIMING_REPEATS must be >= 1')
    if not DIGITS or min(DIGITS) < 12 or max(DIGITS) > 200:
        raise ValueError('DIGITS must be between 12 and 200')
    if any(int(x) != x for x in DIGITS) or len(set(DIGITS)) != len(DIGITS):
        raise ValueError('DIGITS must be distinct integers')
    if not (REFERENCE_DPS_LOW >= 35 and REFERENCE_DPS_HIGH >= REFERENCE_DPS_LOW + 10):
        raise ValueError('Invalid independent-reference precision settings')
    if EVALUATION_MODE != 'grouped':
        raise ValueError('This full-grid negative-equal IDE protocol uses grouped mode only')
    if REFERENCE_SOURCE not in ('auto', 'csv', 'recompute'):
        raise ValueError('Invalid reference source')
    if not (0 < mp.mpf(FA_TAIL_RELATIVE_BUDGET) < 1):
        raise ValueError('Invalid FA tail relative budget')
    if FA_MAX_TOTAL_DEGREE < 8:
        raise ValueError('FA_MAX_TOTAL_DEGREE must be >= 8')
    digits = tuple(sorted(int(x) for x in DIGITS))
    source = find_s8_reference_file()
    if EXPORT_ONLY:
        path=RESULTS/'precision_recovery_raw.csv'
        if not path.is_file():raise FileNotFoundError('No checkpoint for EXPORT_ONLY: '+str(path))
        old=parse_rows(path)
        rows=list(old.values())
        append_csv(RESULTS/'precision_recovery_summary.csv', SUMMARY_COLUMNS, generate_summary(rows))
        wide=generate_wide(rows,digits)
        append_csv(RESULTS/'precision_recovery_plot.csv',list(wide[0].keys()) if wide else [],wide)
        generate_jcs_tables(rows,digits,RESULTS)
        print('Derived tables rebuilt from existing precision_recovery_raw.csv; no numerical evaluations performed.',flush=True)
        return
    cases, archived_count = build_complete_s8_grid(source)
    if REFERENCE_SOURCE == 'csv' and archived_count != len(cases):
        raise RuntimeError(
            f'Latest S9 CSV covers only {archived_count}/{len(cases)} JCS risk geometries; '
            'provide the complete independent-reference fig8_s9_raw.csv.')
    args = SimpleNamespace(
        input=str(source) if source else '', digits=','.join(str(d) for d in digits),
        mode=EVALUATION_MODE,
        ref_low=REFERENCE_DPS_LOW, ref_high=REFERENCE_DPS_HIGH,
        reference_tol=REFERENCE_AGREEMENT_TOL, reference_source=REFERENCE_SOURCE,
        tail_relative=FA_TAIL_RELATIVE_BUDGET,
        support_tail_divisor=SUPPORT_TAIL_DIVISOR, kmax=FA_MAX_TOTAL_DEGREE
    )
    RESULTS.mkdir(parents=True, exist_ok=True)
    rawpath = RESULTS / 'precision_recovery_raw.csv'
    manifest = RESULTS / 'precision_recovery_protocol.json'
    meta = dict(version=VERSION,source=str(source) if source else '',
                source_sha256=sha256_file(source) if source else 'internally-generated-S8-grid',
                n_geometries=len(cases),digits=list(digits),mode=EVALUATION_MODE,
                ref_low=args.ref_low,ref_high=args.ref_high,
                reference_tol=args.reference_tol,reference_source=args.reference_source,
                tail_relative=args.tail_relative,kmax=args.kmax,
                support_tail_divisor=args.support_tail_divisor,
                timing_repeats=TIMING_REPEATS)
    if FRESH:
        for name in ('precision_recovery_raw.csv','precision_recovery_summary.csv',
                     'precision_recovery_plot.csv','precision_recovery_protocol.json',
                     'fig9_jcs_precision_by_digits.csv','fig9_jcs_precision_by_radius.csv',
                     'fig9_jcs_min_digits_per_geometry.csv','fig9_jcs_precision_by_support.csv'):
            (RESULTS / name).unlink(missing_ok=True)
    if manifest.exists():
        if json.loads(manifest.read_text(encoding='utf-8')) != meta:
            raise RuntimeError('Settings/input changed since checkpoint. Use a new RESULTS directory, '
                               'or set FRESH=True to restart deliberately.')
    elif rawpath.exists():
        raise RuntimeError('Checkpoint CSV is present without protocol metadata')
    else:
        manifest.write_text(json.dumps(meta,indent=2,ensure_ascii=False),encoding='utf-8')

    saved = parse_rows(rawpath)
    valid_keys = {(c['case_id'], d) for c in cases for d in digits}
    if set(saved) - valid_keys:
        raise RuntimeError('Checkpoint contains rows outside the selected full grid / DIGITS')
    print(f'JSC precision recovery | {len(cases)} negative-equal geometries '
          f'x {len(digits)} digits = {len(valid_keys)} results', flush=True)
    print('Results:',RESULTS,flush=True)
    print('Independent S8 source:',str(source) if source else '(none: recompute by inverse Laplace)',flush=True)
    print('Archived S8 geometry rows:', archived_count,flush=True)
    print('Previously saved:',len(saved),' remaining:',len(valid_keys)-len(saved),flush=True)
    if source is None and REFERENCE_SOURCE == 'csv':
        raise FileNotFoundError('REFERENCE_SOURCE=csv but no fig8_s9_raw.csv was found')
    if source is None and REFERENCE_SOURCE == 'auto':
        print('WARNING: No precomputed S8 CSV detected. All independent references will be recomputed; '
              'this can be substantially more expensive than the Hybrid calculation.',flush=True)
    for idx, c in enumerate(cases,1):
        remaining = [d for d in digits if (c['case_id'],d) not in saved]
        if not remaining: continue
        print(f'[{idx}/{len(cases)}] {c["case_id"]}',flush=True)
        previous = next((saved[(c['case_id'],d)] for d in digits
                         if (c['case_id'],d) in saved and saved[(c['case_id'],d)].get('reference_status','').startswith('PASS')
                         and saved[(c['case_id'],d)].get('reference')), None)
        if previous is not None:
            with mp.workdps(args.ref_high + 15):
                ref = mp.mpf(previous['reference'])
                status = previous['reference_status']
                disagreement = previous.get('reference_max_disagreement','')
                pos = number(previous.get('positive_reference',''))
                logchi = number(previous.get('log10_cancellation_condition',''))
                if not mp.isfinite(pos) or not mp.isfinite(logchi):
                    pos,logchi=describe_ref(c,ref,status,args)
        else:
            try:
                ref,status,disagreement,pos,logchi=evaluate_case(c,args)
            except Exception as exc:
                print(f'  Independent reference ERROR: {exc}',flush=True)
                ref,status,disagreement,pos,logchi=mp.nan,'UNVERIFIED_REFERENCE_ERROR',str(exc),mp.nan,mp.nan
        oldvalue = get_float64_archive(c)
        with mp.workdps(args.ref_high+5):
            olderr=(abs(number(oldvalue)-ref)/abs(ref) if oldvalue and status.startswith('PASS') else mp.nan)
        for d in remaining:
            row = {k:'' for k in RAW_COLUMNS}
            row.update(protocol=VERSION,case_id=c['case_id'],N=c['N'],support=c['support'],
                       r=c['r'],kind=c['kind'],digits=d,
                       reference=fmt(ref,62) if status.startswith('PASS') else '',
                       reference_status=status,reference_max_disagreement=disagreement,
                       float64_value_archived=oldvalue,
                       float64_rel_error_archived=fmt(olderr,25) if mp.isfinite(olderr) else '',
                       positive_reference=fmt(pos,62) if mp.isfinite(pos) else '',
                       log10_cancellation_condition=fmt(logchi,22) if mp.isfinite(logchi) else '',
                       log10_eps64_times_condition=fmt(logchi+mp.log10(mp.mpf(2)**(-52)),22) if mp.isfinite(logchi) else '',
                       **{'heuristic_digits_for_1e-10':(int(mp.ceil(logchi))+10 if mp.isfinite(logchi) else '')},
                       beta=json.dumps([fmt(b,35) for b in mp_beta_display(c,args)]))
            try:
                if not status.startswith('PASS'):
                    raise ArithmeticError('Independent reference is not validated')
                info=evaluate_repeated(c,d,ref,args)
                with mp.workdps(args.ref_high+15):
                    err=abs(info['value']-ref)/abs(ref)
                row.update(mode=info['mode'],volume=fmt(info['value'],max(20,d+5)),
                           rel_error=fmt(err,36),log10_rel_error=log10_positive(err),
                           log10_rel_error_plot_floor=log10_positive(max(err,number(disagreement)))
                           if disagreement and number(disagreement)>0 else log10_positive(err),
                           reference_resolution_limited=int(bool(disagreement) and number(disagreement)>0 and err<number(disagreement)),
                           abs_error=fmt(err*abs(ref),35),elapsed_seconds=fmt(info['time']),
                           max_FA_order=info['maxK'],FA_tail_abs_bound=fmt(info['tail_abs'],25),
                           FA_tail_rel_bound=fmt(info['tail_rel'],25),
                           FA_tail_budget_met=int(info['tail_ok']),
                           term_count_structural=info['term_count'],evaluated_term_groups=info['groups'],
                           precision_recovery_status=('TAIL_BUDGET_UNMET' if not info['tail_ok']
                                                      else 'NONPHYSICAL' if info['value']<=0
                                                      else 'PASS'),
                           **{'target_'+e:int(err<=threshold and info['value']>0)
                              if info['tail_ok'] else '' for e,threshold in TARGETS})
                print(f'  digits={d:>3} relerr={fmt(err,8):>16} '
                      f'K={info["maxK"]:<4} t={info["time"]:.3f}s {row["precision_recovery_status"]}',flush=True)
            except Exception as exc:
                row.update(precision_recovery_status='ERROR',error=f'{type(exc).__name__}: {exc}')
                print(f'  digits={d:>3} ERROR {row["error"]}',flush=True)
            saved[(c['case_id'],d)] = row
            
            tmp=rawpath.with_suffix('.csv.tmp')
            append_csv(tmp,RAW_COLUMNS,[saved[k] for k in sorted(saved)])
            tmp.replace(rawpath)
        
        rows=list(saved.values())
        append_csv(RESULTS/'precision_recovery_summary.csv',SUMMARY_COLUMNS,generate_summary(rows))
        wide=generate_wide(rows,digits)
        append_csv(RESULTS/'precision_recovery_plot.csv',list(wide[0].keys()) if wide else [],wide)
        generate_jcs_tables(saved.values(),digits,RESULTS)
    
    rows=list(saved.values())
    append_csv(RESULTS/'precision_recovery_summary.csv',SUMMARY_COLUMNS,generate_summary(rows))
    wide=generate_wide(rows,digits)
    append_csv(RESULTS/'precision_recovery_plot.csv',list(wide[0].keys()) if wide else [],wide)
    generate_jcs_tables(saved.values(),digits,RESULTS)
    print(f'DONE: {len(saved)} / {len(valid_keys)} rows',flush=True)
    print('Output CSVs: precision_recovery_raw.csv, precision_recovery_summary.csv, '
          'precision_recovery_plot.csv',flush=True)


if __name__ == '__main__':
    main()
