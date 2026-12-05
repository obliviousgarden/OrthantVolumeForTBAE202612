# Purpose: Coordinate Hybrid/Aono/reference evaluations and accuracy-matched timing.
# Paper: Main Secs. 10-11; Eq. \ref{eq:validation_speedup}; Fig. 13.
"""Orchestrated solve, diagnostics, independent checks, and speed comparison."""
from __future__ import annotations
from dataclasses import dataclass, field, asdict
from typing import Literal, Callable
import math
import time

from ..core.geometry import Geometry,route_preview
from ..core.hybrid import HybridOptions,hybrid_detailed,hybrid_value,high_precision_raw_value,grouped_high_precision_value
from ..core.aono import aono_value,aono_cutoff_scan,AonoWorkLimit
from ..core.reference import ReferenceResult,get_reference
from ..core.diagnostics import cancellation_indicator,accuracy_assessment
from .timing import time_solver

@dataclass(frozen=True)
class RunOptions:
    epsilon:float=1e-10
    hybrid:bool=True
    aono:bool=True
    aono_terms:int=256
    aono_max_terms:int=65536
    scan_aono_cutoff:bool=True
    reference_policy:str='auto'  
    reference_digits:int=50
    fa_max_order:int=16384
    fa_rtol:float=1e-12
    fa_atol:float=1e-14
    quad_epsrel:float=1e-11
    quad_epsabs:float=1e-12
    repeats:int=5
    timing:bool=True
    chi_diagnostic:bool=True
    include_raw_high_precision:bool=False
    raw_dps:int=50
    qmc_power:int=13
    qmc_scrambles:int=8
    max_subset_terms:int=4096
    aono_chunk_elements:int=262144  
    include_grouped_high_precision:bool=False
    grouped_dps:int=32
    grouped_tail_relative:str='1e-55'
    grouped_max_order:int=16384
    grouped_max_groups:int=128
    raw_max_support:int=8
    raw_max_order:int=384

    def __post_init__(self):
        if not (0<self.epsilon<1):raise ValueError('epsilon must be in (0,1)')
        if not (self.hybrid or self.aono or self.include_raw_high_precision or self.include_grouped_high_precision):
            raise ValueError('Select at least one numerical method')
        if self.aono_terms<1 or self.aono_max_terms<1:
            raise ValueError('Aono cutoffs must be positive')
        if self.aono_chunk_elements<1 or self.max_subset_terms<1 or self.grouped_max_groups<1:
            raise ValueError('Resource budgets must be positive')
        if self.grouped_max_order<16:
            raise ValueError('Grouped max FA order must be at least 16')
        if self.grouped_dps not in (16,24,32,50,75):
            raise ValueError('Unsupported grouped working precision')

@dataclass
class MethodRow:
    method:str
    volume:float|None=None
    physical_volume:float|None=None
    numerical_settings:str=''
    route:str=''
    tail_check:str=''
    cancellation:float|None=None
    cancellation_log10:float|None=None
    relative_error:float|None=None
    status:str='not_run'
    evaluation_median_ms:float|None=None
    total_elapsed_s:float|None=None
    speedup_HA:float|None=None
    measured_speedup_HA:float|None=None
    notes:str=''
    extra:dict=field(default_factory=dict)

    def as_record(self):
        ans=asdict(self)
        ans['extra']=str(self.extra)
        return ans

@dataclass
class ComparisonResult:
    geometry:Geometry
    descriptors:dict
    reference:ReferenceResult
    methods:list[MethodRow]
    route_info:dict
    warnings:list[str]


# Paper note: Fresh geometry, reference, method, and optional timing evaluation; main Fig. 13.
def compare(geometry:Geometry, opts:RunOptions=RunOptions(), *,
            progress:Callable[[str],None]|None=None) -> ComparisonResult:
    progress = progress or (lambda msg: None)
    beta=geometry.beta
    desc=geometry.descriptors()
    routing=route_preview(beta)
    warnings=[]
    hf_opts=HybridOptions(fa_rtol=opts.fa_rtol,fa_atol=opts.fa_atol,
             fa_max_order=opts.fa_max_order,quad_epsrel=opts.quad_epsrel,
             quad_epsabs=opts.quad_epsabs)
    
    progress('Reference: checking independent numerical values (may be slow)...')
    reference=get_reference(beta,opts.reference_policy,dps=opts.reference_digits,
                  qmc_power=opts.qmc_power,qmc_scrambles=opts.qmc_scrambles,
                  target_rel=opts.epsilon)
    credible=reference.value if reference.eligible_for_target_check else None
    if credible is None:
        warnings.append('No independently checkable reference at the requested target; '
                        'reported relative errors and accuracy-matched S may be unavailable.')
    if reference.kind=='qmc_approximate':
        warnings.append('QMC stderr is an approximate cross-check, not a tolerance certificate.')
    rows=[]
    if opts.hybrid:
        progress(f'Hybrid float64: N={desc["N"]}, support={desc["s"]}, subset cap={opts.max_subset_terms:,}')
        start=time.perf_counter()
        row=MethodRow(method='Hybrid float64')
        try:
            if desc['N']>4 and desc['s']>=4 and 2**desc['s']>opts.max_subset_terms:
                raise RuntimeError(f'Subset work cap 2^s={2**desc["s"]:,} exceeds {opts.max_subset_terms:,}; increase max_subset_terms intentionally.')
            value,info=hybrid_detailed(beta,hf_opts)
            row.volume=float(value)
            row.physical_volume=value*geometry.scale
            row.route=str(info['route'])
            
            
            row.tail_check=(
                'No generic nonterminating F_A series (analytic/terminating route)'
                if not info['evaluated_generic_FA_terms'] else
                'Generic F_A: max K=%d, internal converged=%s' % (
                    info['max_FA_order'], info['all_FA_converged']))
            row.numerical_settings=f'FAmax={opts.fa_max_order}, rtol={opts.fa_rtol:g}, subset_cap={opts.max_subset_terms:,}'
            verdict=accuracy_assessment(value,credible,opts.epsilon,
                           bool(info['numerically_usable']))
            row.status=verdict['status'];row.relative_error=verdict['relative_error']
            row.extra={'hybrid_info':info}
            if opts.chi_diagnostic:
                chi=cancellation_indicator(beta,value,hf_opts)
                row.cancellation=chi['chi_ideal_est']
                row.cancellation_log10=chi['log10_chi_ideal_est']
                row.extra['chi_diagnostic']=chi
                if chi['chi_valid'] and chi['log10_chi_ideal_est']>6:
                    warnings.append('Severe signed-subset cancellation exposure; '
                                    'float64 result may be unreliable even if FA converged.')
            if opts.timing:
                timing=time_solver(lambda:hybrid_value(beta,hf_opts),repeats=opts.repeats)
                row.evaluation_median_ms=timing.median_s*1000
                row.extra['timing']=asdict(timing)
        except Exception as exc:
            row.status='error'
            row.notes=f'{type(exc).__name__}: {exc}'
        row.total_elapsed_s=time.perf_counter()-start
        rows.append(row)
    if opts.aono:
        progress(f'Aono: K limit={opts.aono_max_terms:,}, per-chunk KN budget={opts.aono_chunk_elements:,}')
        start=time.perf_counter()
        row=MethodRow(method='Aono Fourier-Fresnel')
        try:
            if opts.scan_aono_cutoff and credible is not None:
                scan=aono_cutoff_scan(beta,credible,opts.epsilon,
                                      max_terms=opts.aono_max_terms,
                                      max_array_elements=opts.aono_chunk_elements,progress=progress)
                if scan['terms'] is None:
                    raise AonoWorkLimit(scan.get('message','no available cutoff'))
                terms=scan['terms'];row.extra['cutoff_scan']=scan
                why = ('First target-reaching cutoff in K=16,32,... sequence' if scan['state']=='matched' else
                       'No target-reaching cutoff; used largest tested K')
                row.notes=why
                row.extra['aono_selection']={
                    'mode':'scan','scan_requested':True,'selected_k':terms,
                    'reason':why,'state':scan['state']}
            else:
                terms=opts.aono_terms
                why = ('No eligible independent reference (Compute skips reference)' if credible is None else
                       'Aono cutoff scan disabled in Advanced settings')
                row.notes='Fixed K: '+why+'.'
                row.extra['aono_selection']={
                    'mode':'fixed','scan_requested':opts.scan_aono_cutoff,
                    'selected_k':terms,'reason':why}
            value=aono_value(beta,terms,opts.aono_chunk_elements)
            row.volume=value;row.physical_volume=value*geometry.scale
            row.numerical_settings=f'K_Aono={terms}, chunk_KN<={opts.aono_chunk_elements:,}'
            row.extra['aono_resource']={'terms':terms,'max_chunk_elements':opts.aono_chunk_elements,
                'chunks':math.ceil(terms/max(1,opts.aono_chunk_elements//len(beta)))}
            row.route='Fourier-Fresnel'
            row.tail_check='Fourier cutoff only; no certified truncation bound'
            verdict=accuracy_assessment(value,credible,opts.epsilon,True)
            row.status=verdict['status'];row.relative_error=verdict['relative_error']
            if opts.timing:
                timing=time_solver(lambda:aono_value(beta,terms,opts.aono_chunk_elements),repeats=opts.repeats)
                row.evaluation_median_ms=timing.median_s*1000
                row.extra['timing']=asdict(timing)
        except Exception as exc:
            row.status='error';row.notes=f'{type(exc).__name__}: {exc}'
        row.total_elapsed_s=time.perf_counter()-start
        rows.append(row)
    if opts.include_raw_high_precision:
        progress(f'Raw-subset mpmath: digits={opts.raw_dps}, support cap={opts.raw_max_support}')
        start=time.perf_counter()
        row=MethodRow(method=f'Raw-subset mpmath {opts.raw_dps} dps')
        try:
            value,info=high_precision_raw_value(beta,target_rel=opts.epsilon,digits=opts.raw_dps,
                     max_support=opts.raw_max_support,max_order=opts.raw_max_order)
            row.volume=value;row.physical_volume=value*geometry.scale
            row.numerical_settings=f'raw dps={opts.raw_dps}, s_cap={opts.raw_max_support}, K_cap={opts.raw_max_order}'
            row.route='High-precision raw subset/FA (not symmetry grouped)'
            row.tail_check=str(info.get('high_precision_status',''))
            verdict=accuracy_assessment(value,credible,opts.epsilon,True)
            row.status=verdict['status'];row.relative_error=verdict['relative_error']
            row.extra={'high_precision_info':info}
            if opts.timing:
                timing=time_solver(lambda:high_precision_raw_value(beta,target_rel=opts.epsilon,
                                digits=opts.raw_dps,max_support=opts.raw_max_support,
                                max_order=opts.raw_max_order),repeats=opts.repeats)
                row.evaluation_median_ms=timing.median_s*1000
                row.extra['timing']=asdict(timing)
        except Exception as exc:
            row.status='unavailable';row.notes=f'{type(exc).__name__}: {exc}'
        row.total_elapsed_s=time.perf_counter()-start
        rows.append(row)
    if opts.include_grouped_high_precision:
        progress(f'Symmetry-grouped mpmath: n_dig={opts.grouped_dps}, max FA K={opts.grouped_max_order}')
        start=time.perf_counter()
        row=MethodRow(method=f'Hybrid grouped {opts.grouped_dps} dps')
        try:
            
            
            kwargs=dict(digits=opts.grouped_dps,reference=credible,
                        tail_relative=opts.grouped_tail_relative,
                        max_order=opts.grouped_max_order,
                        max_groups=opts.grouped_max_groups)
            value,info=grouped_high_precision_value(beta,**kwargs)
            row.volume=float(value);row.physical_volume=value*geometry.scale
            row.route='Fig. 12 symmetry-grouped, exact equal |active beta|'
            row.numerical_settings=(f'grouped n_dig={opts.grouped_dps}, '
                    f'FA_K_max={opts.grouped_max_order}, tail={opts.grouped_tail_relative}')
            row.tail_check=(f'K_used={info["max_FA_order"]}, '
                    f'FA_tail_rel<={info["FA_tail_rel_bound"]}, '
                    f'budget_met={info["FA_tail_budget_met"]}')
            row.cancellation_log10=info['log10_chi_exact_terms']
            if row.cancellation_log10 is not None and row.cancellation_log10<300:
                row.cancellation=10**row.cancellation_log10
            verdict=accuracy_assessment(value,credible,opts.epsilon,
                    bool(info['FA_tail_budget_met']))
            row.status=verdict['status'];row.relative_error=verdict['relative_error']
            row.extra={'grouped_info':info}
            if not info['FA_tail_budget_met']:
                row.notes=('FA tail budget not met under the selected cap; '
                           'increase grouped max order and/or investigate conditioning.')
            if opts.timing:
                timing=time_solver(lambda:grouped_high_precision_value(beta,**kwargs),
                                  repeats=opts.repeats,max_batch=2)
                row.evaluation_median_ms=timing.median_s*1000
                row.extra['timing']=asdict(timing)
        except Exception as exc:
            row.status='unavailable' if type(exc).__name__=='GroupedPrecisionLimit' else 'error'
            row.notes=f'{type(exc).__name__}: {exc}'
        row.total_elapsed_s=time.perf_counter()-start
        rows.append(row)
    h=next((x for x in rows if x.method=='Hybrid float64'),None)
    a=next((x for x in rows if x.method=='Aono Fourier-Fresnel'),None)
    if (h and a and h.evaluation_median_ms and a.evaluation_median_ms):
        ratio=a.evaluation_median_ms/h.evaluation_median_ms
        h.measured_speedup_HA=a.measured_speedup_HA=ratio
        if h.status=='reference_pass' and a.status=='reference_pass':
            h.speedup_HA=a.speedup_HA=ratio
        else:
            warnings.append(f'Measured raw time ratio Aono/Hybrid={ratio:.5g}, '
                            'but no accuracy-matched speedup is certified for these results.')
    progress('Finished; accuracy-matched speedups only reported for passing methods.')
    return ComparisonResult(geometry,desc,reference,rows,routing,warnings)
