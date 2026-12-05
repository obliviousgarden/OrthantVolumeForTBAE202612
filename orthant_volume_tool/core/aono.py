# Purpose: Call Aono baseline and scan its Fourier cutoff.
# Paper: Main Sec. 10; Figs. 10-11.
"""Memory-bounded Aono--Nguyen Fourier--Fresnel evaluation and cutoff scan."""
from __future__ import annotations
import math
from .engines.aono import aono_fourier_orthant_chunked

class AonoWorkLimit(RuntimeError):
    pass

# Paper note: Evaluate Fourier-Fresnel baseline at selected cutoff; main Sec. 10.
def aono_value(beta, n_terms=256, max_array_elements=262_144):
    """Compute K terms with a configurable K*N-per-chunk RAM bound.

    Historical argument `max_array_elements` is retained as a compatible alias
    but now means maximum elements PER CHUNK, not a global K*N cutoff.
    """
    k=int(n_terms)
    if k<1: raise ValueError('n_terms must be positive')
    if int(max_array_elements)<len(beta):
        raise AonoWorkLimit(f'Chunk budget {max_array_elements} < N={len(beta)}')
    value=float(aono_fourier_orthant_chunked(beta,n_terms=k,
                       max_chunk_elements=int(max_array_elements)))
    if not math.isfinite(value):raise FloatingPointError('Non-finite Aono result')
    return value

# Paper note: Reference-guided Fourier cutoff search; main Sec. 10, Fig. 13.
def aono_cutoff_scan(beta, reference, epsilon, *, max_terms=65536,
                     max_array_elements=262_144, progress=None):
    """Scan K=16,32,...,K_max; cutoff search excluded from evaluation timing.

    Never converts a non-attaining cutoff into a successful match.
    """
    if max_terms<16:raise ValueError('Aono maximum cutoff must be >=16')
    history=[];k=16
    while k<=max_terms:
        value=aono_value(beta,k,max_array_elements)
        error=abs(value-reference)/abs(reference) if reference else math.inf
        history.append({'terms':k,'value':value,'relative_error':error})
        if progress is not None: progress(f'Aono scan: K={k:,}, relative error={error:.4g}')
        if error<=epsilon:
            return {'terms':k,'value':value,'state':'matched','history':history,
                    'max_chunk_elements':max_array_elements}
        k*=2
    return {'terms':history[-1]['terms'] if history else None,
            'value':history[-1]['value'] if history else None,
            'state':'no_match','history':history,
            'max_chunk_elements':max_array_elements}
