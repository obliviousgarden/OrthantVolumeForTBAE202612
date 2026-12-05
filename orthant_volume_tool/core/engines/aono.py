# Purpose: Numerical Fourier-Fresnel and chunked Aono solver kernels.
# Paper: Main Sec. 10; Figs. 10-11.

from __future__ import annotations

import math
from typing import Sequence

import numpy as np
from scipy import special

from .utils import kappa, validate_beta

def _aono_fresnel_CS(x: np.ndarray | float):
    
    r"""
    Aono convention:
      C_A(x) = int_0^x cos(t^2) dt,
      S_A(x) = int_0^x sin(t^2) dt.

    SciPy convention:
      C_S(z) = int_0^z cos(pi t^2/2) dt,
      S_S(z) = int_0^z sin(pi t^2/2) dt.

    Conversion:
      C_A(x) = sqrt(pi/2) C_S(x sqrt(2/pi)),
      S_A(x) = sqrt(pi/2) S_S(x sqrt(2/pi)).
    """
    z = np.asarray(x) * math.sqrt(2.0 / math.pi)
    S_scipy, C_scipy = special.fresnel(z)
    scale = math.sqrt(math.pi / 2.0)
    return scale * C_scipy, scale * S_scipy


# Paper note: Fourier-Fresnel baseline solver; main Sec. 10 and Fig. 10.
def aono_fourier_fresnel(
    lower: Sequence[float],
    upper: Sequence[float],
    *,
    n_terms: int = 256,
) -> float:
    
    r"""
    Aono--Nguyen Fourier-series / Fresnel representation for

      Vol(Ball_N(1) intersection prod_j [a_j,b_j]).

    Let
      ell = sum_j max(a_j^2,b_j^2).

    If ell <= 1, the entire box is inside the unit ball:
      V = prod_j (b_j-a_j).

    If ell > 1:
      V = prod_j(b_j-a_j) *
          [
            1/2
            - sum_j(a_j^2+b_j^2+a_j b_j)/(3 ell)
            + 1/ell
            + (1/pi) Im sum_{k>=1}
                Phi(-2 pi k/ell)/k * exp(2 pi i k/ell)
          ],

    where
      Phi(omega)
      = prod_j
          {
            [C(b_j sqrt|omega|)-C(a_j sqrt|omega|)]
            + i sgn(omega)
              [S(b_j sqrt|omega|)-S(a_j sqrt|omega|)]
          }
          / [(b_j-a_j)sqrt|omega|].

    The exact formula is an infinite series.
    n_terms controls the numerical truncation.

    For the orthant problem:
      a_i = -beta_i,
      b_i = 1,
      ell = N  (because |beta_i|<1).
    """
    lower = np.asarray(lower, dtype=float)
    upper = np.asarray(upper, dtype=float)

    if lower.shape != upper.shape or lower.ndim != 1:
        raise ValueError("lower and upper must be same-length 1D arrays.")
    if np.any(upper <= lower):
        raise ValueError("Need upper_i > lower_i.")
    if n_terms < 1:
        raise ValueError("n_terms must be positive.")

    widths = upper - lower
    box_volume = float(np.prod(widths))

    ell = float(np.sum(np.maximum(lower**2, upper**2)))

    if ell <= 1.0 + 1e-15:
        return box_volume

    base = (
        0.5
        - float(np.sum(lower**2 + upper**2 + lower * upper))
        / (3.0 * ell)
        + 1.0 / ell
    )

    
    k = np.arange(1, n_terms + 1, dtype=float)
    omega = -2.0 * math.pi * k / ell
    root = np.sqrt(np.abs(omega))

    
    arg_upper = root[:, None] * upper[None, :]
    arg_lower = root[:, None] * lower[None, :]

    Cb, Sb = _aono_fresnel_CS(arg_upper)
    Ca, Sa = _aono_fresnel_CS(arg_lower)

    numerator = (
        (Cb - Ca)
        + 1j * np.sign(omega)[:, None] * (Sb - Sa)
    )
    denominator = widths[None, :] * root[:, None]
    
    Phi = np.prod(numerator / denominator, axis=1)

    series = np.sum(
        Phi / k
        * np.exp(2j * math.pi * k / ell)
    )

    return box_volume * (
        base
        + series.imag / math.pi
    )




# Paper note: Memory-bounded Fourier-Fresnel computation; main Sec. 10.
def aono_fourier_fresnel_chunked(
    lower: Sequence[float], upper: Sequence[float], *,
    n_terms: int = 256, max_chunk_elements: int = 262_144,
) -> float:
    """Exact same truncated Aono Fourier--Fresnel representation, chunked in k.

    `max_chunk_elements` is a K*N *per-chunk* memory budget, not a
    maximum Fourier cutoff.  Each temporary array has at most ceil(B/N)*N
    entries.  Chunk partial sums use math.fsum for stable assembly.
    """
    lower=np.asarray(lower,dtype=float)
    upper=np.asarray(upper,dtype=float)
    if lower.ndim!=1 or upper.shape!=lower.shape or lower.size<1:
        raise ValueError('lower and upper must be equal nonempty 1-D arrays')
    if np.any(upper<=lower): raise ValueError('All upper_i must exceed lower_i')
    if not 1<=int(n_terms): raise ValueError('n_terms must be positive')
    N=lower.size
    if int(max_chunk_elements)<N:
        raise ValueError('Aono chunk budget must allow at least N elements')
    chunk=max(1,int(max_chunk_elements)//N)
    widths=upper-lower
    box_volume=float(np.prod(widths))
    ell=float(np.sum(np.maximum(lower**2,upper**2)))
    if ell<=1+1e-15:return box_volume
    base=(0.5-float(np.sum(lower**2+upper**2+lower*upper))/(3*ell)+1/ell)
    series_imag=[]
    for lo in range(1,int(n_terms)+1,chunk):
        hi=min(int(n_terms)+1,lo+chunk)
        k=np.arange(lo,hi,dtype=float)
        omega=-2*math.pi*k/ell
        root=np.sqrt(np.abs(omega))
        Cb,Sb=_aono_fresnel_CS(root[:,None]*upper[None,:])
        Ca,Sa=_aono_fresnel_CS(root[:,None]*lower[None,:])
        numerator=(Cb-Ca)+1j*np.sign(omega)[:,None]*(Sb-Sa)
        Phi=np.prod(numerator/(widths[None,:]*root[:,None]),axis=1)
        
        partial=(Phi/k*np.exp(2j*math.pi*k/ell)).imag
        series_imag.append(float(np.sum(partial)))
    return float(box_volume*(base+math.fsum(series_imag)/math.pi))


def aono_fourier_orthant_chunked(beta: Sequence[float], *, n_terms: int = 256,
                                  max_chunk_elements: int = 262_144) -> float:
    beta=validate_beta(beta)
    return aono_fourier_fresnel_chunked(-beta,np.ones_like(beta),
        n_terms=n_terms,max_chunk_elements=max_chunk_elements)

# Paper note: Orthant-volume wrapper for Aono; main Sec. 10.
def aono_fourier_orthant(
    beta: Sequence[float],
    *,
    n_terms: int = 256,
) -> float:
    
    """
    Aono Fourier benchmark for the same orthant geometry.

    Mapping:
      lower_i = -beta_i,
      upper_i = 1.
    """
    beta = validate_beta(beta)
    return aono_fourier_fresnel(
        -beta,
        np.ones_like(beta),
        n_terms=n_terms,
    )


def aono_erf_leading(
    lower: Sequence[float],
    upper: Sequence[float],
) -> float:
    
    r"""
    First (fast) term of the Aono--Nguyen Laguerre/erf representation:

      V_erf^(0)
      = kappa_N / 2^N
        prod_j [
          erf(b_j sqrt((N+2)/2))
          - erf(a_j sqrt((N+2)/2))
        ].

    This is an approximation, not the full exact infinite series.
    """
    lower = np.asarray(lower, dtype=float)
    upper = np.asarray(upper, dtype=float)

    if lower.shape != upper.shape or lower.ndim != 1:
        raise ValueError("lower and upper must be same-length 1D arrays.")
    if np.any(upper <= lower):
        raise ValueError("Need upper_i > lower_i.")

    N = lower.size
    scale = math.sqrt((N + 2.0) / 2.0)

    return (
        kappa(N)
        / (2.0 ** N)
        * float(
            np.prod(
                special.erf(upper * scale)
                - special.erf(lower * scale)
            )
        )
    )


def aono_erf_orthant(beta: Sequence[float]) -> float:
    
    r"""
    Orthant specialization:

      U_erf^(0)(beta)
      = kappa_N / 2^N
        prod_i [
          erf(s_N) + erf(s_N beta_i)
        ],
      s_N = sqrt((N+2)/2).
    """
    beta = validate_beta(beta)
    return aono_erf_leading(-beta, np.ones_like(beta))

