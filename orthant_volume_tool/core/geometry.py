# Purpose: Validate and normalize geometry, evaluate directional descriptors and route previews.
# Paper: Main Secs. 2, 8, 11; Eqs. \ref{eq:tool-rho-negative}, \ref{eq:tool-rho-anis}; Figs. 4-5.
"""Normalization and geometric descriptors of the orthant problem.

Only strictly interior geometries ||beta||_2 < 1 are handled, matching the
manuscript.  rho_anis is an effective anisotropy SCALE, not a Euclidean
geometric distance and is not assumed to predict speed by itself.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Sequence
import numpy as np
from .engines.proposed_hybrid import rho_FA, analytic_structure_counts


@dataclass(frozen=True)
class Geometry:
    beta: tuple[float, ...]
    kind: str = "unit_ball"
    scale: float = 1.0  

    @property
    def N(self) -> int:
        return len(self.beta)

    def descriptors(self) -> dict:
        return geometry_descriptors(self.beta)


# Paper note: Validate interior normalized beta; main Eq. \ref{eq:origin_inside_ball}.
def normalized_geometry(beta: Sequence[float]) -> Geometry:
    arr = np.asarray(beta, dtype=float)
    if arr.ndim != 1 or not (1 <= arr.size <= 256):
        raise ValueError("beta must be a nonempty one-dimensional vector (N<=256).")
    if not np.all(np.isfinite(arr)):
        raise ValueError("beta contains a nonfinite value.")
    if not float(np.linalg.norm(arr)) < 1.0:
        raise ValueError("The manuscript assumes ||beta||_2 < 1.")
    return Geometry(tuple(float(x) for x in arr))


# Paper note: Affine normalize physical ball/ellipsoid; main Secs. 2 and 8.
def physical_geometry(
    center: Sequence[float],
    semiaxes: Sequence[float] | float,
    signs: Sequence[float] | None = None,
    *,
    kind: str = "ellipsoid",
) -> Geometry:
    c = np.asarray(center, dtype=float)
    if c.ndim != 1 or not (1 <= len(c) <= 256) or not np.all(np.isfinite(c)):
        raise ValueError("center must be a finite 1-D vector.")
    if np.isscalar(semiaxes):
        a = np.full(len(c), float(semiaxes))
    else:
        a = np.asarray(semiaxes, dtype=float)
        if a.ndim == 1 and a.size == 1:
            a = np.full(len(c), float(a[0]))
    if a.shape != c.shape or not np.all(np.isfinite(a)) or np.any(a <= 0):
        raise ValueError("semiaxes must be N finite, strictly positive lengths.")
    if kind == "ball" and not np.allclose(a, a[0], rtol=1e-12, atol=0):
        raise ValueError("A ball must have equal semiaxes.")
    if signs is None:
        sigma = np.ones_like(c)
    else:
        sigma = np.asarray(signs, dtype=float)
        if sigma.shape != c.shape or not np.all(np.isin(sigma, (-1.0, 1.0))):
            raise ValueError("orthant signs must consist of N values +1 or -1.")
    b = sigma * c / a
    base = normalized_geometry(b)
    scale = float(np.prod(a))
    if not (math.isfinite(scale) and scale > 0):
        raise ValueError("Semiaxes product underflowed or overflowed float64.")
    return Geometry(base.beta, kind, scale)


# Paper note: Compute rho_minus and rho_anis; main Eqs. \ref{eq:tool-rho-negative}, \ref{eq:tool-rho-anis}.
def geometry_descriptors(beta: Sequence[float]) -> dict:
    a = np.asarray(beta, dtype=float)
    if a.ndim != 1 or len(a) < 1 or not np.all(np.isfinite(a)):
        raise ValueError("beta must be a finite, nonempty one-dimensional vector.")
    n = len(a)
    r2 = float(np.dot(a, a))
    if not r2 < 1.0:
        raise ValueError("||beta||_2 must be below unity.")
    r = math.sqrt(r2)
    s = int(np.count_nonzero(a))  
    rho_neg = math.sqrt(float(np.dot(a[a < 0], a[a < 0])))
    if s <= 1 or r2 == 0:
        rho_anis = 0.0
    else:
        fourth = math.fsum(float(v)**4 for v in a if v != 0)
        anis2 = (s * fourth / r2 - r2) / (s - 1)
        rho_anis = math.sqrt(max(0.0, anis2))
    rho_nt = rho_FA(a, n)
    shape = {
        "N": n, "s": s, "r": r,
        "rho_NT": rho_nt, "rho_minus": rho_neg,
        "rho_anis": rho_anis,
        "rho_NT_over_r": rho_nt/r if r else 0.0,
        "rho_minus_over_r": rho_neg/r if r else 0.0,
        "rho_anis_over_r": rho_anis/r if r else 0.0,
        "negative_count": int(np.count_nonzero(a < 0)),
    }
    return shape


# Paper note: Preview Fig. 5 complete-volume / Fig. 4 subset routes.
def route_preview(beta: Sequence[float]) -> dict:
    """Exact FIG. 5 *structural* routing, distinguished from run-time guards.

    Figure 5 selects the complete-volume representation.  Figure 4 applies
    only to subset routes; numerical fallback choices are made by the solver
    at run time and must not be described as pre-selected by this preview.
    """
    d = geometry_descriptors(beta)
    n, s, neg = d['N'], d['s'], d['negative_count']
    counts = analytic_structure_counts(n, s)
    if n <= 3:
        route = f'U^({n}) elementary'
        label = f'N{n}_elementary'
        note = 'Complete elementary expression; no Fig. 4 subset evaluator.'
    elif s == 0:
        route = 'T_empty = kappa_N / 2^N'
        label = 'centered_exact'
        note = 'Centered volume; no subset evaluator.'
    elif n == 4:
        if s == 1:
            route = 'A elementary -> B (incomplete beta) if guarded'
            label = 'N4_A_to_beta'
            note = 'Primary A; cancellation guard may choose the algebraically equivalent incomplete-beta formula.'
        elif s == 2:
            route = 'A + B elementary -> U_prob if guarded'
            label = 'N4_AB_to_Uprob'
            note = 'Primary A+B; cancellation guard may use nonnegative 1D probability quadrature.'
        else:
            route = 'A + B + J(1D)'
            label = 'N4_ABJ'
            note = 'Complete-volume N=4 one-dimensional J formula; no general subset recursion.'
    elif s == 1:
        route = 'B (incomplete beta)'
        label = 's1_beta'
        note = 'Direct stable one-support probability formula.'
    elif s == 2:
        route = ('Psi + P + rC.' if n % 2 else 'P + rC.') + ' -> U_prob if guarded'
        label = 's2_elementary_to_Uprob'
        note = 'Main route is elementary two-support recurrence; stability guard may choose nonnegative 1D U_prob.'
    else:
        if n % 2:  
            route = 'Psi + P + ' + ('F_A + ' if s >= 4 else '') + 'rC.'
            label = 'subset_odd'
            note = ('Only elementary Psi/P and recurrence terms.' if s == 3 else
                    'Subset terms include generic nonterminating F_A (m>=4).')
        else:  
            route = 'P + J(1D) + ' + ('F_A + ' if s >= 5 else '') + 'rC.'
            label = 'subset_even'
            note = ('Subset terms include generic nonterminating F_A (m>=5).'
                    if s >= 5 else 'No generic nonterminating F_A is required.')
            if s == 3:
                if neg >= 2:
                    note += (' At least two negative active components: compute the three '
                             'terminating m=2 pairs directly via F_A^(2) (Fig. 5 orange alternative).')
                else:
                    note += (' The three terminating m=2 pairs use fast recurrence; '
                             'if the assembly cancellation guard triggers, fall back to equivalent terminating F_A^(2).')
    direct = n <= 4 or s <= 2
    if direct:
        term_summary = 'Not used: direct complete-volume route'
    else:
        term_summary = ('Psi=%d | P=%d | J=%d | F_A=%d' % (
            counts['elementary_Psi_terms'], counts['terminating_polynomial_terms'],
            counts['J_terms'], counts['generic_FA_terms']))
    return {'route_preview': route, 'route_key': label, 'route_note': note,
            'term_counts': counts, 'term_summary': term_summary,
            'fig5_conditional': bool(n >= 6 and n % 2 == 0 and s == 3)}
