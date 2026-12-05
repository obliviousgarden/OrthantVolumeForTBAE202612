# Purpose: Summarize guarded terminating G2 pair routes for display.
# Paper: Main Secs. 6.3, 7.6; Fig. 4, Fig. 5.
"""Human-readable actual route telemetry (distinct from structural Fig. 5 preview).

These descriptions only use counters returned by the production Hybrid engine.
They do not infer that a numerical fallback occurred from an analytic route map.
"""
from __future__ import annotations


# Paper note: Report terminating G_{2,p} pairs and guards; main Sec. 7.6.
def even_s3_pair_telemetry(info: dict, n: int, s: int) -> dict | None:
    """Return actual even-N/s=3 pair route fields, or None if not applicable."""
    if n < 6 or n % 2 or s != 3:
        return None
    if not info or 's3_fast_G2_pairs' not in info:
        return {
            'raw': 's3_fast_G2_pairs=N/A; s3_G2_fallback_to_FA=N/A',
            'description': 'No Hybrid float64 execution details available; run Compute, Verify or Benchmark.',
            'count': None,
            'fallback': None,
        }
    fast = int(info['s3_fast_G2_pairs'])
    fallback = bool(info.get('s3_G2_fallback_to_FA', False))
    if fallback:
        description = ('Fast elementary G2 recurrence attempted, then the cancellation guard '
                       'replaced all three m=2 pairs with terminating F_A^(2).')
    elif fast == 3:
        description = 'All three m=2 pairs evaluated by fast elementary G2 recurrence.'
    elif fast == 0:
        description = ('All three m=2 pairs evaluated directly by terminating F_A^(2) '
                       '(sign-conditioned selection).')
    else:
        description = f'{fast} of three m=2 pairs retained the fast G2 recurrence.'
    return {
        'raw': f's3_fast_G2_pairs={fast}; s3_G2_fallback_to_FA={fallback}',
        'description': description,
        'count': fast,
        'fallback': fallback,
    }
