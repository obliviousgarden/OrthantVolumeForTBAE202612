# Purpose: Warm-up and median wall-clock timing helper.
# Paper: Main Sec. 10; Eq. \ref{eq:validation_speedup}; Supplementary S5.
"""Warm-up / batch / median per-evaluation wall-clock timing."""
from __future__ import annotations
from dataclasses import dataclass
import statistics
import time
from collections.abc import Callable

@dataclass(frozen=True)
class Timing:
    median_s:float
    minimum_s:float
    maximum_s:float
    n_repeats:int
    batch_size:int
    sample_times_s:tuple[float,...]


# Paper note: Warm-up plus repeated median evaluation timing; Supplementary S5.
def time_solver(solver:Callable[[],float], *, repeats:int=5,
                target_batch_s:float=0.006,max_batch:int=128) -> Timing:
    if not 1<=repeats<=100:raise ValueError('repeats must be within 1..100')
    solver()  
    start=time.perf_counter_ns();solver()
    pilot=max((time.perf_counter_ns()-start)*1e-9,1e-9)
    batch=max(1,min(max_batch,int(target_batch_s/pilot)))
    times=[]
    for _ in range(repeats):
        start=time.perf_counter_ns()
        for j in range(batch):solver()
        times.append((time.perf_counter_ns()-start)*1e-9/batch)
    return Timing(statistics.median(times),min(times),max(times),repeats,batch,tuple(times))
