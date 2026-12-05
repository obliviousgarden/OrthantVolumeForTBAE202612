# Purpose: Export completed method and reference results to CSV.
# Paper: Main Sec. 11; Fig. 13 (Export).
"""Export a flat, auditable CSV of calculator results."""
from __future__ import annotations
import csv
from pathlib import Path
from .comparison import ComparisonResult
from .reference_rows import reference_display_rows, reference_status_label

# Paper note: Export latest computed results; main Fig. 13.
def export_csv(result:ComparisonResult,path:str|Path):
    p=Path(path);p.parent.mkdir(parents=True,exist_ok=True)
    records=[]
    reference_rows=reference_display_rows(result.reference,result.geometry.scale)
    
    
    for ref_row in reference_rows:
        records.append(dict(method=ref_row.method, volume=ref_row.volume,
            physical_volume=ref_row.physical_volume, status=ref_row.status,
            display_status=reference_status_label(ref_row.status),
            reference_full_u=ref_row.full_volume,
            reference_full_v=ref_row.full_physical_volume,
            reference_dps=ref_row.digits))
    for method in result.methods:
        data=method.as_record()
        data.update(reference_full_u='',reference_full_v='',reference_dps='',
                    display_status=({'reference_pass':'PASS','reference_fail':'FAIL',
                        'unverified':'Unverified','unavailable':'N/A',
                        'nonconverged':'No conv.','invalid':'Invalid',
                        'error':'Error','not_run':'Not run'}.get(method.status,method.status)))
        records.append(data)
    for data in records:
        data.update(beta=repr(result.geometry.beta),scale=result.geometry.scale,
                    geometry=result.geometry.kind,
                    reference_kind=result.reference.kind,
                    reference_value=result.reference.value,
                    reference_stderr=result.reference.stderr,
                    reference_disagreement=result.reference.reference_disagreement)
        for k,v in result.descriptors.items():data['geometry_'+k]=v
    if not records:raise ValueError('No results')
    with p.open('w',newline='',encoding='utf8') as f:
        fields=list(dict.fromkeys(k for data in records for k in data))
        writer=csv.DictWriter(f,fieldnames=fields)
        writer.writeheader();writer.writerows(records)
    return p
