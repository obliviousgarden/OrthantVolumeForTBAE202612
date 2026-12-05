# Purpose: Command-line calculation, export, and GUI-launch entry point.
# Paper: Main Sec. 11; Fig. 13.
"""CLI entry point and optional Qt launcher for Orthant Volume Lab.

Run from project parent: python -m orthant_volume_tool.main --help
Or inside this folder: python main.py --help
"""
from __future__ import annotations
import argparse
from dataclasses import asdict
import json
import sys
from pathlib import Path
if not __package__:
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from orthant_volume_tool.core.geometry import normalized_geometry,physical_geometry
from orthant_volume_tool.benchmark.comparison import compare,RunOptions
from orthant_volume_tool.benchmark.export import export_csv


def parse_vector(text):
    try:
        return [float(x.strip()) for x in text.replace(';',',').split(',') if x.strip()]
    except ValueError as exc:
        raise argparse.ArgumentTypeError('Expected comma-separated real values') from exc


def build_parser():
    p=argparse.ArgumentParser(description='Orthant volume calculator and numerical benchmark')
    p.add_argument('--gui',action='store_true',help='Launch PySide6 GUI')
    g=p.add_argument_group('geometry')
    g.add_argument('--beta',type=parse_vector,default=[0.2,-0.3,0.4,0.0,0.0,0.0])
    g.add_argument('--geometry',choices=['unit_ball','ball','ellipsoid'],default='unit_ball')
    g.add_argument('--center',type=parse_vector)
    g.add_argument('--semiaxes',type=parse_vector)
    g.add_argument('--sigma',type=parse_vector)
    s=p.add_argument_group('methods and checks')
    s.add_argument('--method',choices=['both','hybrid','aono','raw','grouped'],default='both')
    s.add_argument('--epsilon',type=float,default=1e-10)
    s.add_argument('--reference',choices=['auto','off','required','qmc','inverse_laplace'],default='auto')
    s.add_argument('--reference-dps',type=int,default=50)
    s.add_argument('--aono-terms',type=int,default=256)
    s.add_argument('--aono-max-terms',type=int,default=4096)
    s.add_argument('--no-aono-scan',action='store_true')
    s.add_argument('--fa-max-order',type=int,default=16384)
    s.add_argument('--max-subsets',type=int,default=4096)
    s.add_argument('--aono-chunk-elements',type=int,default=262144,
                   help='Maximum K*N Fresnel argument entries per chunk, not a K cutoff')
    s.add_argument('--grouped-dps',type=int,choices=[16,24,32,50,75],default=32)
    s.add_argument('--grouped-tail',default='1e-55')
    s.add_argument('--grouped-max-order',type=int,default=16384)
    s.add_argument('--grouped-max-groups',type=int,default=128)
    s.add_argument('--raw-max-support',type=int,default=8)
    s.add_argument('--raw-max-order',type=int,default=384)
    s.add_argument('--raw-dps',type=int,default=50)
    s.add_argument('--no-chi',action='store_true')
    s.add_argument('--no-timing',action='store_true')
    s.add_argument('--repeats',type=int,default=3)
    s.add_argument('--qmc-power',type=int,default=13)
    s.add_argument('--csv',type=Path)
    return p


# Paper note: Dispatch CLI solve or GUI launch; main Sec. 11.
def main(argv=None):
    p=build_parser(); a=p.parse_args(argv)
    if a.gui:
        from orthant_volume_tool.gui.main_window import main as qt_main
        return qt_main()
    if a.geometry=='unit_ball':
        geometry=normalized_geometry(a.beta)
    else:
        if a.center is None or a.semiaxes is None:
            p.error('--center and --semiaxes are required for physical geometry')
        geometry=physical_geometry(a.center,a.semiaxes,a.sigma,kind=a.geometry)
    options=RunOptions(epsilon=a.epsilon,hybrid=a.method in ('both','hybrid'),
                       aono=a.method in ('both','aono'),
                       include_raw_high_precision=a.method=='raw',
                       include_grouped_high_precision=a.method=='grouped',
                       grouped_dps=a.grouped_dps,grouped_tail_relative=a.grouped_tail,
                       grouped_max_order=a.grouped_max_order,
                       grouped_max_groups=a.grouped_max_groups,
                       aono_chunk_elements=a.aono_chunk_elements,
                       raw_max_support=a.raw_max_support,raw_max_order=a.raw_max_order,
                       aono_terms=a.aono_terms,aono_max_terms=a.aono_max_terms,
                       scan_aono_cutoff=not a.no_aono_scan,
                       reference_policy=a.reference,reference_digits=a.reference_dps,
                       fa_max_order=a.fa_max_order,raw_dps=a.raw_dps,
                       repeats=a.repeats,timing=not a.no_timing,
                       chi_diagnostic=not a.no_chi,qmc_power=a.qmc_power,
                       max_subset_terms=a.max_subsets)
    result=compare(geometry,options)
    output={
        'geometry':{'type':geometry.kind,'beta':geometry.beta,'scale':geometry.scale},
        'descriptors':result.descriptors,'route_info':result.route_info,
        'reference':asdict(result.reference),
        'methods':[row.as_record() for row in result.methods],
        'warnings':result.warnings,
    }
    print(json.dumps(output,ensure_ascii=False,indent=2,default=str))
    if a.csv:print('CSV:',export_csv(result,a.csv))
    return 0

if __name__=='__main__':raise SystemExit(main())
