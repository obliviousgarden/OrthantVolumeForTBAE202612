# Purpose: Regression tests for published calculator inputs, routes, numerical status, and GUI presentation.
# Paper: Main Sec. 11; Figs. 4-5, 13.
"""Headless regression tests, using the app.rar kernels' known outputs.

Run: cd <project-parent> && python -m unittest discover -s orthant_volume_tool/tests -v
"""
from __future__ import annotations
import csv
import math
import tempfile
import unittest
from pathlib import Path
from orthant_volume_tool.core.geometry import (
    normalized_geometry,physical_geometry,geometry_descriptors,route_preview,
)
from orthant_volume_tool.core.hybrid import (
    hybrid_value,hybrid_detailed,HybridOptions,HYBRID_ROUTE_PROTOCOL,
)
from orthant_volume_tool.core.aono import aono_value,aono_cutoff_scan
from orthant_volume_tool.core.engines.aono import aono_fourier_orthant
from orthant_volume_tool.core.hybrid import grouped_high_precision_value
from orthant_volume_tool.core.engines.grouped_precision import GroupedPrecisionLimit
from orthant_volume_tool.core.reference import (
    high_precision_low_support_reference,get_reference,
)
from orthant_volume_tool.benchmark.comparison import compare,RunOptions
from orthant_volume_tool.benchmark.export import export_csv

class GeometryTests(unittest.TestCase):
    def test_center(self):
        d=geometry_descriptors([0,0,0])
        self.assertEqual(d['s'],0)
        self.assertEqual(d['rho_NT'],0)
        self.assertEqual(d['rho_minus'],0)
        self.assertEqual(d['rho_anis'],0)

    def test_equal_anisotropy(self):
        b=[0.4,0.4,0.4,0.4]
        self.assertAlmostEqual(geometry_descriptors(b)['rho_anis'],0.0,places=12)
        d=geometry_descriptors([0.7,0.1,0.05,0])
        self.assertGreater(d['rho_anis'],0.5)
        self.assertLessEqual(d['rho_anis'],d['r'])

    def test_negative_radius(self):
        d=geometry_descriptors([-0.3,0.4,0.0])
        self.assertAlmostEqual(d['rho_minus'],0.3)
        self.assertEqual(d['s'],2)

    def test_affine(self):
        a=physical_geometry([0.2,-0.15,0],[2.0,1.0,1.5],[1,-1,1])
        self.assertEqual(a.beta,(0.1,0.15,0))
        self.assertAlmostEqual(a.scale,3.0)
        self.assertEqual(a.kind,'ellipsoid')

    def test_exclusion(self):
        with self.assertRaises(ValueError):normalized_geometry([1,0])
        with self.assertRaises(ValueError):normalized_geometry([float('nan')])
        with self.assertRaises(ValueError):physical_geometry([0.1,0.1],[1,-1])

class KernelTests(unittest.TestCase):
    def test_original_protocol_marker(self):
        self.assertIn('20261124',HYBRID_ROUTE_PROTOCOL)

    def test_analytic_center(self):
        for N in (1,2,3,4,6):
            b=[0.0]*N
            expected=(math.pi**(N/2)/math.gamma(N/2+1))/(2**N)
            self.assertAlmostEqual(hybrid_value(b,HybridOptions()),expected,places=13)

    def test_reference_vs_hybrid(self):
        for b in ([0.2,-0.3],[-0.4,-0.3,0,0],[0.4,0,0,0],[-0.45,-0.7,0,0,0]):
            reference=high_precision_low_support_reference(b,dps=40)
            self.assertTrue(reference.eligible_for_target_check)
            v=hybrid_value(b,HybridOptions())
            self.assertLess(abs(v-reference.value)/reference.value,1e-10)

    def test_even_s3_fast_and_original_pair(self):
        v,info=hybrid_detailed([0.2,-0.3,0.4,0,0,0],HybridOptions())
        self.assertGreater(v,0)
        self.assertEqual(info['s3_fast_G2_pairs'],3)
        self.assertFalse(info['s3_G2_fallback_to_FA'])
        v2,info2=hybrid_detailed([0.2,-0.3,-0.4,0,0,0],HybridOptions())
        self.assertGreater(v2,0)
        self.assertEqual(info2['s3_fast_G2_pairs'],0)
        self.assertEqual(info2['evaluated_generic_FA_terms'],0)

    def test_aono_low_dim(self):
        v=aono_value([0.2,-0.3],128)
        self.assertTrue(math.isfinite(v))
        self.assertGreater(v,0)

class BenchmarkTests(unittest.TestCase):
    def test_reference_off_does_not_claim_accuracy(self):
        r=compare(normalized_geometry([0.2,-0.3,0.4,0,0,0]),
                  RunOptions(reference_policy='off',timing=False,chi_diagnostic=True,
                             aono_terms=64,scan_aono_cutoff=False))
        self.assertIsNone(r.reference.value)
        self.assertTrue(all(x.status=='unverified' for x in r.methods))
        self.assertIsNone(r.methods[0].relative_error)
        self.assertIsNone(r.methods[0].speedup_HA)
        self.assertGreaterEqual(r.methods[0].cancellation,1)

    def test_low_support_reference_and_export(self):
        r=compare(normalized_geometry([0.2,-0.3]),
                  RunOptions(reference_policy='required',epsilon=1e-10,
                             hybrid=True,aono=False,timing=False))
        self.assertEqual(r.methods[0].status,'reference_pass')
        self.assertIsNotNone(r.methods[0].relative_error)
        with tempfile.TemporaryDirectory() as td:
            path=export_csv(r,Path(td)/'test.csv')
            with path.open(newline='') as f:
                rows=list(csv.DictReader(f))
            self.assertEqual(len(rows),3)
            self.assertEqual([r['method'] for r in rows],
                             ['REF de Hoog','REF Talbot','Hybrid float64'])
            self.assertTrue(all(r['reference_full_u'] for r in rows[:2]))
            self.assertEqual(rows[-1]['status'],'reference_pass')

    def test_ellipsoid_scale(self):
        geom=physical_geometry([0.2,0.1],[2,1],[1,1],kind='ellipsoid')
        result=compare(geom,RunOptions(aono=False,reference_policy='off',timing=False,
                 chi_diagnostic=False))
        self.assertAlmostEqual(result.methods[0].physical_volume,
                               result.methods[0].volume*2,places=15)

    def test_qmc_is_not_reference_certificate(self):
        ref=get_reference([0.1,0.2,0.3],policy='qmc',qmc_power=8,qmc_scrambles=2)
        self.assertEqual(ref.kind,'qmc_approximate')
        self.assertFalse(ref.eligible_for_target_check)


class UpgradeTests(unittest.TestCase):
    def test_chunked_aono_matches_source(self):
        for N in (2,6,12):
            beta=[0.25,-0.2]+[0.01]*(N-2)
            for K in (32,257,8192):
                original=aono_fourier_orthant(beta,n_terms=K)
                for chunk in (N*8,32768):
                    v=aono_value(beta,K,chunk)
                    self.assertLess(abs(original-v),2e-12*max(1,abs(original)))

    def test_chunk_budget_is_not_total_fourier_budget(self):
        beta=[0.2,-0.3,0.01,0.03]
        v=aono_value(beta,2**17,max_array_elements=1024)
        self.assertTrue(math.isfinite(v))
        self.assertAlmostEqual(v,aono_fourier_orthant(beta,n_terms=2**17),places=12)

    def test_grouped_matches_independent_reference(self):
        beta=[-0.9/math.sqrt(6)]*6
        
        ref=2.471124773200772e-7
        v,info=grouped_high_precision_value(beta,digits=32,reference=ref,
                                    tail_relative='1e-40',max_order=1200)
        self.assertLess(abs(v-ref)/ref,1e-10)
        self.assertTrue(info['FA_tail_budget_met'])
        self.assertGreater(info['max_FA_order'],0)
        self.assertEqual(info['evaluated_term_groups'],7)
        self.assertEqual(info['term_count_structural'],64)

    def test_grouped_rejects_anisotropic_without_unsafe_grouping(self):
        with self.assertRaises(GroupedPrecisionLimit):
            grouped_high_precision_value([0.3,-0.4,0,0],digits=32)

    def test_grouped_row_and_user_resource_budget(self):
        b=[-0.2,-0.2,-0.2,0,0,0]
        r=compare(normalized_geometry(b),RunOptions(hybrid=False,aono=False,
                 include_grouped_high_precision=True,grouped_dps=24,
                 reference_policy='off',timing=False,grouped_max_order=100))
        self.assertEqual(r.methods[0].status,'unverified')
        self.assertIn('grouped',r.methods[0].method)
        self.assertIn('K_used=',r.methods[0].tail_check)
        self.assertEqual(r.methods[0].extra['grouped_info']['precision_digits'],24)
        r2=compare(normalized_geometry([0.2]*6),RunOptions(hybrid=True,aono=False,
                   reference_policy='off',timing=False,max_subset_terms=4))
        self.assertEqual(r2.methods[0].status,'error')
        self.assertIn('Subset work cap',r2.methods[0].notes)
        r3=compare(normalized_geometry([0.2]*6),RunOptions(hybrid=True,aono=False,
                   reference_policy='off',timing=False,max_subset_terms=128))
        self.assertNotEqual(r3.methods[0].status,'error')

    def test_low_dimension_direct_route_ignores_subset_cap(self):
        
        
        geom=normalized_geometry([0.25,0.2,0.1,-0.1])
        result=compare(geom,RunOptions(hybrid=True,aono=False,
                 reference_policy='off',timing=False,max_subset_terms=1))
        self.assertNotEqual(result.methods[0].status,'error')

    def test_aono_cutoff_reports_actual_budget(self):
        b=[0.2,-0.3]
        ref=high_precision_low_support_reference(b,dps=35).value
        msgs=[]
        result=aono_cutoff_scan(b,ref,1e-10,max_terms=1024,
                    max_array_elements=128,progress=msgs.append)
        self.assertTrue(msgs)
        self.assertEqual(result['max_chunk_elements'],128)
        self.assertLessEqual(result['terms'],1024)

if __name__=='__main__':unittest.main()
