# Purpose: Regression tests for published calculator inputs, routes, numerical status, and GUI presentation.
# Paper: Main Sec. 11; Figs. 4-5, 13.
"""V3.4 default example must be self-consistent and run the original algorithms."""
import unittest
from pathlib import Path
import xml.etree.ElementTree as ET
from orthant_volume_tool.core.geometry import physical_geometry, route_preview
from orthant_volume_tool.benchmark.comparison import compare, RunOptions

ROOT=Path(__file__).resolve().parents[1]

class DefaultDemoTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        root=ET.parse(ROOT/'gui/main_window.ui').getroot()
        cls.widgets={w.get('name'):w for w in root.iter('widget')}

    def val(self,name,prop,tag):
        widget=self.widgets[name]
        element=next(p for p in widget.findall('property') if p.get('name')==prop)
        return element.find(tag).text

    def test_ui_selected_input_is_physical_ellipsoid(self):
        self.assertEqual(self.val('comboGeometry','currentIndex','number'),'1')
        self.assertEqual(self.val('tabGeometryInput','currentIndex','number'),'1')
        self.assertEqual(self.val('spinDimension','value','number'),'6')
        self.assertEqual(self.val('editCenter','text','string'),'0.4, -0.2, 0.8, 0, 0, 0')
        self.assertEqual(self.val('editSemiaxes','text','string'),'2, 1, 4, 1, 1, 1')
        self.assertEqual(self.val('editDisplacement','plainText','string'),'0.2, -0.2, 0.2, 0, 0, 0')
        self.assertEqual(self.val('comboAccuracy','currentIndex','number'),'1')
        self.assertEqual(self.val('comboWorkingPrecision','currentIndex','number'),'3')
        self.assertEqual(self.val('checkHybrid','checked','bool'),'true')
        self.assertEqual(self.val('checkAono','checked','bool'),'true')
        self.assertEqual(self.val('spinRepeats','value','number'),'3')

    def test_derived_geometry_and_fig5_route(self):
        g=physical_geometry([.4,-.2,.8,0,0,0],[2,1,4,1,1,1],[1]*6,kind='ellipsoid')
        self.assertEqual(g.beta,(.2,-.2,.2,0.,0.,0.))
        self.assertEqual(g.scale,8.)
        d=g.descriptors()
        self.assertEqual(d['s'],3)
        self.assertEqual(d['negative_count'],1)
        self.assertEqual(d['rho_NT'],0)
        self.assertAlmostEqual(d['rho_minus'],.2,places=14)
        self.assertEqual(d['rho_anis'],0)
        pr=route_preview(g.beta)
        self.assertIn('P + J(1D)',pr['route_preview'])
        self.assertIn('fast recurrence',pr['route_note'])
        self.assertEqual(pr['term_counts']['generic_FA_terms'],0)

    def test_integrated_verify_three_pass(self):
        g=physical_geometry([.4,-.2,.8,0,0,0],[2,1,4,1,1,1],[1]*6,kind='ellipsoid')
        out=compare(g,RunOptions(epsilon=1e-8,hybrid=True,aono=True,
            include_grouped_high_precision=True,grouped_dps=32,
            reference_policy='auto',aono_max_terms=2**16,
            scan_aono_cutoff=True,timing=False))
        self.assertTrue(out.reference.eligible_for_target_check)
        self.assertEqual(len(out.methods),3)
        for m in out.methods:
            self.assertEqual(m.status,'reference_pass',m.method+' '+str(m.notes))
            self.assertAlmostEqual(m.physical_volume,8*m.volume,delta=1e-12)
        self.assertAlmostEqual(out.methods[0].volume,0.09693522354438476,delta=1e-12)
        self.assertEqual(out.methods[1].extra['aono_resource']['terms'],256)
        self.assertEqual(out.methods[0].extra['hybrid_info']['s3_fast_G2_pairs'],3)

    def test_startup_only_analyzes(self):
        src=(ROOT/'gui/main_window.py').read_text(encoding='utf8')
        self.assertIn('self.analyze()\n        self._set_status(',src)
        self.assertNotIn('self.launch(\'benchmark\')',src.split('def __init__(',1)[1].split('def w(',1)[0])

if __name__=='__main__':unittest.main()
