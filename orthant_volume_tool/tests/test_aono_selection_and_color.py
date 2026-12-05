# Purpose: Regression tests for published calculator inputs, routes, numerical status, and GUI presentation.
# Paper: Main Sec. 11; Figs. 4-5, 13.
"""Regression checks: K provenance, ranked methods, and auxiliary coloration."""
import unittest
from pathlib import Path
import xml.etree.ElementTree as ET
from orthant_volume_tool.core.geometry import normalized_geometry
from orthant_volume_tool.benchmark.comparison import compare,RunOptions

ROOT=Path(__file__).resolve().parents[1]

class SelectionAndColors(unittest.TestCase):
    def setUp(self):
        self.geom=normalized_geometry([0.2,-0.3])

    def test_scan_chooses_first_matched_k_even_when_equal_to_fixed_default(self):
        r=compare(self.geom,RunOptions(epsilon=1e-8,reference_policy='required',
            aono_terms=256,aono_max_terms=2**16,scan_aono_cutoff=True,
            hybrid=False,aono=True,timing=False))
        row=r.methods[0]
        self.assertEqual(row.extra['aono_selection']['mode'],'scan')
        self.assertEqual(row.extra['aono_resource']['terms'],32768)
        self.assertGreater(len(row.extra['cutoff_scan']['history']),1)

    def test_fixed_k_only_when_scan_disabled(self):
        r=compare(self.geom,RunOptions(epsilon=1e-8,reference_policy='required',
            aono_terms=256,scan_aono_cutoff=False,hybrid=False,aono=True,timing=False))
        row=r.methods[0]
        self.assertEqual(row.extra['aono_selection']['mode'],'fixed')
        self.assertEqual(row.extra['aono_resource']['terms'],256)
        self.assertNotIn('cutoff_scan',row.extra)

    def test_compute_reference_off_uses_fixed_even_with_scan_requested(self):
        r=compare(self.geom,RunOptions(epsilon=1e-8,reference_policy='off',
            aono_terms=128,scan_aono_cutoff=True,hybrid=False,aono=True,timing=False))
        self.assertEqual(r.methods[0].extra['aono_selection']['mode'],'fixed')
        self.assertIn('No eligible independent reference',r.methods[0].notes)

    def test_gui_only_ranks_hybrid_and_aono(self):
        src=(ROOT/'gui/main_window.py').read_text(encoding='utf8')
        self.assertIn("paired_names = {'Hybrid float64', 'Aono Fourier-Fresnel'}",src)
        self.assertIn("auxiliary = row.method.startswith(('Hybrid grouped ', 'Raw-subset mpmath '))",src)
        self.assertIn('color = (gray if auxiliary else',src)
        self.assertIn('Aono K selection:',src)
        self.assertIn("aono_selection['mode'].upper()",src)

    def test_ui_label_explains_fixed_order_and_no_special_pair_row(self):
        root=ET.parse(ROOT/'gui/main_window.ui').getroot()
        names={w.get('name') for w in root.iter('widget')}
        self.assertNotIn('editS3PairExecution',names)
        label=next(w for w in root.iter('widget') if w.get('name')=='labelAonoTerms')
        self.assertIn('fixed K',label.findtext("property[@name='text']/string"))

if __name__=='__main__': unittest.main()
