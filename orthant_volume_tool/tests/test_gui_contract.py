# Purpose: Regression tests for published calculator inputs, routes, numerical status, and GUI presentation.
# Paper: Main Sec. 11; Figs. 4-5, 13.
"""Regression coverage for GUI structural routing and Designer contract.

These tests run without a local Qt runtime; actual QWidget interaction needs
PySide6 in the user's desktop environment.
"""
from pathlib import Path
import unittest
import xml.etree.ElementTree as ET
from orthant_volume_tool.core.geometry import route_preview


class FigFiveRouteTests(unittest.TestCase):
    def route(self,n,s,negative=0):
        assert negative <= s
        beta=[-.12]*negative+[.12]*(s-negative)+[0.]*(n-s)
        return route_preview(beta)

    def test_direct_and_probability_fallbacks(self):
        self.assertIn('U^(2)',self.route(2,2)['route_preview'])
        self.assertIn('A + B + J',self.route(4,4)['route_preview'])
        self.assertIn('incomplete beta',self.route(4,1)['route_preview'])
        self.assertIn('U_prob',self.route(4,2)['route_preview'])
        self.assertIn('U_prob',self.route(5,2)['route_preview'])
        self.assertIn('U_prob',self.route(6,2)['route_preview'])

    def test_odd_even_generic_FA_threshold(self):
        self.assertIn('Psi + P + rC.',self.route(5,3)['route_preview'])
        self.assertNotIn('F_A',self.route(5,3)['route_preview'])
        self.assertIn('F_A',self.route(5,4)['route_preview'])
        self.assertIn('P + J(1D)',self.route(6,4)['route_preview'])
        self.assertNotIn('F_A',self.route(6,4)['route_preview'])
        self.assertIn('F_A',self.route(6,5)['route_preview'])

    def test_even_s3_guarded_pair(self):
        fast=self.route(6,3,negative=1)
        direct=self.route(6,3,negative=2)
        self.assertIn('fast recurrence',fast['route_note'])
        self.assertIn('via F_A^(2)',direct['route_note'])
        self.assertEqual(direct['term_counts']['generic_FA_terms'],0)

    def test_fig4_not_claimed_for_direct_U(self):
        self.assertIn('Not used',self.route(4,3)['term_summary'])
        self.assertIn('Not used',self.route(10,2)['term_summary'])
        self.assertNotIn('Fig. 4:',self.route(10,4)['term_summary'])


class QtUiContractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        p=Path(__file__).resolve().parents[1] / 'gui' / 'main_window.ui'
        cls.root=ET.parse(p).getroot()
        cls.widgets={w.get('name'):w for w in cls.root.iter('widget')}

    def test_compact_table_and_reference_row_fields(self):
        cols=self.widgets['tableBenchmark'].findall('column')
        names=[''.join(c.itertext()).strip() for c in cols]
        self.assertEqual(names,['Method','U (unit)','V (physical)','Rel. err',
                                'Status','t (ms)','S_H/A','K'])

    def test_collapsed_panels_and_scrolling(self):
        for n in ('panelAdvancedNumerical','panelAdvancedResources',
                  'toggleAdvancedNumerical','toggleAdvancedResources','scrollInputs'):
            self.assertIn(n,self.widgets)

    def test_existing_compute_controls_kept(self):
        for n in ('buttonCompute','buttonVerify','buttonBenchmark','buttonExport',
                  'spinAonoTerms','spinKFaMax','spinMaxSubsets','comboGroupedTail'):
            self.assertIn(n,self.widgets)

if __name__ == '__main__':unittest.main()
