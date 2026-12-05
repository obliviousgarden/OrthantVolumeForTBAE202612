# Purpose: Regression tests for published calculator inputs, routes, numerical status, and GUI presentation.
# Paper: Main Sec. 11; Figs. 4-5, 13.
"""Route display contract for the selected-routes section of the GUI.

Run: python -m unittest orthant_volume_tool.tests.test_selected_routes -v
No Qt runtime is required; the GUI renders the exact route_preview strings.
"""
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from orthant_volume_tool.core.geometry import route_preview
from orthant_volume_tool.core.hybrid import HybridOptions, hybrid_detailed
from orthant_volume_tool.core.aono import aono_value


class RouteDisplayTests(unittest.TestCase):
    
    CASES = [
        ("centered", 7, [0]*7, ("T_empty",), None),
        ("N2_elementary", 2, [.2,-.3], ("U^(2) elementary",), None),
        ("N4_s1", 4, [.2,0,0,0], ("A elementary", "incomplete beta"), None),
        ("N4_s2", 4, [.2,-.3,0,0], ("A + B elementary", "U_prob"), None),
        ("N4_s3", 4, [.2,-.2,.25,0], ("A + B + J(1D)",), None),
        ("N5_s1", 5, [.2,0,0,0,0], ("B (incomplete beta",), None),
        ("N5_s2", 5, [.2,-.3,0,0,0], ("Psi + P + rC.", "U_prob"), None),
        ("N5_s3", 5, [.2,-.2,.2,0,0], ("Psi + P + rC.",), (3,1,0,0)),
        ("N5_s4", 5, [.2,-.2,.2,.15,0], ("Psi + P + F_A + rC.",), (6,4,0,1)),
        ("N6_s3_fast", 6, [.2,-.2,.2,0,0,0], ("P + J(1D) + rC.",), (0,3,1,0)),
        ("N6_s3_direct", 6, [-.2,-.2,.2,0,0,0], ("P + J(1D) + rC.",), (0,3,1,0)),
        ("N6_s4", 6, [.2,-.2,.2,.1,0,0], ("P + J(1D) + rC.",), (0,7,4,0)),
        ("N6_s5", 6, [.12,-.18,.2,.16,-.09,0], ("P + J(1D) + F_A + rC.",), (0,15,10,1)),
        ("N7_s4", 7, [.12,-.18,.26,.34,0,0,0], ("Psi + P + F_A + rC.",), (6,4,0,1)),
    ]

    def test_route_grid(self):
        for name,n,b,expected,counts in self.CASES:
            with self.subTest(name=name):
                self.assertEqual(len(b), n)
                p=route_preview(b)
                for phrase in expected: self.assertIn(phrase, p['route_preview'])
                if counts is None:
                    self.assertIn('Not used',p['term_summary'])
                else:
                    got=tuple(p['term_counts'][key] for key in (
                        'elementary_Psi_terms', 'terminating_polynomial_terms',
                        'J_terms','generic_FA_terms'))
                    self.assertEqual(got, counts)
                    self.assertNotIn('Fig. 4:',p['term_summary'])

    def test_even_n_s3_notes_and_implemented_pair_branch(self):
        cases=[([.2,-.2,.2,0,0,0], 'fast recurrence', 3),
               ([-.2,-.2,.2,0,0,0], 'directly via F_A^(2)', 0)]
        for b,note,pair_count in cases:
            with self.subTest(beta=b):
                p=route_preview(b)
                self.assertIn(note,p['route_note'])
                self.assertTrue(p['fig5_conditional'])
                self.assertEqual(p['term_counts']['generic_FA_terms'],0)
                _, actual=hybrid_detailed(b, HybridOptions())
                self.assertEqual(actual['s3_fast_G2_pairs'],pair_count)
                self.assertEqual(actual['evaluated_generic_FA_terms'],0)

    def test_qt_default_window_width(self):
        root=ET.parse(Path(__file__).parents[1]/'gui/main_window.ui').getroot()
        rect=root.find('./widget/property[@name="geometry"]/rect')
        self.assertIsNotNone(rect)
        self.assertEqual(int(rect.findtext('width')),1600)
        self.assertEqual(int(rect.findtext('height')),930)

    def test_gui_selected_routes_binds_full_preview(self):
        source=(Path(__file__).parents[1]/'gui/main_window.py').read_text()
        self.assertIn("self.w('editHybridRoute').setText(preview['route_preview'])", source)
        self.assertIn("self.w('editGRoute').setText(preview['term_summary'])", source)
        self.assertIn("'  ' + preview['route_note']", source)

    def test_aono_k16_vs_default_k256(self):
        beta=[.2,-.3]
        exact=0.6286195062837002
        err16=abs(aono_value(beta,16)-exact)/exact
        err256=abs(aono_value(beta,256)-exact)/exact
        self.assertAlmostEqual(err16, 6.8934360853e-4, delta=1e-12)
        self.assertAlmostEqual(err256, 9.2127836605e-6, delta=1e-12)


if __name__ == "__main__":
    unittest.main()
