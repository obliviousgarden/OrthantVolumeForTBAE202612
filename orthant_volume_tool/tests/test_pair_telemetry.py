# Purpose: Regression tests for published calculator inputs, routes, numerical status, and GUI presentation.
# Paper: Main Sec. 11; Figs. 4-5, 13.
"""Tests of even N, s=3 executed-pair telemetry and GUI bindings."""
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from orthant_volume_tool.core.hybrid import HybridOptions, hybrid_detailed
from orthant_volume_tool.core.route_telemetry import even_s3_pair_telemetry

ROOT = Path(__file__).resolve().parents[1]


class PairTelemetryTests(unittest.TestCase):
    def test_r10_fast_pairs(self):
        beta = [0.2, -0.2, 0.2, 0, 0, 0]
        _, info = hybrid_detailed(beta, HybridOptions())
        diag = even_s3_pair_telemetry(info, 6, 3)
        self.assertEqual(info['s3_fast_G2_pairs'], 3)
        self.assertFalse(info['s3_G2_fallback_to_FA'])
        self.assertIn('s3_fast_G2_pairs=3', diag['raw'])
        self.assertIn('G2 recurrence', diag['description'])
        self.assertEqual(info['evaluated_generic_FA_terms'], 0)

    def test_r11_direct_pairs(self):
        beta = [-0.2, -0.2, 0.2, 0, 0, 0]
        _, info = hybrid_detailed(beta, HybridOptions())
        diag = even_s3_pair_telemetry(info, 6, 3)
        self.assertEqual(info['s3_fast_G2_pairs'], 0)
        self.assertFalse(info['s3_G2_fallback_to_FA'])
        self.assertIn('s3_fast_G2_pairs=0', diag['raw'])
        self.assertIn('directly by terminating F_A^(2)', diag['description'])
        self.assertEqual(info['evaluated_generic_FA_terms'], 0)

    def test_guard_fallback_not_mislabelled_as_direct(self):
        info = {'s3_fast_G2_pairs': 0, 's3_G2_fallback_to_FA': True}
        diag = even_s3_pair_telemetry(info, 6, 3)
        self.assertTrue(diag['fallback'])
        self.assertIn('cancellation guard', diag['description'])
        self.assertIn('s3_G2_fallback_to_FA=True', diag['raw'])
        self.assertNotIn('sign-conditioned selection', diag['description'])

    def test_outside_applicability(self):
        self.assertIsNone(even_s3_pair_telemetry({}, 5, 3))
        self.assertIsNone(even_s3_pair_telemetry({}, 6, 4))
        self.assertIsNone(even_s3_pair_telemetry({}, 4, 3))

    def test_telemetry_only_in_diagnostic_report(self):
        tree = ET.parse(ROOT / 'gui/main_window.ui').getroot()
        names = {w.get('name') for w in tree.iter('widget')}
        self.assertNotIn('editS3PairExecution', names)
        self.assertNotIn('labelS3PairExecution', names)
        src = (ROOT / 'gui' / 'main_window.py').read_text(encoding='utf8')
        self.assertIn("out.append('    Actual pair counters: ' + pair['raw'])", src)
        self.assertNotIn('editS3PairExecution', src)


if __name__ == '__main__':
    unittest.main()
