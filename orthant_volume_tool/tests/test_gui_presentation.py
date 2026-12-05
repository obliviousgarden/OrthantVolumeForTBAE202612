# Purpose: Regression tests for published calculator inputs, routes, numerical status, and GUI presentation.
# Paper: Main Sec. 11; Figs. 4-5, 13.
"""Headless status/color and column-sizing regressions for the Designer GUI.

These tests don't need PySide6; the Windows UI should still be smoke-tested.
"""
import unittest
from pathlib import Path
from orthant_volume_tool.gui.table_style import (
    COLUMN_WIDTHS, STATUS_PALETTE, method_short_name, status_appearance,
)
from orthant_volume_tool.core.geometry import normalized_geometry
from orthant_volume_tool.benchmark.comparison import RunOptions, compare


class StatusPaletteTests(unittest.TestCase):
    def test_required_statuses_use_different_colors(self):
        colors = [status_appearance(x)[0] for x in (
            'reference_pass', 'reference_fail', 'unavailable', 'unverified')]
        self.assertEqual(len(colors), 4)
        self.assertNotEqual(colors[0], colors[1])
        self.assertNotEqual(colors[1], colors[2])
        self.assertTrue(all(x.startswith('#') for x in colors))

    def test_every_rendered_backend_status_has_a_palette_entry(self):
        statuses = ('reference_pass','reference_fail','unverified','invalid',
                    'nonconverged','unavailable','error','not_run')
        for value in statuses:
            self.assertIn(value, STATUS_PALETTE)
        self.assertIn('not a failed result', status_appearance('unavailable')[1].lower())

    def test_narrow_method_and_wider_key_metrics(self):
        self.assertEqual(len(COLUMN_WIDTHS), 8)
        for i in (1, 5, 6):
            self.assertGreater(COLUMN_WIDTHS[i], COLUMN_WIDTHS[0])
        self.assertEqual(method_short_name('Aono Fourier-Fresnel'),'Aono')
        self.assertEqual(method_short_name('Hybrid grouped 32 dps'),'Grouped 32 dps')
        self.assertEqual(method_short_name('Raw-subset mpmath 75 dps'),'Raw MP 75 dps')

    def test_presentation_is_wired_to_table(self):
        source = (Path(__file__).parents[1] / 'gui' / 'main_window.py').read_text()
        self.assertIn('status_appearance(visual_status)', source)
        self.assertIn('if j == 4', source)
        self.assertIn('table.setColumnWidth(i, width)', source)
        self.assertIn('QtWidgets.QHeaderView.Interactive', source)


class StatusIntegrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.beta = normalized_geometry([0.2, -0.3])

    def test_pass_and_fail_with_same_geometry(self):
        r = compare(self.beta, RunOptions(epsilon=1e-10, reference_policy='required',
                     hybrid=True, aono=True, aono_terms=16, scan_aono_cutoff=False,
                     timing=False, chi_diagnostic=False))
        self.assertEqual([m.status for m in r.methods], ['reference_pass','reference_fail'])

    def test_not_applicable_is_not_fail(self):
        r = compare(normalized_geometry([0.12,-0.18,0.26,0.34,0,0,0]),
                    RunOptions(hybrid=False,aono=False,include_grouped_high_precision=True,
                               reference_policy='off',timing=False))
        self.assertEqual(r.methods[0].status,'unavailable')
        self.assertIn('equal', r.methods[0].notes)

    def test_unverified_without_reference(self):
        r = compare(self.beta, RunOptions(reference_policy='off',hybrid=True,aono=False,
                                         timing=False,chi_diagnostic=False))
        self.assertEqual(r.methods[0].status,'unverified')

if __name__ == '__main__':
    unittest.main()
