# Purpose: Regression tests for published calculator inputs, routes, numerical status, and GUI presentation.
# Paper: Main Sec. 11; Figs. 4-5, 13.
"""V3.7: compact route labels and auxiliary REF display policy."""
import unittest
from pathlib import Path
import xml.etree.ElementTree as ET
from orthant_volume_tool.core.geometry import route_preview, physical_geometry
from orthant_volume_tool.gui.table_style import presentation_status, status_appearance
from orthant_volume_tool.benchmark.comparison import RunOptions, compare

ROOT=Path(__file__).resolve().parents[1]

class CompactLabels(unittest.TestCase):
    def test_no_duplicated_fig_label_for_every_route_family(self):
        betas = [[0.,0.,0.], [0.2,-0.3], [0.2,0.,0.,0.],
                 [0.2,-0.2,0.2,0.], [0.2,-0.2,0.2,0.,0.],
                 [0.2,-0.2,0.2,0.,0.,0.],
                 [0.12,-0.18,0.20,0.16,-0.09,0.]]
        for b in betas:
            with self.subTest(beta=b):
                r=route_preview(b)
                self.assertNotIn('(Fig. 5)',r['route_preview'])
                self.assertNotIn('Fig. 4:',r['term_summary'])
                self.assertNotIn('(Fig. 5)',r['term_summary'])
    def test_routes_still_present_count_and_classification(self):
        route=route_preview([0.12,-0.18,0.20,0.16,-0.09,0.])
        self.assertEqual(route['route_key'],'subset_even')
        self.assertEqual(route['term_summary'],'Psi=0 | P=15 | J=10 | F_A=1')

class ReferenceDisplay(unittest.TestCase):
    def test_grouped_remains_pass_or_fail_not_ref(self):
        grouped='Hybrid grouped 32 dps'
        for status in ('reference_pass', 'reference_fail', 'unverified',
                       'unavailable', 'nonconverged'):
            for eligible in (True, False):
                self.assertEqual(presentation_status(grouped,status,
                    independent_reference_eligible=eligible),status)
        self.assertEqual(status_appearance('reference_agreed')[0],'#16864C')
        self.assertEqual(status_appearance('reference_disagreed')[0],'#C03636')

    def test_default_demo_two_distinct_reference_algorithms(self):
        from orthant_volume_tool.benchmark.reference_rows import reference_display_rows
        geo=physical_geometry([.4,-.2,.8,0,0,0],[2,1,4,1,1,1],[1]*6,kind='ellipsoid')
        out=compare(geo,RunOptions(epsilon=1e-8,hybrid=True,aono=False,
            include_grouped_high_precision=True,grouped_dps=32,
            reference_policy='required',timing=False,chi_diagnostic=False))
        self.assertTrue(out.reference.eligible_for_target_check)
        self.assertEqual(out.reference.kind,'inverse_laplace_crosschecked')
        entries=reference_display_rows(out.reference,geo.scale)
        self.assertEqual([x.method for x in entries],['REF de Hoog','REF Talbot'])
        self.assertEqual([x.status for x in entries],['reference_agreed']*2)
        from orthant_volume_tool.benchmark.reference_rows import reference_status_label
        self.assertEqual([reference_status_label(x.status) for x in entries],['REF. PASS']*2)
        self.assertEqual([x.digits for x in entries],[50]*2)
        for ref_row in entries:
            self.assertAlmostEqual(ref_row.volume,0.09693522354438476,places=13)
            self.assertAlmostEqual(ref_row.physical_volume,8*ref_row.volume,places=13)
            self.assertGreater(len(ref_row.full_volume),30)
        grouped=next(r for r in out.methods if r.method=='Hybrid grouped 32 dps')
        self.assertEqual(grouped.status,'reference_pass')
        self.assertEqual(presentation_status(grouped.method,grouped.status,
            independent_reference_eligible=True),'reference_pass')

    def test_off_and_disagreed_reference_rows(self):
        from orthant_volume_tool.core.reference import ReferenceResult
        from orthant_volume_tool.benchmark.reference_rows import reference_display_rows
        self.assertEqual(reference_display_rows(ReferenceResult(None,'disabled',''),1),())
        ref=ReferenceResult(None,'inverse_laplace_unresolved','numbers did not match',
             reference_methods=(('de Hoog','0.123'),('Talbot','0.124')))
        self.assertEqual([r.status for r in reference_display_rows(ref,2)],
                         ['reference_disagreed']*2)

    def test_reference_status_label_and_color(self):
        from orthant_volume_tool.benchmark.reference_rows import reference_status_label
        self.assertEqual(reference_status_label('reference_agreed'),'REF. PASS')
        self.assertEqual(reference_status_label('reference_disagreed'),'REF. FAIL')
        self.assertEqual(status_appearance('reference_agreed')[0],'#16864C')
        self.assertEqual(status_appearance('reference_disagreed')[0],'#C03636')

    def test_reference_status_is_exported_readably_without_losing_machine_code(self):
        from orthant_volume_tool.benchmark.export import export_csv
        import tempfile,csv
        from pathlib import Path
        geo=physical_geometry([.4,-.2,.8,0,0,0],[2,1,4,1,1,1],[1]*6,kind='ellipsoid')
        out=compare(geo,RunOptions(epsilon=1e-8,hybrid=True,aono=False,
                                   reference_policy='required',timing=False,
                                   chi_diagnostic=False))
        with tempfile.TemporaryDirectory() as temp:
            path=export_csv(out,Path(temp)/'out.csv')
            with path.open(newline='',encoding='utf8') as handle:
                data=list(csv.DictReader(handle))
        self.assertEqual([d['method'] for d in data[:2]],['REF de Hoog','REF Talbot'])
        self.assertEqual([d['status'] for d in data[:2]],['reference_agreed']*2)
        self.assertEqual([d['display_status'] for d in data[:2]],['REF. PASS']*2)
        self.assertEqual(data[2]['display_status'],'PASS')

    def test_gui_has_two_reference_rows_with_method_ref_labels(self):
        s=(ROOT/'gui/main_window.py').read_text(encoding='utf8')
        self.assertIn('reference_display_rows(ref, result.geometry.scale)',s)
        self.assertIn('table.setRowCount(len(ref_rows) + len(rows))',s)
        self.assertIn('reference_row.method',s)
        self.assertIn('reference_row.full_volume',s)
        self.assertIn('reference_row.full_physical_volume',s)
        self.assertNotIn("'aux_reference': 'REF'",s)
        ui=ET.parse(ROOT/'gui/main_window.ui').getroot()
        hint=next(w for w in ui.iter('widget') if w.get('name')=='labelTableHint')
        text=hint.findtext("property[@name='text']/string")
        self.assertIn('REF de Hoog',text)
        self.assertIn('REF Talbot',text)
        self.assertIn('REF. PASS', (ROOT/'gui/main_window.py').read_text(encoding='utf8'))

if __name__=='__main__': unittest.main()
