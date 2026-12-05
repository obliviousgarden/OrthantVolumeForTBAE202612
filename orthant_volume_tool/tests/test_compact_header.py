# Purpose: Regression tests for published calculator inputs, routes, numerical status, and GUI presentation.
# Paper: Main Sec. 11; Figs. 4-5, 13.
"""Header display regression test (no GUI dependency)."""
import unittest
from pathlib import Path
import xml.etree.ElementTree as ET


class CompactHeaderTests(unittest.TestCase):
    def test_quick_start_only(self):
        ui = Path(__file__).resolve().parents[1] / "gui" / "main_window.ui"
        root = ET.parse(ui).getroot()
        labels = {w.get("name"): w for w in root.iter("widget") if w.tag == "widget"}
        title = labels["labelTitle"].findtext("property[@name='text']/string")
        quick = labels["labelSubtitle"].findtext("property[@name='text']/string")
        self.assertIn("Orthant Volume", title)
        self.assertTrue(quick.startswith("QUICK START"))
        self.assertEqual(len(quick.splitlines()), 1)
        self.assertLess(len(quick), 120)
        self.assertNotIn("Compute:", quick)
        self.assertNotIn("AONO K", quick)
        self.assertNotIn("DEFAULT DEMO", quick)
        self.assertIn("Verify / Benchmark", quick)


if __name__ == "__main__":
    unittest.main()
