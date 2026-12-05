# Purpose: Qt user interface and button execution orchestration.
# Paper: Main Sec. 11; Fig. 13.
"""Qt Designer GUI for the orthant volume calculator.

The UI is loaded directly from main_window.ui.  Compute/Verify/Benchmark each
launch ONE fresh comparison job; they never call one another or reuse old data.
All numerical calculations remain in the unchanged backend and run off the GUI
thread. REF labels designate the two separate inverse-Laplace numerical
inversions (de Hoog and Talbot); Grouped is a solver whose own status is PASS,
FAIL, etc. Color coding for relative speed is reserved for Hybrid vs Aono.
"""
from __future__ import annotations

import math
import re
import sys
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets, QtUiTools
from ..core.geometry import normalized_geometry, physical_geometry, route_preview
from ..core.route_telemetry import even_s3_pair_telemetry
from ..benchmark.comparison import compare, RunOptions
from ..benchmark.export import export_csv
from ..benchmark.reference_rows import reference_display_rows
from .table_style import COLUMN_WIDTHS, status_appearance, method_short_name, presentation_status


def numbers(text):
    tokens = [x for x in re.split(r'[,;\s]+', text.strip()) if x]
    if not tokens:
        raise ValueError('Enter at least one numeric value.')
    try:
        return [float(x) for x in tokens]
    except ValueError as exc:
        raise ValueError('Use comma-separated numeric values.') from exc


class ComputeWorker(QtCore.QObject):
    completed = QtCore.Signal(object)
    failed = QtCore.Signal(str)
    progress = QtCore.Signal(str)

    def __init__(self, geometry, options):
        super().__init__()
        self.geom = geometry
        self.options = options

    # Paper note: Run fresh comparison in background worker; main Fig. 13.
    @QtCore.Slot()
    def run(self):
        try:
            self.completed.emit(compare(self.geom, self.options, progress=self.progress.emit))
        except Exception as exc:
            self.failed.emit(f'{type(exc).__name__}: {exc}')


class Controller(QtCore.QObject):
    COLUMNS = ('Method', 'U (unit)', 'V (physical)', 'Rel. err',
               'Status', 't (ms)', 'S_H/A', 'K')

    def __init__(self, window):
        super().__init__(window)
        self.win = window
        self.latest = None
        self.worker = None
        self.thread = None
        self.last_action = None
        self.last_options = None
        self._custom_epsilon = 1e-10
        self._connect()
        
        
        
        self.analyze()
        self._set_status('Demo loaded. Geometry/routes previewed; click Verify or Benchmark to run.')

    def w(self, name):
        obj = self.win.findChild(QtCore.QObject, name)
        if obj is None:
            raise RuntimeError(f'Missing widget {name}; check main_window.ui')
        return obj

    def _connect(self):
        self.w('buttonAnalyze').clicked.connect(self.analyze)
        self.w('buttonCompute').clicked.connect(lambda: self.launch('compute'))
        self.w('buttonVerify').clicked.connect(lambda: self.launch('verify'))
        self.w('buttonBenchmark').clicked.connect(lambda: self.launch('benchmark'))
        self.w('buttonExport').clicked.connect(self.export)
        self.w('comboGeometry').currentIndexChanged.connect(self._geometry_changed)
        self.w('comboAccuracy').currentIndexChanged.connect(self._accuracy_changed)
        self.w('comboWorkingPrecision').currentIndexChanged.connect(self._update_resource_summary)
        for resource in ('spinMaxSubsets', 'spinAonoChunkElements'):
            self.w(resource).valueChanged.connect(self._update_resource_summary)
        self.w('checkHybrid').toggled.connect(self._update_resource_summary)
        self.w('checkAono').toggled.connect(self._update_resource_summary)

        
        self.w('panelAdvancedNumerical').setVisible(False)
        self.w('panelAdvancedResources').setVisible(False)
        self.w('toggleAdvancedNumerical').toggled.connect(
            lambda state: self._toggle_advanced('Numerical', state))
        self.w('toggleAdvancedResources').toggled.connect(
            lambda state: self._toggle_advanced('Resources', state))
        self._update_resource_summary()

        table = self.w('tableBenchmark')
        table.setColumnCount(len(self.COLUMNS))
        table.setHorizontalHeaderLabels(self.COLUMNS)
        table.setAlternatingRowColors(True)
        table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        table.setWordWrap(False)
        
        
        
        
        header = table.horizontalHeader()
        header.setStretchLastSection(False)
        header.setMinimumSectionSize(46)
        for i, width in enumerate(COLUMN_WIDTHS):
            header.setSectionResizeMode(i, QtWidgets.QHeaderView.Interactive)
            table.setColumnWidth(i, width)
        header.setToolTip('Drag column borders to resize; full method names are in row tooltips and the report.')
        table.setHorizontalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        table.setToolTip('U=normalized unit-ball volume; V=physical volume; '
                         'S_H/A=t_Aono/t_Hybrid only if both pass the reference check. '
                         'Detailed numerical settings and diagnostics are in the report below.')

        log = self.w('editDiagnostics')
        log.setFont(QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.FixedFont))
        log.setLineWrapMode(QtWidgets.QPlainTextEdit.WidgetWidth)
        self.w('editHybridRoute').setToolTip('Exact Fig. 5 structural route. Run-time guard outcomes are in the diagnostic report.')
        self.w('editGRoute').setToolTip('Fig. 4 subset terms; direct complete-volume formulas do not invoke G subset recursion.')
        self.w('spinAonoTerms').setToolTip(
            'Fixed K is used by Compute (no reference), when Scan is off, or if no eligible reference exists. '
            'It is not a scan starting value.')
        self.w('checkAutoCutoff').setToolTip(
            'When enabled and a credible independent reference exists, Verify/Benchmark scan K=16,32,... up to Max Aono K. '
            'Compute always uses fixed K because it skips reference calculation.')
        self.w('comboWorkingPrecision').setToolTip(
            'Original float64 plus optional extra grouped (equal |beta| only) or raw mpmath run.')
        for name, helptext in (
            ('buttonCompute', 'Fresh solve with internal diagnostics; skips independent reference and timing.'),
            ('buttonVerify', 'Fresh solve + independent reference check; no repeated timing.'),
            ('buttonBenchmark', 'Fresh solve + reference check + repeated timing; does not invoke other buttons.'),
            ('buttonAnalyze', 'Inspect N,s,r,rho and expected Fig. 5/4 routes, without solving volume.'),
        ):
            self.w(name).setToolTip(helptext)

    def _toggle_advanced(self, category, visible):
        self.w(f'panelAdvanced{category}').setVisible(visible)
        self.w(f'toggleAdvanced{category}').setText(
            ('Hide' if visible else 'Show') + ' advanced ' + category.lower() + ' settings  ' + ('▾' if visible else '▸'))
        if visible and category == 'Resources':
            self._update_resource_summary()

    def _update_resource_summary(self, *unused):
        precision = self.w('comboWorkingPrecision').currentIndex()
        hybrid = self.w('checkHybrid').isChecked()
        aono = self.w('checkAono').isChecked()
        choices = []
        if hybrid:
            choices.append(f"Hybrid subsets ≤ {self.w('spinMaxSubsets').value():,}")
        if aono:
            choices.append(f"Aono block ≤ {self.w('spinAonoChunkElements').value():,} K×N")
        if 1 <= precision <= 5:
            choices.append('Grouped-precision budgets')
        if precision >= 6:
            choices.append('Raw-mpmath limits')
        self.w('labelResourceSummary').setText(
            'Defaults: ' + ('  |  '.join(choices) if choices else 'no active algorithms') +
            '. Expand only if you need different limits.')
        for label, field, relevant in (
            ('label_spinMaxSubsets', 'spinMaxSubsets', hybrid),
            ('label_spinAonoChunkElements', 'spinAonoChunkElements', aono),
            ('label_spinGroupedMaxGroups', 'spinGroupedMaxGroups', 1 <= precision <= 5),
            ('label_spinGroupedMaxOrder', 'spinGroupedMaxOrder', 1 <= precision <= 5),
            ('label_comboGroupedTail', 'comboGroupedTail', 1 <= precision <= 5),
            ('label_spinRawMaxSupport', 'spinRawMaxSupport', precision >= 6),
            ('label_spinRawMaxOrder', 'spinRawMaxOrder', precision >= 6),
        ):
            self.w(label).setVisible(relevant)
            self.w(field).setVisible(relevant)

    def _geometry_changed(self, idx):
        if idx == 1:
            self.w('tabGeometryInput').setCurrentIndex(1)

    def _accuracy_changed(self, idx):
        if self.w('comboAccuracy').currentText() == 'Custom':
            value, ok = QtWidgets.QInputDialog.getDouble(
                self.win, 'Target accuracy', 'Relative-error target ε:',
                self._custom_epsilon, 1e-15, 0.1, decimals=15)
            if ok and value > 0:
                self._custom_epsilon = value
            else:
                self.w('comboAccuracy').setCurrentIndex(2)

    def _set_status(self, message):
        self.win.statusBar().showMessage(message)

    def _parse_geometry(self):
        n = self.w('spinDimension').value()
        if self.w('tabGeometryInput').currentIndex() == 0:
            beta = numbers(self.w('editDisplacement').toPlainText())
            if len(beta) != n:
                raise ValueError(f'Expected {n} beta components, got {len(beta)}')
            return normalized_geometry(beta)
        center = numbers(self.w('editCenter').text())
        radii = numbers(self.w('editSemiaxes').text())
        signs = numbers(self.w('editOrthant').text())
        if len(center) != n or len(signs) != n:
            raise ValueError(f'Expected {n} center and {n} orthant signs.')
        if len(radii) == 1:
            radii *= n
        return physical_geometry(center, radii, signs,
                kind='ball' if self.w('comboGeometry').currentIndex() == 0 else 'ellipsoid')

    # Paper note: Display geometry descriptors/route previews; main Fig. 13.
    def analyze(self):
        try:
            geom = self._parse_geometry()
            desc, preview = geom.descriptors(), route_preview(geom.beta)
            self._fill_geometry(desc, preview)
            self.w('editDiagnostics').setPlainText(self._analysis_log(geom, desc, preview))
            self._set_status('Geometry OK. Fig. 5 route is a preview; run-time guards may change the path.')
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self.win, 'Invalid geometry', str(exc))

    @staticmethod
    def _analysis_log(geom, desc, preview):
        return '\n'.join([
            'GEOMETRY ANALYSIS  (no volume calculation)',
            '=' * 61,
            f"N = {desc['N']};  support s = {desc['s']};  radius r = {desc['r']:.10g}",
            f"beta = {geom.beta}",
            f"rho_NT = {desc['rho_NT']:.8g};  rho_- = {desc['rho_minus']:.8g};  rho_anis = {desc['rho_anis']:.8g}",
            f'Physical volume scale = {geom.scale:.10g}', '',
            'FIG. 5 / COMPLETE VOLUME',
            '  ' + preview['route_preview'],
            '  ' + preview['route_note'], '',
            'FIG. 4 / SUBSET CONTRIBUTIONS',
            '  ' + preview['term_summary'], '',
            'NEXT STEP',
            '  Compute: solve only; Verify: solve + reference; Benchmark: solve + reference + timing.',
            '  Each action runs independently; no prior computation is reused.'
        ])

    def _fill_geometry(self, desc, preview):
        names = {'editDerivedN': 'N', 'editSupport': 's', 'editRadiusDerived': 'r',
                 'editRhoNT': 'rho_NT', 'editRhoMinus': 'rho_minus',
                 'editRhoAnis': 'rho_anis'}
        for widget, key in names.items():
            v = desc[key]
            self.w(widget).setText(str(v) if isinstance(v, int) else f'{v:.8g}')
        self.w('editHybridRoute').setText(preview['route_preview'])
        self.w('editHybridRoute').setToolTip(preview['route_note'])
        self.w('editGRoute').setText(preview['term_summary'])
        self.w('editRisk').setText(
            f"{desc['negative_count']} negative coordinate(s); rho_-/r={desc['rho_minus_over_r']:.3g}; see report")

    def _options(self, action):
        accuracy = self.w('comboAccuracy').currentText()
        eps = self._custom_epsilon if accuracy == 'Custom' else float(accuracy)
        selection = self.w('comboWorkingPrecision').currentIndex()
        chosen_reference = ('auto', 'off', 'required', 'qmc', 'inverse_laplace')[
            self.w('comboReference').currentIndex()]
        
        
        policy = ('off' if action == 'compute' else
                  ('auto' if chosen_reference == 'off' else chosen_reference))
        cutoff = self.w('comboKAono').currentText()
        kmax = 2 ** int(cutoff.split('^')[-1])
        return RunOptions(
            epsilon=eps,
            hybrid=self.w('checkHybrid').isChecked(),
            aono=self.w('checkAono').isChecked(),
            include_grouped_high_precision=1 <= selection <= 5,
            grouped_dps=(16,24,32,50,75)[selection-1] if 1 <= selection <= 5 else 32,
            grouped_tail_relative=self.w('comboGroupedTail').currentText(),
            grouped_max_order=self.w('spinGroupedMaxOrder').value(),
            grouped_max_groups=self.w('spinGroupedMaxGroups').value(),
            include_raw_high_precision=selection >= 6,
            raw_dps=50 if selection == 6 else 75,
            raw_max_support=self.w('spinRawMaxSupport').value(),
            raw_max_order=self.w('spinRawMaxOrder').value(),
            max_subset_terms=self.w('spinMaxSubsets').value(),
            aono_chunk_elements=self.w('spinAonoChunkElements').value(),
            aono_terms=self.w('spinAonoTerms').value(),
            aono_max_terms=kmax,
            scan_aono_cutoff=self.w('checkAutoCutoff').isChecked(),
            reference_policy=policy,
            fa_max_order=self.w('spinKFaMax').value(),
            repeats=self.w('spinRepeats').value(),
            timing=(action == 'benchmark'),
            chi_diagnostic=self.w('checkChi').isChecked())

    # Paper note: Start a fresh Compute, Verify, or Benchmark job; main Fig. 13.
    def launch(self, action):
        if self.thread is not None:
            return
        try:
            geometry = self._parse_geometry()
            opts = self._options(action)
            self._fill_geometry(geometry.descriptors(), route_preview(geometry.beta))
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self.win, 'Input error', str(exc))
            return
        self.last_action = action
        self.last_options = opts
        self._set_buttons_enabled(False)
        self._set_status(f'{action.capitalize()}: starting a new job (no cached results)...')
        self.thread = QtCore.QThread(self.win)
        self.worker = ComputeWorker(geometry, opts)
        self.worker.moveToThread(self.thread)
        self.thread.started.connect(self.worker.run)
        self.worker.completed.connect(self.on_result)
        self.worker.failed.connect(self.on_error)
        self.worker.progress.connect(self._set_status)
        self.worker.completed.connect(self.thread.quit)
        self.worker.failed.connect(self.thread.quit)
        self.thread.finished.connect(self.worker.deleteLater)
        self.thread.finished.connect(self.thread.deleteLater)
        self.thread.finished.connect(self.on_done)
        self.thread.start()

    def _set_buttons_enabled(self, active):
        for name in ('buttonCompute', 'buttonVerify', 'buttonBenchmark',
                     'buttonAnalyze', 'buttonExport'):
            self.w(name).setEnabled(active)

    @QtCore.Slot()
    def on_done(self):
        self.thread = None
        self.worker = None
        self._set_buttons_enabled(True)

    @QtCore.Slot(str)
    def on_error(self, text):
        self._set_status('Calculation failed; inspect the error dialog.')
        QtWidgets.QMessageBox.critical(self.win, 'Calculation failed', text)

    @staticmethod
    def fmt(v, digits=9):
        if v is None:
            return '—'
        if isinstance(v, float) and not math.isfinite(v):
            return 'nan / inf'
        return f'{v:.{digits}g}' if isinstance(v, (int, float)) else str(v)

    @staticmethod
    def _method_K(row):
        if 'aono_resource' in row.extra:
            return str(row.extra['aono_resource'].get('terms', '—'))
        if 'grouped_info' in row.extra:
            return str(row.extra['grouped_info'].get('max_FA_order', '—'))
        if 'hybrid_info' in row.extra:
            k = row.extra['hybrid_info'].get('max_FA_order', 0)
            return str(k) if k else '—'
        return '—'

    @staticmethod
    def _display_status(v):
        return {
            'reference_pass': 'PASS', 'reference_fail': 'FAIL',
            'reference_agreed': 'REF. PASS', 'reference_disagreed': 'REF. FAIL',
            'unverified': 'Unverified', 'invalid': 'Invalid',
            'nonconverged': 'No conv.', 'unavailable': 'N/A',
            'error': 'Error', 'not_run': 'Not run'
        }.get(v, v)

    def _diagnostic_report(self, result):
        d, geom, ref, rows = result.descriptors, result.geometry, result.reference, result.methods
        headline = f'ORTHANT VOLUME REPORT  |  {str(self.last_action or "run").upper()}'
        eps = self.last_options.epsilon if self.last_options is not None else None
        out = [headline, '=' * 67,
               '  Target relative error: ' + self.fmt(eps, 9),
               '  Independent check: ' + ('skipped (Compute)' if self.last_action == 'compute'
                                         else 'attempted; may be unavailable or approximate'),
               '  Repeated timing: ' + ('YES (Benchmark)' if self.last_action == 'benchmark' else 'NO'),
               '',
               '1  GEOMETRY', '-' * 67,
               f"  Geometry: {geom.kind}    N={d['N']}  s={d['s']}  r={d['r']:.10g}",
               '  beta: ' + ', '.join(f'{v:.9g}' for v in geom.beta),
               f"  rho_NT={d['rho_NT']:.8g}   rho_-={d['rho_minus']:.8g}   rho_anis={d['rho_anis']:.8g}",
               f'  Physical scaling: V = U x {geom.scale:.12g}', '',
               '2  FIGURE 5 & FIGURE 4 ROUTES', '-' * 67,
               '  Fig. 5: ' + result.route_info['route_preview'],
               '  Detail: ' + result.route_info['route_note'],
               '  ' + result.route_info['term_summary'], '',
               '3  REFERENCE / ERROR INTERPRETATION', '-' * 67,
               f'  Source: {ref.kind}',
               '  U_ref: ' + self.fmt(ref.value, 16),
               '  V_ref: ' + self.fmt(ref.value * geom.scale if ref.value is not None else None, 16),
               f"  Eligible for relative-error target check: {'YES (numerical)' if ref.eligible_for_target_check else 'NO'}",
               '  Cross-check discrepancy: ' + self.fmt(ref.reference_disagreement, 6),
               '  Inverse-Laplace high-dps reference candidates:',
               *(('    REF ' + name + ': U = ' + value) for name,value in ref.reference_methods),
               '  QMC stderr (approximate): ' + self.fmt(ref.stderr, 6),
               '  Notes: ' + (ref.notes or '—'),
               '  Caution: independent numerical cross-check, not interval certification.', '',
               '4  METHOD DETAILS', '-' * 67]
        for idx, row in enumerate(rows, 1):
            visual_status = presentation_status(
                row.method, row.status,
                independent_reference_eligible=ref.eligible_for_target_check)
            out += [f'  [{idx}] {row.method}  [{row.status}]',
                    '    Table status: ' + self._display_status(visual_status),
                    '    U = ' + self.fmt(row.volume, 16),
                    '    V = ' + self.fmt(row.physical_volume, 16),
                    '    Relative error: ' + self.fmt(row.relative_error, 6),
                    '    Actual route: ' + (row.route or '—'),
                    '    Internal FA/tail check: ' + (row.tail_check or '—'),
                    '    log10(chi_ideal estimate): ' + self.fmt(row.cancellation_log10, 7),
                    '    Numerical parameters: ' + (row.numerical_settings or '—'),
                    '    Actual K (or FA order): ' + self._method_K(row),
                    '    Evaluation median: ' + self.fmt(row.evaluation_median_ms, 7) + ' ms',
                    '    Method elapsed (including scan/diagnostics): ' +
                    self.fmt(row.total_elapsed_s * 1e3 if row.total_elapsed_s is not None else None, 7) + ' ms']
            info = row.extra.get('hybrid_info', {})
            if info:
                pair = even_s3_pair_telemetry(info, d['N'], d['s'])
                if pair is not None:
                    out.append('    Fig. 5 orange pair route: ' + pair['description'])
                    out.append('    Actual pair counters: ' + pair['raw'])
                out.append('    Subset calls: singleton=%s, P=%s, Psi=%s, J=%s, generic F_A=%s' % (
                    info.get('evaluated_singleton_terms'), info.get('evaluated_terminating_terms'),
                    info.get('evaluated_Psi_terms'), info.get('evaluated_J_terms'),
                    info.get('evaluated_generic_FA_terms')))
            if 'grouped_info' in row.extra:
                i = row.extra['grouped_info']
                out += ['    Grouped terms: %s (structural: %s)' % (
                            i['evaluated_term_groups'], i['term_count_structural']),
                        '    Grouped FA tail ratio: %s ; budget satisfied: %s' % (
                            i['FA_tail_rel_bound'], i['FA_tail_budget_met'])]
            if 'aono_resource' in row.extra:
                a = row.extra['aono_resource']
                out.append('    Fourier chunking: K=%s, chunk K×N≤%s, chunks=%s' % (
                    a['terms'], a['max_chunk_elements'], a['chunks']))
            if row.method == 'Aono Fourier-Fresnel':
                sel = row.extra.get('aono_selection', {})
                if sel:
                    out.append('    Aono K selection: ' + sel.get('mode', '?').upper() +
                               ' — ' + sel.get('reason', ''))
                    out.append('    Final Aono K: ' + str(sel.get('selected_k', '—')) +
                               ' ; scan requested: ' + str(sel.get('scan_requested', False)))
            if 'cutoff_scan' in row.extra:
                scan = row.extra['cutoff_scan']
                out.append('    Aono cutoff scan outcome: ' + str(scan.get('state', '—')))
                history = scan.get('history', [])
                if history:
                    out.append('       K tested         rel. error to reference')
                    for point in history:
                        out.append(f"       {point['terms']:>10,}       " +
                                   self.fmt(point.get('relative_error'), 6))
            if row.notes:
                out.append('    Note: ' + row.notes)
            out.append('')
        h = next((x for x in rows if x.method == 'Hybrid float64'), None)
        a = next((x for x in rows if x.method == 'Aono Fourier-Fresnel'), None)
        out += ['5  RUNTIME COMPARISON', '-' * 67]
        if h and a and h.evaluation_median_ms is not None and a.evaluation_median_ms is not None:
            ratio = a.evaluation_median_ms / h.evaluation_median_ms
            out += ['  Measured S_H/A = t_Aono / t_Hybrid = ' + self.fmt(ratio, 9),
                    '  Hybrid t = ' + self.fmt(h.evaluation_median_ms, 7) + ' ms',
                    '  Aono   t = ' + self.fmt(a.evaluation_median_ms, 7) + ' ms']
            if h.status == 'reference_pass' and a.status == 'reference_pass':
                faster = 'Hybrid' if ratio > 1 else ('Aono' if ratio < 1 else 'Tie')
                out.append('  ACCURACY-MATCHED: YES; faster passing method = ' + faster)
            else:
                out.append('  ACCURACY-MATCHED: NO; raw timing ratio is diagnostic only.')
        else:
            out.append('  No paired time ratio. Use Benchmark with Hybrid and Aono enabled.')
        out += ['  Green/red method text compares Hybrid float64 vs Aono ONLY.',
                '  REF de Hoog and REF Talbot are separate numerical inversions of the SAME Laplace transform.',
                '  Their high-precision results are retained in section 3 and the CSV.',
                '  Grouped is a Hybrid solver; it keeps PASS/FAIL (not REF).',
                '  Timing median excludes shared reference creation and K-search.',
                '  Method elapsed includes method-specific scan and diagnostics,',
                '  but excludes shared reference creation.', '',
                '6  WARNINGS / LIMITATIONS', '-' * 67]
        if result.warnings:
            out.extend('  - ' + str(v) for v in result.warnings)
        else:
            out.append('  None from this run.')
        out += ['', '  FA tail convergence is not whole-volume accuracy certification.',
                '  log10(chi) estimates the ideal signed-subset condition number;',
                '  it is not the condition number of a stabilized computation.',
                '  Only independently checked reference errors qualify for PASS.',
                '  Green/red METHOD text compares timed, reference-passing Hybrid vs Aono.',
               '  Gray Grouped/Raw MP rows are auxiliary solvers, not independent references.',
               '  REF Method rows display both reference inversions when available.',
               '  REF. PASS means both numerical inversions and precision repeats passed the cross-check.',
               '  REF. FAIL means this numerical cross-check failed; neither is an interval certificate.',
               '  STATUS colors: PASS/REF. PASS=green; FAIL/REF. FAIL/Invalid/Error=red;',
               '  N/A/Unverified=amber; REF method rows remain gray.',
               '  FAIL: a reference-checked error exceeds tolerance; N/A: method not applicable/available.']
        return '\n'.join(out)

    @QtCore.Slot(object)
    def on_result(self, result):
        self.latest = result
        self._fill_geometry(result.descriptors, result.route_info)
        rows = list(result.methods)
        ref = result.reference
        
        
        ref_rows = reference_display_rows(ref, result.geometry.scale)
        table = self.w('tableBenchmark')
        table.setRowCount(len(ref_rows) + len(rows))

        
        
        paired_names = {'Hybrid float64', 'Aono Fourier-Fresnel'}
        verified = [m for m in rows if m.method in paired_names and
                    m.status == 'reference_pass' and
                    m.evaluation_median_ms is not None and math.isfinite(m.evaluation_median_ms)]
        fastest = min(verified, key=lambda m: m.evaluation_median_ms) if len(verified) == 2 else None
        slowest = max(verified, key=lambda m: m.evaluation_median_ms) if len(verified) == 2 else None
        dark = self.win.palette().color(QtGui.QPalette.Text)
        green = QtGui.QColor('#197A3D')
        red = QtGui.QColor('#B33B3B')
        gray = QtGui.QColor('#888888')
        for idx, reference_row in enumerate(ref_rows):
            vals = [reference_row.method, self.fmt(reference_row.volume, 13),
                    self.fmt(reference_row.physical_volume, 13), '—',
                    self._display_status(reference_row.status), '—', '—', '—']
            status_color, status_meaning = status_appearance(reference_row.status)
            tip = ('Numerical reference candidate: ' + reference_row.method +
                   '\nWorking precision: ' + str(reference_row.digits) + ' dps' +
                   '\nFull-precision U: ' + reference_row.full_volume +
                   '\nFull-precision V: ' + reference_row.full_physical_volume +
                   '\nCross-check max relative discrepancy: ' +
                   self.fmt(ref.reference_disagreement, 8) +
                   '\n' + status_meaning +
                   '\nBoth inversions use the same Laplace transform; agreement is not a rigorous error bound.')
            for j, val in enumerate(vals):
                item = QtWidgets.QTableWidgetItem(val)
                item.setForeground(QtGui.QBrush(QtGui.QColor(status_color)) if j == 4
                                   else QtGui.QBrush(gray))
                if j == 4:
                    font = item.font()
                    font.setBold(True)
                    item.setFont(font)
                    item.setTextAlignment(QtCore.Qt.AlignCenter)
                if j in (1,2,3,5,6,7):
                    item.setTextAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                item.setToolTip(tip)
                table.setItem(idx, j, item)

        for idx, row in enumerate(rows, start=len(ref_rows)):
            visual_status = presentation_status(
                row.method, row.status,
                independent_reference_eligible=ref.eligible_for_target_check)
            vals = [method_short_name(row.method), self.fmt(row.volume, 13), self.fmt(row.physical_volume, 13),
                    self.fmt(row.relative_error, 5), self._display_status(visual_status),
                    self.fmt(row.evaluation_median_ms, 7), self.fmt(row.speedup_HA, 5),
                    self._method_K(row)]
            auxiliary = row.method.startswith(('Hybrid grouped ', 'Raw-subset mpmath '))
            color = (gray if auxiliary else
                     green if row is fastest and row is not slowest else
                     red if row is slowest and row is not fastest else dark)
            for j, text in enumerate(vals):
                item = QtWidgets.QTableWidgetItem(text)
                
                
                
                status_color, status_meaning = status_appearance(visual_status)
                item.setForeground(QtGui.QBrush(QtGui.QColor(status_color)) if j == 4
                                   else QtGui.QBrush(color))
                if j == 4:
                    status_font = item.font()
                    status_font.setBold(True)
                    item.setFont(status_font)
                    item.setTextAlignment(QtCore.Qt.AlignCenter)
                if j in (1, 2, 3, 5, 6, 7):
                    item.setTextAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                item.setToolTip('Method: ' + row.method + '\n' +
                    'Status: ' + self._display_status(visual_status) + ' (solver: ' +
                    row.status + ') — ' + status_meaning + '\n' +
                    ('Reference-verified and fastest among passing methods.' if row is fastest and row is not slowest
                     else 'Reference-verified and slowest among passing methods.' if row is slowest and row is not fastest
                     else 'Auxiliary high-precision solver (not one of the REF inversion rows or part of S_H/A ranking).' if auxiliary
                     else 'No relative performance color unless both Hybrid float64 and Aono pass and are timed.') +
                    ('\n' + row.notes if row.notes else ''))
                table.setItem(idx, j, item)

        table.resizeRowsToContents()
        h = next((m for m in rows if m.method == 'Hybrid float64'), None)
        if h:
            pair = even_s3_pair_telemetry(
                h.extra.get('hybrid_info', {}), result.descriptors['N'], result.descriptors['s'])
            actual = h.route or 'Unknown'
            
            
            self.w('editHybridRoute').setToolTip(
                'Fig. 5 structural route: ' + result.route_info['route_preview'] +
                '\nImplemented path: ' + actual + '\n' + result.route_info['route_note'])
            if h.cancellation_log10 is not None:
                self.w('editRisk').setText(
                    f'log10(chi_ideal)≈{self.fmt(h.cancellation_log10, 5)}; {h.status}')
        self.w('editDiagnostics').setPlainText(self._diagnostic_report(result))
        aono_row = next((m for m in rows if m.method == 'Aono Fourier-Fresnel'), None)
        aono_selection = aono_row.extra.get('aono_selection', {}) if aono_row else {}
        k_note = (f" Aono K={aono_selection['selected_k']} "
                  f"({aono_selection['mode'].upper()});" if aono_selection else '')
        self._set_status('Finished.' + k_note +
                         ' See results for U, V, relative error and benchmark; details in log.')

    # Paper note: Export latest available numerical results to CSV; main Fig. 13.
    def export(self):
        if self.latest is None:
            QtWidgets.QMessageBox.information(self.win, 'Export', 'Compute a result first.')
            return
        filename, _ = QtWidgets.QFileDialog.getSaveFileName(
            self.win, 'Export CSV', str(Path.cwd() / 'orthant_results.csv'), 'CSV files (*.csv)')
        if filename:
            export_csv(self.latest, filename)
            self._set_status('CSV exported: ' + filename)


def main():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)
    loader = QtUiTools.QUiLoader()
    qfile = QtCore.QFile(str(Path(__file__).with_name('main_window.ui')))
    if not qfile.open(QtCore.QIODevice.ReadOnly):
        raise OSError('Could not open Qt Designer .ui')
    window = loader.load(qfile)
    qfile.close()
    if window is None:
        raise RuntimeError('Qt Designer UI load failed: ' + loader.errorString())
    window._controller = Controller(window)  
    window.show()
    return app.exec()


if __name__ == '__main__':
    raise SystemExit(main())
