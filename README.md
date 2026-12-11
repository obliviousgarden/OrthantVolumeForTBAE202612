# OrthantVolumeForTBAE202612

Research code and numerical datasets accompanying the manuscript **“Analytical orthant-volume formulae for translated balls and axis-aligned ellipsoids”**, prepared for the *Journal of Scientific Computing*.

The repository contains an exact subset/Lauricella representation, low-dimensional and low-support analytical reductions, the support-first **Hybrid** evaluator, an **Aono Fourier–Fresnel** comparison method, numerical validation/benchmark scripts, and an interactive **PySide6** orthant-volume calculator. The archived CSV datasets include the raw, summary, and/or OriginPro plotting tables used for the numerical results.

**Documentation revision (v1.0.1).** The figure and table correspondence below follows the final submission manuscript. This revision is intended to preserve the numerical source code, archived datasets, and computational protocols of the [v1.0.0 reproducibility release](https://github.com/obliviousgarden/OrthantVolumeForTBAE202612/releases/tag/v1.0.0), while updating the documentation. No new benchmark results are introduced.

> **Domain and numerical scope.** The implemented cases assume the normalized displacement satisfies $\|\boldsymbol{\beta}\|_2<1$, so the origin lies inside the normalized ball (or the affinely normalized ellipsoid). Numerical agreement, `PASS` flags, and convergence indicators are **not rigorous error certificates**. Cancellation can be substantial for some signed displacements, particularly negative-equal configurations. See the manuscript and Supplementary Information for the applicability conditions and limitations.

## Repository structure

```text
OrthantVolumeForTBAE202612/
├── app/                        # Standalone manuscript simulations and numerical kernels
├── csv_data/                   # Archived numerical results and OriginPro plotting inputs
│   ├── README.md               # Dataset inventory, provenance, and figure correspondence
│   ├── table1_*.csv
│   ├── fig4a_*.csv ... fig9_jcs_*.csv
│   └── plot8colorcode.xlsx
├── orthant_volume_tool/        # GUI, CLI, computational backends, and regression tests
├── README.md
├── CITATION.cff
├── requirements.txt
├── .gitignore
└── LICENSE                     # BSD 3-Clause License
```

- **[`app/`](app/)** contains standalone scripts for the manuscript's numerical experiments. The script filenames and internal documentation preserve an **earlier figure numbering scheme**. The final manuscript correspondence is given in the table below and in [`csv_data/README.md`](csv_data/README.md).
- **[`csv_data/`](csv_data/)** contains **46 CSV files** and **one auxiliary XLSX workbook**. See [`csv_data/README.md`](csv_data/README.md) for the complete dataset map and the distinction between `raw`, `summary`, `plot`, and other processed tables.
- **[`orthant_volume_tool/`](orthant_volume_tool/)** contains the GUI and command-line calculator, evaluation backends, benchmarking utilities, and unit tests. The Qt Designer layout is `orthant_volume_tool/gui/main_window.ui`.

Some numerical components are duplicated between `app/` and `orthant_volume_tool/` for historical reasons. Their tested structures are retained rather than refactored solely for publication.

## Requirements and installation

**Recommended environment:** Python 3.12 on 64-bit Windows, matching the operating system used for the manuscript's timing experiments. The computational routines may also run on other supported platforms, but exact timings and GUI behavior can differ.

From the repository root, in PowerShell:

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

On Linux/macOS, use `source .venv/bin/activate` instead of the PowerShell activation command.

The principal direct dependencies are **NumPy, SciPy, mpmath, psutil, and PySide6**. [`requirements.txt`](requirements.txt) specifies compatibility ranges, **not** a fully locked environment. The versions and hardware used for the reported timings are described in Supplementary Sec. S5; benchmark timings are hardware- and environment-dependent.

## Running the calculator

### Graphical interface

```powershell
python -m orthant_volume_tool.main --gui
```

The GUI supports the operations illustrated in main-text **Fig. 13**: geometry analysis, computation, independent-reference checks, repeated timing, and CSV export. `Analyze`, `Compute`, `Verify`, and `Benchmark` are independent, cumulative actions; they do not need to be clicked in sequence.

### Command-line interface

```powershell
python -m orthant_volume_tool.main --beta "0.2,-0.2,0.2,0,0,0" --epsilon 1e-8 --reference inverse_laplace --aono-max-terms 512 --repeats 3
```

The CLI returns JSON containing geometry descriptors, solver results, status fields, and diagnostics. Append `--csv orthant_results.csv` to export the latest result, or run:

```powershell
python -m orthant_volume_tool.main --help
```

For the six-dimensional example above, the expected normalized volume is approximately $U^{(6)}=0.0969352235443848$. The de Hoog and Talbot inverse-Laplace checks provide independent **numerical cross-checks**, not certified error bounds.

### Windows executable

A prebuilt Windows executable is available from the earlier [v0.1.0 release](https://github.com/obliviousgarden/OrthantVolumeForTBAE202612/releases/tag/v0.1.0): [OrthantVolumeTool.exe](https://github.com/obliviousgarden/OrthantVolumeForTBAE202612/releases/download/v0.1.0/OrthantVolumeTool.exe). For transparent numerical reproduction, use the archived Python source and datasets; a prebuilt executable is not a replacement for the source code.

## Manuscript experiments and data

**Important:** script names such as `simulation_fig8.py`, `# Paper:` headers, and internal comments/docstrings may retain development-stage numbering. The following table takes precedence for the final manuscript. Table 3 in the main text summarizes the numerical experiments and their reference/comparison protocols; the numerical results of the geometric consistency experiment are reported in Table 4.

| Script in `app/` | Final manuscript target | Dataset prefix in `csv_data/` |
| --- | --- | --- |
| `simulation_table_1.py` | Sec. 9.2 / Table 4; geometric consistency | `table1_` |
| `simulation_fig4_a.py` | Sec. 9.3 / Fig. 7(a), Figs. S1–S2; isolated $\mathcal J$ verification | `fig4a_` |
| `simulation_fig4_b.py` | Sec. 9.3 / Fig. 7(b), Fig. S3; complete $N=4$ volume, 1D/3D timing (Appendix B reduction) | `fig4b_` |
| `simulation_fig5_a.py` | Sec. 9.4 / Fig. 8(a–c); axis-aligned ellipsoid/QMC validation | `fig5a_` |
| `simulation_fig5_b.py` | Sec. 9.4 / Fig. 8(d), Fig. S4; Lauricella truncation and stopping residual | `fig5b_` |
| `simulation_fig5_c.py` | Supplementary Sec. S7 / Fig. S5; signed-subset cancellation diagnostics | `fig5c_` |
| `simulation_fig6_a.py` | Sec. 9.5 / Fig. 9(a,b); raw subset/Lauricella cost versus support | `fig6a_` |
| `simulation_fig6_b.py` | Sec. 9.5 / Fig. 9(c,d); reduced Hybrid route efficiency | `fig6b_` |
| `simulation_fig7_a.py` | Sec. 10.2 / Fig. 10(a), Fig. S6; fixed-support accuracy-matched comparison | `fig7a_` |
| `simulation_fig7_b.py` | Sec. 10.2 / Fig. 10(b), Fig. S7; full-support accuracy-matched comparison | `fig7b_` |
| `simulation_fig8.py` | Sec. 10.3 / Fig. 11; accuracy-dependent method-selection maps | `fig8_` (excluding `fig8_s9_`) |
| `simulation_fig8_s9.py` | Supplementary Sec. S9 / Fig. S8; independent numerical stability assessment | `fig8_s9_` |
| `simulation_fig9.py` | Sec. 10.4 / Fig. 12; symmetry-grouped working-precision recovery | `fig9_jcs_` |

For the final plotting fields, coverage classes, and panel order of Figs. 11, 12, and S8, see the detailed [data README](csv_data/README.md). The final Fig. 12(b) and Fig. S8(b) are the precision cost ratio and failure fraction, respectively; the heatmaps are panels (c). The archived filenames are unchanged.

Run a standalone example from the repository root:

```powershell
python app/simulation_table_1.py
```

Scripts write outputs to their **own configured result directories**, which are not necessarily `csv_data/`. The files in `csv_data/` are **snapshots of the manuscript datasets**, provided so that one need not repeat all expensive benchmarks solely to inspect the reported values or plotting inputs. Consult script settings and the manuscript/Supplementary Information before attempting full regeneration: some runs are computationally intensive and may require checkpoints or previously generated inputs. OriginPro plot tables are included, but OriginPro project files and exact visual formatting are not supplied here.

## Testing

From the repository root:

```powershell
python -m unittest discover -s orthant_volume_tool/tests -v
```

The publication-cleanup pass was checked for unchanged Python executable tokens/ASTs in the retained modules, and the regression tests passed at that stage. Independently re-run the tests in a clean checkout before relying on a new release.

## Numerical interpretation and reproducibility limits

- **Hybrid** uses displacement-support reductions, subset structure, and guarded numerical routes (main-text Figs. 4–5).
- **Aono** provides the Fourier–Fresnel comparison method for accuracy-matched benchmarking.
- **Independent references** based on de Hoog and Talbot inversions are numerical agreement checks where available, not mathematically certified enclosures.
- **`PASS` / `REF. PASS`** means the implemented numerical criteria were satisfied, not that a rigorous accuracy guarantee has been established.
- **Cancellation** may substantially impair numerical accuracy for signed subset summation. The original benchmark reference checks can miss shared cancellation errors; the independent inverse-Laplace assessment in Supplementary Sec. S9 reassesses stored numerical outputs without replacing the original timings.
- **Working-precision recovery (Fig. 12)** uses a separate symmetry-grouped representation with reference-informed truncation control on a fixed negative-equal grid. Its paired timing statistic excludes independent reference construction and does not require both paired evaluations to meet the accuracy target. This experiment is not a standalone adaptive-precision algorithm or a universal accuracy guarantee. The archived Fig. 12 tables summarize the experiment rather than preserving every per-geometry timing record.
- **Reproduction of speed ratios** should distinguish the archived measurements from fresh reruns, since processor, operating system, library versions, and timing conditions matter.

## Citation, releases, and license

The citation metadata is in [`CITATION.cff`](CITATION.cff). For a reproducible citation, use the **version-specific Zenodo DOI** associated with the GitHub release used in the manuscript, rather than the moving `master` branch or the DOI that resolves to the latest version of the archive. See the [GitHub releases](https://github.com/obliviousgarden/OrthantVolumeForTBAE202612/releases) for the corresponding archival record. The v1.0.0 release remains a fixed historical snapshot; v1.0.1 is the documentation revision for the final manuscript. A new version-specific DOI should be recorded once the corresponding Zenodo deposit is published.

The implementation is distributed under the [BSD 3-Clause License](LICENSE). The associated paper is under preparation for the *Journal of Scientific Computing*; no article DOI is currently asserted.
