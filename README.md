# OrthantVolumeForTBAE202612

Research code accompanying the manuscript **“Analytical orthant-volume formulae for translated balls and axis-aligned ellipsoids”** (prepared for *Journal of Scientific Computing*).

This repository implements an exact subset/Lauricella representation and its low-dimensional and low-support analytical reductions, a support-first **Hybrid** evaluator, an **Aono Fourier–Fresnel** comparison method, numerical validation and benchmarking, and an interactive **PySide6** orthant-volume calculator.

> **Scope.** The implementation assumes the normalized displacement satisfies $\|\boldsymbol{\beta}\|_2<1$ (the origin is inside the ball/ellipsoid after normalization). Accuracy flags and internal convergence checks should not be interpreted as rigorous error certificates. Cancellation can be severe for negative-equal displacements; refer to the manuscript and Supplementary Information for the precise numerical limitations.

## Repository layout

The original verified directory structure and Python evaluation routines are retained.

```text
OrthantVolumeForTBAE202612/
├── app/                       # Numerical experiments and figure data scripts
├── orthant_volume_tool/       # GUI, CLI, evaluation backends, and tests
├── README.md
├── CITATION.cff
├── requirements.txt
├── .gitignore
└── LICENSE                    # BSD 3-Clause License
```

- **`app/`** contains standalone scripts for the numerical experiments. Script file names refer to an earlier figure numbering scheme; **the `# Paper:` header in each script identifies the final figure/equation**.
- **`orthant_volume_tool/`** contains the Sec. 11 graphical calculator (`app.py`), CLI (`main.py`), calculation engines, and regression tests. The Qt Designer layout is at `orthant_volume_tool/gui/main_window.ui`.

The two folders contain some duplicated historical numerical components. They are intentionally left structurally unchanged so that the tested scripts and the associated numerical workflows continue to run without refactoring.

## Requirements and installation

**Recommended:** Python 3.12, 64-bit Windows (the environment used for the manuscript's numerical timings). The computational code can also run on other supported Python platforms; GUI behavior and exact timings may vary.

From the repository root:

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

On Linux/macOS, activate the environment with `source .venv/bin/activate` instead.

The direct dependencies used by the checked code are **NumPy, SciPy, mpmath, psutil**, and **PySide6**. `requirements.txt` provides compatible version ranges; exact versions used for the manuscript's benchmarks are documented in Supplementary Sec. S5. A version-range installation is **not** a substitute for reproducing the originally reported CPU timings on comparable hardware.

## Windows executable

A prebuilt Windows version of the Orthant Volume Tool
is available from the
[GitHub Releases](../../releases/latest) page.

Download the executable package from the release assets.
For ZIP distributions, extract the complete archive before
launching the application.

The source-based installation instructions are provided below.

## Quick start: graphical calculator

From the repository root, launch the existing GUI entry point:

```powershell
python -m orthant_volume_tool.main --gui
```

Or use the command-line entry point with a GUI flag:

```powershell
python orthant_volume_tool/app.py
```

The GUI implements the workflow shown in main-text **Fig. 13**: geometry analysis, computation, reference cross-checks, repeated timing, and CSV export. `Analyze`, `Compute`, `Verify`, and `Benchmark` are **independent actions with cumulative functionality**; they do not need to be clicked sequentially.

## Quick start: command-line calculation

From the repository root:

```powershell
python -m orthant_volume_tool.main --beta "0.2,-0.2,0.2,0,0,0" --epsilon 1e-8 --reference inverse_laplace --aono-max-terms 512 --repeats 3
```

The output is JSON (geometry, descriptors, solver results, statuses, and diagnostics). The exact wall-clock timings depend on the machine and workload. To export the latest CLI results to CSV, append `--csv orthant_results.csv`. Available CLI options:

```powershell
python -m orthant_volume_tool.main --help
```

For the six-dimensional example above, the expected normalized volume is approximately $U^{(6)}=0.0969352235443848$. Independent reference inversions use the de Hoog and Talbot algorithms; numerical agreement between them is a consistency check, not a proof of a strict error bound.

## Numerical experiment scripts

The standalone scripts in `app/` were developed during manuscript preparation; **their filenames retain the original figure numbers**. Use the final-figure correspondence below rather than renaming the files.

| Script | Main-text target |
| --- | --- |
| `simulation_fig4_a.py`, `simulation_fig4_b.py` | Fig. 7(a,b): four-dimensional $\mathcal J$ validation and timing |
| `simulation_fig5_a.py`, `simulation_fig5_b.py`, `simulation_fig5_c.py` | Fig. 8(a–c): ellipsoid/QMC, Lauricella convergence, cancellation |
| `simulation_fig6_a.py`, `simulation_fig6_b.py` | Fig. 9(a,b): Hybrid evaluation cost and route comparisons |
| `simulation_fig7_a.py`, `simulation_fig7_b.py` | Fig. 10(a,b): accuracy-matched Hybrid–Aono comparisons |
| `simulation_fig8.py` | Fig. 11: accuracy-dependent method-selection map |
| `simulation_fig8_s9.py` | Supplementary Sec. S9: independent high-precision stability assessment |
| `simulation_fig9.py` | Fig. 12: symmetry-grouped precision-recovery experiment |
| `simulation_table_1.py` | Low-dimensional geometric consistency checks |

Example standalone script (run from the repository root):

```powershell
python app/simulation_table_1.py
```

Some full-scale benchmark scripts may require substantial CPU time, memory, and/or precomputed CSV checkpoints. Read each script's settings and its `# Paper:` header before running. **Generated result files and all manuscript figures are not guaranteed to be included in this initial code package.** The complete reproduction release should be checked against the original input/summary/plot CSVs before the journal submission.

## Testing

Run the regression suite from the repository root:

```powershell
python -m unittest discover -s orthant_volume_tool/tests -v
```

The tested publication-cleanup pass only changed Python comments and removed demonstrably unused modules. All retained Python files were checked for unchanged executable tokens and abstract syntax trees; the existing tool's regression tests also passed at the time of preparation. Re-run these tests after packaging and on the public checkout.

## Numerical interpretation

- **Hybrid:** analytical reduction based on displacement support, subset structure, and guarded numerical routes (main-text Figs. 4–5).
- **Aono:** Fourier–Fresnel numerical baseline used in accuracy-matched timing comparisons.
- **Independent references:** de Hoog and Talbot inverse-Laplace evaluations are cross-checked where supported.
- **Precision:** reported `PASS`/`REF. PASS` indicates satisfaction of the implemented numerical checks, **not** a mathematically certified enclosure.
- **Cancellation:** signed subset summation can lose many significant digits for negative displacements. The grouped higher-precision experiment is a specialized validation of the tested negative-equal grid, not a general guarantee for arbitrary input geometries.

See the manuscript, its Supplementary Information, and the in-file `# Paper:` comments for the full equations, figure references, and experimental protocols.

## Citation and license

Citation metadata is provided in [`CITATION.cff`](CITATION.cff). The manuscript article DOI has **not** been assigned and should be added once available. For reproducible citation, use a fixed GitHub Release/tag (and an archival DOI if one is created).

The source code is distributed under the BSD 3-Clause
License. See [LICENSE](LICENSE) for details.