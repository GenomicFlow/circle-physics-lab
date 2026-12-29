"""Generate a self-contained .ipynb from the reviewed local Python source."""
from pathlib import Path
import nbformat as nbf

root=Path(__file__).resolve().parent
nb=nbf.v4.new_notebook()
nb.metadata={"kernelspec":{"display_name":"Python 3","language":"python","name":"python3"},
             "language_info":{"name":"python","version":"3.10+","file_extension":".py"},
             "colab":{"provenance":[],"include_colab_link":True}}
nb.cells=[
nbf.v4.new_markdown_cell("""# CircleDynamics
### Descriptive coordinate metrology · GenomicFlow · Experimental prototype 0.1.1

Analyze a supplied time-series of **observed points from inert ring standards**, either 2D or 3D. The animation displays measured coordinates and joins only adjacent observed points in the supplied roster. This is not a physical simulation, biological topology predictor, sequence-analysis tool or experimental protocol. All included examples are artificial geometry; no experimental validation is claimed.

**Run cells in order.** The default artificial demo needs no input. To use your own inert-standard observations, edit Cell 2 after checking the templates in Cell 4."""),
nbf.v4.new_code_cell("""# @title 1 · Check dependencies
import importlib.util
import subprocess
import sys
import os
REQUIREMENTS = {"numpy":"numpy>=1.26,<3","pandas":"pandas>=2,<3",
                "plotly":"plotly==6.9.0","matplotlib":"matplotlib>=3.8,<4"}
missing = [spec for module,spec in REQUIREMENTS.items() if importlib.util.find_spec(module) is None]
if missing:
    subprocess.check_call([sys.executable,"-m","pip","install","--quiet",*missing])
print("Dependency check complete. Installed versions are captured in provenance.json.")"""),
nbf.v4.new_markdown_cell("""## Input contract

UTF-8 comma CSV or tab TSV, decimal point; headers are case-sensitive. Required columns: `time,point_id,order,x,y`; optional `z` makes every record 3D. Provide consistent coordinate and time units. `time` is numeric and defines a frame; `point_id` identifies the same landmark at every frame; `order` is a unique contiguous integer 0…N−1 defining its cyclic order on the supplied inert standard. Include one row per landmark/time or omit missing observations; if including a missing point, leave **all** its coordinate fields blank. Supply optional coordinate standard deviations `sigma_x,sigma_y[,sigma_z]` in the same units; blank uncertainty prevents conditional intervals for that frame, never defaults to zero. The expected roster is the union of supplied IDs (every expected landmark must appear in at least one row to be counted). No coordinate or missing-value imputation.

An artificial example with 72 landmarks over 24 time points is supplied by the program. Select `CSV/TSV path` or `Colab upload` only for your own permitted inert-standard data. FASTA is a sequence record and cannot generate measured physical coordinates; use CircleLedger for sequence-coordinate representations only. Upload mode sends your chosen file into the Google Colab runtime; do not use confidential records unless its use is authorized."""),
nbf.v4.new_code_cell("""# @title 2 · Input and output settings
SOURCE = "Synthetic demo" # @param ["Synthetic demo", "CSV/TSV path", "Colab upload"]
TABLE_PATH = "observations.csv" # @param {type:"string"}
DEMO_DIMENSIONS = 3 # @param [2,3] {type:"raw"}
COORDINATE_UNIT = "a.u." # @param {type:"string"}
TIME_UNIT = "frame" # @param {type:"string"}
MIN_COVERAGE = 0.75 # @param {type:"number"}
UNCERTAINTY_DRAWS = 200 # @param {type:"integer"}
SEED = 20261229 # @param {type:"integer"}
OUTPUT_DIR = "CircleDynamics_output" # @param {type:"string"}
DOWNLOAD_TEMPLATES = False # @param {type:"boolean"}
DOWNLOAD_ZIP = False # @param {type:"boolean"}
SHOW_FIGURES = True # @param {type:"boolean"}
# Automated notebook checks suppress interactive display; HTML exports still run.
if os.environ.get("CIRCLEDYNAMICS_HEADLESS") == "1":
    SHOW_FIGURES = False"""),
nbf.v4.new_markdown_cell("""## Method and limitations

Mean distance and coefficient of variation describe distances from the **observed-point centroid**. The square root of the ratio of the two largest covariance eigenvalues (minor/major) is a dimensionless second-moment anisotropy descriptor, not a circle-fit or physical deformation parameter. A 3D plane RMS residual is the square root of the smallest centered population-covariance eigenvalue, reported only for at least 4 points with nonzero second axis. The ordered polygon perimeter (sum of successive chord lengths, including the supplied closing adjacency) is withheld unless all roster points are observed. It is not a fitted contour length or proof of closure.

The coverage cutoff withholds all shape metrics on insufficiently observed frames. Above it, partial-frame centroid/shape metrics may be biased by the subset observed. No missing coordinates are filled and no edges are drawn across missing landmarks. Conditional 95% measurement-perturbation intervals use the 2.5/97.5 percentiles of independent Gaussian coordinate perturbations from supplied coordinate SDs. They do **not** capture missingness, sampling variation, systematic error, correlated errors, or validate the measurement model. Zero or missing SDs are treated explicitly. Use of a different instrument calibration/error model requires independent validation. No rates, physical models, biological inference or topology classifications are performed.

### Primary references
- Pearson K. (1901). *On lines and planes of closest fit to systems of points in space.* Philosophical Magazine, 2(11), 559–572. https://doi.org/10.1080/14786440109462720 (classical least-squares geometric fitting).
- Holmes EP et al. (2025). *Quantifying complexity in DNA structures with high resolution Atomic Force Microscopy.* Nature Communications 16, 5482. https://doi.org/10.1038/s41467-025-60559-x (context for the importance of separating coordinate measurements from topology claims; this notebook does not reproduce or use their biological pipeline, data or methods).

The numerical engine uses NumPy's compiled vectorized kernels and covariance eigendecomposition. There is no optional compiler or GPU requirement for computation. The interactive Plotly renderer may use hardware acceleration where supported; vector/static exports remain independent of WebGL. This notebook is AI-assisted experimental software, not a validated research method."""),
nbf.v4.new_code_cell("# @title 3 · Coordinate-analysis engine\n"+(root/"circle_dynamics.py").read_text()),
nbf.v4.new_code_cell("""# @title 4 · Create downloadable input templates
paths = write_input_templates()
for path in paths:
    print("Template/example:", path)
if DOWNLOAD_TEMPLATES:
    try:
        from google.colab import files
        for path in paths:
            files.download(str(path))
    except ImportError:
        print("Templates are saved locally; browser download is available inside Colab.")
print("Fill the 2D or 3D header template with your own measured inert-standard coordinates.")
"""),
nbf.v4.new_code_cell("""# @title 5 · Run analysis and export
if SOURCE == "Synthetic demo":
    raw = synthetic_demo(dimensions=DEMO_DIMENSIONS, seed=SEED)
    input_kind = "fictional inert geometry demo"
elif SOURCE == "CSV/TSV path":
    table_path = Path(TABLE_PATH)
    if not table_path.is_file():
        raise FileNotFoundError(f"Coordinate table not found: {table_path}")
    raw = table_path.read_bytes()
    input_kind = "user-supplied inert standard coordinate table"
elif SOURCE == "Colab upload":
    from google.colab import files
    uploads = files.upload()
    if len(uploads) != 1:
        raise ValueError("Select exactly one CSV or TSV file.")
    raw = next(iter(uploads.values()))
    input_kind = "user-supplied inert standard coordinate table"
else:
    raise ValueError("Select a supported source.")
obs = load_observations(raw)
metrics = analyze(obs,min_coverage=MIN_COVERAGE,draws=UNCERTAINTY_DRAWS,seed=SEED)
figures = build_figures(obs,metrics,unit=COORDINATE_UNIT,time_unit=TIME_UNIT)
zip_path = export_results(obs,metrics,figures,Path(OUTPUT_DIR),source=input_kind,unit=COORDINATE_UNIT,
                          time_unit=TIME_UNIT,min_coverage=MIN_COVERAGE,draws=UNCERTAINTY_DRAWS,seed=SEED)
print(f"CircleDynamics: {len(obs.times)} frames; {len(obs.roster)} expected landmarks.")
print(metrics.geometry_status.value_counts().to_string())
print("Outputs:",zip_path)
if SHOW_FIGURES:
    from IPython.display import display
    display(metrics[["time","n_observed","coverage_fraction","mean_radius","axis_ratio","polygon_perimeter","geometry_status"]].head(12))
    figures[0].show()
    figures[1].show()
if DOWNLOAD_ZIP:
    try:
        from google.colab import files
        files.download(str(zip_path))
    except ImportError:
        print("Download is available inside Colab; the ZIP is already saved locally.")"""),
nbf.v4.new_markdown_cell("""## Outputs
- `observed_geometry.html`: standalone 2D or 3D interactive animation (embedded Plotly, no CDN dependency). Displays at most 81 representative frames; all timestamps are retained in metrics.
- `time_series.html`: interactive shape/coverage trends; conditional measurement bands when present.
- `geometry_summary.svg`, PDF and 300-dpi PNG: vector/publication-quality static overview.
- `metrics.csv`: every observed time point, counts, coverage, metrics, and conditional uncertainty limits.
- `provenance.json`: SHA-256 of exact input bytes, settings and runtime versions.
- `CircleDynamics_results.zip`: all the above.

The HTML geometry file includes the supplied observed coordinate data and point labels. Review all outputs before sharing. Empty metric cells mean not estimable, not zero. No biological classification, topology estimate or scientific validation is claimed.""")
]
# Future import must occur before code in its own cell, including title comment allowed.
nbf.validate(nb)
nbf.write(nb,root/"CircleDynamics.ipynb")
print("Generated self-contained CircleDynamics.ipynb")
