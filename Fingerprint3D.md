# Fingerprint 3D
**Observed point-cloud geometry • GenomicFlow • research software prototype v0.1.1**

Fingerprint 3D compares *measured or otherwise supplied* three-dimensional point clouds of inert ring-shaped physical standards. Its demonstration is fictional mathematical geometry, not an experimental dataset. It is not a molecular simulator, sequence analyzer, biological topology detector, plasmid classifier, or mechanism prediction tool.

## Start in a notebook
Open `Fingerprint3D.ipynb` in Google Colab or Jupyter and run the cells in order. The default example is self-contained and deterministic. No GitHub-specific files need to be downloaded alongside the notebook. Standard NumPy, pandas and Matplotlib are required; Plotly (optional WebGL viewer) is used only if available. The included standalone HTML viewer always works without Plotly or external network access; open its exported file in a browser. Only already-observed calibrated coordinate tables from inert physical standards may be imported. In the template cell, set DOWNLOAD_TEMPLATES=True to request both CSV downloads in Colab; otherwise open the generated files in the local/runtime file pane. Use demo mode, upload exactly one CSV/TSV in Colab, or choose path mode for a local/runtime file.

### Input schema (CSV or TSV)

Download [header-only template](Fingerprint3D-template.csv) (add measurement rows before analyzing) or the [fictional geometric example](Fingerprint3D-example.csv) (not experimental). The notebook generates both files automatically. No FASTA or GenBank input: sequence coordinates cannot establish observed physical x/y/z. [CircleLedger](https://github.com/GenomicFlow/circle-ledger) is a separate sequence-coordinate visualization tool, not a reconstruction of observed molecular conformation. Files must be comma-separated .csv or tab-separated .tsv, UTF-8, no larger than 64 MiB.
| Column | Meaning |
|---|---|
| group | Comparison group of independent physical objects |
| object_id | Globally unique independent object ID; same ID across its repeats |
| repeat_id | Acquisition repeat identifier within object |
| point_id | Unique point identifier within repeat |
| x, y, z | Numeric coordinate observations in consistent units |

Use one common unit per run. A 2D image's x/y alone is not 3D information, and assigning zero z does not turn a projection into a physical conformation (interpret only as a planar projected cloud if you explicitly supply zero z). At least four points per acquisition, total ≤200,000. No missing/invalid coordinates; the tool reports an error instead of imputing. Identifiers must be safe simple ASCII strings. Data processing/export occurs in the notebook's current runtime, which may be remotely hosted in Colab: do not upload private materials without permission. No sequence input.

### What gets measured
- Radius of gyration: square root of the covariance trace, in input units.
- Relative covariance axis ratios: square roots of λ₂/λ₁ and λ₃/λ₁ (λ sorted descending).
- Dimensionless covariance anisotropy: 3/2 × sum((λᵢ/sum λ − 1/3)²). Values near zero indicate a more isotropic distribution of sampled points, but do **not** establish geometric connectivity or topology.

NumPy's floating-point eigensolver uses a trace-normalized, scale-stabilized covariance. Each sampled point is equally weighted; sampling density, projection, calibration, acquisition noise and object selection can affect all descriptors. Point clouds are centered; optional visual per-cloud fitting does not normalize the reported statistics. No interpolation.

The mean of each repeat's descriptors produces an object-level estimate. Within-object sample standard deviations across repeats (columns ending in _repeat_sd, NA with one acquisition) quantify repeat-level dispersion without equating it with measurement bias or uncertainty in physical topology. Group means weight each independent object equally, irrespective of how many acquisitions or points it contains. The percentile bootstrap resamples whole objects (n ≥ 3, 2,000 replicates, seed recorded); for tiny n the interval is exploratory only. No causal inference or significance test. Dependence between objects invalidates the interval. Replicate/example counts are printed, and repeated measures are not treated as independent samples.

### Outputs
CSV (acquisition, object and group level), editable vector SVG (text remains text), PNG, standalone HTML orbit viewer, run metadata/provenance JSON. The HTML embeds supplied coordinates in its file; share only data you may disclose. It displays the first 60 repeats in sorted order, up to 1,500 points each (explicit count); statistical analysis retains all accepted points. The optional Plotly WebGL viewer uses the same display limits and centering. The output is not anonymized.

### Local testing
```bash
python -m unittest -v test_fingerprint3d.py
```
The notebook embeds the same module source and runs independently. No claim is made of biological or clinical validation. Analytical checks include exact circle and ellipse, rigid transform/point-order invariance, scaling, degenerate/invalid data, deterministic bootstrap, repeat weighting and actual export contents.

Scientific context only: quantitative analysis of observed biomolecular geometry is an active research area (see [Nature Communications (2025)](https://www.nature.com/articles/s41467-025-60559-x)). This prototype does not implement that paper’s method or claim its novelty. Please cite GenomicFlow, *Fingerprint 3D* (prototype v0.1.1), when reporting analyses. Cite original experimental sources separately. No new license or DOI implied.
