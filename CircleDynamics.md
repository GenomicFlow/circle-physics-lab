# CircleDynamics
**Observed geometry over time | Experimental module by GenomicFlow**

CircleDynamics is a self-contained Google Colab-compatible notebook for descriptive analysis of measured 2D or 3D point trajectories on inert ring standards. It uses a vectorized NumPy numerical engine, interactive Plotly/WebGL graphics, and publication-quality SVG/PDF/300-dpi PNG summaries. It does not infer a molecule's topology, predict biological functions, analyze DNA sequences, or reproduce a biological experimental protocol. All examples are invented coordinate geometry.

## Run

Open [CircleDynamics.ipynb](CircleDynamics.ipynb) in Google Colab or Jupyter and run all five code cells. The default **Synthetic demo** requires no external data. To use your own authorized inert-standard coordinate data, change SOURCE to **CSV/TSV path** or **Colab upload**. Colab upload transfers the chosen file to that hosted runtime; only provide permitted files. The notebook installs missing dependencies only; actual versions are recorded in the provenance output.

The included [CircleDynamics-example.csv](CircleDynamics-example.csv) demonstrates the 2D schema. It contains two separate sets of four fictional observed points; one observation is absent in the second time frame. Full 3D demo coordinates are generated deterministically within the notebook. Download [empty 2D template](CircleDynamics-template.csv) or [empty 3D template](CircleDynamics-template-3d.csv) and fill it with already measured coordinates. Cell 4 generates fresh copies locally (without overwriting edited templates), and the optional DOWNLOAD_TEMPLATES flag downloads them in Colab before the analysis/import step. Use TABLE_PATH for local CSV/TSV, or Colab upload to choose one file.

## CSV/TSV schema

Use UTF-8 comma CSV or tab TSV, exact case-sensitive headers and a decimal point. Semicolon CSV, duplicate headers, inconsistent row lengths and malformed quoting are rejected. FASTA is a sequence record and cannot generate measured physical coordinates; [CircleLedger](https://github.com/GenomicFlow/circle-ledger) provides sequence-coordinate representations only, not physical measurements.

| Column | Meaning |
|---|---|
| time | Finite numeric frame/time |
| point_id | Stable landmark identifier |
| order | Unique contiguous integer 0…N−1 defining cyclic landmark adjacency |
| x, y | Required observed coordinates in the same units |
| z | Optional; if included input is 3D |
| sigma_x, sigma_y[, sigma_z] | Optional coordinate standard deviations, same units as position |

One point per time. Keep ID/order consistent across frames. Omit a missing observation or leave all coordinate fields blank for that point; do not put zeros in place of gaps. All expected landmarks must appear in at least one row to be included in the union roster. Missing SD values disable uncertainty intervals for that frame. Do not mix 2D and 3D coordinate rows.

## Outputs

- Offline interactive coordinate animation and time-series (HTML).
- Editable high-quality static summary (SVG, PDF and 300-dpi PNG).
- Per-frame metrics and measurement-perturbation intervals (CSV).
- Exact source SHA-256, runtime versions and analysis settings (JSON).
- All above in CircleDynamics_results.zip.

The geometry animation includes at most 81 representative frames for responsiveness, retaining the complete time-series metrics. It connects only adjacent observed landmark pairs in the supplied roster without bridging missing coordinates. HTML figures embed observed coordinates and labels; review before sharing.

### Descriptors

Measured-point centroid and mean radial distance, sample radial CV, covariance-based axis ratio, 3D least-squares plane RMS residual, ordered polygon perimeter only with complete observed roster, and coverage. Descriptors from partial frames describe observed points only and may be biased by missingness. Frames under the threshold withhold geometry metrics. No interpolation or inferred gaps.

Conditional 2.5/97.5% uncertainty bounds derive from independent Gaussian perturbations using only supplied coordinate SDs. These are not sampling confidence intervals, may not contain the observed point estimate for nonlinear metrics, and exclude systematic/calibration error, correlations and missingness.

### Primary references

- Pearson K. (1901). *On lines and planes of closest fit to systems of points in space*. Philosophical Magazine, 2(11), 559–572. https://doi.org/10.1080/14786440109462720 (classical geometric fitting).
- Holmes EP et al. (2025). *Quantifying complexity in DNA structures with high resolution Atomic Force Microscopy*. Nature Communications 16, 5482. https://doi.org/10.1038/s41467-025-60559-x (measurement context only; no methods, biological pipeline, data or experimental protocol reproduced).

## Verification

Run the pure-Python regression suite with the same dependencies as the notebook:

    python -m unittest -v test_circle_dynamics

All nine tests passed: analytical circle, ellipse/rigid transforms, 2D and 3D data, missingness and nonbridging adjacency, zero/absent/incomplete measurement uncertainties, reproducibility, invalid inputs, demo animation and trend serialization, CSV/TSV equivalence, empty and changed templates, and invalid delimiter/header/row handling.

Every actual notebook code cell was executed in sequence in a single Python process, using Python 3.12.16, NumPy 2.3.5, pandas 2.2.3, Plotly 6.9.0 and Matplotlib (version recorded in generated provenance). The generated demo ZIP passed CRC/integrity inspection; actual PNG output was visually reviewed. A live Jupyter kernel could not bind local TCP/IPC sockets in the test environment. Google Colab execution and browser WebGL playback were not independently verified. No experimental validation or performance comparison is claimed.

The program is AI-assisted experimental software. No license grant is introduced here.
