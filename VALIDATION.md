# Validation report · 2026-12-29

Scope: software correctness and export reproducibility for the deterministic artificial geometry/measurement-label demonstrations. No independent experimental or biological validation, clinical use, or discovery is claimed.

## Automated checks

The three module suites were run together in Python 3.12.16: **25 tests passed (7 + 9 + 9)**. All default code cells of all three notebooks (4 + 3 + 4 = 11 cells) were executed in independent clean Python processes and temporary output directories. Plotly 6.9.0 was available to the tests; figure JSON serialization was checked in place of opening browser windows. Local testing used the package versions in `requirements-tested.txt`.

| Notebook | Checked behavior | Verified generated files |
| --- | --- | --- |
| CircleDynamics | Circle/ellipse geometry; rigid transforms; missing points; 2D restrictions; zero/missing supplied SD; deterministic uncertainty; malformed input | CSV, provenance JSON, 2 offline HTML plots, editable SVG, PDF, PNG, ZIP |
| TopoTruth | Explicit abstention vs missing; denominators; Wilson interval; invalid labels and malformed CSV; independent record IDs; stratum coverage; SVG | 5 CSVs, JSON and SVG |
| Fingerprint 3D | Circle/ellipse descriptors; rigid transforms and point order; scaling; degenerate/invalid data; independent-object weighting and deterministic bootstrap; export contents | 3 CSVs, JSON, PNG, editable SVG, HTML orbit viewer |

Demo observations only: CircleDynamics has 24 invented frames and 72 declared landmarks (23 eligible frames, one intentionally incomplete); TopoTruth has 49 invented label pairs (48 reference-known, 39 decisions and 33 agreements); Fingerprint 3D has 2,560 invented coordinates over 20 acquisitions and 10 fictional independent objects. These counts are **not biological accuracy or experimental measurements**.

## Reproduce locally

```sh
python -m pip install -r requirements-tested.txt
python -m unittest -v test_circle_dynamics.py test_topotruth.py test_fingerprint3d.py
python verify_notebooks.py
```

The second command checks the module regression tests. The third executes the notebook code in a local Python process, validates Plotly serialization and checks the output filenames without a Colab login. A real Google Colab runtime and interactive browser GPU path were not established in the development environment. The alternative standalone Fingerprint 3D HTML canvas was tested with a Node canvas mock; a live browser was unable to reach the private local server. No GPU acceleration or runtime benchmarks are claimed.

## Optional native C++17 check

`python test_moments.py` compiles the generic numeric kernel with g++ 14.2.0 on Linux. Ten deterministic inert 2D/3D synthetic arrays (1–100,000 points) agreed with NumPy under the stated tolerance, and a nonfinite input was rejected. The independent kernel is not used by the notebooks and no performance improvement is claimed.

## Interpretation

Model-based uncertainty intervals rely on each notebook's explicit assumptions. A sampling interval is not a guarantee of reference accuracy, and image projection is not a measurement of native physical topology. For experiments, choose calibrated independently established inert standards, document provenance and sampling assumptions, and validate selected measurement methods separately. The tools do not provide experimental protocols or biological inference.

## v0.1.1 import and onboarding update · 2026-12-29

- **33 combined regression tests passed** (CircleDynamics 9, TopoTruth 12, Fingerprint 3D 12).
- All **14 notebook code cells** (5 + 4 + 5) ran in independent local Python processes, producing the original reports plus 7 template/example CSVs. The illustrative previews remain from the v0.1.0 demonstration.
- Valid CSV and TSV inputs, strict schema checks and explicit incompatible-format rejection were tested. CircleDynamics was also run in both CSV and TSV file modes; Fingerprint 3D in local CSV path mode. Header-only templates intentionally require measurement rows before analysis.
- Colab upload/download controls use the documented `google.colab.files` interface; the notebook code itself was executed locally, not the live Colab upload/download GUI. No experimental validation or biological inference is claimed. FASTA/GenBank contain sequence coordinates, not calibrated physical x/y/z or independent reference measurements.
