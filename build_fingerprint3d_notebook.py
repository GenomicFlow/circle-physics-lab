from pathlib import Path
import json
root=Path(__file__).parent
def md(s):return {"cell_type":"markdown","metadata":{},"source":s.splitlines(keepends=True)}
def code(s):return {"cell_type":"code","execution_count":None,"metadata":{},"outputs":[],"source":s.splitlines(keepends=True)}
cells=[
md("# FINGERPRINT 3D\n**GenomicFlow · v0.1.0 · Observed point-cloud geometry**\n\nCompare coordinate distributions from already-observed inert physical ring standards. Start with a fictional geometric demo. This is not a molecular simulator, DNA/anatomical reconstruction or biological topology predictor. The example is not experimental data."),
md("## 1 · Numerical engine\nSelf-contained source; NumPy, pandas, Matplotlib. Optional Plotly gives interactive WebGL in environments where it is installed. No network installation is needed for base analysis."),
code((root/"fingerprint3d.py").read_text()),
md("## 2 · Input\nDefault uses deterministic fictional shapes. For user-provided coordinates, place a CSV in the notebook runtime and set INPUT_CSV to its path. Required columns: group, object_id, repeat_id, point_id, x, y, z. Use globally unique object IDs and consistent calibrated units. No sequence input; local or remote runtime may store the dataset; upload authorized material only."),
code('INPUT_CSV = ""  # Leave empty for fictional geometric standards\nUNIT = "a.u."\nOUTPUT_DIR = "fingerprint3d_output"\nN_BOOT = 2000\nSEED = 20261229\nDEMO = not bool(INPUT_CSV)\ndata = fictional_demo() if DEMO else load_csv(INPUT_CSV)\nprint("FICTIONAL GEOMETRY | NOT EXPERIMENTAL DATA" if DEMO else "SUPPLIED OBSERVATIONS")\nprint(f"{len(data)} points, {data.object_id.nunique()} independent object IDs")\nprint(data.head().to_string(index=False))'),
md("## 3 · Analyse\nCovariance eigenspectrum describes dispersion of sampled points, not connectivity or physical topology. We aggregate acquisition-level descriptors per object, then bootstrap whole independent objects. Descriptive 95% percentile intervals need at least three objects per group; small samples are exploratory. Use consistent measurement calibration, and treat projected z=0 data explicitly as a projection."),
code('repeats, objects, summary, figure = export_all(data, OUTPUT_DIR, UNIT, DEMO, N_BOOT, SEED)\nprint(summary.to_string(index=False))\nimport matplotlib.pyplot as plt\nplt.show()'),
md("## 4 · Interactive 3D view and scientific export\nThe standalone HTML file contains an orbit camera, selectable acquisitions, scale bar, zoom and coverage disclosure. It embeds the input coordinates used for display; share cautiously. Plotly is optional and renders only if installed. Display uses at most the first 60 sorted repeat clouds and 1,500 points each; statistical analysis retains all accepted points."),
code('print("Export folders:", OUTPUT_DIR)\nfor path in sorted(Path(OUTPUT_DIR).glob("*")):\n    print(path.name, path.stat().st_size, "bytes")\ntry:\n    import plotly\nexcept ImportError:\n    print("Plotly not installed; open interactive_clouds.html in a browser instead.")\nelse:\n    pfig = plotly_view(data, UNIT, DEMO)\n    pfig.show()'),
md("## 5 · Methods and limitations\n"+(root/"Fingerprint3D.md").read_text().split("### What gets measured")[1].split("### Local testing")[0].strip()+"\n\nSource context: [Nature Communications (2025)](https://www.nature.com/articles/s41467-025-60559-x). Not a reproduction of their pipeline. No independent experimental validation claimed. Cite GenomicFlow (2026), Fingerprint 3D (prototype 0.1.0), and the underlying measurement sources separately.")
]
nb={"cells":cells,"metadata":{"kernelspec":{"display_name":"Python 3","language":"python","name":"python3"},"language_info":{"name":"python","version":"3.10"},"colab":{"provenance":[],"name":"Fingerprint3D.ipynb"}},"nbformat":4,"nbformat_minor":5}
for i,c in enumerate(cells):c["id"]=f"fingerprint-{i}"
(root/"Fingerprint3D.ipynb").write_text(json.dumps(nb,ensure_ascii=False,indent=1))
