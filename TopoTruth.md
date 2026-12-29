# TopoTruth
A descriptive metrology agreement notebook for inert physical or synthetic ring standards. It compares existing reference/observation labels; it makes no measurements or topology predictions. This prototype was developed with AI coding assistance.

## Run
Open `TopoTruth.ipynb` in Google Colab or Jupyter and run all cells. The default sample is entirely fictional. Select CSV upload or local path in the final cell to use an inert-standard label table. Requires Python 3.10+, NumPy, pandas, Matplotlib. Plotly is optional for interactive charts; SVG and CSV outputs do not depend on Plotly. No explicit package installation or network fetch is performed by notebook code.

Input is UTF-8 CSV with exactly `record_id,reference,observation` and optional `instrument`. Unique nonblank identifiers; reference labels closed/open/blank; observation closed/open/abstain/blank. Blank reference rows are excluded and counted. Invalid labels and malformed fields are rejected. Blank observation and explicit abstention are distinct. One independent inert standard per row.

Outputs in `topotruth_output/`: counts JSON, confusion matrix, overall and instrument-level metric CSVs, stratum counts, and editable vector `agreement.svg`. Wilson 95% intervals are descriptive marginal confidence intervals for independent Bernoulli observations, not proof of correctness. Conditional agreement uses decided rows; coverage includes all known references. Undefined rates remain missing; reference errors, correlated replicates and selection bias are not modeled. No biological data or classifier is supported.

## Reproduce checks
```bash
MPLBACKEND=Agg python -m unittest -v test_topotruth.py
```
For a software citation use: GenomicFlow, *TopoTruth* [computer software]. No DOI or publication has been assigned.
