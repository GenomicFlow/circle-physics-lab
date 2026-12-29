# CirclePhysics Lab

**Three complementary notebooks for the geometry and quality of circular-shape measurements.**

GenomicFlow · v0.1.1 prototype · import and onboarding update · experimental research software concept

![CirclePhysics Lab: three fictional v0.1.0 demonstration previews](social-preview.png)

| Notebook | Question it helps explore | Run now |
| --- | --- | --- |
| **[CircleDynamics](CircleDynamics.ipynb)** | How do *observed* geometric descriptors vary over time, and where is missing data? | [Open in Colab](https://colab.research.google.com/github/GenomicFlow/circle-physics-lab/blob/main/CircleDynamics.ipynb) |
| **[TopoTruth](TopoTruth.ipynb)** | How well do independently supplied reference and observation labels agree, accounting for abstentions? | [Open in Colab](https://colab.research.google.com/github/GenomicFlow/circle-physics-lab/blob/main/TopoTruth.ipynb) |
| **[Fingerprint 3D](Fingerprint3D.ipynb)** | How does measured shape geometry vary across independently observed objects? | [Open in Colab](https://colab.research.google.com/github/GenomicFlow/circle-physics-lab/blob/main/Fingerprint3D.ipynb) |

[CircleDynamics preview](CircleDynamics-preview.svg) · [TopoTruth preview](TopoTruth-preview.svg) · [Fingerprint 3D preview](Fingerprint3D-geometry.png)

## Choose the input you actually have

| What you have | Where to start | Downloadable CSV examples |
| --- | --- | --- |
| Coordinates of landmarks measured at different time points | CircleDynamics | [2D template](CircleDynamics-template.csv) · [3D template](CircleDynamics-template-3d.csv) · [Fictional example](CircleDynamics-example.csv) |
| Independent reference labels and observation labels for inert ring standards | TopoTruth | [Empty template](TopoTruth-template.csv) · [Fictional example](TopoTruth-example.csv) |
| Previously measured numeric x, y, z observations | Fingerprint 3D | [Empty template](Fingerprint3D-template.csv) · [Fictional example](Fingerprint3D-example.csv) |
| A FASTA or GenBank file | [CircleLedger sequence-coordinate viewer](https://genomicflow.github.io/circle-ledger/) | Not a measurement CSV; no physical coordinates can be inferred from a sequence alone. |

Every notebook offers a built-in demonstration, local CSV/TSV input, or a Colab file chooser, and writes the example and template files for inspection before import. Templates contain only headers; fill them with authorized, independently measured data. Examples are entirely fictional. Keep coordinates in a consistent calibrated unit. A textual sequence's base positions (1, 2, 3…) are **sequence coordinates**, not physical x/y/z coordinates. A schematic display cannot substitute for measured 3D points or independently established reference labels.

## Start in minutes

Open any of the notebooks and run all cells with its default demonstration. Each contains its own illustrative input generator and analysis; no account or research data is needed for local execution. In Colab, use the normal Colab runtime and the documented optional display libraries. See each notebook for the exact CSV input contract and export options. All default inputs and preview graphics are **fictional geometric demonstrations**, not biological samples, experimental observations, or model performance claims.

## Scientifically responsible scope

The notebooks analyze supplied numerical geometry or supplied measurement labels for inert ring standards. They do not process genomic or biological sequence data, infer physical molecular topology, identify or classify plasmids, call genes, predict molecular structure, or provide experimental protocols. A 3D display is a view of supplied coordinates, not confirmation of a molecule's native conformation. Statistical precision depends on the measurement, independence, sampling, and calibration assumptions described in each notebook. There is no independent experimental validation or peer-reviewed evaluation of this software yet.

## Documentation and tests

- [CircleDynamics guide](CircleDynamics.md)
- [TopoTruth guide](TopoTruth.md)
- [Fingerprint 3D guide](Fingerprint3D.md)
- [Verification notes](VALIDATION.md)
- [Optional C++17 numerical kernel](Native-Cpp.md): local centroid/covariance demonstration independently checked against NumPy; not required by the Colab notebooks.

Software citation: GenomicFlow (2026), *CirclePhysics Lab* (v0.1.1 prototype) [Computer software], https://github.com/GenomicFlow/circle-physics-lab. Please identify the module and commit or version used in publications. [Machine-readable citation](CITATION.cff). No DOI or paper has been assigned. Public source is available for inspection; no additional project license is implied.

## Research context and prior work

These tools operate on supplied measurements or artificial geometric examples, rather than performing the experimental image acquisition, reconstruction or molecular topology methods described in the literature. For context on current research in measurement of DNA shape, see Holmes et al. (2025), [Nature Communications](https://doi.org/10.1038/s41467-025-60559-x); and Wiggins et al. (2026), [Small](https://doi.org/10.1002/smll.202514267). For the established Wilson score interval used descriptively in TopoTruth, see Wilson (1927), [JASA](https://doi.org/10.1080/01621459.1927.10502953). No novelty or priority claim is made for these statistical and geometry methods.

Maintained under GenomicFlow and developed with AI coding assistance. Feedback: [open an issue](https://github.com/GenomicFlow/circle-physics-lab/issues). Please do not share confidential measurements or identifiers publicly. See also [CircleLedger](https://github.com/GenomicFlow/circle-ledger), a separate prototype for supplied sequence-coordinate bookkeeping.
