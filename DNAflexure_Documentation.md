# DNAflexure
## Complete user and scientific documentation

**Computational platform for analysis of sequence-encoded mechanical flexibility of B-DNA**

Version: unified single-folder distribution  
Execution modes: Streamlit web application and standalone Jupyter Notebook

---

# 1. Purpose and scope

DNAflexure is a sequence-analysis platform that maps DNA sequence windows to descriptor-specific lookup values associated with structural or mechanical properties of B-DNA. The software provides two interfaces over the same scientific concept:

1. **Streamlit application (`app.py`)** — interactive interface suitable for local use and deployment from a GitHub repository.
2. **Standalone Jupyter Notebook (`DNAflexure_Standalone_Analysis.ipynb`)** — a reproducible, editable analysis workflow that can be run directly from the downloaded project folder.

Both are delivered in this single directory. The notebook does not import `app.py` or require Streamlit to run. The Streamlit app uses the same descriptor registry and analysis definitions available in this directory.

DNAflexure is a sequence-based descriptor analysis tool. It does not perform molecular dynamics, solve an elastic-rod model, predict protein binding affinity, or directly measure DNA mechanics. Lookup-derived profiles should be interpreted according to the source, units, experimental context and limitations of each descriptor.

# 2. Compact single-folder package layout

Extract the ZIP and keep the project root intact. The distribution contains exactly five code artefacts: four Python files and one standalone notebook. All sequence examples and literature-derived datasets are kept in one `datasets/` directory.

```text
DNAflexure_Complete/
├── app.py                              # Streamlit web interface
├── dnaflex_analysis.py                 # Parsing, lookup, statistics, window engine
├── dnaflex_visuals.py                  # Sequence logos and scientific plots
├── ui_config.py                        # Annotated UI/plot tunable parameters
├── DNAflexure_Standalone_Analysis.ipynb # Independent local workflow
├── descriptors.yaml                    # Descriptor registry and lookup tables
├── requirements.txt
├── references.bib
├── flexibility_modes.webp
├── README.md
├── DNAflexure_Documentation.md
└── datasets/                            # All example and literature resources
```

The standalone notebook does not require Streamlit. The web application and notebook share the descriptor definitions and the dataset directory. Do not move individual files out of this root directory.

# 3. Installation

## 3.1 Recommended environment

Python 3.10–3.13 is recommended. Create a virtual environment to avoid conflicts with packages installed for other projects.

### Windows PowerShell

```powershell
cd path\to\DNAflexure_Complete
python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -r requirements.txt
```

### Linux/macOS

```bash
cd /path/to/DNAflexure_Complete
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
```

The unified `requirements.txt` installs the packages required for both interfaces. Users who only need the notebook may install the smaller notebook dependency set listed in `requirements_notebook.txt` when that file is present in the release. Streamlit is not imported by the notebook.

# 4. Running the Streamlit application

From the project root:

```bash
streamlit run app.py
```

Streamlit prints a local URL, usually `http://localhost:8501`. Open that address in a browser.

The Streamlit app can also be deployed from GitHub. Upload the complete project-root contents to one repository and select `app.py` as the application entry point in Streamlit Community Cloud. Do not upload only `app.py`: the application also needs the descriptor YAML file, Python modules, image assets, examples and literature datasets.

# 5. Running the Jupyter Notebook

The notebook is included at the project root:

```text
DNAflexure_Standalone_Analysis.ipynb
```

Launch JupyterLab:

```bash
jupyter lab
```

Open the notebook and execute its cells from top to bottom. Alternatively:

```bash
jupyter lab DNAflexure_Standalone_Analysis.ipynb
```

The notebook reads `descriptors.yaml` and the example/literature files relative to the project directory. It does not import `app.py`, Streamlit, or the Streamlit user-interface modules. This is intentional: a user can download the project, install the scientific Python dependencies and run the notebook without deploying the web app.

If Jupyter is launched from a different working directory, set the notebook's `ROOT` variable in the first setup cell to the extracted project folder.

# 6. Application workflow

## 6.1 Home

The Home page introduces the scientific objective and the mechanical modes considered by the application. It provides a conceptual overview of sequence-encoded B-DNA properties and directs the user to the input and analysis workflows.

The mechanical modes are distinct physical concepts. They should not be collapsed into a single generic quantity called flexibility unless a defined and validated model supports such a combination.

## 6.2 Upload and Analyse

The input interface supports:
- One FASTA file.
- Multiple FASTA files.
- Multi-record FASTA.
- Plain text containing a single sequence on one line.
- Wrapped plain-text sequence input.
- Example sequences supplied with the package.
- Supported NCBI accession or sequence retrieval workflows where enabled in the app.

The parser removes whitespace, converts lowercase bases to uppercase, and converts U to T. DNA IUPAC ambiguity symbols are accepted by the parser. A k-mer containing ambiguous symbols is not assigned a lookup value; it is recorded as missing (`NaN`). Missing k-mers are never silently converted to zero.

Each FASTA header is retained as the sequence identifier. If a plain sequence is supplied without a header, a default sequence identifier is assigned.

Input checks should include sequence length, number of records, valid symbols, GC content and whether the sequence is long enough for the selected descriptor's k-mer size.

## 6.3 Results

For each sequence and descriptor, the software calculates a native-resolution overlapping k-mer profile. The horizontal coordinate is the 1-based midpoint of each k-mer. No smoothing is applied to the native profile.

The Results interface may provide:
- Per-sequence descriptor line profiles.
- Sequence-level mean, standard deviation, median and quartiles.
- Number of resolved and missing k-mers.
- Across-sequence descriptive summaries.
- Boxplots and violin plots.
- Histograms and profile comparisons.
- Exportable result tables and figures.

For multi-record FASTA, each record is a separate sequence record. The user must decide whether records are independent biological replicates, technical replicates, sequence variants, or related constructs. The software cannot infer this from FASTA headers.

A plot containing many k-mer observations is descriptive. Adjacent overlapping k-mers are spatially dependent and must not be treated as independent replicates in a conventional statistical test.

## 6.4 Advanced: two-sample analysis

The two-sample workflow compares Group A and Group B. It reports sequence-level descriptor summaries and, where enabled, inferential statistics.

Potential outputs include:
- Group-specific sample sizes and means.
- Mean difference (Group B − Group A).
- Welch's two-sample t-test.
- Mann–Whitney U test.
- Hedges' g effect size.
- Confidence intervals for mean differences.
- Variance and distribution diagnostics.
- Benjamini–Hochberg adjusted p-values.

### Experimental design requirement

Inferential statistics are meaningful only if the records are independent experimental units or if the statistical model explicitly accounts for the dependence structure. Multiple sequence variants from one protein-binding experiment are not automatically independent biological replicates. A collection of motif variants should generally be treated as a descriptive construct panel unless replicated measurements are available.

The p53 high-/lower-affinity constructs in the literature folder have reported affinity information for their original assay context. They are not biological replicates and should not be treated as such. The CAP sequence variants have reported protein-bound kink context; their kink-angle labels are not replicate measurements of intrinsic free-DNA flexibility.

### Position-wise comparisons

Position-wise tests require equal-length sequences that are biologically aligned in the same orientation and coordinate system. Equal length alone does not establish homology or positional equivalence.

When the alignment requirement is satisfied, the application can compare descriptor values at corresponding k-mer midpoints. Position-wise p-values may be adjusted using Benjamini–Hochberg FDR. Adjacent positions are correlated because k-mers overlap; therefore position-wise p-values should be interpreted as exploratory unless the dependence structure is addressed.

## 6.5 Advanced: sliding-window analysis

Sliding-window analysis is intended for long DNA sequences. The default window size is 10 nt. The user can adjust the window size and step.

For each window, the software averages resolved native k-mer values whose midpoint coordinate falls inside the nucleotide window. This is a window-level summary of the selected lookup descriptor; it is not a new molecular measurement and should not replace the native k-mer profile.

When multiple sequences are compared position by position, they must have equal lengths and a defensible alignment. For sequences of different lengths, analyze each sequence independently or use a biologically justified alignment/resampling strategy rather than assuming coordinate correspondence.

## 6.6 Documentation

The Documentation page summarizes descriptor meanings, units, equations or lookup conventions, data interpretation and references. The accompanying markdown documentation and provenance audit provide the more detailed scientific background.

# 7. Descriptor calculation framework

## 7.1 Lookup-based sequence profiling

For a descriptor with k-mer size \(k\), sequence \(S=s_1s_2...s_L\), and lookup function \(f\), the value at start position \(i\) is:

\[
P_i=f(s_i,s_{i+1},...,s_{i+k-1})
\]

for \(i=1,...,L-k+1\), provided all bases in that k-mer are unambiguous and the k-mer is present in the lookup table.

The midpoint coordinate is:

\[
x_i=i+\frac{k-1}{2}
\]

The number of possible overlapping windows is \(L-k+1\). The number of resolved windows may be smaller when the sequence contains ambiguous bases or lookup entries are absent.

## 7.2 Descriptor-specific interpretation

The descriptor registry in `descriptors.yaml` is the authoritative computational input for the lookup tables. The registry stores descriptor names, k-mer size, units, descriptive metadata and the k-mer-to-value mapping.

The following distinctions are essential:

- **DNase I-derived values:** sequence-dependent DNase I cleavage/bending-propensity proxy. The values are in arbitrary units and are not a direct elastic bending modulus.
- **Nucleosome-positioning preference (NPP):** nucleosome-associated sequence preference. It is not a direct bending modulus and is reported in arbitrary units.
- **Twist dispersion:** a torsional variability descriptor. It is not automatically a torsional stiffness or torsional modulus.
- **Stretching stiffness:** the supplied local lookup scale is expressed in pN/Å. It must not be confused with the effective stretch modulus of an entire DNA duplex, commonly expressed in pN. Its 16-entry provenance remains subject to the audit.
- **Wedge-angle magnitude:** an intrinsic curvature-related parameter. Magnitude-only values do not contain the full directional information required to reconstruct a complete three-dimensional curvature trajectory.

Do not compare numerical magnitudes across descriptors with different units or meanings. Do not average them into a global flexibility score without a justified normalization and validation framework.

# 8. Statistical methods and interpretation

## 8.1 Descriptive statistics

For resolved values \(x_1,...,x_n\), the application may report:
- Mean.
- Sample standard deviation.
- Median.
- First and third quartiles.
- Interquartile range.
- Number of resolved values.
- Number of missing values.

These statistics describe the observed lookup values for the supplied sequence. They do not quantify biological replicate uncertainty unless the input records represent independent replicates.

## 8.2 Welch's t-test

Welch's t-test compares group means without assuming equal population variances. Its assumptions still include independent observations and a suitable sampling distribution. With very small group sizes, inference is fragile and confidence intervals may be wide.

## 8.3 Mann–Whitney U test

The Mann–Whitney U test compares rank distributions between two independent groups. It is not automatically a test of medians unless additional distributional assumptions hold.

## 8.4 Effect size

Hedges' g is a small-sample corrected standardized mean difference. The sign convention in DNAflexure is Group B minus Group A. Report the group ordering explicitly when interpreting positive or negative values.

## 8.5 Multiple testing

When many positions or descriptors are tested, unadjusted p-values inflate the expected number of false positives. Benjamini–Hochberg adjustment controls the false discovery rate under its assumptions. The tested family must be defined and reported.

## 8.6 Sequence logo interpretation

The standalone Jupyter notebook also includes a dedicated two-sample sequence-logo section. It renders Group A and Group B logos side by side and a signed Group B − Group A frequency-difference logo, and saves all three as 600-dpi PNG files in `notebook_results/`.

The aligned nucleotide logos show position-specific nucleotide frequencies. The signed difference logo shows Group B minus Group A nucleotide frequency. These are composition plots, not mechanical-property profiles and not necessarily information-content logos. They are appropriate only for equal-length aligned sequences with consistent orientation.

# 9. Literature-derived example datasets

The `datasets/` folder contains all example and literature-derived sequence constructs, with a manifest describing source and interpretation. The examples include CAP-binding-site variants, p53 response-element constructs, p53 affinity comparison constructs and DNA stretching motif constructs.

These datasets have different experimental endpoints:
- CAP examples relate to protein-bound DNA kink/bending geometry.
- p53 examples relate to response-element sequence architecture, cooperativity or affinity as specified in the cited study.
- Stretching examples relate to reported computational stretch-rigidity estimates for specified motif constructs.

These endpoints are not interchangeable. A reported protein-bound kink angle is not a free-DNA bending persistence length. Protein-binding affinity is not a mechanical stiffness. A computational stretch-rigidity estimate is not necessarily an experimentally measured force-extension modulus.

The dataset manifest and literature README should be consulted before interpreting any example. The original publication's assay conditions, construct architecture, sequence orientation and measurement definition should accompany any result reused in a manuscript.

# 10. Plotting and publication export

DNAflexure uses interactive Plotly visualizations in the Streamlit interface and Matplotlib in publication-oriented exports and the Jupyter notebook.

Recommended figure practice:
- Use Arial where available, with a metrically compatible sans-serif fallback.
- Keep axis titles and tick labels readable at final publication dimensions.
- Use consistent line weights and distinguish groups using both colour and line style where possible.
- Show uncertainty bands only when the underlying replicate structure supports them.
- State descriptor units explicitly.
- State k-mer size and coordinate convention in figure legends.
- Report sliding-window size and step.
- Avoid smoothing unless the smoothing operation and parameters are explicitly described.
- Export vector formats (PDF/SVG) for line art and high-resolution raster formats for journal systems that require them.

A publication-ready appearance does not itself validate the scientific model. Figure legends should identify the lookup source, sequence set, biological context, replicate unit, statistical test and multiple-testing correction.

# 11. Output files

Notebook outputs are written to `notebook_results/` by the notebook workflow. Typical outputs include CSV tables, PNG/PDF plots and a ZIP archive where configured.

Streamlit downloads are generated through the application interface. Save exported files to a separate results directory so that input data and source code remain unchanged.

# 12. Reproducibility and provenance

For every analysis, preserve:
1. DNAflexure release/version.
2. Input FASTA or plain-text sequence file.
3. Sequence identifiers and orientation.
4. Descriptor name and k-mer size.
5. Lookup-table version and provenance.
6. Handling of ambiguous bases.
7. Sliding-window parameters, if used.
8. Group definitions and replicate unit.
9. Statistical test and alternative hypothesis.
10. Multiple-testing procedure and tested family.
11. Plot export settings.

The lookup-table provenance audit identifies descriptor tables whose exact source mapping is not yet verified. Those tables should be described as legacy or provisional lookup scales until their complete provenance is established. Do not claim that every entry is directly reproduced from a cited publication unless the exact table and mapping have been checked.

# 13. Troubleshooting

## `FileNotFoundError: descriptors.yaml`

Run the notebook or Streamlit command from the extracted project root. Confirm that `descriptors.yaml` is beside `app.py` and the notebook.

## Missing Python package

Activate the intended virtual environment and run:

```bash
python -m pip install -r requirements.txt
```

## Streamlit cannot find a module

Do not move `app.py` away from its supporting modules. Keep the complete project root together and launch Streamlit from that directory.

## Notebook cannot find examples

Set `ROOT` in the first notebook setup cell to the extracted project directory. Confirm that the `datasets/` and `datasets/` directories are present.

## Empty or missing profile values

Check sequence length relative to the descriptor k-mer size. Ambiguous IUPAC bases cause affected k-mers to be marked missing. This is intentional and avoids treating unknown sequence as a zero-valued mechanical descriptor.

## Statistical tests return NaN

A test may be undefined when there are too few independent observations, zero within-group variance, or insufficient valid positions. Do not replace undefined p-values with zero. Review the replicate design and resolved data counts.

# 14. Recommended reporting language

For a lookup-derived profile:

"Sequence-specific profiles were generated by mapping overlapping k-mers to the corresponding descriptor lookup table. Values were plotted at k-mer midpoint coordinates. K-mers containing ambiguous nucleotide symbols were treated as missing."

For a sliding-window summary:

"Window-level descriptor values were calculated as the arithmetic mean of resolved native k-mer lookup values whose midpoint coordinates fell within each 10-nt window, advanced by the specified step size."

For two-group comparisons:

"Sequence-level means were used as the observational units for group comparisons. Welch's t-test and Mann–Whitney U test were applied as complementary analyses, with Hedges' g reported using Group B minus Group A as the effect direction. The independence of sequence records was assessed from the experimental design."

These statements should be adapted to the actual analysis. Do not state that FASTA records are biological replicates unless that is established by the experiment.

# 15. Citation and scientific-use note

Use the citations listed in `LITERATURE_REFERENCES.md`, `references.bib`, the literature dataset manifest and the lookup provenance audit. Verify the original article and supplementary information before reusing exact sequence constructs or quantitative measurements in a publication.

DNAflexure is a research and educational analysis platform. It reports calculations based on supplied sequences and lookup tables; it does not replace experimental measurements or a validated physical model of DNA mechanics.


---

# DNAflexure: User and Scientific Documentation

## 1. Overview
DNAflexure maps DNA sequence k-mers to descriptor-specific lookup values associated with structural or mechanical properties of B-DNA. It provides two ways to work with the same project: an interactive Streamlit application (`app.py`) and a standalone Jupyter notebook (`DNAflexure_Standalone_Analysis.ipynb`). The notebook does not import Streamlit.

DNAflexure is a lookup-based sequence-analysis platform. It is not a molecular-dynamics simulator, an elastic-rod solver, a protein-binding predictor, or a direct experimental measurement. Interpret every descriptor according to its source, unit, experimental context and limitations.

## 2. Compact folder contents
- `app.py` — Streamlit interface and workflows.
- `DNAflexure_Standalone_Analysis.ipynb` — independent Jupyter analysis, including two-sample logos.
- `dnaflex_analysis.py` — parsing, descriptor profiling, summaries, statistics and sliding-window calculations.
- `dnaflex_visuals.py` — Plotly/Matplotlib figures, two-sample sequence logos and publication exports.
- `descriptors.yaml` — central k-mer lookup registry and descriptor metadata.
- `requirements.txt` — dependencies for both interfaces.
- `datasets/` — consolidated multi-record FASTA and plain-text input examples.
- `datasets/` — literature sequence constructs, dataset manifest and dataset notes.
- `flexibility_modes.webp` — application graphic.
- `references.bib` — bibliography.
- `DNAflexure_Documentation.md` — this guide.

Keep the folder structure intact.

## 3. Installation
Use Python 3.10–3.13 and preferably a virtual environment. From the extracted project directory run:

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate
# Linux/macOS: source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
```

The single requirements file supports both the notebook and Streamlit app.

## 4. Run either interface
### Jupyter notebook
```bash
jupyter lab DNAflexure_Standalone_Analysis.ipynb
```
Run cells from top to bottom. The notebook reads `descriptors.yaml` and the adjacent example/literature folders.

### Streamlit
```bash
streamlit run app.py
```
For GitHub deployment, upload the complete folder contents to the repository root and set `app.py` as the Streamlit entry point. Do not upload `app.py` alone.

## 5. Input formats
The application accepts FASTA/multi-FASTA, multiple records, plain single-line DNA and wrapped plain-text DNA. FASTA headers define record names. U is converted to T. Supported IUPAC ambiguity symbols are retained in sequences; any k-mer containing an ambiguous symbol is excluded from lookup-based numerical profiles and represented as missing (NaN), never as zero.

Use `datasets/DNAflexure_examples.fasta` to inspect representative FASTA records. `single_sequence_plain.txt` and `wrapped_sequence_plain.txt` illustrate non-FASTA input.

## 6. Descriptor profiling
For a descriptor with k-mer length k, the program calculates overlapping k-mer lookup values at every valid start position. Coordinates are reported at the k-mer midpoint (1-based). No smoothing, interpolation or rolling average is applied to the native profile. A sequence shorter than k cannot be profiled for that descriptor.

The registry in `descriptors.yaml` is the source of descriptor names, k-mer sizes, values and metadata. Preserve it with the application. Do not infer a physical unit from a descriptor label alone; consult the descriptor metadata and cited source.

## 7. Two-sample comparison and sequence logos
The Advanced → Two-sample comparison workflow accepts Group A and Group B sequences. Sequence-logo comparison requires equal-length sequences in a common positional coordinate system. It presents Group A and Group B nucleotide-frequency logos and a signed base-frequency difference (Group B − Group A). These are nucleotide-composition logos, not mechanical-flexibility logos or information-content logos.

At each position, A/C/G/T frequencies are calculated using unambiguous bases available at that position; ambiguous symbols are excluded from that position's denominator. A signed difference indicates a change in base frequency, not a change in a DNA mechanical descriptor.

Equal sequence length alone does not establish biological alignment. Confirm orientation, positional homology and construct design before interpreting position-wise plots or logos.

## 8. Statistics and replicate interpretation
Sequence-level summaries and group comparisons are descriptive unless the input records represent independent biological or technical replicates and the design supports the selected test. Literature construct variants are not automatically independent replicates. Do not interpret p-values calculated across variant panels as biological inference. Overlapping k-mers are dependent observations and must not be treated as independent replicates.

Where applicable, report sample definitions, replicate type, sample size, test, effect size, confidence interval and multiple-testing correction. Distinguish exploratory descriptive comparisons from confirmatory statistical inference.

## 9. Sliding-window analysis
The Advanced → Sliding-window analysis workflow divides long sequences into windows using user-defined window and step sizes. Each window is profiled using the selected descriptor, and a window-level summary is calculated from valid k-mer values. The reported coordinate should be interpreted relative to the window and sequence coordinate system. Ambiguous-containing k-mers are omitted rather than assigned zero.

Window size and step size affect resolution and overlap. Adjacent windows are therefore not independent observations.

## 10. Literature datasets
The `datasets/` folder contains all input examples, CAP DNA kink/bending variants, p53 response-element/affinity/cooperativity constructs and DNA stretching-related motif constructs. Consult `LITERATURE_DATASET_MANIFEST.csv` and `README_LITERATURE_DATASETS.md` for source context and intended interpretation. These datasets represent distinct experimental endpoints and must not be pooled as if they measured the same property. Computationally estimated stretching values must be distinguished from direct single-molecule measurements.

## 11. Scientific limitations and descriptor caveats
- DNase I and NPP values are arbitrary-unit proxies; NPP reflects nucleosome-associated sequence preference and is not an elastic bending modulus.
- Twist dispersion is a variability proxy, not a torsional modulus.
- The legacy local stretching-stiffness table is expressed in pN/Å; its exact 16-entry provenance remains unresolved. It must not be confused with a whole-duplex stretch modulus expressed in pN.
- Wedge-angle magnitude provides intrinsic-curvature information but does not encode complete directional geometry.
- Lookup-derived values inherit the limitations of their source datasets and parameterization.
- Literature sequence variants are not automatically independent biological replicates.

## 12. Figures and exports
The application provides interactive profiles and comparative plots. Publication exports include static figure formats where available. Preserve the original sequence files and analysis settings alongside exported plots. For reproducibility, record the software version, descriptor, k-mer size, lookup registry version, ambiguous-base handling, window size/step, group definitions, alignment assumptions and statistical method.

## 13. Troubleshooting
- **Missing module:** activate the intended environment and rerun `pip install -r requirements.txt`.
- **Lookup file not found:** run commands from the extracted project folder and keep `descriptors.yaml` beside the Python files.
- **No valid profile:** check sequence length relative to k and inspect ambiguous bases.
- **Logo unavailable:** verify that both groups contain sequences of equal length and that the records share a valid positional alignment.
- **Unexpected statistical significance:** verify the independent-replicate structure; do not treat overlapping k-mers or literature variants as independent biological replicates.

## 14. Citation and reporting
Cite the original source associated with each descriptor and cite relevant literature datasets using the supplied manifest and bibliography. In reports, describe DNAflexure outputs as lookup-derived sequence profiles rather than direct measurements of DNA mechanics. State the descriptor, unit, k-mer size, handling of ambiguous bases and all comparison assumptions.


## Web application controls and performance

The Streamlit web application is intended for moderate-sized FASTA inputs (recommended maximum 5 MB per uploaded file). Use the standalone Jupyter notebook for larger genomes, many thousands of sequences, or memory-intensive analyses. The notebook runs locally and does not depend on Streamlit.

The Upload page provides an explicit **Run Analysis** action; users do not need to use Ctrl+Enter. The Advanced page has separate actions for two-sample and sliding-window analyses. The long-sequence plot displays the across-sequence mean at each window position with a descriptive ±1 SD band. Individual sequence traces are optional and hidden by default to avoid overplotting.

All example and literature-derived sequence resources are stored together in the single `datasets/` directory. UI colours, borders, dimensions, plot defaults, upload guidance and window defaults are annotated in `ui_config.py`; modify that file to adjust appearance without changing analysis methods.


## Three-mode B-DNA deformation framework (registry v1.1.0)

DNAflexure groups descriptors into Bending, Twisting and Stretching modes. The mode label is a navigation and interpretation aid, not evidence that the underlying mechanical coordinates are independent. Each descriptor retains its original unit and provenance status; no composite flexibility score is computed.

The analysis engine reads both inline YAML `values` dictionaries and external CSV lookup tables. CSVs are loaded lazily. The optional higher-order tables are `datasets/tables/mgw_4mer.csv`, `datasets/tables/helical_rise_4mer.csv` and `datasets/tables/dnase1_6mer.csv`. See `datasets/tables/README.md` for the accepted CSV schema.

The Matplotlib visualization module includes `plot_multimode_profile` (three stacked axes sharing a 1-based nucleotide coordinate) and `plot_stretching_dual_regime` (local axial stiffness and blunt-end stacking energy on separate y-axes). Publication exports are saved at 600 dpi when an output stem is supplied.

Scientific cautions: local axial stiffness in pN/Å is not whole-duplex stretch rigidity in pN; blunt-end stacking free energy in kcal/mol is a distinct unstacking endpoint; DNase I/NPP/TRX descriptors are not macroscopic elastic moduli; and literature motif variants are not biological replicates. The axial-stiffness lookup and twist-dispersion table retain provisional or table-mapping-unverified provenance until their numeric entries are independently traced.
