# What does a blood RNA panel tell us about cell balance?

The lymphocyte RNA score tracked blood composition at the same draw. The clinical ratio has the lymphocyte fraction in its denominator. This positive control is verified from aggregate statistics.

[Interactive article](https://synthoryai.github.io/blood-rna-cell-balance/) · [Methods and decisions](METHODS.md) · [Full verification runs](https://github.com/synthoryai/blood-rna-cell-balance/actions/workflows/verify.yml) · [CSV](docs/estimates.csv) · [JSON](docs/evidence.json)

## Study

We used same-draw data from Austin emergency-department patients and Vancouver heart-failure clinics. We estimated the partial correlation of a six-gene lymphocyte score with log₂ NLR, adjusting for a three-gene neutrophil score, age and sex. Six Austin participants with age coded “90+” were excluded. The Vancouver GEO record uses GPL11532. The processing description in Shannon et al. also mentions GPL6244.

Adjusted correlations with the log₂ neutrophil-to-lymphocyte ratio were −0.769 in Austin (132 of 138) and −0.440 in Vancouver (197 of 197). Both upper 95% limits were below −0.10. The model adjusted for age, sex and a neutrophil RNA score.

The lymphocyte fraction is the denominator of the clinical ratio. A greater fraction can raise the RNA score and lower the ratio. This is a useful positive control. It provides no calibration of absolute cell counts, cell state or future risk. Related associations were previously described.

## Reproduce

**Aggregate-statistic reproduction** · 132 Austin and 197 Vancouver observations

The run recomputes partial correlations and intervals from aggregate statistics, checks the array mapping and retains the original age exclusions. Raw sequencing, array normalization and individual sample joins are outside this release.

Inputs include frozen cohort cross-products and public GPL11532 annotation. [Manifest](inputs.json) · [Reference answers](expected.json) · [Study implementation](study.py)

Use 64-bit CPython 3.13.5. The example below uses Windows PowerShell.

```powershell
git clone https://github.com/synthoryai/blood-rna-cell-balance.git
cd blood-rna-cell-balance
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --only-binary=:all: -r requirements.txt
.\.venv\Scripts\python.exe reproduce.py
```

On Linux or macOS, use the same clone and directory, followed by

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: -r requirements.txt
.venv/bin/python reproduce.py
```

In an activated 3.13 environment the full command is `python reproduce.py`. Input transfer is 5.6 MB from public sources, plus the Python environment. Allow up to 2 GB of working disk space and 4 GB of available RAM as planning estimates. Runtime depends on download speed. Allow several minutes. No token or model API is required.

The command checks the inputs and calculates new results before reading out agreement. It compares keys, order, counts, categories and decisions exactly and uses absolute tolerance 1e-10 and relative tolerance 0 for floating-point estimates. It exits with a failure on drift. Field counts include metadata. They do not measure confidence in a biological conclusion.

Open `work/report/index.html` for your calculation and its CSV, JSON and verification receipt. Prior successful outputs are moved out of the current report on rerun. Downloaded files in `work/cache` are checked again before use. To run from empty storage use a new clone. The [published figure](https://synthoryai.github.io/blood-rna-cell-balance/) reads only the reviewed reference data at build time.

## Test and inspect

Run `python -m unittest -v` for offline regression tests and `python build_page.py` to rebuild the published page. Check `git diff --exit-code -- docs`. GitHub Actions performs the full calculation on a fresh runner and stores only aggregate outputs. Open a successful run to download its reproduction artifact and see the exact source revision.

## Interpretation

With the same adjustment, correlations with the log lymphocyte fraction alone were +0.772 and +0.474. Those with the log neutrophil fraction were −0.627 and −0.183. These are consistent with composition contributing to the result.

Collect absolute cell counts and independent measures of cell state to separate cell numbers from RNA per cell.

Synthory conducted a secondary analysis with internal AI review. The numerical check does not validate the upstream research process or establish a clinical decision rule. Original investigators and data providers retain credit for the studies linked below. Follow each provider’s terms for access and reuse.

- [O’Connell et al. · leukocyte composition and whole-blood RNA variation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10872590/)
- [Wan et al. · NLR-associated transcription in chronic heart failure](https://pubmed.ncbi.nlm.nih.gov/29901123/)
- [PRJNA949611 · Austin blood RNA-seq](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA949611)
- [Shannon et al. · whole-blood gene expression in chronic heart failure](https://doi.org/10.1186/s12864-016-3460-1)
- [GSE77343 · Vancouver · heart failure clinic, GPL11532 array annotation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE77343)
- [Becht et al. · MCP-counter marker signatures](https://doi.org/10.1186/s13059-016-1070-5)
