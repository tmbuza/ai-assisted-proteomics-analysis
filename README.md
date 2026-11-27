# AI-Assisted Proteomics Analysis with Python

A learner guide for moving from quantified protein measurements to results you can inspect, verify and explain. Follow **synthetic practice → published ubiquitin enrichment → your own study**, with seven steps for each dataset.

## Start

Open `00-setup.qmd` or preview the guide with `quarto preview`. Activate a Python environment, then:

```bash
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python -m pip check
python scripts/python/check_inputs.py data/synthetic
python scripts/python/run_workflow.py data/synthetic results/synthetic
python scripts/python/verify_protein.py data/synthetic results/synthetic SYN00001
python scripts/python/create_report.py results/synthetic reports/synthetic-report.html
```

The bundled public dataset is available under `data/ubiquitin/`; substitute that folder and `results/ubiquitin`, and verify `UBI01843`. No network or R installation is needed to run the bundled data. Optional recreation of the DEP inputs uses Python/pyreadr and pinned source checksums.

## What is included

- 26 guide pages and an editable report template.
- Synthetic LFQ-like data: 1,200 fictional proteins, 16 simulated biological samples, separate truth table.
- Published DEP UbiLength subset: 2,907 protein groups, three Ctrl and three Ubi4 experimental replicate labels, source-row/flag audit and provenance.
- Fourteen PNG figure families per dataset, saved numerical/display tables, input/script checksums and package versions.
- Observed-value Welch comparison, BH adjustment, nominal intervals and normalization sensitivity analysis.
- Independent raw-input protein verification and portable HTML report generation.

## Scientific scope

Starts from quantified protein-group abundance tables, not raw spectra. The main engine supports independent, unpaired two-group comparisons. It does not fit paired/batch/covariate models, handle TMT-specific structure or perform peptide-level inference. It never imputes absent values.

The published example measures affinity enrichment rather than whole-cell abundance. The DEP design table does not establish independent biological sampling; its tests are exploratory and conditional on independence, not confirmatory biological evidence. Counts differ from DEP because its original preprocessing and empirical-Bayes method are not reproduced.

See `data/provenance/`, `THIRD-PARTY-NOTICES.md`, and the appendix for sources, assumptions and extensions. Learner reports live in ignored `reports/`; templates remain tracked. `requirements-tested.txt` records versions exercised on the build platform.

## Rendering

```bash
quarto render
```

Analysis and rendering are separate. Rerun Python after changing data or scripts; then render to refresh published copies in `docs/`.
