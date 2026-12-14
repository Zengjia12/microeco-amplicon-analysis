# Microeco Amplicon Analysis

A Codex skill for reproducible downstream analysis of 16S/ITS amplicon studies with the R [`microeco`](https://github.com/ChiLiubio/microeco) package.

The skill routes an analysis from feature-table import and preprocessing through taxonomic composition, alpha and beta diversity, differential abundance, environmental explanation, optional functional prediction, visualization, and evidence-based conclusions.

## Contents

- `SKILL.md`: core workflow and decision rules.
- `references/workflow.md`: API examples derived from the official microeco tutorial.
- `references/conclusions.md`: evidence-to-conclusion and reporting rules.
- `references/source_provenance.md`: upstream versions, commits, citations, and local source map.
- `references/microeco_tutorial/`: vendored snapshot of the official microeco tutorial at commit `2df9bbccb70694230d83fbfbb9447a466beee13d`.
- `scripts/validate_inputs.R`: schema and consistency checks for feature, sample, taxonomy, and tree inputs.
- `scripts/run_workflow.R`: configurable end-to-end microeco workflow.
- `scripts/summarize_results.R`: deterministic evidence summary generated from the exported result tables.

## Install

Clone the repository into the personal Codex skills directory.

PowerShell:

```powershell
git clone https://github.com/Zengjia12/microeco-amplicon-analysis.git "$HOME\.codex\skills\microeco-amplicon-analysis"
```

macOS/Linux:

```bash
git clone https://github.com/Zengjia12/microeco-amplicon-analysis.git "$HOME/.codex/skills/microeco-amplicon-analysis"
```

Start a new Codex turn after installation, then invoke:

```text
Use $microeco-amplicon-analysis to analyze this 16S amplicon project.
```

## R requirements

The core workflow requires R, `microeco`, and `ggplot2`. Tree-based UniFrac and Faith's PD additionally require `GUniFrac` and `picante`; the environmental ordination plot uses `ggrepel`; environmental imputation uses `mice`. Method-specific dependencies include `FSA`/`rcompanion` for `KW_dunn`, `agricolae` for one-way ANOVA post-tests, and the packages listed for other differential-abundance methods in `references/workflow.md`.

The feature table should be a feature-by-sample count table with features as row names and samples as column names. Sample metadata must use sample names as row names. The taxonomy table must use the same feature names as row names.

`microeco` starts from an OTU/ASV or other feature table. Raw FASTQ quality control and denoising should be completed upstream with tools such as QIIME 2 or DADA2.

## Input validation

```text
Rscript scripts/validate_inputs.R --otu FEATURE.csv --samples METADATA.csv --taxonomy TAXONOMY.csv --group GROUP_COLUMN [--tree TREE.nwk]
```

## End-to-end run

```text
Rscript scripts/run_workflow.R --otu FEATURE.csv --samples METADATA.csv --taxonomy TAXONOMY.csv --group GROUP_COLUMN --outdir RESULTS [--tree TREE.nwk] [--seed 123] [--rarefy-depth N] [--alpha-method KW] [--permutations 999] [--diff-method KW] [--diff-filter 0.001] [--kingdom-pattern "Bacteria|Archaea"] [--env-cols pH,TOC] [--complete-na FALSE] [--faprotax TRUE]
```

The workflow saves cleaned input tables, alpha/beta diversity outputs, PERMANOVA and PERMDISP results, differential taxa, optional environmental and FAPROTAX results, figures, raw and analyzed R objects, input MD5 checksums, `sessionInfo()`, citation information, and an analysis manifest. It rejects unknown options, forwards the seed to rarefaction, and records filters and permutation settings.

Generate a table-backed evidence summary after the workflow:

```text
Rscript scripts/summarize_results.R --outdir RESULTS
```

This writes `RESULTS/results_summary.md`. Keep each conclusion linked to its exported table or figure, and distinguish association, prediction, and causation.

## Upstream attribution

The bundled tutorial and documented API patterns come from the official [microeco](https://github.com/ChiLiubio/microeco) and [microeco_tutorial](https://github.com/ChiLiubio/microeco_tutorial) repositories. See `references/source_provenance.md` for commits and citations.
