---
name: microeco-amplicon-analysis
description: Analyze 16S or ITS amplicon projects with the official R microeco workflow from feature-table import and preprocessing through composition, diversity, differential abundance, environmental explanation, visualization, and evidence-based conclusions.
---

# Microeco Amplicon Analysis

Use this skill when a project already has an amplicon feature table, sample metadata, and usually a taxonomy table. It covers the downstream workflow implemented by `microeco` and `file2meco`.

## Ground rules

- Treat the cloned official tutorial under `references/microeco_tutorial/` as the source of truth for API names, arguments, and example patterns. Read `references/source_provenance.md` when version or provenance matters.
- `microeco` starts from an OTU/ASV table or another feature table. Raw FASTQ filtering, primer removal, denoising, read merging, and chimera removal happen upstream in tools such as QIIME 2 and DADA2. Do not claim that `microeco` performs those operations.
- Inspect the real tables before selecting a group variable, taxonomic rank, normalization, or statistical method. Never invent metadata columns, p-values, figures, or biological conclusions.
- Preserve the original `microtable` object with `clone()` before destructive filtering, subsetting, or transformation.
- Use only functions documented in the local official tutorial or package help. If the installed version differs, verify the API with `?microeco`, `?microtable`, or the corresponding class help page.
- Write conclusions into an evidence summary that cites the generated result tables and figures. Use `references/conclusions.md`; do not return only plots or unsupported narrative.
- Treat `trans_func$cal_func()` output as predicted trait presence/absence and `cal_func_FR(abundance_weighted = FALSE)` as trait coverage/functional redundancy. Neither is a direct function measurement or, by itself, a group-level predicted-function abundance test. Follow `references/microeco_tutorial/14-Other_examples.Rmd` for the documented abundance-weighted FAPROTAX comparison pattern.

## First pass

1. Locate the feature table, sample table, taxonomy table, optional tree, optional environmental variables, and optional representative sequences.
2. Record the upstream pipeline, amplicon region, primers, taxonomy database and version, study groups, biological question, controls, and batch variables.
3. Check the runtime before a full run: `microeco` and `ggplot2` are the core packages; `GUniFrac` and `picante` are required for tree-based UniFrac and Faith's PD; `ggrepel` is needed by the documented environmental ordination plot; `mice` is needed for environmental imputation; method-specific dependencies include `FSA`/`rcompanion` for `KW_dunn`, `agricolae` for one-way ANOVA post-tests, and the packages listed in `references/workflow.md` for other differential methods. The workflow script checks the requested options.
4. Run the input checker before analysis:

```text
Rscript scripts/validate_inputs.R --otu FEATURE.csv --samples METADATA.csv --taxonomy TAXONOMY.csv --group GROUP_COLUMN [--tree TREE.nwk]
```

5. Resolve fatal schema errors before proceeding. Report warnings about zero-count samples, sample mismatches, missing taxonomy rows, singleton groups, and non-integer abundances. Input tables are expected to have identifiers in the first column, followed by data columns.

## Workflow

1. **Preprocess within the documented boundary.** Import a QIIME 2 result with `file2meco::qiime2meco()` where appropriate, or read data frames manually. Run `tidy_taxonomy()`, create the `microtable`, preserve `dataset_raw`, apply a documented domain filter only when justified (for example `Bacteria|Archaea` in a 16S study whose taxonomy contains other domains), remove documented contaminants only when justified, run `tidy_dataset()`, and apply abundance/occurrence filters only with an explicit rationale.
2. **Choose normalization by analysis.** Diversity, composition plots, differential abundance, and ordination do not automatically use the same transformation. Read `references/workflow.md` and state why rarefaction, TSS, CLR/RCLR, CSS, or another documented option is used.
3. **Explore the core structure.** Generate taxonomic composition, alpha diversity, beta diversity, ordination, group tests, and differential taxa with the official `trans_abund`, `trans_alpha`, `trans_beta`, and `trans_diff` classes.
4. **Explain when data permit.** Use `trans_env` for measured environmental variables and `trans_func` only for explicitly labeled predicted traits or functions.
5. **Export evidence.** Save the input manifest, raw and analyzed objects, cleaned tables, result tables, figures, `sessionInfo()`, package versions, random seeds, and plot-export status.
6. **Draw conclusions from the saved evidence.** Read `references/conclusions.md` before writing results. Separate description, association, prediction, and causal inference.

For an end-to-end project run, use:

```text
Rscript scripts/run_workflow.R --otu FEATURE.csv --samples METADATA.csv --taxonomy TAXONOMY.csv --group GROUP_COLUMN --outdir RESULTS [--tree TREE.nwk] [--seed 123] [--rarefy-depth N] [--alpha-method KW] [--permutations 999] [--diff-method KW] [--diff-filter 0.001] [--kingdom-pattern "Bacteria|Archaea"] [--env-cols pH,TOC] [--complete-na FALSE] [--faprotax TRUE]
```

The script rejects unknown options, preserves the unfiltered `dataset_raw` object, forwards `--seed` to rarefaction, and records the requested permutations and filtering parameters in `analysis_manifest.txt`. If `--rarefy-depth` is omitted, diversity is calculated on unrarefied counts and the script emits an explicit warning.

After a workflow run, generate a table-backed evidence summary:

```text
Rscript scripts/summarize_results.R --outdir RESULTS
```

This writes `results_summary.md` with numeric statements linked to the exported tables and a "Supported statement" section that keeps association, dispersion, prediction, and causation distinct. Rewrite it in the study language if needed, preserving the cited evidence.

If `Rscript` is not on `PATH`, locate it under the installed R version. On Windows, the executable is commonly under `C:\Program Files\R\R-<version>\bin\Rscript.exe`; on macOS/Linux, use `which Rscript` or the path shown by your R installation.

## References

- Read `references/workflow.md` for the official example snippets and module routing.
- Read `references/conclusions.md` for evidence-to-conclusion rules and reporting language.
- Read `references/source_provenance.md` for repository commits, versions, and source locations.
- Consult `references/microeco_tutorial/02-basic_class.Rmd`, `03-Composition-based_class.Rmd`, `04-Diversity-based_class.Rmd`, `05-Model-based_class.Rmd`, `06-Explainable_class.Rmd`, and `08-file2meco.Rmd` for the authoritative examples.
- Consult `references/microeco_tutorial/14-Other_examples.Rmd` for the official FAPROTAX abundance-weighted differential-comparison example.

## Completion checks

Do not finish an analysis without confirming:

- sample names and feature names align across all tables;
- the normalization and statistical test match the data type and study design;
- the unfiltered object is preserved and the manifest records filters, rarefaction depth, seed, and permutations;
- p-value adjustment and pairwise-comparison handling are reported;
- beta-diversity interpretation checks group dispersion when relevant;
- differential results report direction, effect or score, and adjusted significance;
- environmental and functional results are described as associations or predictions unless directly measured; functional redundancy is not described as measured function or automatically as group-enriched function abundance;
- figures are generated from the saved result objects rather than manually typed values;
- the conclusion summary ties each claim to a result table or figure and distinguishes association from causation;
- R warnings and exit status are reviewed; an abnormal process exit is recorded and resolved rather than reported as a clean run;
- all outputs and versions are reproducible.
