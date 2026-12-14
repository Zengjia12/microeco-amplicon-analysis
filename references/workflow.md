# Official microeco workflow map

This reference summarizes reusable patterns from the cloned tutorial. The exact source files are listed in `source_provenance.md`; consult them before changing arguments or adding a class.

## 1. Scope and input boundary

The tutorial defines a `microtable` from a feature-by-sample abundance table, sample metadata, a taxonomy table, and an optional phylogenetic tree. The feature table must have features as row names and samples as column names. The sample table must have sample names as row names. The taxonomy table must use the same feature names as row names.

The package begins with an OTU/ASV or other feature table. Raw-read QC and denoising are outside this skill. If the upstream pipeline is QIIME 2, the tutorial shows `file2meco::qiime2meco()` for `.qza` input.

```r
library(file2meco)
library(microeco)

d1 <- qiime2meco(
  abund_file_path,
  sample_table = sample_file_path,
  taxonomy_table = taxonomy_file_path,
  phylo_tree = tree_data,
  rep_fasta = rep_data,
  auto_tidy = TRUE
)
```

For ordinary CSV/TSV tables, read them as `data.frame` objects with feature/sample identifiers as row names, then create the object:

```r
taxonomy_table <- tidy_taxonomy(taxonomy_table)
dataset <- microtable$new(
  sample_table = sample_table,
  otu_table = otu_table,
  tax_table = taxonomy_table,
  phylo_tree = phylo_tree
)
```

## Runtime and optional dependencies

The core workflow needs `microeco` and `ggplot2`. The package source and tutorial identify additional dependencies for specific modules:

- tree-based UniFrac requires `GUniFrac`;
- Faith's phylogenetic diversity (`cal_alphadiv(PD = TRUE)`) requires `picante` and a valid tree;
- the environmental ordination plot uses `ggrepel` for arrow labels;
- `trans_env$new(complete_na = TRUE)` uses `mice`;
- plot types using hulls or `gg*` functions may require `ggpubr`;
- `KW_dunn` uses `FSA`, and `trans_alpha` significance letters use `rcompanion`; one-way `anova` post-tests in the documented default path use `agricolae`;
- other differential methods have their own dependencies: `randomForest`, `metagenomeSeq` + `Biobase`, `DESeq2`, `edgeR`, `ALDEx2`, `ANCOMBC` + `file2meco`, `MicrobiomeStat`, `maaslin3`, or `ropls`.

The command-line workflow checks the dependencies required by the requested options. Differential methods that require an explicit `formula` argument (`lm`, `lme`, `glmm`, `glmm_beta`, `betareg`, and `scheirerRayHare`) are intentionally not exposed through the fixed CLI; use the documented R API and adapt the formula to the experimental design.

Use an R installation whose patch release matches the installed binary packages. Package binaries built for a newer patch release can emit warnings or fail during shutdown even after an analysis finishes. If a shutdown-level access violation occurs, recreate the package library from clean binaries for the active R installation and test in a fresh environment. Record the R version, package versions, warnings, and process exit status in the project log.

## 2. Preprocessing

The tutorial's basic example first restricts the taxonomy to the domains of interest when needed, removes documented contaminants, harmonizes table dimensions, calculates taxonomic abundance, and applies optional abundance/occurrence filtering:

```r
# 16S example: keep rows assigned to Archaea or Bacteria when other domains are present
dataset$tax_table <- base::subset(
  dataset$tax_table,
  Kingdom == "k__Archaea" | Kingdom == "k__Bacteria"
)
dataset$filter_pollution(taxa = c("mitochondria", "chloroplast"))
dataset$tidy_dataset()
dataset$filter_taxa(rel_abund = 0.0001, freq = 0.1)
dataset$cal_abund()
```

Record why each filter is used. Chloroplast or mitochondrial reads may be unwanted in one study and biologically informative in another. Feature filtering also changes diversity and enrichment results, so apply it to the analysis table deliberately and preserve the unfiltered object.

`filter_taxa(rel_abund = ..., freq = ...)` filters the OTU/ASV table by relative abundance and occurrence before `cal_abund()`. Its abundance threshold is based on overall taxon abundance across the table; it is not automatically a per-sample prevalence rule. Record the exact thresholds and object state.

Use `clone()` for a true independent R6 copy:

```r
dataset_raw <- clone(dataset)
```

## 3. Normalization

The tutorial states that normalization depends on the downstream analysis and describes rarefaction, TSS, CLR, RCLR, DESeq2, TMM, RLE, CSS, GMPR, Wrench, and transformations. The official examples include:

```r
dataset_rarefied <- clone(dataset)
dataset_rarefied$rarefy_samples(sample.size = 10000)

norm <- trans_norm$new(dataset = dataset)
dataset_clr <- norm$norm(method = "clr")
dataset_tss <- norm$norm(method = "TSS")
dataset_css <- norm$norm(method = "CSS")
```

In microeco 2.5.x, the `replace` argument defaults to `FALSE`, so documented rarefaction is without replacement unless `replace = TRUE` is stated. Do not use one transformed table automatically for every module. State which module uses which table. For differential methods that use raw counts internally, follow the official `trans_diff` examples for that method.

`rarefy_samples()` passes arguments to `trans_norm$norm()`, whose rarefaction seed parameter is `rngseed` and whose microeco 2.5.x default is `123`. When a project seed matters, pass it explicitly rather than relying only on an earlier `set.seed()`:

```r
dataset_rarefied$rarefy_samples(
  sample.size = 10000,
  rngseed = 123,
  replace = FALSE
)
```

Omitting rarefaction can be defensible for some analyses, but observed richness and Shannon-type indices can be depth-sensitive. If counts are not rarefied, state that choice, report library-size variation, and avoid unsupported claims about diversity differences caused by the grouping variable.

## 4. Composition and exploratory visualization

Calculate taxonomic relative abundance at each available rank:

```r
dataset$cal_abund()
```

The official composition examples use `trans_abund`:

```r
bar <- trans_abund$new(
  dataset = dataset,
  taxrank = "Phylum",
  ntaxa = 8,
  groupmean = "Group"
)
bar$plot_bar(others_color = "grey70", legend_text_italic = FALSE)

box <- trans_abund$new(dataset = dataset, taxrank = "Genus", ntaxa = 15)
box$plot_box(group = "Group", xtext_angle = 30)

heat <- trans_abund$new(dataset = dataset, taxrank = "Genus", ntaxa = 40)
heat$plot_heatmap(group = "Group")
```

For shared/unique features, the tutorial uses `merge_samples()` and `trans_venn`:

```r
merged <- dataset_rarefied$merge_samples("Group")
venn <- trans_venn$new(merged, ratio = NULL)
venn$plot_venn()
```

Exploratory plots identify patterns. They are not replacements for the group tests below.

## 5. Alpha diversity

```r
dataset_rarefied$cal_alphadiv(PD = FALSE)
alpha <- trans_alpha$new(dataset = dataset_rarefied, group = "Group")
alpha$cal_diff(method = "KW")
alpha$plot_alpha(measure = "Shannon")
```

The tutorial lists `KW`, `KW_dunn`, `wilcox`, `t.test`, `anova`, `lme`, and other methods. Choose based on the number of groups, pairing/repeated measures, covariates, distribution, and sample size. For two groups, use the documented paired or unpaired test as appropriate.

Faith's phylogenetic diversity requires a tree; use `cal_alphadiv(PD = TRUE)` only when the tree and tips are valid.

The CLI workflow exposes the group-comparison methods `KW`, `KW_dunn`, `wilcox`, `t.test`, and one-way `anova`. Formula-based methods remain available through the R API as shown in the official tutorial.

## 6. Beta diversity

```r
dataset_rarefied$cal_betadiv(unifrac = TRUE)
beta <- trans_beta$new(
  dataset = dataset_rarefied,
  group = "Group",
  measure = "bray"
)
beta$cal_ordination(method = "PCoA")
beta$plot_ordination(
  plot_color = "Group",
  plot_shape = "Group",
  plot_type = c("point", "ellipse")
)
beta$cal_manova(manova_all = TRUE, permutations = 999)
beta$cal_betadisper(permutest_args = list(permutations = 999))
```

Use `unifrac = FALSE` when no trustworthy tree is available. PCoA and NMDS require a documented dissimilarity matrix. PERMANOVA tests group separation; PERMDISP checks dispersion heterogeneity. If PERMANOVA is significant while PERMDISP is also significant, do not interpret the result solely as a difference in group centroids.

`beta$res_betadisper` is a `permutest.betadisper` result object, not a data frame. Preserve it in the saved R object or print/capture it to a text report; do not label a plain text dump as a tabular TSV file.

The tutorial also documents NMDS, PCA, DCA, group-distance tests, ANOSIM, and multi-factor PERMANOVA through `manova_set`.

## 7. Differential abundance

The official tutorial warns that different methods may produce different results. It recommends comparing methods rather than treating one result as definitive.

Simple documented example:

```r
diff <- trans_diff$new(
  dataset = dataset,
  method = "KW",
  group = "Group",
  taxa_level = "Genus",
  filter_thres = 0.001 # example threshold; report the value selected for the study
)
diff$res_diff
diff$plot_diff_abund(use_number = 1:20)
```

Dependent examples include LEfSe, random forest, metagenomeSeq, ALDEx2, ANCOM-BC2, LinDA, DESeq2, edgeR, beta regression, and mixed models. Install and document the required optional packages. Use `tidy_taxonomy()` before taxonomy-dependent differential tests.

For the final result table, preserve at least the taxon, tested term/group, direction of change, effect or score, raw p-value if available, adjusted p-value, and method-specific significance. Do not select only the method with the smallest p-values.

The CLI workflow prechecks the external packages for the selected method and accepts group-comparison methods that can be run from the supplied arguments. It rejects formula-required methods with a clear message; use the R API and specify the study formula for those designs.

## 8. Environmental explanation

Put measured environmental variables into `sample_table` or pass them with `add_data`. The tutorial uses `trans_env`:

```r
env <- trans_env$new(dataset = dataset_rarefied, env_cols = c("pH", "TOC"))
env$cal_ordination(method = "dbRDA", use_measure = "bray")
env$cal_ordination_anova()
env$cal_ordination_envfit()
env$plot_ordination(plot_color = "Group")

env$cal_cor(
  use_data = "Genus",
  p_adjust_method = "fdr",
  p_adjust_type = "Env"
)
env$plot_cor()
```

The tutorial also documents Mantel tests, partial Mantel tests, RDA/CCA, environmental group tests, and scatter/regression plots. Correlation and constrained ordination describe association or explained variance in the sampled data; they do not by themselves establish causation.

The documented environmental ordination path expects numeric variables. Missing environmental values must be handled explicitly: either clean them before analysis or use the official `complete_na = TRUE` path with `mice` installed and record the imputation decision. The CLI workflow stops early if a requested environmental column is non-numeric or contains missing values without `--complete-na TRUE`.

## 9. Functional prediction

FAPROTAX is available through `trans_func`:

```r
func <- trans_func$new(dataset)
func$cal_func(prok_database = "FAPROTAX")
func$cal_func_FR(abundance_weighted = FALSE, perc = FALSE, adj_tax = FALSE)
func$plot_func_FR()
```

In this documented basic example, `res_func` is a binary feature-by-trait prediction table and `cal_func_FR(abundance_weighted = FALSE)` reports functional redundancy/trait coverage by sample. It is not by itself a test of whether predicted function abundance differs among groups, and it does not measure gene expression or activity.

The official tutorial's abundance-weighted FAPROTAX differential example is in `references/microeco_tutorial/14-Other_examples.Rmd`:

```r
t1 <- trans_func$new(dataset)
t1$cal_func(prok_database = "FAPROTAX")
t1$cal_func_FR(abundance_weighted = TRUE)

tmp_mt <- clone(dataset)
tmp <- as.data.frame(t(t1$res_func_FR), check.names = FALSE)
tmp_mt$taxa_abund$func <- tmp

t2 <- trans_diff$new(
  dataset = tmp_mt,
  method = "anova",
  group = "Group",
  taxa_level = "func"
)
t2$plot_diff_abund(add_sig = TRUE) + ggplot2::ylab("Relative abundance (%)")
```

These outputs remain predictions or trait mappings. For PICRUSt2 or Tax4Fun2, follow the tutorial's import and dependency instructions. Do not describe predicted functions as direct metagenomic or metabolomic measurements.

## 10. Export and reproducibility

The documented save methods include:

```r
dataset$save_table(dirpath = "basic_files", sep = ",")
dataset$save_abund(dirpath = "taxa_abund")
dataset_rarefied$save_alphadiv(dirpath = "alpha_diversity")
dataset_rarefied$save_betadiv(dirpath = "beta_diversity")
save(dataset, dataset_rarefied, file = "microeco_objects.RData")
```

Also save the analysis arguments, random seed, package versions, `sessionInfo()`, source data MD5 checksums, R warnings and exit status, and the result tables stored inside each R6 object. Finish with an evidence summary that cites these artifacts.

The skill includes a deterministic summarizer that consumes the saved tables:

```text
Rscript scripts/summarize_results.R --outdir RESULTS
```

It writes `results_summary.md` with sample/feature counts, alpha tests, PERMANOVA/PERMDISP, differential taxa, environmental associations, and the FAPROTAX interpretation boundary. Check it against the source tables and adapt the prose to the study question without removing evidence citations.
