# Source and version provenance

This skill was built from the official repositories, not from a third-party reconstruction.

- Official tutorial: <https://github.com/ChiLiubio/microeco_tutorial>
- Official tutorial website: <https://chiliubio.github.io/microeco_tutorial/>
- Local clone: `references/microeco_tutorial/`
- Tutorial commit used: `2df9bbccb70694230d83fbfbb9447a466beee13d`
- Tutorial commit date: 2026-12-07
- Tutorial version at clone time: v2.5.0
- Official package repository: <https://github.com/ChiLiubio/microeco>
- Package commit inspected: `dc8a2be00e47dc6935af6c377a75e6af6722a7d2`
- Package version at inspection time: 2.5.1
- Retrieval date: 2026-12-14
- Latest audit date: 2026-12-14

Primary publication cited by the official tutorial:

Chi Liu, Felipe R. P. Mansoldo, Hankang Li, Alane Beatriz Vermelho, Raymond Jianxiong Zeng, Xiangzhen Li, Minjie Yao. A workflow for statistical analysis and visualization of microbiome omics data using the R microeco package. *Nature Protocols* (2026; published online 2025). <https://doi.org/10.1038/s41596-025-01239-4>

Original package publication:

Chi Liu, Yaoming Cui, Xiangzhen Li, Minjie Yao. *microeco*: an R package for data mining in microbial community ecology. *FEMS Microbiology Ecology* 97, fiaa255 (2021). <https://doi.org/10.1093/femsec/fiaa255>

## Authoritative local files

| Topic | Official file |
| --- | --- |
| Package concepts and dependencies | `references/microeco_tutorial/01-intro.Rmd` |
| Input tables, basic class, filtering, normalization | `references/microeco_tutorial/02-basic_class.Rmd` |
| Taxonomic abundance and Venn/UpSet visualization | `references/microeco_tutorial/03-Composition-based_class.Rmd` |
| Alpha diversity, beta diversity, ordination, group tests | `references/microeco_tutorial/04-Diversity-based_class.Rmd` |
| Differential abundance, classification, network, null models | `references/microeco_tutorial/05-Model-based_class.Rmd` |
| Environmental explanation and functional prediction | `references/microeco_tutorial/06-Explainable_class.Rmd` |
| QIIME/QIIME 2/PICRUSt2 import patterns | `references/microeco_tutorial/08-file2meco.Rmd` |
| R6 cloning, saving, plot customization | `references/microeco_tutorial/10-Notes.Rmd` |
| FAPROTAX abundance-weighted differential-test example and non-tabular RDA export | `references/microeco_tutorial/14-Other_examples.Rmd` |
| Pipeline examples | `references/microeco_tutorial/15-Pipeline.Rmd` |

When an installed package version differs from the tutorial, use the installed package help as the final API authority. Do not silently adapt a function name or argument to an undocumented equivalent.

## Regression-audit baseline

The skill scripts were rechecked against the official microeco example data (`sample_info_16S`, `otu_table_16S`, `taxonomy_table_16S`, `phylo_tree_16S`, and `env_data_16S`) using a stratified 30-sample subset. The audited workflow:

- ran with 30 samples and 12,394 input features;
- reported 1,702 extra tree tips absent from the feature table and let `tidy_dataset()` trim them without losing feature-table rows;
- removed 33 chloroplast/mitochondria features, then rarefied each sample to 11,000 reads without replacement;
- forwarded an explicit seed (`321`) and 199 permutations into the manifest and stochastic analyses;
- preserved `dataset_raw`, `dataset`, and `diversity_data` in the saved RData object;
- produced composition, alpha, beta, PERMANOVA/PERMDISP, differential-taxa, environmental db-RDA/correlation, and FAPROTAX outputs;
- generated seven figures and a deterministic `results_summary.md` from the exported tables;
- passed schema checks and early-failure checks for unknown arguments, invalid booleans, non-integer abundances, and missing optional packages.

A local runtime issue remains in the test machine's isolated R library: when `ggplot2`/`microeco` were loaded from the CRAN binaries used for this audit, the R process raised an access violation during shutdown after writing all outputs. The same behavior was reproduced with a matching isolated R 4.6.2 runtime, so the cause is not established as a patch mismatch alone. Recreate the package library from clean binaries (or a clean environment) for the active R installation before production, and treat an abnormal exit status as an unresolved runtime warning rather than a clean run.

## Explicit boundary

The official tutorial distinguishes the `microeco` R package from the separate MecoToolkit application. In particular, FAPROTAX2 is documented as a MecoToolkit module, not as a `microeco` R function. This skill must not present MecoToolkit-only features as package APIs.
