#!/usr/bin/env Rscript

parse_args <- function(args) {
  out <- list()
  i <- 1L
  while (i <= length(args)) {
    if (!startsWith(args[[i]], "--")) {
      stop("Unexpected argument: ", args[[i]], call. = FALSE)
    }
    key <- sub("^--", "", args[[i]])
    if (i == length(args) || startsWith(args[[i + 1L]], "--")) {
      stop("Missing value for --", key, call. = FALSE)
    }
    if (!is.null(out[[key]])) {
      stop("Duplicate argument: --", key, call. = FALSE)
    }
    out[[key]] <- args[[i + 1L]]
    i <- i + 2L
  }
  out
}

read_table <- function(path) {
  if (!file.exists(path)) {
    stop("File not found: ", path, call. = FALSE)
  }
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    raw <- utils::read.csv(
      path,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  } else if (ext %in% c("tsv", "txt")) {
    raw <- utils::read.delim(
      path,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  } else {
    stop("Unsupported table extension: ", ext, call. = FALSE)
  }
  if (ncol(raw) < 2L) {
    stop(
      "Table must contain an identifier column followed by at least one data column: ",
      path,
      call. = FALSE
    )
  }
  ids <- as.character(raw[[1L]])
  if (anyNA(ids) || any(trimws(ids) == "")) {
    stop("Table contains missing or empty identifiers: ", path, call. = FALSE)
  }
  if (anyDuplicated(ids)) {
    stop("Table contains duplicate identifiers: ", path, call. = FALSE)
  }
  rownames(raw) <- ids
  raw[[1L]] <- NULL
  raw
}

parse_bool_arg <- function(args, key, default = FALSE) {
  value <- args[[key]]
  if (is.null(value)) {
    return(default)
  }
  normalized <- tolower(trimws(value))
  if (normalized %in% c("true", "t", "1", "yes", "y")) {
    return(TRUE)
  }
  if (normalized %in% c("false", "f", "0", "no", "n")) {
    return(FALSE)
  }
  stop("--", key, " must be TRUE or FALSE.", call. = FALSE)
}

write_tsv <- function(x, path) {
  if (is.null(x)) {
    return(invisible(FALSE))
  }
  if (is.data.frame(x) || is.matrix(x)) {
    utils::write.table(
      x,
      file = path,
      sep = "\t",
      quote = FALSE,
      col.names = NA
    )
    return(invisible(TRUE))
  }
  capture.output(print(x), file = path)
  invisible(TRUE)
}

plot_failures <- character()

save_plot <- function(plot, path, width = 8, height = 6) {
  tryCatch(
    ggplot2::ggsave(
      filename = path,
      plot = plot,
      width = width,
      height = height,
      units = "in",
      dpi = 300
    ),
    error = function(e) {
      plot_failures <<- c(plot_failures, basename(path))
      warning("Plot could not be saved: ", conditionMessage(e), call. = FALSE)
    }
  )
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
required <- c("otu", "samples", "taxonomy", "group", "outdir")
allowed <- c(
  required,
  "tree", "seed", "tax-rank", "diff-rank", "diff-method", "alpha-method",
  "top-n", "diff-filter", "pollution", "kingdom-pattern", "rel-abund",
  "freq", "rarefy-depth", "env-cols", "complete-na", "faprotax",
  "permutations"
)
missing <- setdiff(required, names(args))
if (length(missing) > 0L) {
  stop(
    "Missing required arguments: ",
    paste0("--", missing, collapse = ", "),
    call. = FALSE
  )
}
unknown <- setdiff(names(args), allowed)
if (length(unknown) > 0L) {
  stop(
    "Unknown arguments: ",
    paste0("--", unknown, collapse = ", "),
    call. = FALSE
  )
}

alpha_method <- if (is.null(args[["alpha-method"]])) "KW" else args[["alpha-method"]]
allowed_alpha_methods <- c("KW", "KW_dunn", "wilcox", "t.test", "anova")
if (!alpha_method %in% allowed_alpha_methods) {
  stop(
    "--alpha-method must be one of: ",
    paste(allowed_alpha_methods, collapse = ", "),
    ".",
    call. = FALSE
  )
}

diff_method <- if (is.null(args[["diff-method"]])) "KW" else args[["diff-method"]]
formula_required_diff <- c("lm", "lme", "glmm", "glmm_beta", "betareg", "scheirerRayHare")
if (diff_method %in% formula_required_diff) {
  stop(
    "--diff-method ", diff_method,
    " requires a formula. Use the documented microeco R API for that method.",
    call. = FALSE
  )
}

complete_na <- parse_bool_arg(args, "complete-na", FALSE)
faprotax_enabled <- parse_bool_arg(args, "faprotax", FALSE)

method_dependencies <- list(
  alpha = switch(
    alpha_method,
    KW_dunn = c("FSA", "rcompanion"),
    anova = "agricolae",
    character()
  ),
  diff = switch(
    diff_method,
    KW_dunn = c("FSA", "rcompanion"),
    rf = "randomForest",
    anova = "agricolae",
    metagenomeSeq = c("metagenomeSeq", "Biobase"),
    DESeq2 = "DESeq2",
    edgeR = "edgeR",
    ALDEx2_t = "ALDEx2",
    ALDEx2_kw = "ALDEx2",
    ancombc2 = c("ANCOMBC", "file2meco"),
    linda = "MicrobiomeStat",
    maaslin = "maaslin3",
    VIP = "ropls",
    character()
  )
)

required_packages <- c("microeco", "ggplot2")
if (!is.null(args$tree)) {
  required_packages <- c(required_packages, "ape", "GUniFrac", "picante")
}
if (!is.null(args[["env-cols"]])) {
  required_packages <- c(required_packages, "ggrepel")
}
if (complete_na) {
  required_packages <- c(required_packages, "mice")
}
required_packages <- c(
  required_packages,
  method_dependencies$alpha,
  method_dependencies$diff
)
required_packages <- unique(required_packages)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop(
    "Missing R packages for the requested workflow: ",
    paste(missing_packages, collapse = ", "),
    ". Install the missing packages before running.",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(microeco)
  library(ggplot2)
})

installed <- utils::packageVersion("microeco")
if (utils::compareVersion(as.character(installed), "2.5.0") < 0L) {
  warning(
    "This workflow was written against microeco 2.5.x; installed version is ",
    installed,
    ". Verify class arguments with ?microeco.",
    call. = FALSE
  )
}

seed <- if (is.null(args$seed)) 123L else as.integer(args$seed)
if (is.na(seed)) {
  stop("--seed must be an integer.", call. = FALSE)
}
set.seed(seed)

tax_rank <- if (is.null(args[["tax-rank"]])) "Phylum" else args[["tax-rank"]]
diff_rank <- if (is.null(args[["diff-rank"]])) "Genus" else args[["diff-rank"]]
top_n <- if (is.null(args[["top-n"]])) 10L else as.integer(args[["top-n"]])
diff_filter <- if (is.null(args[["diff-filter"]])) 0.001 else as.numeric(args[["diff-filter"]])
permutations <- if (is.null(args$permutations)) 999L else as.integer(args$permutations)
if (is.na(top_n) || top_n < 1L) {
  stop("--top-n must be a positive integer.", call. = FALSE)
}
if (is.na(diff_filter) || diff_filter < 0 || diff_filter >= 1) {
  stop("--diff-filter must be a numeric value in [0, 1).", call. = FALSE)
}
if (is.na(permutations) || permutations < 1L) {
  stop("--permutations must be a positive integer.", call. = FALSE)
}

rel_abund <- NULL
if (!is.null(args[["rel-abund"]])) {
  rel_abund <- as.numeric(args[["rel-abund"]])
  if (is.na(rel_abund) || rel_abund < 0 || rel_abund >= 1) {
    stop("--rel-abund must be a numeric value in [0, 1).", call. = FALSE)
  }
}
freq <- NULL
if (!is.null(args$freq)) {
  freq <- as.numeric(args$freq)
  if (is.na(freq) || freq < 0) {
    stop("--freq must be a non-negative number.", call. = FALSE)
  }
}
if (!is.null(rel_abund) || !is.null(freq)) {
  rel_abund <- if (is.null(rel_abund)) 0 else rel_abund
  freq <- if (is.null(freq)) 0 else freq
}

pollution <- if (is.null(args$pollution)) {
  c("mitochondria", "chloroplast")
} else if (identical(tolower(args$pollution), "none")) {
  character()
} else {
  values <- trimws(strsplit(args$pollution, ",", fixed = TRUE)[[1]])
  values <- values[values != ""]
  if (length(values) == 0L) {
    stop("--pollution must contain terms or the value none.", call. = FALSE)
  }
  values
}
kingdom_pattern <- if (is.null(args[["kingdom-pattern"]])) NULL else args[["kingdom-pattern"]]

outdir <- args$outdir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outdir <- normalizePath(outdir, mustWork = TRUE)
for (subdir in c("tables", "figures", "objects", "logs")) {
  dir.create(file.path(outdir, subdir), recursive = TRUE, showWarnings = FALSE)
}

otu <- read_table(args$otu)
samples <- read_table(args$samples)
taxonomy <- read_table(args$taxonomy)

non_numeric <- names(otu)[!vapply(otu, is.numeric, logical(1))]
if (length(non_numeric) > 0L) {
  stop(
    "Non-numeric feature-table columns: ",
    paste(non_numeric, collapse = ", "),
    call. = FALSE
  )
}
otu_matrix <- as.matrix(otu)
if (anyNA(otu_matrix)) {
  stop("The feature table contains NA values.", call. = FALSE)
}
if (any(otu_matrix < 0)) {
  stop("The feature table contains negative abundances.", call. = FALSE)
}
if (any(abs(otu_matrix - round(otu_matrix)) > 1e-8)) {
  warning(
    "The feature table contains non-integer values. Confirm that count-based methods are appropriate.",
    call. = FALSE
  )
}
if (length(intersect(rownames(otu), rownames(taxonomy))) == 0L) {
  stop("No feature identifiers are shared by the feature and taxonomy tables.", call. = FALSE)
}
input_feature_count <- nrow(otu)
input_sample_count <- ncol(otu)

if (!args$group %in% colnames(samples)) {
  stop("Group column not found in sample table: ", args$group, call. = FALSE)
}
group_values <- samples[[args$group]]
if (anyNA(group_values) || any(trimws(as.character(group_values)) == "")) {
  stop("Group column contains missing or empty values.", call. = FALSE)
}
if (length(unique(group_values)) < 2L) {
  stop("At least two groups are required for group comparisons.", call. = FALSE)
}
group_counts <- table(group_values)
if (any(group_counts < 2L)) {
  warning(
    "Some groups have fewer than two samples: ",
    paste(names(group_counts)[group_counts < 2L], collapse = ", "),
    ". Group tests and dispersion estimates may be unstable.",
    call. = FALSE
  )
}
missing_samples <- setdiff(colnames(otu), rownames(samples))
if (length(missing_samples) > 0L) {
  stop(
    length(missing_samples),
    " feature-table samples lack metadata rows. Run validate_inputs.R first.",
    call. = FALSE
  )
}

env_cols <- NULL
if (!is.null(args[["env-cols"]])) {
  env_cols <- trimws(strsplit(args[["env-cols"]], ",", fixed = TRUE)[[1]])
  env_cols <- env_cols[env_cols != ""]
  if (length(env_cols) == 0L) {
    stop("--env-cols must contain at least one column name.", call. = FALSE)
  }
  missing_env <- setdiff(env_cols, colnames(samples))
  if (length(missing_env) > 0L) {
    stop(
      "Missing environmental columns: ",
      paste(missing_env, collapse = ", "),
      call. = FALSE
    )
  }
  env_frame <- samples[, env_cols, drop = FALSE]
  non_numeric_env <- names(env_frame)[!vapply(env_frame, is.numeric, logical(1))]
  if (length(non_numeric_env) > 0L) {
    stop(
      "Environmental columns must be numeric: ",
      paste(non_numeric_env, collapse = ", "),
      call. = FALSE
    )
  }
  missing_env_values <- vapply(
    env_frame,
    function(x) any(is.na(x) | trimws(as.character(x)) == ""),
    logical(1)
  )
  if (any(missing_env_values) && !complete_na) {
    stop(
      "Environmental columns contain missing values: ",
      paste(names(missing_env_values)[missing_env_values], collapse = ", "),
      ". Supply complete values or explicitly use --complete-na TRUE.",
      call. = FALSE
    )
  }
}

if (!is.null(args$tree) && !file.exists(args$tree)) {
  stop("Tree file not found: ", args$tree, call. = FALSE)
}

checksum_paths <- c(
  otu = args$otu,
  samples = args$samples,
  taxonomy = args$taxonomy,
  tree = args$tree
)
checksum_paths <- checksum_paths[file.exists(checksum_paths)]
checksums <- tools::md5sum(checksum_paths)
checksum_table <- data.frame(
  Input = names(checksum_paths),
  Path = normalizePath(checksum_paths),
  MD5 = unname(checksums),
  stringsAsFactors = FALSE
)
write.table(
  checksum_table,
  file = file.path(outdir, "logs", "input_checksums.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

taxonomy <- tidy_taxonomy(taxonomy)
phylo_tree <- NULL
if (!is.null(args$tree)) {
  if (!requireNamespace("ape", quietly = TRUE)) {
    stop("The ape package is required to read --tree.", call. = FALSE)
  }
  phylo_tree <- ape::read.tree(args$tree)
}

missing_taxonomy <- setdiff(rownames(otu), rownames(taxonomy))
if (length(missing_taxonomy) > 0L) {
  warning(
    length(missing_taxonomy),
    " feature-table rows lack taxonomy and will be removed by tidy_dataset().",
    call. = FALSE
  )
}
if (!is.null(phylo_tree)) {
  missing_tips <- setdiff(rownames(otu), phylo_tree$tip.label)
  if (length(missing_tips) > 0L) {
    stop(
      length(missing_tips),
      " feature-table rows are absent from the phylogenetic tree.",
      call. = FALSE
    )
  }
  extra_tips <- setdiff(phylo_tree$tip.label, rownames(otu))
  if (length(extra_tips) > 0L) {
    warning(
      length(extra_tips),
      " tree tips are absent from the feature table and will be trimmed.",
      call. = FALSE
    )
  }
}

dataset <- microtable$new(
  sample_table = samples,
  otu_table = otu,
  tax_table = taxonomy,
  phylo_tree = phylo_tree
)
dataset_raw <- clone(dataset)
if (!is.null(kingdom_pattern)) {
  if (is.null(dataset$tax_table) || !"Kingdom" %in% colnames(dataset$tax_table)) {
    stop("--kingdom-pattern requires a Kingdom column in the taxonomy table.", call. = FALSE)
  }
  keep_kingdom <- grepl(
    kingdom_pattern,
    as.character(dataset$tax_table$Kingdom),
    ignore.case = TRUE
  )
  if (!any(keep_kingdom)) {
    stop("--kingdom-pattern did not match any taxonomy rows.", call. = FALSE)
  }
  dataset$tax_table <- dataset$tax_table[keep_kingdom, , drop = FALSE]
}
if (length(pollution) > 0L) {
  dataset$filter_pollution(taxa = pollution)
}
dataset$tidy_dataset()

if (!is.null(rel_abund) || !is.null(freq)) {
  dataset$filter_taxa(rel_abund = rel_abund, freq = freq)
}

dataset$cal_abund()
dataset$save_table(file.path(outdir, "tables", "basic_files"), sep = ",")
dataset$save_abund(file.path(outdir, "tables", "taxa_abund"))

diversity_data <- clone(dataset)
if (!is.null(args[["rarefy-depth"]])) {
  depth <- as.integer(args[["rarefy-depth"]])
  if (is.na(depth) || depth <= 0L) {
    stop("--rarefy-depth must be a positive integer.", call. = FALSE)
  }
  min_depth <- min(diversity_data$sample_sums())
  if (depth > min_depth) {
    stop(
      "--rarefy-depth ",
      depth,
      " exceeds the smallest sample library (",
      min_depth,
      ").",
      call. = FALSE
    )
  }
  diversity_data$rarefy_samples(
    sample.size = depth,
    rngseed = seed,
    replace = FALSE
  )
} else {
  warning(
    "No --rarefy-depth was supplied. Alpha and beta diversity will use unrarefied counts; interpret depth-sensitive metrics accordingly.",
    call. = FALSE
  )
}
set.seed(seed)

has_tree <- !is.null(diversity_data$phylo_tree)
diversity_data$cal_alphadiv(PD = has_tree)
diversity_data$cal_betadiv(unifrac = has_tree)
diversity_data$save_alphadiv(file.path(outdir, "tables", "alpha_diversity"))
diversity_data$save_betadiv(file.path(outdir, "tables", "beta_diversity"))

composition <- trans_abund$new(
  dataset = dataset,
  taxrank = tax_rank,
  ntaxa = top_n,
  groupmean = args$group
)
composition_bar <- composition$plot_bar(
  others_color = "grey70",
  legend_text_italic = FALSE
)
save_plot(
  composition_bar,
  file.path(outdir, "figures", paste0("composition_", tax_rank, "_bar.png")),
  width = 9,
  height = 6
)

alpha <- trans_alpha$new(dataset = diversity_data, group = args$group)
alpha$cal_diff(method = alpha_method)
alpha_plot <- alpha$plot_alpha(measure = "Shannon")
save_plot(alpha_plot, file.path(outdir, "figures", "alpha_shannon.png"))
write_tsv(alpha$res_diff, file.path(outdir, "tables", "alpha_difference.tsv"))

beta <- trans_beta$new(
  dataset = diversity_data,
  group = args$group,
  measure = "bray"
)
beta$cal_ordination(method = "PCoA")
ordination_plot <- beta$plot_ordination(
  plot_color = args$group,
  plot_shape = args$group,
  plot_type = c("point", "ellipse")
)
save_plot(ordination_plot, file.path(outdir, "figures", "beta_bray_pcoa.png"))
beta$cal_manova(manova_all = TRUE, permutations = permutations)
write_tsv(beta$res_manova, file.path(outdir, "tables", "beta_permanova.tsv"))
beta$cal_betadisper(
  permutest_args = list(permutations = permutations)
)
capture.output(
  print(beta$res_betadisper),
  file = file.path(outdir, "tables", "beta_permdist.txt")
)

diff <- trans_diff$new(
  dataset = dataset,
  method = diff_method,
  group = args$group,
  taxa_level = diff_rank,
  filter_thres = diff_filter
)
write_tsv(diff$res_diff, file.path(outdir, "tables", "differential_taxa.tsv"))
available_diff <- nrow(diff$res_diff)
if (available_diff > 0L) {
  diff_plot <- diff$plot_diff_abund(
    use_number = seq_len(min(top_n, available_diff))
  )
  save_plot(
    diff_plot,
    file.path(outdir, "figures", paste0("differential_", diff_rank, ".png")),
    width = 9,
    height = 7
  )
}

env_object <- NULL
if (!is.null(env_cols)) {
  env_object <- trans_env$new(
    dataset = diversity_data,
    env_cols = env_cols,
    complete_na = complete_na
  )
  env_object$cal_ordination(method = "dbRDA", use_measure = "bray")
  env_object$cal_ordination_anova(permutations = permutations)
  env_object$cal_ordination_envfit(permutations = permutations)
  env_plot <- env_object$plot_ordination(plot_color = args$group)
  save_plot(env_plot, file.path(outdir, "figures", "environment_dbRDA.png"))
  write_tsv(
    env_object$res_ordination_terms,
    file.path(outdir, "tables", "environment_dbRDA_terms.tsv")
  )
  write_tsv(
    env_object$res_ordination_axis,
    file.path(outdir, "tables", "environment_dbRDA_axes.tsv")
  )
  capture.output(
    print(env_object$res_ordination_envfit),
    file = file.path(outdir, "tables", "environment_dbRDA_envfit.txt")
  )

  env_object$cal_cor(
    use_data = diff_rank,
    p_adjust_method = "fdr",
    p_adjust_type = "Env"
  )
  env_cor_plot <- env_object$plot_cor()
  save_plot(
    env_cor_plot,
    file.path(outdir, "figures", paste0("environment_", diff_rank, "_correlation.png")),
    width = 10,
    height = 7
  )
  write_tsv(env_object$res_cor, file.path(outdir, "tables", "environment_correlation.tsv"))
}

func_object <- NULL
if (faprotax_enabled) {
  if (is.null(dataset$tax_table) || !"Kingdom" %in% colnames(dataset$tax_table)) {
    stop("--faprotax TRUE requires a Kingdom column in the taxonomy table.", call. = FALSE)
  }
  kingdom_values <- as.character(dataset$tax_table$Kingdom)
  if (!any(grepl("Bacteria|Archaea", kingdom_values, ignore.case = TRUE))) {
    stop(
      "--faprotax TRUE requires prokaryotic taxonomy (Bacteria or Archaea in Kingdom).",
      call. = FALSE
    )
  }
  func_object <- trans_func$new(dataset)
  func_object$cal_func(prok_database = "FAPROTAX")
  func_object$cal_func_FR(
    abundance_weighted = FALSE,
    perc = FALSE,
    adj_tax = FALSE
  )
  write_tsv(func_object$res_func, file.path(outdir, "tables", "faprotax_traits.tsv"))
  write_tsv(func_object$res_func_FR, file.path(outdir, "tables", "faprotax_functional_redundancy.tsv"))
  save_plot(
    func_object$plot_func_FR(),
    file.path(outdir, "figures", "faprotax_functional_redundancy.png"),
    width = 10,
    height = 7
  )
}

writeLines(
  c(
    paste("Run time:", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    paste("microeco version:", as.character(installed)),
    paste("Feature table:", normalizePath(args$otu)),
    paste("Sample table:", normalizePath(args$samples)),
    paste("Taxonomy table:", normalizePath(args$taxonomy)),
    paste("Tree:", if (is.null(args$tree)) "none" else normalizePath(args$tree)),
    paste("Group column:", args$group),
    paste("Input features:", input_feature_count),
    paste("Input samples:", input_sample_count),
    paste("Analyzed features after filtering:", nrow(dataset$otu_table)),
    paste("Analyzed samples:", ncol(dataset$otu_table)),
    paste("Kingdom filter:", if (is.null(kingdom_pattern)) "none" else kingdom_pattern),
    paste("Pollution filter:", if (length(pollution) == 0L) "none" else paste(pollution, collapse = ", ")),
    paste("Relative-abundance filter:", if (is.null(rel_abund)) "none" else rel_abund),
    paste("Occurrence filter:", if (is.null(freq)) "none" else freq),
    paste("Rarefaction depth:", if (is.null(args[["rarefy-depth"]])) "none" else args[["rarefy-depth"]]),
    paste("Composition rank:", tax_rank),
    paste("Alpha-diversity test:", alpha_method),
    paste("Differential rank:", diff_rank),
    paste("Differential method:", diff_method),
    paste("Differential filter threshold:", diff_filter),
    paste("PERMANOVA/PERMDISP permutations:", permutations),
    paste("Environmental columns:", if (is.null(env_cols)) "none" else paste(env_cols, collapse = ", ")),
    paste("Impute environmental NAs:", as.character(complete_na)),
    paste("FAPROTAX:", as.character(faprotax_enabled)),
    paste("Random seed:", seed),
    paste(
      "Plot export failures:",
      if (length(plot_failures) == 0L) "none" else paste(plot_failures, collapse = ", ")
    )
  ),
  file.path(outdir, "logs", "analysis_manifest.txt")
)
capture.output(utils::sessionInfo(), file = file.path(outdir, "logs", "sessionInfo.txt"))
utils::capture.output(
  print(utils::citation("microeco")),
  file = file.path(outdir, "logs", "microeco_citation.txt")
)
save(
  dataset_raw,
  dataset,
  diversity_data,
  alpha,
  beta,
  diff,
  env_object,
  func_object,
  file = file.path(outdir, "objects", "microeco_objects.RData")
)

if (length(plot_failures) > 0L) {
  warning(
    "Some figures could not be saved: ",
    paste(plot_failures, collapse = ", "),
    call. = FALSE
  )
}
cat("Workflow complete. Results:", outdir, "\n")
