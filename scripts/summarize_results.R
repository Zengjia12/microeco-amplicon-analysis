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

read_result_table <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  raw <- utils::read.delim(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  if (ncol(raw) < 2L) {
    return(NULL)
  }
  rownames(raw) <- as.character(raw[[1L]])
  raw[[1L]] <- NULL
  raw
}

read_manifest <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  parts <- strsplit(lines, ": ", fixed = TRUE)
  keys <- vapply(parts, function(x) x[[1L]], character(1))
  values <- vapply(
    parts,
    function(x) if (length(x) > 1L) paste(x[-1L], collapse = ": ") else "",
    character(1)
  )
  stats::setNames(values, keys)
}

fmt_num <- function(x, digits = 3L) {
  if (length(x) == 0L || is.na(x)) {
    return("NA")
  }
  formatC(as.numeric(x), format = "f", digits = digits)
}

fmt_p <- function(x) {
  if (length(x) == 0L || is.na(x)) {
    return("NA")
  }
  x <- as.numeric(x)
  if (x < 0.001) {
    formatC(x, format = "e", digits = 2L)
  } else {
    formatC(x, format = "f", digits = 3L)
  }
}

clean_taxon <- function(x) {
  x <- gsub("\\|", " > ", x)
  gsub("`", "'", x)
}

parse_permdist_p <- function(path) {
  if (!file.exists(path)) {
    return(NA_real_)
  }
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  line_index <- grep("^Groups\\s+", lines)
  if (length(line_index) == 0L) {
    return(NA_real_)
  }
  tokens <- strsplit(trimws(lines[[line_index[[1L]]]]), "\\s+")[[1L]]
  while (length(tokens) > 0L && tokens[[length(tokens)]] %in% c("*", ".", "***", "**")) {
    tokens <- tokens[-length(tokens)]
  }
  value <- suppressWarnings(as.numeric(tokens[[length(tokens)]]))
  if (is.na(value)) NA_real_ else value
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
allowed <- c("outdir", "output")
required <- "outdir"
missing <- setdiff(required, names(args))
if (length(missing) > 0L) {
  stop("Missing required arguments: --outdir", call. = FALSE)
}
unknown <- setdiff(names(args), allowed)
if (length(unknown) > 0L) {
  stop("Unknown arguments: ", paste0("--", unknown, collapse = ", "), call. = FALSE)
}

outdir <- normalizePath(args$outdir, mustWork = TRUE)
output <- if (is.null(args$output)) {
  file.path(outdir, "results_summary.md")
} else {
  args$output
}
manifest_path <- file.path(outdir, "logs", "analysis_manifest.txt")
if (!file.exists(manifest_path)) {
  stop("Missing analysis manifest: ", manifest_path, call. = FALSE)
}
manifest <- read_manifest(manifest_path)
manifest_value <- function(key, default = "not recorded") {
  if (key %in% names(manifest)) manifest[[key]] else default
}

alpha_path <- file.path(outdir, "tables", "alpha_difference.tsv")
permanova_path <- file.path(outdir, "tables", "beta_permanova.tsv")
permdist_path <- file.path(outdir, "tables", "beta_permdist.txt")
diff_path <- file.path(outdir, "tables", "differential_taxa.tsv")
env_terms_path <- file.path(outdir, "tables", "environment_dbRDA_terms.tsv")
env_cor_path <- file.path(outdir, "tables", "environment_correlation.tsv")
faprotax_path <- file.path(outdir, "tables", "faprotax_functional_redundancy.tsv")

alpha <- read_result_table(alpha_path)
permanova <- read_result_table(permanova_path)
permdist_p <- parse_permdist_p(permdist_path)
diff_table <- read_result_table(diff_path)
env_terms <- read_result_table(env_terms_path)
env_cor <- read_result_table(env_cor_path)
faprotax <- read_result_table(faprotax_path)

lines <- c(
  "# Microeco amplicon analysis evidence summary",
  "",
  paste("Generated from the exported result files in", paste0("`", outdir, "`.")),
  "",
  "## Analysis scope",
  "",
  paste("- Run time:", manifest_value("Run time")),
  paste("- microeco version:", manifest_value("microeco version")),
  paste("- Grouping column:", paste0("`", manifest_value("Group column"), "`")),
  paste(
    "- Input:",
    manifest_value("Input features"),
    "features x",
    manifest_value("Input samples"),
    "samples"
  ),
  paste(
    "- After filtering:",
    manifest_value("Analyzed features after filtering"),
    "features x",
    manifest_value("Analyzed samples"),
    "samples"
  ),
  paste("- Kingdom filter:", manifest_value("Kingdom filter")),
  paste("- Pollution filter:", manifest_value("Pollution filter")),
  paste("- Relative-abundance filter:", manifest_value("Relative-abundance filter")),
  paste("- Occurrence filter:", manifest_value("Occurrence filter")),
  paste("- Rarefaction depth:", manifest_value("Rarefaction depth")),
  paste("- Random seed:", manifest_value("Random seed")),
  paste("- Permutations:", manifest_value("PERMANOVA/PERMDISP permutations")),
  "",
  "## Alpha diversity",
  ""
)

if (is.null(alpha) || nrow(alpha) == 0L) {
  lines <- c(lines, "No alpha-diversity result table was available.", "")
} else {
  alpha_adj <- if ("P.adj" %in% colnames(alpha)) alpha[["P.adj"]] else rep(NA_real_, nrow(alpha))
  alpha_raw <- if ("P.unadj" %in% colnames(alpha)) alpha[["P.unadj"]] else rep(NA_real_, nrow(alpha))
  alpha_evidence <- ifelse(
    !is.na(alpha_adj),
    alpha_adj < 0.05,
    !is.na(alpha_raw) & alpha_raw < 0.05
  )
  lines <- c(
    lines,
    paste0(
      "- Adjusted p < 0.05 was reported for ",
      sum(alpha_evidence, na.rm = TRUE),
      " of ",
      nrow(alpha),
      " alpha-diversity result rows. A non-significant result is not evidence of equivalence. "
    ),
    paste0("- Evidence file: [alpha_difference.tsv](tables/alpha_difference.tsv).", "\n")
  )
  for (i in seq_len(nrow(alpha))) {
    measure <- if ("Measure" %in% colnames(alpha)) alpha$Measure[[i]] else rownames(alpha)[[i]]
    method <- if ("Method" %in% colnames(alpha)) alpha$Method[[i]] else manifest_value("Alpha-diversity test")
    group <- if ("Group" %in% colnames(alpha)) alpha$Group[[i]] else NA_character_
    p_unadj <- if ("P.unadj" %in% colnames(alpha)) alpha[["P.unadj"]][[i]] else NA_real_
    p_adj <- if ("P.adj" %in% colnames(alpha)) alpha[["P.adj"]][[i]] else NA_real_
    sig <- if ("Significance" %in% colnames(alpha)) alpha$Significance[[i]] else ""
    group_text <- if (!is.na(group) && nzchar(group)) {
      paste0("; reported group = `", group, "`")
    } else {
      ""
    }
    lines <- c(
      lines,
      paste0(
        "- **", measure, "**: ", method,
        group_text,
        "; raw p = ", fmt_p(p_unadj),
        "; adjusted p = ", fmt_p(p_adj),
        "; label = `", sig, "`."
      )
    )
  }
  lines <- c(lines, "")
}

lines <- c(
  lines,
  "## Beta diversity and group structure",
  ""
)

if (is.null(permanova) || nrow(permanova) == 0L) {
  lines <- c(lines, "No PERMANOVA result table was available.", "")
} else {
  candidate_terms <- rownames(permanova)[!rownames(permanova) %in% c("Residual", "Total")]
  term_name <- if ("Group" %in% rownames(permanova)) {
    "Group"
  } else if (length(candidate_terms) > 0L) {
    candidate_terms[[1L]]
  } else {
    rownames(permanova)[[1L]]
  }
  term_row <- permanova[term_name, , drop = FALSE]
  r2 <- if ("R2" %in% colnames(term_row)) term_row$R2[[1L]] else NA_real_
  f_value <- if ("F" %in% colnames(term_row)) term_row$F[[1L]] else NA_real_
  p_name <- intersect(c("Pr(>F)", "P.value", "p.value"), colnames(term_row))
  permanova_p <- if (length(p_name) > 0L) term_row[[p_name[[1L]]]][[1L]] else NA_real_
  lines <- c(
    lines,
    paste0(
      "- PERMANOVA for `", term_name, "` (Bray-Curtis): R2 = ",
      fmt_num(r2, 3L), ", F = ", fmt_num(f_value, 3L),
      ", permutation p = ", fmt_p(permanova_p), "."
    ),
    paste0(
      "- PERMDISP global permutation p = ", fmt_p(permdist_p),
      ". PERMDISP evaluates dispersion heterogeneity; it does not test centroid location by itself."
    ),
    "- Evidence files: [beta_permanova.tsv](tables/beta_permanova.tsv), [beta_permdist.txt](tables/beta_permdist.txt), and [beta_bray_pcoa.png](figures/beta_bray_pcoa.png).",
    ""
  )
  if (!is.na(permanova_p) && permanova_p < 0.05) {
    if (!is.na(permdist_p) && permdist_p < 0.05) {
      lines <- c(
        lines,
        paste(
          "Supported statement: group membership was associated with Bray-Curtis community dissimilarity,",
          "but group dispersions also differed; do not attribute the PERMANOVA result solely to differences in centroid composition."
        ),
        ""
      )
    } else {
      lines <- c(
        lines,
        paste(
          "Supported statement: group membership was associated with Bray-Curtis community dissimilarity.",
          "PERMDISP did not detect dispersion heterogeneity at alpha = 0.05, which is not proof that dispersions are equal."
        ),
        ""
      )
    }
  } else {
    lines <- c(
      lines,
      paste(
        "Supported statement: PERMANOVA did not provide evidence at alpha = 0.05 for a group-associated difference.",
        "This is not evidence that the communities are identical."
      ),
      ""
    )
  }
}

lines <- c(
  lines,
  "## Differential abundance",
  ""
)

if (is.null(diff_table) || nrow(diff_table) == 0L) {
  lines <- c(lines, "No differential-taxa result table was available.", "")
} else {
  if ("P.adj" %in% colnames(diff_table)) {
    significant <- !is.na(diff_table$P.adj) & diff_table$P.adj < 0.05
    ordered_index <- order(diff_table$P.adj, na.last = TRUE)
    effect_text <- "P.adj < 0.05"
  } else if ("Significance" %in% colnames(diff_table)) {
    significant <- !is.na(diff_table$Significance) &
      !tolower(trimws(diff_table$Significance)) %in% c("", "ns")
    ordered_index <- seq_len(nrow(diff_table))
    effect_text <- "non-ns method-specific significance"
  } else {
    significant <- rep(FALSE, nrow(diff_table))
    ordered_index <- seq_len(nrow(diff_table))
    effect_text <- "no parsed significance column"
  }
  diff_figure_rel <- file.path(
    "figures",
    paste0("differential_", manifest_value("Differential rank"), ".png")
  )
  diff_evidence_line <- if (file.exists(file.path(outdir, diff_figure_rel))) {
    paste0(
      "- Evidence files: [differential_taxa.tsv](tables/differential_taxa.tsv) and ",
      "[differential figure](", gsub("\\\\", "/", diff_figure_rel), ")."
    )
  } else {
    "- Evidence file: [differential_taxa.tsv](tables/differential_taxa.tsv)."
  }
  lines <- c(
    lines,
    paste0(
      "- Method `", manifest_value("Differential method"),
      "` at rank `", manifest_value("Differential rank"),
      "` reported ", sum(significant, na.rm = TRUE),
      " significant row(s) using ", effect_text, "."
    ),
    diff_evidence_line,
    ""
  )
  sig_index <- ordered_index[significant[ordered_index]]
  if (length(sig_index) > 0L) {
    lines <- c(lines, "Top reported differential taxa:", "")
    for (i in head(sig_index, 10L)) {
      taxon <- if ("Taxa" %in% colnames(diff_table)) clean_taxon(diff_table$Taxa[[i]]) else rownames(diff_table)[[i]]
      group <- if ("Group" %in% colnames(diff_table)) diff_table$Group[[i]] else NA_character_
      p_adj <- if ("P.adj" %in% colnames(diff_table)) diff_table$P.adj[[i]] else NA_real_
      p_unadj <- if ("P.unadj" %in% colnames(diff_table)) diff_table$P.unadj[[i]] else NA_real_
      sig <- if ("Significance" %in% colnames(diff_table)) diff_table$Significance[[i]] else ""
      group_text <- if (!is.na(group) && nzchar(group)) paste0("group `", group, "`; ") else ""
      lines <- c(
        lines,
        paste0(
          "- ", taxon, " (", group_text,
          "raw p = ", fmt_p(p_unadj),
          ", adjusted p = ", fmt_p(p_adj),
          ", label = `", sig, "`)."
        )
      )
    }
  } else {
    lines <- c(
      lines,
      "No taxon met the parsed significance criterion. This does not establish biological equivalence."
    )
  }
  lines <- c(lines, "")
}

lines <- c(
  lines,
  "## Environmental association",
  ""
)

if (is.null(env_terms) || nrow(env_terms) == 0L) {
  lines <- c(lines, "Environmental analysis was not requested or did not produce an ordination table.", "")
} else {
  p_col <- intersect(c("Pr(>F)", "P.value", "p.value"), colnames(env_terms))
  term_lines <- character()
  if (length(p_col) > 0L) {
    for (i in seq_len(nrow(env_terms))) {
      term <- rownames(env_terms)[[i]]
      if (term %in% c("Residual", "Total")) {
        next
      }
      term_lines <- c(
        term_lines,
        paste0("`", term, "` permutation p = ", fmt_p(env_terms[[p_col[[1L]]]][[i]]))
      )
    }
  }
  lines <- c(
    lines,
    paste0(
      "- db-RDA term tests: ",
      if (length(term_lines) > 0L) paste(term_lines, collapse = "; ") else "not parseable",
      ". These are associations in the sampled data, not causal effects."
    ),
    "- Evidence files: [environment_dbRDA_terms.tsv](tables/environment_dbRDA_terms.tsv), [environment_dbRDA_envfit.txt](tables/environment_dbRDA_envfit.txt), and [environment_dbRDA.png](figures/environment_dbRDA.png).",
    ""
  )
}

if (!is.null(env_cor) && nrow(env_cor) > 0L && "AdjPvalue" %in% colnames(env_cor)) {
  sig_cor <- !is.na(env_cor$AdjPvalue) & env_cor$AdjPvalue < 0.05
  lines <- c(
    lines,
    paste0(
      "- Taxon-environment correlation table: ",
      sum(sig_cor, na.rm = TRUE),
      " of ",
      nrow(env_cor),
      " rows had adjusted p < 0.05."
    ),
    "- Evidence files: [environment_correlation.tsv](tables/environment_correlation.tsv) and the environmental correlation figure under `figures/`.",
    ""
  )
}

lines <- c(
  lines,
  "## Predicted traits and functional redundancy",
  ""
)

if (is.null(faprotax) || nrow(faprotax) == 0L) {
  lines <- c(lines, "FAPROTAX analysis was not requested or produced no table.", "")
} else {
  lines <- c(
    lines,
    paste0(
      "- FAPROTAX assigned ",
      ncol(faprotax),
      " trait/function columns across ",
      nrow(faprotax),
      " samples."
    ),
    "- `cal_func_FR(abundance_weighted = FALSE)` reports taxonomic trait coverage/functional redundancy. It is not a direct measurement of gene expression, enzyme activity, or metabolic flux.",
    "- Evidence files: [faprotax_traits.tsv](tables/faprotax_traits.tsv), [faprotax_functional_redundancy.tsv](tables/faprotax_functional_redundancy.tsv), and [faprotax_functional_redundancy.png](figures/faprotax_functional_redundancy.png).",
    ""
  )
}

lines <- c(
  lines,
  "## Interpretation limits",
  "",
  "- Amplicon profiles describe relative sequence abundance, not absolute microbial load or activity.",
  "- Observational group, diversity, ordination, and correlation results support association statements unless the study design supplies causal identification.",
  "- Differential abundance findings are method-dependent; compare a second defensible method when feasible and report the prespecified primary method.",
  "- FAPROTAX and other amplicon-based function outputs are predictions or trait mappings and require direct functional validation for mechanistic claims.",
  "- Report upstream sequencing QC, primers, amplicon region, taxonomy database/version, negative controls, batch variables, and limitations alongside these results.",
  ""
)

writeLines(lines, con = output, useBytes = TRUE)
cat("Evidence summary written to:", normalizePath(output, mustWork = FALSE), "\n")
