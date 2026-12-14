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

add_error <- function(state, message) {
  state$errors <- c(state$errors, message)
  state
}

add_warning <- function(state, message) {
  state$warnings <- c(state$warnings, message)
  state
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
required <- c("otu", "samples", "taxonomy", "group")
allowed <- c(required, "tree")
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

state <- list(errors = character(), warnings = character())
otu <- read_table(args$otu)
samples <- read_table(args$samples)
taxonomy <- read_table(args$taxonomy)

if (anyDuplicated(rownames(otu))) {
  state <- add_error(state, "Duplicate feature names in the feature-table row names.")
}
if (anyDuplicated(colnames(otu))) {
  state <- add_error(state, "Duplicate sample names in the feature-table column names.")
}
if (anyDuplicated(rownames(samples))) {
  state <- add_error(state, "Duplicate sample names in the sample-table row names.")
}
if (anyDuplicated(rownames(taxonomy))) {
  state <- add_error(state, "Duplicate feature names in the taxonomy-table row names.")
}

non_numeric <- names(otu)[!vapply(otu, is.numeric, logical(1))]
if (length(non_numeric) > 0L) {
  state <- add_error(
    state,
    paste0("Non-numeric feature-table columns: ", paste(non_numeric, collapse = ", "))
  )
}

if (all(vapply(otu, is.numeric, logical(1)))) {
  mat <- as.matrix(otu)
  if (anyNA(mat)) {
    state <- add_error(state, "The feature table contains NA values.")
  }
  if (any(mat < 0, na.rm = TRUE)) {
    state <- add_error(state, "The feature table contains negative abundances.")
  }
  if (any(mat == 0, na.rm = TRUE)) {
    state <- add_warning(state, "The feature table contains zeros; check sparsity and filtering.")
  }
  finite_values <- mat[is.finite(mat)]
  if (length(finite_values) > 0L && any(abs(finite_values - round(finite_values)) > 1e-8)) {
    state <- add_warning(
      state,
      paste0(
        "The feature table contains non-integer values. Confirm whether it was already ",
        "normalized or transformed before using count-based filtering or differential methods."
      )
    )
  }
  zero_samples <- colnames(mat)[colSums(mat, na.rm = TRUE) == 0]
  zero_features <- rownames(mat)[rowSums(mat, na.rm = TRUE) == 0]
  if (length(zero_samples) > 0L) {
    state <- add_warning(
      state,
      paste0("Zero-count samples: ", paste(zero_samples, collapse = ", "))
    )
  }
  if (length(zero_features) > 0L) {
    state <- add_warning(
      state,
      paste0(length(zero_features), " zero-count features will be removed by tidy_dataset().")
    )
  }
}

missing_metadata <- setdiff(colnames(otu), rownames(samples))
extra_metadata <- setdiff(rownames(samples), colnames(otu))
if (length(missing_metadata) > 0L) {
  state <- add_error(
    state,
    paste0(
      length(missing_metadata),
      " feature-table samples lack metadata rows: ",
      paste(utils::head(missing_metadata, 20), collapse = ", ")
    )
  )
}
if (length(extra_metadata) > 0L) {
  state <- add_warning(
    state,
    paste0(length(extra_metadata), " metadata rows have no matching feature-table sample.")
  )
}

if (!args$group %in% colnames(samples)) {
  state <- add_error(
    state,
    paste0("Group column '", args$group, "' is absent from the sample table.")
  )
} else if (anyNA(samples[[args$group]]) || any(trimws(as.character(samples[[args$group]])) == "")) {
  state <- add_error(state, "The group column contains missing or empty values.")
} else if (length(unique(samples[[args$group]])) < 2L) {
  state <- add_error(state, "The group column contains fewer than two groups.")
} else {
  group_counts <- table(samples[[args$group]])
  singleton_groups <- names(group_counts)[group_counts < 2L]
  if (length(singleton_groups) > 0L) {
    state <- add_warning(
      state,
      paste0(
        "Groups with fewer than two samples: ",
        paste(singleton_groups, collapse = ", "),
        ". Group comparisons and dispersion tests may be unstable."
      )
    )
  }
}

missing_taxonomy <- setdiff(rownames(otu), rownames(taxonomy))
if (length(missing_taxonomy) > 0L) {
  state <- add_warning(
    state,
    paste0(
      length(missing_taxonomy),
      " features lack taxonomy rows and may be removed by tidy_dataset(): ",
      paste(utils::head(missing_taxonomy, 20), collapse = ", ")
    )
  )
}
extra_taxonomy <- setdiff(rownames(taxonomy), rownames(otu))
if (length(extra_taxonomy) > 0L) {
  state <- add_warning(
    state,
    paste0(
      length(extra_taxonomy),
      " taxonomy rows have no matching feature-table row and will be trimmed."
    )
  )
}

if (!is.null(args$tree)) {
  if (!file.exists(args$tree)) {
    state <- add_error(state, paste0("Tree file not found: ", args$tree))
  } else if (requireNamespace("ape", quietly = TRUE)) {
    tree <- tryCatch(
      ape::read.tree(args$tree),
      error = function(e) e
    )
    if (inherits(tree, "error")) {
      state <- add_error(state, paste0("Tree parsing failed: ", conditionMessage(tree)))
    } else {
      missing_tips <- setdiff(rownames(otu), tree$tip.label)
      extra_tips <- setdiff(tree$tip.label, rownames(otu))
      if (length(missing_tips) > 0L) {
        state <- add_error(
          state,
          paste0(length(missing_tips), " feature-table rows are absent from the tree.")
        )
      }
      if (length(extra_tips) > 0L) {
        state <- add_warning(
          state,
          paste0(length(extra_tips), " tree tips are absent from the feature table.")
        )
      }
    }
  } else {
    state <- add_warning(
      state,
      "The ape package is unavailable, so tree parsing and tip matching were skipped."
    )
  }
}

cat("microeco input validation\n")
cat("Feature table:", nrow(otu), "features x", ncol(otu), "samples\n")
cat("Sample table:", nrow(samples), "samples x", ncol(samples), "variables\n")
cat("Taxonomy table:", nrow(taxonomy), "features x", ncol(taxonomy), "ranks/fields\n")
if (all(vapply(otu, is.numeric, logical(1)))) {
  totals <- colSums(as.matrix(otu), na.rm = TRUE)
  cat(
    "Library size range:",
    format(min(totals), scientific = FALSE),
    "to",
    format(max(totals), scientific = FALSE),
    "\n"
  )
}

if (length(state$warnings) > 0L) {
  cat("\nWarnings:\n")
  cat(paste0("- ", state$warnings, collapse = "\n"), "\n")
}
if (length(state$errors) > 0L) {
  cat("\nErrors:\n")
  cat(paste0("- ", state$errors, collapse = "\n"), "\n")
  quit(status = 1L)
}

cat("\nNo fatal schema errors detected.\n")
