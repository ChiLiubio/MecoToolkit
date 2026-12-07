# lib.R -- shared helpers for mec.R (sourced, not run directly)
# Depends on globals defined in mec.R: TOOL / req / OUT_FILE / CLI_OUTDIR / SCRIPT_DIR

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

# ---- Request field access ----------------------------------------------------------
# R's `$` / `[[` do **partial matching** by default: req$p_adjust matches req$p_adjust_type,
# req$method matches req$method_breadth / req$methods, req$env_col matches req$env_cols, and so on...
# Such cross-talk happens easily in plain R, and errors point nowhere near the cause (e.g., treating "Taxa" as
# a p.adjust method name). All request fields must be read exactly via req_get().
req_get <- function(name) {
  if (!exists("req", inherits = TRUE)) return(NULL)
  r <- get("req", inherits = TRUE)
  if (!is.list(r)) return(NULL)
  r[[name, exact = TRUE]]
}


as_chr <- function(x) if (is.null(x)) character() else as.character(unlist(x, use.names = FALSE))

num_or <- function(x, default) {
  v <- suppressWarnings(as.numeric(unlist(x, use.names = FALSE)))
  if (!length(v) || is.na(v[1])) default else v[1]
}

int_or <- function(x, default) {
  v <- suppressWarnings(as.integer(unlist(x, use.names = FALSE)))
  if (!length(v) || is.na(v[1])) default else v[1]
}

bool_or <- function(x, default = FALSE) {
  if (is.null(x)) return(default)
  if (is.logical(x)) return(isTRUE(x[1]))
  if (is.numeric(x)) return(isTRUE(x[1] != 0))
  tolower(as.character(x)[1]) %in% c("true", "t", "1", "yes", "y")
}

# Fetch an internal microecoshiny function. An installed build may not yet have a
# newer backend (e.g. the recently added SourceTrack / C-score kernels); in that
# case this must return NULL so call sites can report runtime_incompatible
# instead of throwing "object not found".
meco_fn <- function(name) {
  ns <- tryCatch(asNamespace("microecoshiny"), error = function(e) NULL)
  if (is.null(ns)) return(NULL)
  if (!exists(name, envir = ns, inherits = FALSE)) return(NULL)
  get(name, envir = ns)
}

head_df <- function(df, n = 5L) {
  x <- utils::head(as.data.frame(df), n)
  rownames(x) <- NULL
  x
}

app_home <- function() {
  env <- Sys.getenv("MECOTOOLKIT_HOME")
  if (nzchar(env) && dir.exists(env)) {
    return(normalizePath(env, winslash = "/", mustWork = FALSE))
  }
  normalizePath(file.path(R.home(), "../.."), winslash = "/", mustWork = FALSE)
}

pick_outdir <- function() {
  d <- CLI_OUTDIR %||% req$outdir %||% file.path(getwd(), "mec_out")
  d <- normalizePath(d, winslash = "/", mustWork = FALSE)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

emit <- function(x) {
  # Use [[ ]] for exact access: $file partially matches file2meco, causing the probe response to include a spurious
  # files = ["0.9.2"] field.
  if (is.null(x[["files"]]) && !is.null(x[["file"]])) x[["files"]] <- x[["file"]]
  # With length-1 files, auto_unbox collapses to a string, giving the caller unstable types; force an array
  if (!is.null(x[["files"]])) x[["files"]] <- as.list(unname(x[["files"]]))
  # Evidence field: callers check executed first, then numbers.
  if (is.null(x[["executed"]])) x[["executed"]] <- TRUE
  # When non-GUI values were used (explicitly confirmed via allow_non_gui), the result must carry a marker
  # so it is not mistaken for a GUI-equivalent run.
  if (isTRUE(get0("non_gui_confirmed", ifnotfound = FALSE))) {
    if (is.null(x[["non_gui"]])) x[["non_gui"]] <- TRUE
    if (is.null(x[["non_gui_note"]])) {
      x[["non_gui_note"]] <- "request uses values that the MecoToolkit GUI does not offer; do not present it as a GUI-equivalent run"
    }
  }
  if (is.null(x[["provenance"]])) x[["provenance"]] <- "mec.R"
  if (is.null(x[["engine"]])) x[["engine"]] <- "mecotoolkit-r"
  # Every response carries the actual runtime so callers need not guess whether it is the app-bundled R or a system R.
  if (is.null(x[["runtime"]])) {
    rs <- Sys.getenv("MECOTOOLKIT_RSCRIPT")
    if (nzchar(rs)) {
      src <- Sys.getenv("MECOTOOLKIT_RUNTIME_SOURCE")
      parity <- Sys.getenv("MECOTOOLKIT_RUNTIME_PARITY")
      x[["runtime"]] <- list(
        rscript = rs,
        source = if (nzchar(src)) src else "unknown",
        parity_verified = identical(tolower(parity), "true")
      )
    }
  }
  txt <- jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", na = "null", digits = NA)
  if (!is.null(OUT_FILE) && nzchar(OUT_FILE)) {
    dir.create(dirname(OUT_FILE), recursive = TRUE, showWarnings = FALSE)
    writeLines(txt, OUT_FILE, useBytes = TRUE)
  }
  cat(txt, "\n", sep = "")
  invisible(NULL)
}

fail <- function(code, message, hint = NULL, extra = list()) {
  base <- list(
    ok = FALSE,
    tool = TOOL,
    error = code,
    message = message,
    hint = hint,
    executed = FALSE,
    provenance = "mec.R",
    engine = "mecotoolkit-r"
  )
  emit(c(base, extra))
  quit(save = "no", status = 0L)
}

warn_push <- function(bag, msg) {
  if (is.null(msg) || !length(msg) || !nzchar(as.character(msg)[1])) return(bag)
  c(bag, as.character(msg))
}

save_csv <- function(df, path, rn = FALSE) {
  # Empty tables are not written: some microeco methods (cal_module / cal_ordination_anova / cal_autocor)
  # return success with an empty result; writing a CSV would produce a file containing only '""', looking like a real artifact.
  # Block them uniformly here; callers naturally skip via c(written, NULL); call sites that need a notice push a warning themselves.
  if (is.null(df)) return(NULL)
  d <- tryCatch(as.data.frame(df), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0L || ncol(d) == 0L) return(NULL)
  utils::write.csv(d, path, row.names = rn, fileEncoding = "UTF-8")
  path
}

# ---- dataset ---------------------------------------------------------------

dataset_path <- function() {
  p <- req$dataset %||% file.path(pick_outdir(), "dataset.rds")
  normalizePath(p, winslash = "/", mustWork = FALSE)
}

load_mt <- function() {
  p <- dataset_path()
  if (!file.exists(p)) {
    fail("dataset_not_found",
         sprintf("dataset not found: %s", p),
         "Run the import tool first, or pass the correct dataset path.")
  }
  mt <- tryCatch(readRDS(p), error = function(e) NULL)
  if (is.null(mt)) fail("dataset_unreadable", sprintf("cannot read %s", p))
  list(mt = mt, path = p)
}

persist <- function(mt, path) {
  saveRDS(mt, path)
  invisible(path)
}

mt_summary <- function(mt) {
  n_s <- tryCatch(nrow(mt$sample_table), error = function(e) NA_integer_)
  n_f <- tryCatch(nrow(mt$otu_table), error = function(e) NA_integer_)
  n_l <- tryCatch(ncol(mt$tax_table), error = function(e) NA_integer_)
  reads <- tryCatch(as.numeric(sum(as.matrix(mt$otu_table), na.rm = TRUE)),
                    error = function(e) NA_real_)
  st <- tryCatch(mt$sample_table, error = function(e) NULL)
  group_cols <- character()
  num_cols <- character()
  if (!is.null(st)) {
    keep <- vapply(st, function(x) {
      u <- unique(as.character(x))
      (is.character(x) || is.factor(x) || is.logical(x)) &&
        length(u) > 1L && length(u) <= 20L
    }, logical(1))
    group_cols <- names(st)[keep]
    num_cols <- names(st)[vapply(st, is.numeric, logical(1))]
  }
  list(
    n_samples = n_s,
    n_features = n_f,
    n_taxa_levels = n_l,
    total_reads = reads,
    has_tree = !is.null(mt$phylo_tree),
    has_fasta = !is.null(mt$rep_fasta),
    sample_cols = tryCatch(colnames(st), error = function(e) character()),
    group_cols = group_cols,
    numeric_cols = num_cols
  )
}

group_pick <- function(mt, want = NULL) {
  g <- want
  if (is.null(g) || !length(g) || !nzchar(as.character(g)[1])) {
    s <- mt_summary(mt)
    candidates <- s$group_cols
    if (length(candidates) == 1L) {
      g <- candidates[1]
    } else if (length(candidates) > 1L) {
      decision_required(
        reason = "group_required",
        message = sprintf("Multiple candidate grouping columns found (%s); the GUI will not guess, please specify group.",
                          paste(candidates, collapse = ", ")),
        options = lapply(candidates, function(x) {
          list(id = paste0("use_group_", x), label = sprintf("Use group = \"%s\"", x),
               patch = list(group = x))
        }),
        gui_module = NULL,
        extra = list(candidates = candidates))
    } else {
      g <- NULL
    }
  }
  if (is.null(g)) {
    fail("no_group", "no grouping column found; pass req.group explicitly")
  }
  g <- as.character(g)[1]
  st <- mt$sample_table
  if (is.null(st) || !g %in% colnames(st)) {
    fail("bad_group", sprintf("column '%s' not in sample_table", g))
  }
  g
}

taxa_col <- function(mt, want = NULL, default = NULL) {
  t <- want %||% default
  if (is.null(t)) return(NULL)
  t <- as.character(t)[1]
  # microeco uses "OTU" uniformly for the ASV/OTU level; this value does not appear as a tax_table column name
  if (toupper(t) %in% c("OTU", "ASV")) return("OTU")
  if (!is.null(mt$tax_table) && !t %in% colnames(mt$tax_table)) {
    fail("bad_taxa_level", sprintf("taxonomic level '%s' not in tax_table", t))
  }
  t
}

# ---- plotting --------------------------------------------------------------

save_plot <- function(p, path, width = 6, height = 4.5, dpi = 300) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(NULL)
  ggplot2::ggsave(path, p, width = width, height = height, dpi = dpi)
  path
}

theme_mec <- function() {
  ggplot2::theme_bw() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}
