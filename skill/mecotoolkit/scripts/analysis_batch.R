# analysis_batch.R -- batch correction (ConQuR kernel; the "Batch correction" tab of mod_batchcorr.r / mod_dataprep)
#
# Same kernel as the GUI: microecoshiny:::cq_julia_invoke() / cq_julia_tune().
# Artifact semantics match the GUI -- **a new dataset is created** (called <source>_conqur in the GUI) and the original dataset is untouched;
# here it is written as `<input stem>_conqur.rds` and that path becomes the response's `dataset` for downstream tool chaining.

# The GUI's "quantile precision" dropdown: three presets (mod_batchcorr.r::taus_choices)
CQ_TAUS_PRESETS <- c(standard = "0.005:0.005:0.995",
                     fast = "0.01:0.01:0.99",
                     fine = "0.0025:0.0025:0.9975")

# Accepts a preset name (standard/fast/fine) or a raw "a:b:c" string
cq_resolve_taus <- function(x, default = "0.005:0.005:0.995") {
  v <- as_chr(x)
  if (!length(v) || !nzchar(v[1])) return(default)
  # Use single-bracket indexing: `[[` raises subscript out of bounds for an unregistered name
  hit <- unname(CQ_TAUS_PRESETS[tolower(v[1])])
  if (length(hit) && !is.na(hit)) hit else v[1]
}

# ---- batch_correct ---------------------------------------------------------

do_batch_correct <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  warnings <- character(0)

  st <- tryCatch(mt$sample_table, error = function(e) NULL)
  if (is.null(st) || !is.data.frame(st) || !nrow(st)) {
    fail("no_sample_table", "sample_table is empty; run import/tidy first")
  }
  otu <- tryCatch(mt$otu_table, error = function(e) NULL)
  if (is.null(otu) || !nrow(otu) || !ncol(otu)) {
    fail("no_otu_table", "otu_table is empty; nothing to correct")
  }

  # ---- Batch column ----
  batch_col <- as_chr(req_get("batch_col"))
  if (!length(batch_col) || !nzchar(batch_col[1])) {
    fail("bad_batch_col", "req.batch_col is required",
         "Pass the sample_table column that holds the batch label (>= 2 levels).")
  }
  batch_col <- batch_col[1]
  if (!batch_col %in% names(st)) {
    fail("bad_batch_col", sprintf("column '%s' is not in sample_table", batch_col),
         sprintf("Available columns: %s", paste(names(st), collapse = ", ")))
  }

  batch_raw <- st[[batch_col]]
  batch <- as.character(batch_raw)
  if (anyNA(batch)) {
    fail("batch_missing",
         sprintf("column '%s' contains missing values", batch_col),
         "Drop or impute those samples first; ConQuR cannot treat NA as a batch level.")
  }
  lv <- if (is.factor(batch_raw)) {
    intersect(levels(droplevels(batch_raw)), unique(batch))
  } else {
    sort(unique(batch))
  }
  if (length(lv) < 2L) {
    fail("few_batch_levels",
         sprintf("column '%s' has %d level(s); batch correction needs >= 2",
                 batch_col, length(lv)),
         "Pick a column that really separates sequencing batches (plate/run/batch id).")
  }

  # ---- Backend (built-in kernel only; no R fallback) ----
  fn_be <- meco_fn("cq_julia_backend")
  fn_invoke <- meco_fn("cq_julia_invoke")
  fn_apply <- meco_fn("cq_apply_microtable")
  fn_r2 <- meco_fn("cq_batch_r2")
  if (any(vapply(list(fn_be, fn_invoke, fn_apply, fn_r2), is.null, logical(1)))) {
    fail("runtime_incompatible",
         "this runtime has no batch-correction backend (cq_* functions missing)",
         "The installed MecoToolkit predates the batch-correction module; update the app (or the skill) and retry.")
  }
  be <- tryCatch(fn_be(), error = function(e) list(ok = FALSE, reason = conditionMessage(e)))
  if (!isTRUE(be$ok)) {
    fail("no_conqur",
         sprintf("batch-correction engine unavailable: %s", be$reason %||% "unknown reason"),
         "ConQuR has no R fallback here. Reinstall/update the app so resources/julia_env ships ConQuR, then retry.")
  }

  # ---- Run mode ----
  run_mode <- tolower(as_chr(req_get("run_mode") %||% "standard")[1])
  if (!run_mode %in% c("standard", "tune")) {
    fail("bad_run_mode", sprintf("run_mode must be standard or tune, got '%s'", run_mode))
  }

  # ---- Covariates (the GUI does not pass them either when simple_match is on) ----
  cov <- as_chr(req_get("covariates"))
  cov <- setdiff(cov[nzchar(cov)], c(batch_col, "sample", "batch"))
  bad_cov <- setdiff(cov, names(st))
  if (length(bad_cov)) {
    fail("bad_covariates",
         sprintf("covariate column(s) not in sample_table: %s", paste(bad_cov, collapse = ", ")),
         sprintf("Available columns: %s", paste(names(st), collapse = ", ")))
  }

  simple_match <- bool_or(req_get("simple_match"), FALSE)
  if (isTRUE(simple_match)) cov <- character(0)

  delta <- num_or(req_get("delta"), 0.4999)
  if (!is.finite(delta) || delta <= 0 || delta >= 0.5) {
    fail("bad_delta", sprintf("delta must be in (0, 0.5), got %s", delta))
  }
  seed <- int_or(req_get("seed"), 123L)
  nthreads <- int_or(req_get("nthreads"), NA_integer_)
  if (!is.na(nthreads) && nthreads < 1L) fail("bad_nthreads", "nthreads must be >= 1")
  nthreads <- if (is.na(nthreads)) NULL else nthreads

  dir <- tempfile("conqur_")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(dir, recursive = TRUE, force = TRUE), add = TRUE)

  if (identical(run_mode, "standard")) {
    batch_ref <- as_chr(req_get("batch_ref"))
    if (!length(batch_ref) || !nzchar(batch_ref[1])) {
      # Consistent with the GUI: the reference batch must be chosen by the user; never pick the first one automatically
      decision_required(
        reason = "batch_ref_required",
        message = sprintf("run_mode=standard requires a reference batch (levels of column '%s': %s)",
                          batch_col, paste(lv, collapse = ", ")),
        options = lapply(lv, function(v) {
          list(id = sprintf("use_batch_ref_%s", gsub("[^A-Za-z0-9]+", "_", v)),
               label = sprintf("Use \"%s\" as the reference batch (corrected values are aligned to it)", v),
               patch = list(batch_ref = v))
        }),
        gui_module = "mod_batchcorr")
    }
    batch_ref <- batch_ref[1]
    if (!batch_ref %in% lv) {
      fail("bad_batch_ref",
           sprintf("batch_ref '%s' is not a level of '%s'", batch_ref, batch_col),
           sprintf("Levels: %s", paste(lv, collapse = ", ")))
    }

    mode <- tolower(as_chr(req_get("mode") %||% "conqur")[1])
    qtype <- tolower(as_chr(req_get("quantile_type") %||% "standard")[1])
    lambda <- as_chr(req_get("lambda_quantile") %||% "2p/n")[1]
    logistic_lasso <- bool_or(req_get("logistic_lasso"), FALSE)
    interplt <- bool_or(req_get("interplt"), FALSE)
    res <- tryCatch(
      fn_invoke(
        mt = mt, batch_col = batch_col, batch_ref = batch_ref, cov_cols = cov,
        mode = mode, simple_match = simple_match,
        logistic_lasso = logistic_lasso,
        quantile_type = qtype, lambda_quantile = lambda,
        interplt = interplt, delta = delta,
        taus = cq_resolve_taus(req_get("taus")), seed = seed,
        nthreads = nthreads, dir = dir
      ),
      error = function(e) fail("conqur_failed", conditionMessage(e),
                               "Check that the dataset holds raw non-negative counts and that every sample has reads."))
    params <- list(method = "ConQuR", batch_ref = batch_ref, mode = mode,
                   simple_match = simple_match, logistic_lasso = logistic_lasso,
                   quantile_type = qtype, lambda_quantile = lambda, covariates = cov,
                   interplt = interplt, delta = delta,
                   taus = cq_resolve_taus(req_get("taus")), seed = seed)
  } else {
    refs <- as_chr(req_get("ref_pool") %||% req_get("batch_ref"))
    refs <- refs[nzchar(refs)]
    if (!length(refs)) refs <- lv                       # The GUI selects all by default
    bad <- setdiff(refs, lv)
    if (length(bad)) {
      fail("bad_batch_ref",
           sprintf("ref_pool has level(s) not in '%s': %s", batch_col, paste(bad, collapse = ", ")),
           sprintf("Levels: %s", paste(lv, collapse = ", ")))
    }
    taus_tune <- cq_resolve_taus(req_get("taus"), default = "0.01:0.01:0.99")  # The GUI tune default is fast
    lasso_on <- bool_or(req_get("lasso_pool"), FALSE)
    fn_tune <- meco_fn("cq_julia_tune")
    if (is.null(fn_tune)) {
      fail("runtime_incompatible", "this runtime has no Tune_ConQuR backend",
           "Update the app so cq_julia_tune() is available, or set run_mode=standard.")
    }
    res <- tryCatch(
      fn_tune(
        mt = mt, batch_col = batch_col, batch_ref_pool = refs, cov_cols = cov,
        logistic_lasso_pool = if (bool_or(req_get("logistic_lasso_pool"), FALSE)) c(FALSE, TRUE) else FALSE,
        quantile_type_pool = c("standard", if (lasso_on) "lasso"),
        simple_match_pool = if (bool_or(req_get("simple_match_pool"), FALSE)) c(FALSE, TRUE) else FALSE,
        lambda_quantile_pool = if (lasso_on) {
          c(NA_character_, "2p/n", if (bool_or(req_get("lambda_logn"), FALSE)) "2p/logn")
        } else NA_character_,
        interplt_pool = if (bool_or(req_get("interplt_pool"), FALSE)) c(FALSE, TRUE) else FALSE,
        frequencyL = num_or(req_get("frequency_l"), 0),
        frequencyU = num_or(req_get("frequency_u"), 1),
        cutoff = num_or(req_get("cutoff"), 0.1),
        delta = 0.4999, taus = taus_tune, seed = seed,
        nthreads = nthreads, dir = dir
      ),
      error = function(e) fail("conqur_failed", conditionMessage(e),
                               "Tune_ConQuR fits many models; narrow the method pool or the prevalence range and retry.")
    )
    params <- list(method = "Tune_ConQuR", batch_ref_pool = refs, covariates = cov,
                   logistic_lasso_pool = bool_or(req_get("logistic_lasso_pool"), FALSE),
                   quantile_type_pool = c("standard", if (lasso_on) "lasso"),
                   simple_match_pool = bool_or(req_get("simple_match_pool"), FALSE),
                   interplt_pool = bool_or(req_get("interplt_pool"), FALSE),
                   lambda_logn = bool_or(req_get("lambda_logn"), FALSE),
                   frequency_l = num_or(req_get("frequency_l"), 0),
                   frequency_u = num_or(req_get("frequency_u"), 1),
                   cutoff = num_or(req_get("cutoff"), 0.1),
                   delta = 0.4999, taus = taus_tune, seed = seed)
  }

  corrected <- res$corrected
  if (is.null(corrected) || !is.matrix(corrected)) {
    fail("conqur_empty", "the engine returned no corrected matrix")
  }

  new_mt <- tryCatch(fn_apply(mt, corrected),
                     error = function(e) fail("conqur_apply_failed", conditionMessage(e)))
  sample_ids <- rownames(st)
  if (!all(sample_ids %in% colnames(otu))) {
    fail("baseline_mismatch",
         "sample_table rows are not all present in otu_table columns",
         "Run tidy_dataset() first (or re-import) so the two tables share sample ids.")
  }
  batch_aligned <- as.character(st[[batch_col]])
  otu_before <- as.matrix(otu[, sample_ids, drop = FALSE])
  otu_after <- t(corrected)[, sample_ids, drop = FALSE]
  r2_before <- tryCatch(fn_r2(otu_before, batch_aligned), error = function(e) NA_real_)
  r2_after <- tryCatch(fn_r2(otu_after, batch_aligned), error = function(e) NA_real_)
  if (is.finite(r2_before) && is.finite(r2_after) && r2_after >= r2_before) {
    warnings <- warn_push(warnings,
      sprintf("batch R2 did not decrease (%.4f -> %.4f); check whether the batch column also carries the biological signal",
              r2_before, r2_after))
  }

  # ---- New dataset (does not overwrite the source dataset; synonymous with the GUI's <source>_conqur) ----
  base <- tools::file_path_sans_ext(basename(x$path))
  out_name <- as_chr(req_get("output_name"))[1]
  if (is.na(out_name) || !nzchar(out_name)) out_name <- paste0(base, "_conqur")
  out_name <- tools::file_path_sans_ext(out_name)
  new_path <- file.path(dirname(x$path), paste0(out_name, ".rds"))
  persist(new_mt, new_path)

  # ---- Artifacts ----
  written <- character(0)
  diag_tab <- res$diagnostics
  if (!is.null(diag_tab) && nrow(diag_tab)) {
    written <- c(written, save_csv(diag_tab, file.path(outdir, "batchcorr_diagnostics.csv")))
  }
  stats_tab <- NULL
  if (length(res$stats)) {
    stats_tab <- data.frame(key = names(res$stats),
                            value = vapply(res$stats, function(v) as.character(v)[1], character(1)),
                            stringsAsFactors = FALSE)
    rownames(stats_tab) <- NULL
    written <- c(written, save_csv(stats_tab, file.path(outdir, "batchcorr_run_stats.csv")))
  }
  r2_tab <- data.frame(stage = c("before", "after"),
                       batch_r2 = c(r2_before, r2_after),
                       stringsAsFactors = FALSE)
  written <- c(written, save_csv(r2_tab, file.path(outdir, "batchcorr_batch_r2.csv")))
  written <- c(new_path, written)

  # Provenance record: write the upstream public interface (the ConQuR R package), not the built-in kernel -- users want a workflow they can copy.
  # Tune's prevalence bins / method pool are extra formal arguments in the R package; only the parts that can be stated with certainty are written here,
  # and comments record what this run actually used, avoiding invented argument names.
  cov_lit <- if (length(params$covariates)) {
    paste0("c(", paste(sprintf('"%s"', params$covariates), collapse = ", "), ")")
  } else {
    "NULL"
  }
  if (identical(params$method, "Tune_ConQuR")) {
    code <- sprintf(paste0(
      "# Upstream equivalent: Tune_ConQuR (R package ConQuR)\n",
      "library(ConQuR)\n",
      "tax_tab <- t(as.matrix(mt$otu_table))          # samples x taxa\n",
      "# Candidates: reference batch c(%s); prevalence %s-%s (bin %s);\n",
      "# candidate methods: %s\n",
      "res_tune <- Tune_ConQuR(tax_tab = tax_tab, batchid = mt$sample_table[[\"%s\"]],\n",
      "                        covariates = %s, batch_ref = c(%s))\n",
      "corrected <- res_tune$corrected\n"),
      paste(sprintf('"%s"', params$batch_ref_pool), collapse = ", "),
      params$frequency_l, params$frequency_u, params$cutoff,
      paste(c("quantile regression (standard)",
              if (isTRUE(params$simple_match_pool)) "simple QQ matching",
              if (isTRUE(params$logistic_lasso_pool)) "L1-penalized logistic",
              if (isTRUE(params$interplt_pool)) "boundary interpolation",
              if (isTRUE(identical(params$quantile_type_pool, c("standard", "lasso")))) "L1 quantile regression"),
            collapse = ", "),
      batch_col, cov_lit,
      paste(sprintf('"%s"', params$batch_ref_pool), collapse = ", "))
  } else {
    code <- sprintf(paste0(
      "# Upstream equivalent: ConQuR (R package ConQuR)\n",
      "library(ConQuR)\n",
      "tax_tab <- t(as.matrix(mt$otu_table))          # samples x taxa\n",
      "corrected <- ConQuR::ConQuR(tax_tab = tax_tab, batchid = mt$sample_table[[\"%s\"]],\n",
      "                            covariates = %s, batch_ref = \"%s\",\n",
      "                            simple_match = %s, logistic_lasso = %s,\n",
      "                            quantile_type = \"%s\", interplt = %s, delta = %s,\n",
      "                            taus = seq(%s))\n"),
      batch_col, cov_lit,
      params$batch_ref,
      if (isTRUE(params$simple_match)) "TRUE" else "FALSE",
      if (isTRUE(params$logistic_lasso)) "TRUE" else "FALSE",
      params$quantile_type,
      if (isTRUE(params$interplt)) "TRUE" else "FALSE",
      params$delta,
      # "0.005:0.005:0.995" -> "0.005, 0.995, by = 0.005"
      {
        p <- as.numeric(strsplit(params$taus, ":", fixed = TRUE)[[1]])
        if (length(p) >= 2 && p[2] > 0) {
          sprintf("%s, %s, by = %s", format(p[1]), format(p[length(p)]), format(p[2]))
        } else params$taus
      })
  }

  emit(list(
    ok = TRUE, tool = "batch_correct",
    dataset = new_path, source_dataset = x$path,
    run_mode = run_mode, backend = "julia", julia_metrics = "batch_correct",
    method = params$method,
    batch_col = batch_col,
    batch_ref = if (identical(run_mode, "standard")) params$batch_ref else NULL,
    ref_pool = if (identical(run_mode, "tune")) params$batch_ref_pool else NULL,
    final_ref = if (identical(run_mode, "tune")) (res$stats$final_ref %||% NULL) else params$batch_ref,
    covariates = if (length(params$covariates)) params$covariates else NULL,
    r2_before = r2_before, r2_after = r2_after,
    n_samples = nrow(st), n_taxa = nrow(otu),
    diagnostics_preview = if (!is.null(diag_tab)) head_df(diag_tab) else NULL,
    summary = mt_summary(new_mt),
    warnings = if (length(warnings)) warnings else NULL,
    files = written,
    code = code
  ))
}
