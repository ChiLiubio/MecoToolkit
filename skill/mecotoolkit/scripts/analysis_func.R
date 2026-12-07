# analysis_func.R -- function prediction / phylo / niche / ML / FEAST / datapack
# Depends on lib.R

# ---- datapack --------------------------------------------------------------

do_datapack <- function() {
  name <- as.character(req_get("name") %||% "")
  if (!nzchar(name)) {
    fail("no_pack_name", "req.name is required",
         "One of: tax4fun2_reference, faprotax2_reference, metorigin_db")
  }
  action <- as.character(req_get("action") %||% "check")
  root <- req_get("root")
  if (is.null(root) || !nzchar(as.character(root)[1])) {
    root <- tryCatch(microecoshiny:::app_data_root(), error = function(e) NULL)
  }

  spec <- tryCatch(microecoshiny:::datapack_spec(name), error = function(e) NULL)
  if (is.null(spec)) {
    fail("unknown_pack", sprintf("unknown data pack: %s", name),
         "Run probe or check references/params.md for available packs.")
  }
  packs <- tryCatch(names(microecoshiny:::app_config$data_packs), error = function(e) character())

  if (identical(action, "check")) {
    st <- tryCatch(microecoshiny:::datapack_probe(name, root),
                   error = function(e) fail("datapack_probe_failed", conditionMessage(e)))
    emit(list(ok = TRUE, tool = "datapack", action = "check", name = name,
              label = spec$label, size_mb = round(spec$size_bytes / 1048576, 1),
              ready = isTRUE(st$ready), dir = st$dir, root = st$root,
              modes = st$modes, missing = st$missing, url = spec$url,
              available = packs))
    return(invisible(NULL))
  }

  if (!identical(action, "download")) {
    fail("bad_action", sprintf("unknown action: %s", action), "Use check or download.")
  }

  t0 <- Sys.time()
  res <- tryCatch(
    suppressMessages(microecoshiny:::datapack_prepare(
      name, root = root, force = bool_or(req_get("force"), FALSE), log = FALSE)),
    error = function(e) fail("datapack_download_failed", conditionMessage(e)))
  secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)

  emit(list(ok = isTRUE(res$ok), tool = "datapack", action = "download", name = name,
            label = spec$label, path = res$path, from_cache = res$from_cache,
            downloaded = res$downloaded, seconds = secs,
            error = if (!isTRUE(res$ok)) "datapack_prepare_failed" else NULL,
            message = if (!isTRUE(res$ok)) res$error else NULL,
            hint = "Reuse this path as path_to_reference_data / reference folder."))
}

# ---- func (FAPROTAX / NJC19 / FUNGuild) ------------------------------------

do_func <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  prok <- as.character(req_get("prok_database") %||% "FAPROTAX")
  fungi <- as.character(req_get("fungi_database") %||% "FUNGuild")
  abundance_weighted <- bool_or(req_get("abundance_weighted"), TRUE)

  tf <- tryCatch(microeco::trans_func$new(dataset = mt),
                 error = function(e) fail("func_object_failed", conditionMessage(e)))
  tryCatch(tf$cal_spe_func(prok_database = prok, fungi_database = fungi),
           error = function(e) {
             msg <- conditionMessage(e)
             # When taxonomic names match nothing in the database, microeco surfaces an internal
             # column-selection error; this is not a "calculation failure" but an annotation
             # mismatch, so give a dedicated error code and an actionable hint.
             if (grepl("undefined columns|subscript out of bounds|no.*match",
                       msg, ignore.case = TRUE)) {
               fail("func_no_match",
                    sprintf("No taxonomic name in tax_table matches any entry in the %s database (original error: %s)",
                            prok, msg),
                    paste0("Check whether the genus/species spelling in tax_table matches the ", prok,
                           " database; alternatively use func_faprotax2 (reference-tree inference) or another database."))
             }
             fail("func_cal_failed", msg)
           })
  tryCatch(tf$cal_spe_func_perc(abundance_weighted = abundance_weighted),
           error = function(e) fail("func_perc_failed", conditionMessage(e)))

  written <- character()
  res <- tryCatch(as.data.frame(tf$res_spe_func_perc), error = function(e) NULL)
  # With zero matches cal_spe_func may "succeed" but produce 0 columns; previously this raised
  # undefined columns selected (unhandled) at res[, 1:min(8, ncol(res))] in preview.
  if (is.null(res) || nrow(res) == 0L || ncol(res) == 0L) {
    fail("func_no_match",
         sprintf("The taxonomic annotation has no matching entry in the %s database; the function abundance table is empty (0 rows/0 columns).", prok),
         paste0("Check whether the genus/species spelling in tax_table matches the ", prok,
                " database; alternatively use func_faprotax2 (reference-tree inference) or another database."))
  }
  rn <- rownames(res)
  written <- c(written, save_csv(res, file.path(outdir, sprintf("func_%s_perc.csv", prok))))

  p <- tryCatch(tf$plot_spe_func_perc(use_percent = TRUE), error = function(e) NULL)
  if (!is.null(p) && requireNamespace("ggplot2", quietly = TRUE)) {
    out <- file.path(outdir, sprintf("func_%s_perc.png", prok))
    tryCatch({ ggplot2::ggsave(out, p, width = 9, height = 6, dpi = 300); written <- c(written, out) },
             error = function(e) NULL)
  }

  emit(list(ok = TRUE, tool = "func", dataset = x$path, files = written,
            prok_database = prok, fungi_database = fungi,
            n_samples = nrow(res), n_functions = ncol(res),
            preview = head_df(res[, seq_len(min(8, ncol(res))), drop = FALSE]),
            code = sprintf('tf <- microeco::trans_func$new(dataset = mt)\ntf$cal_spe_func(prok_database = "%s", fungi_database = "%s")\ntf$cal_spe_func_perc(abundance_weighted = %s)\ntf$res_spe_func_perc\n',
                           prok, fungi, abundance_weighted)))
}

# ---- func_spe (trait matrix) -----------------------------------------------

do_func_spe <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  prok <- as.character(req_get("prok_database") %||% "FAPROTAX")

  tf <- tryCatch(microeco::trans_func$new(dataset = mt),
                 error = function(e) fail("func_object_failed", conditionMessage(e)))
  tryCatch(tf$cal_spe_func(prok_database = prok),
           error = function(e) fail("func_cal_failed", conditionMessage(e)))
  res <- tryCatch(as.data.frame(tf$res_spe_func), error = function(e) NULL)
  if (is.null(res)) fail("func_spe_empty", "res_spe_func is empty")

  csv <- save_csv(res, file.path(outdir, sprintf("func_%s_species.csv", prok)))
  emit(list(ok = TRUE, tool = "func_spe", dataset = x$path, file = csv,
            n_taxa = nrow(res), n_functions = ncol(res),
            preview = head_df(res[, 1:min(8, ncol(res)), drop = FALSE]),
            code = sprintf('tf$cal_spe_func(prok_database = "%s")\ntf$res_spe_func\n', prok)))
}

# ---- func_fr (functional redundancy) ---------------------------------------

do_func_fr <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  prok <- as.character(req_get("prok_database") %||% "FAPROTAX")
  perc <- bool_or(req_get("perc"), FALSE)

  tf <- tryCatch(microeco::trans_func$new(dataset = mt),
                 error = function(e) fail("func_object_failed", conditionMessage(e)))
  tryCatch(tf$cal_spe_func(prok_database = prok),
           error = function(e) fail("func_cal_failed", conditionMessage(e)))
  tryCatch(tf$cal_func_FR(abundance_weighted = bool_or(req_get("abundance_weighted"), TRUE), perc = perc),
           error = function(e) fail("func_fr_failed", conditionMessage(e)))

  res <- tryCatch(as.data.frame(tf$res_func_FR), error = function(e) NULL)
  if (is.null(res)) fail("func_fr_empty", "res_func_FR is empty")
  csv <- save_csv(res, file.path(outdir, "func_FR.csv"))

  emit(list(ok = TRUE, tool = "func_fr", dataset = x$path, file = csv,
            n_samples = nrow(res), n_functions = ncol(res),
            preview = head_df(res[, 1:min(8, ncol(res)), drop = FALSE]),
            code = sprintf('tf$cal_spe_func(prok_database = "%s")\ntf$cal_func_FR(perc = %s)\ntf$res_func_FR\n', prok, perc)))
}

# ---- func_tax4fun2 ---------------------------------------------------------

do_func_tax4fun2 <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  mode <- as.character(req_get("database_mode") %||% "Ref99NR")[1]
  if (!mode %in% c("Ref99NR", "Ref100NR")) {
    fail("bad_param", sprintf("database_mode = %s is not a GUI choice", mode),
         "GUI: Ref99NR / Ref100NR")
  }
  # The GUI's min_identity_to_reference is a percentage (default 97, range 80-100), not a 0-1 fraction
  min_identity <- num_or(req_get("min_identity") %||% req_get("min_identity_to_reference"), 97)
  if (!is.finite(min_identity) || min_identity < 80 || min_identity > 100) {
    fail("bad_param",
         sprintf("min_identity = %s is outside the GUI range [80, 100]", min_identity),
         "The GUI's min_identity_to_reference is a percentage (default 97, range 80-100), not a 0-1 fraction.")
  }
  num_threads <- int_or(req_get("num_threads"), 1L)
  if (num_threads < 1L || num_threads > 16L) {
    fail("bad_param", sprintf("num_threads = %d is outside the GUI range [1, 16]", num_threads),
         "The GUI's thread range is 1-16.")
  }

  ref <- req_get("reference_data")
  if (is.null(ref) || !nzchar(as.character(ref)[1])) {
    # When unspecified: first check local readiness; if missing, download only after the user decides
    root <- tryCatch(microecoshiny:::app_data_root(), error = function(e) NULL)
    st <- tryCatch(microecoshiny:::datapack_probe("tax4fun2_reference", root),
                   error = function(e) NULL)
    if (is.null(st) || !isTRUE(st$ready)) {
      if (!bool_or(req_get("auto_download"), FALSE)) {
        decision_required(
          reason = "datapack_required",
          message = "The Tax4Fun2 reference database (tax4fun2_reference, about 32 MB) is not ready; the skill does not download it by default.",
          options = list(
            list(id = "download_now", label = "Download tax4fun2_reference now and continue",
                 patch = list(auto_download = TRUE)),
            list(id = "provide_path", label = "I already have the reference database; I will add reference_data and resend",
                 patch = list()),
            list(id = "stop", label = "Stop for now", patch = list())
          ),
          gui_module = "mod_func",
          extra = list(datapack = "tax4fun2_reference"))
      }
      got <- tryCatch(
        suppressMessages(microecoshiny:::datapack_prepare("tax4fun2_reference",
                                                          root = root, log = FALSE)),
        error = function(e) fail("datapack_download_failed", conditionMessage(e)))
      if (!isTRUE(got$ok)) {
        fail("datapack_download_failed", got$error %||% "datapack_prepare returned ok=false")
      }
      st <- tryCatch(microecoshiny:::datapack_probe("tax4fun2_reference", root),
                     error = function(e) NULL)
    }
    if (is.null(st) || !isTRUE(st$ready)) {
      fail("no_reference", "Tax4Fun2 reference database is still not ready after download")
    }
    ref <- st$dir
  }
  ref <- as.character(ref)[1]
  # Same rule as the GUI: the reference root must contain a subfolder named after database_mode
  if (!dir.exists(file.path(ref, mode))) {
    subs <- tryCatch(list.dirs(ref, recursive = FALSE, full.names = FALSE),
                     error = function(e) character())
    fail("bad_reference_data",
         sprintf("The reference database lacks the %s subfolder: %s", mode, ref),
         paste0("The reference root must contain a subfolder with the same name as database_mode; it currently contains: ",
                if (length(subs)) paste(subs, collapse = ", ") else "(empty)",
                ". If you selected the ", mode, " folder directly, select its parent folder instead."))
  }

  # Consistent with the GUI: user-specified > app-bundled > let microeco use PATH (pass NULL)
  blast <- req_get("blast_tool_path")
  if (is.null(blast) || !nzchar(as.character(blast)[1])) {
    bundle <- file.path(app_home(), "resources", "blast", "bin")
    if (!dir.exists(bundle)) bundle <- file.path(app_home(), "resources", "blast")
    blast <- if (dir.exists(bundle)) bundle else NULL
  }
  blast <- if (is.null(blast)) NULL else as.character(blast)[1]
  tmp <- req_get("temp_folder") %||% file.path(outdir, "tax4fun2_tmp")
  dir.create(tmp, recursive = TRUE, showWarnings = FALSE)

  # BLAST+ does not support non-ASCII paths on Windows; reuse the same ASCII mapping helper as the GUI
  mapped <- FALSE
  asc <- tryCatch(microecoshiny:::t4f2_ascii_paths(ref, tmp), error = function(e) NULL)
  if (!is.null(asc) && isTRUE(asc$ok)) {
    ref <- asc$ref_dir %||% ref
    tmp <- asc$temp_dir %||% tmp
    mapped <- isTRUE(asc$mapped_ref) || isTRUE(asc$mapped_temp)
  }

  tf <- tryCatch(microeco::trans_func$new(dataset = mt),
                 error = function(e) fail("func_object_failed", conditionMessage(e)))
  tryCatch(
    tf$cal_tax4fun2(
      blast_tool_path = blast,
      path_to_reference_data = ref,
      path_to_temp_folder = tmp,
      database_mode = mode,
      normalize_by_copy_number = bool_or(req_get("normalize_by_copy_number"), TRUE),
      min_identity_to_reference = min_identity,
      use_uproc = bool_or(req_get("use_uproc"), TRUE),
      num_threads = num_threads,
      normalize_pathways = bool_or(req_get("normalize_pathways"), FALSE)),
    error = function(e) {
      msg <- conditionMessage(e)
      hint <- if (grepl("rep_fasta is missing", msg)) {
        "Tax4Fun2 predicts from 16S sequences: import the rep seqs (QIIME2 seqs.qza or a fasta) so dataset has rep_fasta."
      } else if (grepl("blastn not found|makeblastdb|BLAST", msg, ignore.case = TRUE)) {
        paste0("BLAST+ could not start (blastn/makeblastdb missing or missing DLLs). ",
               "Point blast_tool_path at a working NCBI BLAST+ bin directory, ",
               "or use func / func_faprotax2 instead.")
      } else if (mapped) {
        "Path contained non-ASCII characters and was auto-mapped to an ASCII junction; if it still fails, move the reference/temp folders to a plain-English path."
      } else NULL
      fail("tax4fun2_failed", msg, hint)
    })

  # microeco's result fields are res_tax4fun2_pathway / res_tax4fun2_KO (there is no res_tax4fun2)
  path_tbl <- tryCatch(as.data.frame(tf$res_tax4fun2_pathway, check.names = FALSE),
                       error = function(e) NULL)
  ko_tbl <- tryCatch(as.data.frame(tf$res_tax4fun2_KO, check.names = FALSE),
                     error = function(e) NULL)
  if (is.null(path_tbl) && is.null(ko_tbl)) {
    fail("tax4fun2_empty",
         "Tax4Fun2 finished but produced no result table (expected res_tax4fun2_pathway / res_tax4fun2_KO).")
  }

  add_id <- function(df, id_name) {
    if (is.null(df)) return(NULL)
    d <- as.data.frame(df, check.names = FALSE)
    if (!id_name %in% colnames(d)) {
      d <- cbind(stats::setNames(data.frame(rownames(d), stringsAsFactors = FALSE), id_name), d)
    }
    d
  }
  path_out <- add_id(path_tbl, "Pathway")
  ko_out <- add_id(ko_tbl, "KO")

  written <- character()
  path_csv <- save_csv(path_out, file.path(outdir, sprintf("func_tax4fun2_%s_pathway.csv", mode)))
  if (!is.null(path_csv)) written <- c(written, path_csv)
  ko_csv <- save_csv(ko_out, file.path(outdir, sprintf("func_tax4fun2_%s_KO.csv", mode)))
  if (!is.null(ko_csv)) written <- c(written, ko_csv)

  # Optional: compute FRI right after the same run (the GUI's "Calculate FRI" button)
  fri <- bool_or(req_get("fri"), FALSE)
  afri_csv <- NULL
  rfri_csv <- NULL
  if (fri) {
    tryCatch(tf$cal_tax4fun2_FRI(),
             error = function(e) fail("tax4fun2_fri_failed", conditionMessage(e),
                                      "FRI depends on the Tax4Fun2 results and reference tree from the previous step; make sure the reference database is complete."))
    afri <- add_id(tryCatch(as.data.frame(tf$res_tax4fun2_aFRI, check.names = FALSE),
                            error = function(e) NULL), "ID")
    rfri <- add_id(tryCatch(as.data.frame(tf$res_tax4fun2_rFRI, check.names = FALSE),
                            error = function(e) NULL), "ID")
    if (is.null(afri) && is.null(rfri)) {
      fail("tax4fun2_fri_empty", "FRI finished but produced no aFRI/rFRI table")
    }
    afri_csv <- save_csv(afri, file.path(outdir, "func_tax4fun2_aFRI.csv"))
    rfri_csv <- save_csv(rfri, file.path(outdir, "func_tax4fun2_rFRI.csv"))
    written <- c(written, afri_csv, rfri_csv)
  }

  preview <- if (!is.null(path_out)) {
    head_df(path_out[, seq_len(min(8L, ncol(path_out))), drop = FALSE])
  } else head_df(ko_out[, seq_len(min(8L, ncol(ko_out))), drop = FALSE])

  emit(list(ok = TRUE, tool = "func_tax4fun2", dataset = x$path,
            files = written, file = path_csv %||% ko_csv,
            pathway_file = path_csv, ko_file = ko_csv,
            afri_file = afri_csv, rfri_file = rfri_csv,
            database_mode = mode, reference_data = ref, blast = blast,
            min_identity = min_identity, num_threads = num_threads,
            n_pathway = if (!is.null(path_out)) nrow(path_out) else NA_integer_,
            n_ko = if (!is.null(ko_out)) nrow(ko_out) else NA_integer_,
            fri = fri, ascii_mapped = mapped,
            preview = preview,
            code = sprintf('tf$cal_tax4fun2(path_to_reference_data = "%s", database_mode = "%s", min_identity_to_reference = %s, num_threads = %d)\n',
                           ref, mode, format(min_identity), num_threads)))
}

# ---- func_faprotax2 --------------------------------------------------------

# FAPROTAX2: the same implementation as the GUI (Julia FAPROTAX package + official reference database);
# reuse microecoshiny's internal export / argument assembly / invoke / read helpers instead of rewriting them.
do_func_faprotax2 <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()

  mode <- as.character(req_get("mode") %||% "taxonomy")[1]
  if (!mode %in% c("taxonomy", "sequence")) {
    fail("bad_param", sprintf("mode = %s is not a GUI choice", mode),
         "GUI: taxonomy (default, locate by taxonomic name) / sequence (ML placement of representative sequences)")
  }
  normalize <- as.character(req_get("normalize") %||% "none")[1]
  norm_allowed <- c("none", "binarize_before_collapsing", "columns_before_collapsing",
                    "rows_before_collapsing", "columns_before_collapsing_excluding_unassigned",
                    "columns_after_collapsing", "rows_after_collapsing",
                    "binarize_after_collapsing")
  if (!normalize %in% norm_allowed) {
    fail("bad_param", sprintf("normalize = %s is not a GUI choice", normalize),
         paste0("GUI: ", paste(norm_allowed, collapse = " / ")))
  }
  algorithm <- as.character(req_get("hsp_algorithm") %||% "config")[1]
  alg_allowed <- c("config", "Markov", "binomial", "empirical_probabilities",
                   "max_parsimony", "nearest_neighbor", "naive")
  if (!algorithm %in% alg_allowed) {
    fail("bad_param", sprintf("hsp_algorithm = %s is not a GUI choice", algorithm),
         paste0("GUI: ", paste(alg_allowed, collapse = " / ")))
  }
  urs <- as.character(req_get("unknown_ref_states") %||% "config")[1]
  if (!urs %in% c("config", "omit", "absent", "present")) {
    fail("bad_param", sprintf("unknown_ref_states = %s is not a GUI choice", urs),
         "GUI: config / omit / absent / present")
  }
  placement_failure <- as.character(req_get("placement_failure") %||% "omit_otus")[1]
  if (!placement_failure %in% c("omit_otus", "error")) {
    fail("bad_param", sprintf("placement_failure = %s is not a GUI choice", placement_failure),
         "GUI: omit_otus / error")
  }
  rate_model <- as.character(req_get("placement_rate_model") %||% "mean")[1]
  if (!rate_model %in% c("mean", "free")) {
    fail("bad_param", sprintf("placement_rate_model = %s is not a GUI choice", rate_model),
         "GUI: mean / free")
  }
  nthreads <- req_get("threads")
  if (!is.null(nthreads) && length(nthreads)) {
    nthreads <- suppressWarnings(as.integer(nthreads)[1])
    if (is.na(nthreads) || nthreads < 1L || nthreads > 16L) {
      fail("bad_param", "threads must be an integer in [1, 16]",
           "The GUI's FAPROTAX2 thread range is 1-16.")
    }
  } else {
    nthreads <- NULL
  }
  seed <- req_get("seed")
  if (!is.null(seed) && length(seed)) {
    seed <- suppressWarnings(as.integer(seed)[1])
    if (is.na(seed)) fail("bad_param", "seed must be an integer", "The GUI's seed is a positive integer.")
  } else {
    seed <- NULL
  }
  low_memory <- bool_or(req_get("low_memory"), FALSE)
  if (!identical(mode, "sequence") && low_memory) {
    fail("unsupported_option",
         "low_memory only applies to ML placement in sequence mode.",
         "Taxonomy mode does not need this parameter; either drop low_memory or change mode to sequence.")
  }

  # ---- Reference database: custom directory > cloud data package (the user decides whether to download) ----
  ref <- req_get("reference_data")
  if (is.null(ref) || !nzchar(as.character(ref)[1])) {
    root <- tryCatch(microecoshiny:::app_data_root(), error = function(e) NULL)
    st <- tryCatch(microecoshiny:::datapack_probe("faprotax2_reference", root),
                   error = function(e) NULL)
    if (is.null(st) || !isTRUE(st$ready)) {
      if (!bool_or(req_get("auto_download"), FALSE)) {
        decision_required(
          reason = "datapack_required",
          message = "The FAPROTAX2 reference database (faprotax2_reference, about 13 MB) is not ready; the skill does not download it automatically by default.",
          options = list(
            list(id = "download_now", label = "Download faprotax2_reference now and continue",
                 patch = list(auto_download = TRUE)),
            list(id = "provide_path", label = "I already have the reference database; I will add reference_data and resend",
                 patch = list()),
            list(id = "stop", label = "Stop for now", patch = list())
          ),
          gui_module = "mod_func",
          extra = list(datapack = "faprotax2_reference"))
      }
      got <- tryCatch(
        suppressMessages(microecoshiny:::datapack_prepare("faprotax2_reference",
                                                          root = root, log = FALSE)),
        error = function(e) fail("datapack_download_failed", conditionMessage(e)))
      if (!isTRUE(got$ok)) {
        fail("datapack_download_failed", got$error %||% "datapack_prepare returned ok=false")
      }
      st <- tryCatch(microecoshiny:::datapack_probe("faprotax2_reference", root),
                     error = function(e) NULL)
    }
    if (is.null(st) || !isTRUE(st$ready)) {
      fail("no_reference", "FAPROTAX2 reference database is still not ready after download")
    }
    ref <- st$dir
  }
  ref <- as.character(ref)[1]

  # ---- Compute components (Julia + the FAPROTAX package) ----
  be <- tryCatch(microecoshiny:::faprotax2_backend(), error = function(e) NULL)
  if (is.null(be) || !isTRUE(be$ok)) {
    decision_required(
      reason = "julia_unavailable",
      message = "The Julia component for FAPROTAX2 is unavailable; mec.py should inject resources/julia and julia_env.",
      options = list(
        list(id = "stop", label = "Stop for now; I will check the Julia / MecoToolkit installation", patch = list())
      ),
      gui_module = "mod_func",
      extra = list(backend_code = if (is.null(be)) NULL else be$code,
                   backend_reason = if (is.null(be)) NULL else be$reason))
  }

  # ---- Export inputs + assemble arguments ----
  work <- file.path(outdir, sprintf("faprotax2_%s", mode))
  inp <- tryCatch(
    microecoshiny:::faprotax2_export_inputs(mt, work, mode = mode),
    error = function(e) {
      msg <- conditionMessage(e)
      # The CJK alternatives below intentionally match the upstream package's Chinese error text;
      # they are functional patterns, not documentation, and must not be translated.
      hint <- if (identical(mode, "sequence") && grepl("代表序列|rep_fasta", msg)) {
        "sequence mode requires representative sequences: import with QIIME2 seqs.qza / a fasta, or switch to mode=taxonomy."
      } else if (grepl("分类学|分类表", msg)) {
        "taxonomy mode requires taxonomic information in tax_table; complete the taxonomy table, or import representative sequences and switch to sequence."
      } else NULL
      fail("faprotax2_input_failed", msg, hint)
    })

  out_fun <- file.path(work, "function_table.tsv")
  out_otu <- file.path(work, "otu_function_table.tsv")
  out_prob <- file.path(work, "probabilities.tsv")
  out_rep <- file.path(work, "report.txt")
  out_log <- file.path(work, "run.log")

  args <- microecoshiny:::faprotax2_build_args(
    ref_dir = ref,
    otu_path = inp$otu_path,
    tax_path = inp$tax_path,
    fasta_path = inp$fasta_path,
    header_sep = inp$header_sep,
    normalize = normalize,
    weigh_by_probability = bool_or(req_get("weigh_by_probability"), FALSE),
    unknown_ref_states = urs,
    hsp_algorithm = algorithm,
    hsp_binomial_min_known = num_or(req_get("hsp_binomial_min_known"), 1),
    hsp_binomial_max_ste = as.character(req_get("hsp_binomial_max_ste") %||% "Inf")[1],
    hsp_max_parsimony_edge_exponent = num_or(req_get("hsp_max_parsimony_edge_exponent"), 0),
    hsp_min_likelihood_for_presence = as.character(req_get("hsp_min_likelihood_for_presence") %||% "0.50000001")[1],
    hsp_max_likelihood_for_absence = as.character(req_get("hsp_max_likelihood_for_absence") %||% "0.49999999")[1],
    hsp_max_phylodistance = as.character(req_get("hsp_max_phylodistance") %||% "Inf")[1],
    only_otus = as_chr(req_get("only_otus")),
    omit_otus = as_chr(req_get("omit_otus")),
    only_samples = as_chr(req_get("only_samples")),
    omit_samples = as_chr(req_get("omit_samples")),
    only_functions = as_chr(req_get("only_functions")),
    taxon_delimiter = as.character(req_get("taxon_delimiter") %||% ";")[1],
    placement_failure = placement_failure,
    max_placement_length = {
      v <- req_get("max_placement_length")
      if (is.null(v) || !nzchar(as.character(v)[1])) NULL else num_or(v, NULL)
    },
    placement_rate_model = rate_model,
    placement_likelihood_block = {
      v <- req_get("placement_likelihood_block")
      if (is.null(v)) 0 else num_or(v, 0)
    },
    low_memory = low_memory,
    include_summary_comments = bool_or(req_get("include_summary_comments"), FALSE),
    nthreads = nthreads,
    seed = seed,
    out_function_table = out_fun,
    out_otu_function_table = out_otu,
    out_annotation_probabilities = out_prob,
    out_report = out_rep,
    out_log = out_log)

  iv <- microecoshiny:::faprotax2_invoke(args, work, nthreads = nthreads)
  if (!isTRUE(iv$ok)) {
    fail("faprotax2_failed",
         iv$error %||% "FAPROTAX2 computation failed",
         paste0("Check the run log: ", iv$log_path),
         list(julia_log = iv$log_path,
              julia_log_tail = utils::tail(iv$stdout, 40),
              n_taxa_in = inp$n_taxa_in,
              n_dropped_no_tax = inp$n_dropped_no_tax,
              n_missing_seq = inp$n_missing_seq))
  }

  outs <- microecoshiny:::faprotax2_read_outputs(work)
  report <- tryCatch(microecoshiny:::faprotax2_parse_report(out_rep),
                     error = function(e) NULL)

  add_id <- function(df, id_name) {
    if (is.null(df)) return(NULL)
    d <- as.data.frame(df, check.names = FALSE)
    if (!id_name %in% colnames(d)) {
      d <- cbind(stats::setNames(data.frame(rownames(d), stringsAsFactors = FALSE), id_name), d)
    }
    d
  }
  fun_tbl <- add_id(outs$function_sample, "Function")
  otu_tbl <- add_id(outs$otu_function, "OTU")
  prob_tbl <- add_id(outs$probabilities, "OTU")

  written <- character()
  fun_csv <- save_csv(fun_tbl, file.path(outdir, "faprotax2_function_table.csv"))
  if (!is.null(fun_csv)) written <- c(written, fun_csv)
  otu_csv <- save_csv(otu_tbl, file.path(outdir, "faprotax2_otu_function.csv"))
  if (!is.null(otu_csv)) written <- c(written, otu_csv)
  prob_csv <- save_csv(prob_tbl, file.path(outdir, "faprotax2_probabilities.csv"))
  if (!is.null(prob_csv)) written <- c(written, prob_csv)
  rep_json <- NULL
  if (!is.null(report)) {
    rep_json <- file.path(outdir, "faprotax2_report.json")
    tryCatch(jsonlite::write_json(report, rep_json, auto_unbox = TRUE, pretty = TRUE),
             error = function(e) NULL)
    if (file.exists(rep_json)) written <- c(written, rep_json)
  }
  if (!length(written)) {
    fail("faprotax2_empty", "FAPROTAX2 finished but produced no output table",
         paste0("Check the run log: ", iv$log_path),
         list(julia_log = iv$log_path))
  }

  n_fun <- if (!is.null(fun_tbl)) nrow(fun_tbl) else NA_integer_
  n_smp <- if (!is.null(fun_tbl)) max(0L, ncol(fun_tbl) - 1L) else NA_integer_
  emit(list(ok = TRUE, tool = "func_faprotax2", dataset = x$path,
            files = written,
            mode = mode, normalize = normalize, hsp_algorithm = algorithm,
            reference_data = ref, nthreads = iv$nthreads,
            n_functions = n_fun, n_samples = n_smp,
            n_taxa_in = inp$n_taxa_in,
            n_dropped_no_tax = inp$n_dropped_no_tax,
            n_missing_seq = inp$n_missing_seq,
            report = report,
            missing_outputs = outs$missing,
            julia_log = iv$log_path,
            preview = if (!is.null(fun_tbl)) {
              head_df(fun_tbl[, seq_len(min(8L, ncol(fun_tbl))), drop = FALSE])
            } else NULL,
            code = paste0(
              "inp <- microecoshiny:::faprotax2_export_inputs(mt, \"", work, "\", mode = \"", mode, "\")\n",
              "args <- microecoshiny:::faprotax2_build_args(ref_dir = \"", ref, "\", otu_path = inp$otu_path, ...)\n",
              "microecoshiny:::faprotax2_invoke(args, \"", work, "\")\n")))
}

# ---- phylo tree ------------------------------------------------------------

do_phylo <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  if (is.null(mt$phylo_tree)) {
    decision_required(
      reason = "no_tree",
      message = "phylo requires a phylogenetic tree but the dataset has no phylo_tree; the GUI will not draw a tree that does not exist.",
      options = list(
        list(id = "add_tree", label = "I will add the phylogenetic tree before running (include .nwk / QIIME2 tree at import)", patch = list())
      ),
      gui_module = "mod_phylo")
  }

  layout <- as.character(req_get("layout") %||% "fan")
  show_label <- bool_or(req_get("show_tip_label"), FALSE)
  out <- file.path(outdir, "phylo_tree.png")

  # Rendering a tree with 30,000 tips using ggtree easily runs out of memory; ape's base plotting is the most robust
  ok <- tryCatch({
    grDevices::png(out, width = 3000, height = 3000, res = 300)
    on.exit(grDevices::dev.off(), add = TRUE)
    ape::plot.phylo(mt$phylo_tree, type = if (identical(layout, "rect")) "phylogram" else "fan",
                    show.tip.label = show_label, cex = 0.15, lwd = 0.5, no.margin = TRUE)
    TRUE
  }, error = function(e) FALSE)
  if (!ok) fail("phylo_save_failed", "ape::plot.phylo failed on this tree")

  emit(list(ok = TRUE, tool = "phylo", dataset = x$path, files = out,
            n_tips = tryCatch(length(mt$phylo_tree$tip.label), error = function(e) NA),
            layout = layout,
            code = sprintf('ape::plot.phylo(mt$phylo_tree, type = "%s", show.tip.label = %s)\n',
                           if (identical(layout, "rect")) "phylogram" else "fan", show_label)))
}

# ---- niche -----------------------------------------------------------------

do_niche <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  env <- env_frame(mt, as_chr(req_get("env_cols")))
  taxa_level <- taxa_col(mt, req_get("taxa_level"), NULL)
  taxa_name <- as.character(req_get("taxa_name") %||% "")[1]
  method_b <- as.character(req_get("method_breadth") %||% "levins")
  # Valid values for overlap are pianka / OMI / hypervolume / TPD (no schoener)
  method_o <- as.character(req_get("method_overlap") %||% "pianka")

  # trans_niche's taxa_level / taxa_name must appear together: giving both subsets the data to
  # a single taxon before computing the niche; giving neither computes for all taxa. Giving only the level raises an error.
  niche_args <- list(dataset = mt, env_cols = colnames(env), add_data = env)
  if (nzchar(taxa_name)) {
    if (is.null(taxa_level) || identical(taxa_level, "OTU")) {
      fail("bad_taxa_level", "taxa_name requires taxa_level (e.g. Genus)")
    }
    niche_args$taxa_level <- taxa_level
    niche_args$taxa_name <- taxa_name
  }

  tn <- tryCatch(
    do.call(microeco::trans_niche$new, niche_args),
    error = function(e) fail("niche_object_failed", conditionMessage(e)))

  written <- character(); out <- list(ok = TRUE, tool = "niche", dataset = x$path,
                                      env_cols = colnames(env), warnings = NULL)
  # metrics accepts only breadth / overlap; unknown values must not silently become empty results
  want <- as_chr(req_get("metrics"))
  alias <- c(niche_breadth = "breadth", niche_overlap = "overlap",
             breadth = "breadth", overlap = "overlap")
  if (length(want)) {
    unknown <- unique(want[!tolower(want) %in% names(alias)])
    if (length(unknown)) {
      fail("bad_metric", sprintf("unknown niche metric: %s", paste(unknown, collapse = ", ")),
           "Available: breadth / overlap (aliases: niche_breadth / niche_overlap)")
    }
    want <- unname(alias[tolower(want)])
  }
  if ("breadth" %in% want || is.null(req_get("metrics"))) {
    r <- tryCatch({ tn$cal_niche_breadth(method = method_b)
                    as.data.frame(tn$res_niche_breadth) },
                  error = function(e) { out$warnings <<- warn_push(out$warnings, conditionMessage(e)); NULL })
    if (!is.null(r)) {
      written <- c(written, save_csv(r, file.path(outdir, "niche_breadth.csv")))
      out$breadth <- head_df(r)
    }
  }
  want_overlap <- "overlap" %in% want || is.null(req_get("metrics"))
  n_taxa <- tryCatch(nrow(mt$otu_table), error = function(e) NA_integer_)
  if (want_overlap && !is.na(n_taxa) && n_taxa > 5000L) {
    # Overlap is a taxa x taxa matrix; 33k ASVs need ~8 GB, so skip it and give actionable advice
    out$warnings <- warn_push(out$warnings,
      sprintf("niche_overlap_skipped: %d taxa would need a %d x %d matrix (~%.1f GB); run preprocess(filter_thres) first, or set taxa_name to restrict to one taxon",
              n_taxa, n_taxa, n_taxa, n_taxa^2 * 8 / 1024^3))
    want_overlap <- FALSE
  }
  if (want_overlap) {
    r <- tryCatch({ tn$cal_niche_overlap(method = method_o)
                    as.data.frame(tn$res_niche_overlap) },
                  error = function(e) { out$warnings <<- warn_push(out$warnings, conditionMessage(e)); NULL })
    if (!is.null(r)) {
      written <- c(written, save_csv(r, file.path(outdir, "niche_overlap.csv")))
      out$overlap_dim <- dim(r)
    }
  }
  out$files <- written
  if (!length(written)) { out$ok <- FALSE; out$error <- "niche_empty"; out$message <- "no niche metric succeeded" }
  emit(out)
}

# ---- ML --------------------------------------------------------------------

do_ml <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  taxa_level <- taxa_col(mt, req_get("taxa_level"), "Genus")
  group <- group_pick(mt, req_get("group"))
  prop <- num_or(req_get("prop_train"), 0.7)
  method <- as.character(req_get("method") %||% "rf")
  seed <- int_or(req_get("seed"), 123L)
  set.seed(seed)

  tc <- tryCatch(
    microeco::trans_classifier$new(dataset = mt, x.predictors = taxa_level, y.response = group),
    error = function(e) fail("ml_object_failed", conditionMessage(e)))
  tryCatch(tc$cal_split(prop.train = prop),
           error = function(e) fail("ml_split_failed", conditionMessage(e)))
  tryCatch(tc$cal_preProcess(method = c("center", "scale")),
           error = function(e) fail("ml_preprocess_failed", conditionMessage(e)))

  # Cross-validation parameters: consistent with the GUI mod_ml.r ml_tc_* defaults.
  tc_method <- as.character(req_get("tc_method") %||% "repeatedcv")[1]
  tc_number <- int_or(req_get("tc_number"), 5L)
  tc_repeats <- int_or(req_get("tc_repeats"), 3L)
  tc_classProbs <- bool_or(req_get("tc_classProbs"), TRUE)
  tc_savePredictions <- bool_or(req_get("tc_savePredictions"), TRUE)
  tc_args <- list(method = tc_method, number = tc_number,
                  classProbs = tc_classProbs, savePredictions = tc_savePredictions)
  if (identical(tc_method, "repeatedcv")) tc_args$repeats <- tc_repeats
  tryCatch(do.call(tc$set_trainControl, tc_args),
           error = function(e) fail("ml_traincontrol_failed", conditionMessage(e)))

  max_runs <- int_or(req_get("max_runs"), 300L)
  if (max_runs < 11L) {
    fail("bad_max_runs", sprintf("max_runs = %d is too small", max_runs),
         "Boruta requires maxRuns > 10; use 50-300.")
  }
  warnings <- character()
  degraded <- FALSE
  fs <- tryCatch({
    tc$cal_feature_sel(boruta.maxRuns = max_runs,
                       boruta.pValue = num_or(req_get("p_value"), 0.01),
                       boruta.repetitions = int_or(req_get("repetitions"), 4L),
                       seed = seed)
    list(ok = TRUE, msg = NULL)
  }, error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
  if (!fs$ok) {
    if (!bool_or(req_get("allow_fallback"), FALSE)) {
      decision_required(
        reason = "feature_selection_failed",
        message = paste0("Boruta feature selection failed: ", fs$msg,
                         ". The GUI does not silently switch to all features, please decide the next step."),
        options = list(
          list(id = "use_all_features", label = "Accept downgrade: train on all features and mark the result degraded",
               patch = list(allow_fallback = TRUE)),
          list(id = "retry_more_runs", label = "Retry with a higher max_runs (e.g. 500)",
               patch = list(max_runs = 500L)),
          list(id = "stop", label = "I will stop and check the data / grouping", patch = list())
        ),
        gui_module = "mod_ml",
        extra = list(original_error = fs$msg))
    }
    degraded <- TRUE
    warnings <- c(warnings, paste0("feature_sel_skipped: ", fs$msg))
  }

  tune_length <- int_or(req_get("tuneLength"), 3L)
  train_args <- list(method = method, tuneLength = tune_length)
  if (identical(method, "rf")) {
    train_args$max.mtry <- int_or(req_get("max_mtry"), 2L)
    train_args$ntree <- int_or(req_get("ntree"), 500L)
  }
  set.seed(int_or(req_get("train_seed"), seed))
  tryCatch(do.call(tc$cal_train, train_args),
           error = function(e) fail("ml_train_failed", conditionMessage(e)))
  imp <- tryCatch({ tc$cal_feature_imp(); as.data.frame(tc$res_feature_imp) }, error = function(e) NULL)

  written <- character()
  if (!is.null(imp)) written <- c(written, save_csv(imp, file.path(outdir, "ml_feature_importance.csv")))

  pred <- tryCatch({ tc$cal_predict(); as.data.frame(tc$res_predict) }, error = function(e) NULL)
  if (!is.null(pred)) written <- c(written, save_csv(pred, file.path(outdir, "ml_predict.csv")))

  roc <- tryCatch({ tc$cal_ROC(); as.data.frame(tc$res_ROC) }, error = function(e) NULL)
  if (!is.null(roc)) written <- c(written, save_csv(roc, file.path(outdir, "ml_ROC.csv")))

  for (kind in c("confusionMatrix", "ROC", "feature_imp")) {
    p <- tryCatch({
      if (kind == "confusionMatrix") tc$plot_confusionMatrix()
      else if (kind == "ROC") tc$plot_ROC()
      else tc$plot_feature_imp()
    }, error = function(e) NULL)
    if (!is.null(p) && requireNamespace("ggplot2", quietly = TRUE)) {
      out <- file.path(outdir, paste0("ml_", kind, ".png"))
      tryCatch({ ggplot2::ggsave(out, p, width = 7, height = 5, dpi = 300); written <- c(written, out) },
               error = function(e) NULL)
    }
  }
  if (!length(written)) fail("ml_empty", "ML produced no output")

  emit(list(ok = TRUE, tool = "ml", dataset = x$path, files = written,
            group = group, predictors = taxa_level, method = method, prop_train = prop,
            tc_method = tc_method, tc_number = tc_number, tc_repeats = tc_repeats,
            tuneLength = tune_length,
            feature_imp = if (!is.null(imp)) head_df(imp) else NULL,
            feature_selection = fs$ok,
            degraded = degraded,
            degraded_from = if (degraded) "Boruta" else NULL,
            warnings = if (length(warnings)) warnings else NULL,
            code = sprintf('tc <- microeco::trans_classifier$new(dataset = mt, x.predictors = "%s", y.response = "%s")\ntc$cal_split(prop.train = %s)\ntc$cal_train(method = "%s", tuneLength = %d)\n',
                           taxa_level, group, prop, method, tune_length)))
}

# ---- FEAST -----------------------------------------------------------------
# ---- Source tracking (feast) ------------------------------------------------
#
# 2026-12-06: the GUI's source-tracking module no longer depends on the FEAST R package and uses
# the built-in SourceTrack engine instead (Julia; cell-for-cell agreement with R FEAST 0.1.0
# within 1e-12, tens of times faster). The skill reuses microecoshiny's backend bridge functions
# so it runs the same implementation and produces the same numbers as the GUI.
#
# Correspondence with the GUI (mod_feast.r):
#   source_sink_col        -> feast_sourcesink_col
#   env_col                -> feast_env_col
#   id_col                 -> feast_id_col (omitted = automatic numbering, allowed only with flag=0)
#   different_sources_flag -> feast_different_sources (GUI default 1)
#   coverage               -> feast_coverage (0/empty = automatic, minimum depth of the first sink group)
#   em_iterations          -> feast_em_iterations (default 1000)
do_feast <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()

  st_run <- meco_fn("st_julia_run")
  st_meta <- meco_fn("st_metadata_from_samples")
  st_backend <- meco_fn("st_julia_backend")
  st_msg <- meco_fn("st_metadata_message")
  if (is.null(st_run) || is.null(st_meta) || is.null(st_backend)) {
    fail("runtime_incompatible",
         "the installed microecoshiny has no source-tracking engine (added 2026-12-06)",
         "Reinstall / update MecoToolkit so that R/fct_sourcetrack_julia.r ships with it.")
  }
  be <- tryCatch(st_backend(), error = function(e) NULL)
  if (!isTRUE(be$ok)) {
    fail("no_sourcetrack",
         paste0("source-tracking engine is unavailable: ", be$reason %||% "unknown"),
         "The app ships this engine; reinstall MecoToolkit. There is no R fallback (the GUI has none either).")
  }

  st <- mt$sample_table
  env_col <- as.character(req_get("env_col") %||% group_pick(mt, req_get("group")))
  ss_col <- as.character(req_get("source_sink_col") %||% "")
  id_col <- as.character(req_get("id_col") %||% "")
  flag <- int_or(req_get("different_sources_flag"), 1L)
  if (!flag %in% c(0L, 1L)) {
    fail("bad_param", sprintf("different_sources_flag must be 0 or 1, got %s", flag))
  }
  if (!nzchar(ss_col) || !ss_col %in% colnames(st)) {
    fail("no_source_sink", "req.source_sink_col must name a column containing Source/Sink labels")
  }
  if (!env_col %in% colnames(st)) fail("bad_group", sprintf("column '%s' not found", env_col))
  if (nzchar(id_col) && !id_col %in% colnames(st)) {
    fail("bad_id", sprintf("id_col '%s' is not a column of sample_table", id_col))
  }

  # Aggregate by taxonomic rank before running (the GUI does not aggregate; the skill defaults
  # to Genus to avoid 30,000-row inputs)
  level <- taxa_col(mt, req_get("taxa_level"), "Genus")
  work <- microeco::clone(mt)
  if (!is.null(level) && !identical(level, "OTU")) {
    work <- tryCatch(work$merge_taxa(taxa = level), error = function(e) work)
  }
  # The engine expects samples x taxa (the old R FEAST interface used the same layout; older
  # versions of this skill passed it transposed)
  counts <- t(as.matrix(work$otu_table))
  if (anyNA(counts)) fail("bad_param", "the abundance table contains NA")
  if (any(counts != trunc(counts))) {
    fail("bad_param", "the abundance table contains non-integer values; source tracking needs integer counts")
  }
  storage.mode(counts) <- "integer"
  if (is.null(rownames(counts)) || is.null(colnames(counts))) {
    fail("baseline_mismatch", "otu_table has no sample/taxa row or column names")
  }

  common <- intersect(rownames(st), rownames(counts))
  if (length(common) != nrow(counts)) {
    fail("feast_id_mismatch",
         sprintf("otu columns (%d) and metadata rows (%d) share only %d ids",
                 nrow(counts), nrow(st), length(common)),
         "Check that sample names in otu_table and sample_table are identical.")
  }
  st <- st[common, , drop = FALSE]
  counts <- counts[common, , drop = FALSE]

  meta_res <- st_meta(st, env_col, ss_col,
                      if (nzchar(id_col)) id_col else NULL,
                      different_sources_flag = flag)
  if (!isTRUE(meta_res$ok)) {
    code <- meta_res$code
    msg <- if (is.null(st_msg)) code else st_msg(code, function(zh, en) en)
    if (identical(code, "id_required")) {
      decision_required(
        reason = "id_required",
        message = paste0(msg,
                         " With different_sources_flag=1 the GUI likewise requires an ID column and never numbers sinks automatically."),
        options = list(
          list(id = "use_same_sources",
               label = "Switch to same-sources (flag=0; sinks are numbered 1..N automatically)",
               patch = list(different_sources_flag = 0L)),
          list(id = "add_id_column",
               label = "I will add an id column to the sample table and rerun (flag=1)",
               patch = list())),
        gui_module = "mod_feast")
    }
    if (code %in% c("no_env", "no_sourcesink")) fail("bad_group", msg)
    if (code %in% c("ss_missing", "no_sink", "no_source")) {
      fail("bad_source_sink", msg,
           "Source tracking needs a sample-table column whose values include 'Source' and 'Sink'; pass source_sink_col naming that column.")
    }
    fail("bad_id", msg,
         "id must be numeric, one unique value per sink, and (when flag=1) shared with its sources.")
  }
  meta <- meta_res$metadata

  coverage <- int_or(req_get("coverage"), 0L)
  if (is.na(coverage) || coverage <= 0) coverage <- NULL
  em_iterations <- int_or(req_get("em_iterations"), 1000L)

  d <- file.path(tempdir(), sprintf("feast_run_%s", format(Sys.time(), "%Y%m%d%H%M%S")))
  on.exit(unlink(d, recursive = TRUE, force = TRUE), add = TRUE)

  res <- tryCatch(
    st_run(counts = counts,
           sample_ids = rownames(counts),
           taxa_ids = colnames(counts),
           metadata = meta,
           coverage = coverage,
           different_sources_flag = flag,
           em_iterations = em_iterations,
           dir = d),
    error = function(e) fail("feast_failed", conditionMessage(e),
                             "Retry once; if it persists check the app log. No R fallback is attempted."))
  props <- res$proportions
  if (is.null(props) || !is.data.frame(props) || !nrow(props)) {
    fail("feast_empty", "the source-tracking engine returned no result")
  }
  csv <- save_csv(as.data.frame(props), file.path(outdir, "feast_result.csv"), rn = TRUE)

  emit(list(ok = TRUE, tool = "feast", dataset = x$path, file = csv,
            env_col = env_col, source_sink_col = ss_col,
            id_col = if (nzchar(id_col)) id_col else NULL,
            different_sources_flag = flag,
            coverage = if (is.null(coverage)) "auto" else coverage,
            em_iterations = em_iterations,
            n_sink = sum(meta_res$sink_mask), n_source = sum(!meta_res$sink_mask),
            seed = res$seed %||% NULL,
            backend = "julia",
            n = nrow(props), preview = head_df(props),
            code = sprintf("# source tracking (built-in engine, no FEAST R package)\n# samples=%d taxa=%d different_sources_flag=%d coverage=%s em_iterations=%d\n",
                           nrow(counts), ncol(counts), flag,
                           if (is.null(coverage)) "auto" else as.character(coverage),
                           em_iterations)))
}
