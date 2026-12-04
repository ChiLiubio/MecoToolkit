# analysis_multi.R -- metagenome / multiomics / genome
# Depends on lib.R
#
# Alignment with the GUI (R/app_config.r):
#   in module_omics, mod_genome_retrieve/annot/compare -> "genome"
#   mod_multiomics_integration spans multiple omics; module_omics is deliberately not registered, grouped under "Multiomics"
#   HUMAnN import belongs to the microbiome import branch (the humann tab of mod_import)

# ---- metagenome_import (HUMAnN functional profile) ------------------------------------

do_metagenome_import <- function() {
  outdir <- pick_outdir()
  files <- as_chr(req_get("files"))
  if (!length(files)) fail("no_files", "req.files is empty")
  miss <- files[!file.exists(files)]
  if (length(miss)) fail("file_not_found", paste(miss, collapse = "; "))
  if (!requireNamespace("file2meco", quietly = TRUE)) fail("no_file2meco", "file2meco is not installed")
  # humann2meco() uses data("MetaCyc_pathway_map") internally to fetch bundled data,
  # with namespace-only loading, data() cannot find the object (object not found), so it must be attached
  suppressPackageStartupMessages(library(file2meco))

  # humann2meco(db=) uses match.arg(c("MetaCyc","KEGG","gene")): note that only gene is lowercase,
  # applying tolower() uniformly is rejected (historical defect: MetaCyc/KEGG always fail)
  db_in <- as.character(req_get("db") %||% "MetaCyc")[1]
  db <- switch(tolower(db_in),
               metacyc = "MetaCyc",
               kegg = "KEGG",
               gene = "gene",
               fail("bad_db", sprintf("unknown HUMAnN database: %s", db_in),
                    "Use MetaCyc / KEGG / Gene"))
  # Non-ASCII paths are staged to an ASCII directory first, consistent with import
  stage <- file.path(tempdir(), "mec_mg_stage")
  dir.create(stage, recursive = TRUE, showWarnings = FALSE)
  staged <- character(length(files))
  for (i in seq_along(files)) {
    dest <- file.path(stage, basename(files[i]))
    if (!file.copy(files[i], dest, overwrite = TRUE)) {
      fail("stage_failed", sprintf("cannot copy %s", files[i]))
    }
    staged[i] <- dest
  }
  files <- staged
  feature <- files[1]
  sample_tbl <- if (length(files) > 1L) files[2] else NULL
  match_tbl <- if (length(files) > 2L) files[3] else NULL

  mt <- tryCatch(
    file2meco::humann2meco(feature_table = feature, db = db,
                           sample_table = sample_tbl, match_table = match_tbl),
    error = function(e) fail("humann_failed", conditionMessage(e)))
  if (!inherits(mt, "microtable")) fail("humann_failed", "humann2meco returned no microtable")

  s <- mt_summary(mt)
  ds <- file.path(outdir, "metagenome_dataset.rds")
  persist(mt, ds)
  emit(list(ok = TRUE, tool = "metagenome_import", dataset = ds, outdir = outdir,
            db = db, summary = s,
            code = sprintf('mt <- file2meco::humann2meco(feature_table = "%s", db = "%s")\n', feature, db)))
}

# ---- multiomics_integrate （DIABLO / sPLS）----------------------------------

do_multiomics_integrate <- function() {
  mb <- load_microb()
  me <- load_metab()
  outdir <- pick_outdir()
  if (!requireNamespace("microeco", quietly = TRUE)) fail("no_microeco", "microeco is not installed")
  if (!requireNamespace("mixOmics", quietly = TRUE)) {
    fail("no_mixomics", "mixOmics is required for DIABLO",
         "Install mixOmics, or run datapack / r_packages_online through the GUI once.")
  }

  group <- group_pick(mb$mt, req_get("group"))
  # Sample alignment: take the intersection of the two domains, then tidy each
  common <- intersect(rownames(mb$mt$sample_table), rownames(me$mt$sample_table))
  if (length(common) < 6L) {
    fail("no_shared_samples",
         sprintf("microbiome (%d) and metabolome (%d) share only %d samples",
                 nrow(mb$mt$sample_table), nrow(me$mt$sample_table), length(common)),
         "Check sample IDs; DIABLO needs the same samples across blocks.")
  }
  mb_sub <- microeco::clone(mb$mt)
  mb_sub$sample_table <- mb_sub$sample_table[common, , drop = FALSE]
  mb_sub$tidy_dataset()
  me_sub <- microeco::clone(me$mt)
  me_sub$sample_table <- me_sub$sample_table[common, , drop = FALSE]
  me_sub$tidy_dataset()

  tmo <- tryCatch(
    microeco::trans_multiomics$new(microtables = list(microbiome = mb_sub, metabolome = me_sub),
                                   group_col = group),
    error = function(e) fail("multiomics_object_failed", conditionMessage(e)))

  tryCatch(tmo$preprocess_data(method = as.character(req_get("preprocess") %||% "clr"),
                               pseudocount = num_or(req_get("pseudocount"), 1),
                               filter_freq = num_or(req_get("filter_freq"), 0.1)),
           error = function(e) fail("preprocess_failed", conditionMessage(e)))
  tryCatch(tmo$set_design(weight = num_or(req_get("weight"), 0.1)),
           error = function(e) NULL)

  ncomp <- int_or(req_get("ncomp"), 2L)
  keepX <- as_chr(req_get("keepX"))
  keepX <- if (length(keepX)) { v <- suppressWarnings(as.integer(keepX)); v[!is.na(v)] } else NULL
  run_args <- list(ncomp = ncomp, scale = TRUE)
  if (!is.null(keepX) && length(keepX)) run_args$keepX <- keepX

  tryCatch(do.call(tmo$run_diablo, run_args),
           error = function(e) fail("diablo_failed", conditionMessage(e)))

  written <- character()
  feat <- tryCatch(as.data.frame(tmo$get_features()), error = function(e) NULL)
  if (!is.null(feat)) written <- c(written, save_csv(feat, file.path(outdir, "multiomics_features.csv")))

  for (kind in c("samples", "loadings", "circos", "heatmap")) {
    p <- tryCatch({
      if (kind == "samples") tmo$plot_samples()
      else if (kind == "loadings") tmo$plot_loadings()
      else if (kind == "circos") tmo$plot_circos()
      else tmo$plot_heatmap()
    }, error = function(e) NULL)
    if (!is.null(p) && requireNamespace("ggplot2", quietly = TRUE)) {
      out <- file.path(outdir, paste0("multiomics_", kind, ".png"))
      tryCatch({ ggplot2::ggsave(out, p, width = 8, height = 6, dpi = 300); written <- c(written, out) },
               error = function(e) NULL)
    }
  }
  if (!length(written)) fail("multiomics_empty", "DIABLO produced no output")

  emit(list(ok = TRUE, tool = "multiomics_integrate", files = written,
            dataset = mb$path, metab_dataset = me$path, group = group,
            n_shared_samples = length(common), ncomp = ncomp,
            preview = if (!is.null(feat)) head_df(feat) else NULL,
            code = sprintf('tmo <- microeco::trans_multiomics$new(microtables = list(microbiome = mb, metabolome = me), group_col = "%s")\ntmo$preprocess_data(method = "clr")\ntmo$set_design(weight = 0.1)\ntmo$run_diablo(ncomp = %d)\ntmo$get_features()\n',
                           group, ncomp)))
}

# ---- multiomics_plspm ------------------------------------------------------

do_multiomics_plspm <- function() {
  outdir <- pick_outdir()
  blocks <- req_get("blocks")
  if (is.null(blocks) || !length(blocks)) {
    fail("no_blocks", "req.blocks is required",
         'Example: {"Soil":["pH","SOM"],"Plant":["TN","PN"],"Microbe":["Shannon"]}')
  }
  blocks <- lapply(blocks, as_chr)
  path <- req_get("path")
  if (is.null(path) || !length(path)) {
    fail("no_path", "req.path is required",
         'Example: [["Soil","Plant"],["Plant","Microbe"]] (from -> to)')
  }

  # Data: the microbiome sample table + metabolome (if provided) merged into one wide table.
  # Note that fail() calls quit() internally, which tryCatch cannot intercept; check file existence first;
  # Metabolome-only users have no dataset.rds, so the microbiome cannot be required.
  mb_path <- req_get("dataset") %||% file.path(outdir, "dataset.rds")
  me_path <- req_get("metab_dataset") %||% file.path(outdir, "metab_dataset.rds")
  mb <- if (file.exists(mb_path)) load_microb() else NULL
  me <- if (file.exists(me_path)) load_metab() else NULL
  if (is.null(mb) && is.null(me)) {
    fail("no_dataset", "neither microbiome nor metabolome dataset found",
         "Pass req.dataset and/or req.metab_dataset, or run import first.")
  }
  st <- as.data.frame((mb %||% me)$mt$sample_table)
  if (!is.null(mb) && !is.null(me)) {
    otu <- as.matrix(me$mt$otu_table)
    common <- intersect(rownames(st), colnames(otu))
    if (length(common) >= 3L) {
      add <- as.data.frame(t(otu[, common, drop = FALSE]))
      st <- cbind(st[common, , drop = FALSE], add)
    }
  }

  used <- unique(unlist(blocks, use.names = FALSE))
  missing <- setdiff(used, colnames(st))
  if (length(missing)) {
    fail("missing_indicators", paste(missing, collapse = ", "),
         "Every indicator in blocks must be a numeric column of the sample table (or a top metabolite).")
  }
  data <- st[, used, drop = FALSE]
  num_ok <- vapply(data, is.numeric, logical(1))
  if (!all(num_ok)) {
    fail("non_numeric_indicators", paste(names(data)[!num_ok], collapse = ", "),
         "PLS-PM needs numeric indicators; encode factors before use.")
  }

  n <- length(blocks)
  inner <- matrix(0, n, n, dimnames = list(names(blocks), names(blocks)))
  for (p in path) {
    p <- as_chr(p)
    if (length(p) != 2L || !all(p %in% names(blocks))) {
      fail("bad_path", paste(p, collapse = " -> "),
           "Each path must be [from, to] using block names.")
    }
    inner[p[2], p[1]] <- 1
  }
  if (!requireNamespace("plspm", quietly = TRUE)) fail("no_plspm", "plspm is not installed")

  modes <- as_chr(req_get("modes"))
  if (length(modes) != n) modes <- rep("A", n)

  pls <- tryCatch(
    plspm::plspm(Data = data, path_matrix = inner, blocks = blocks, modes = modes,
                 boot.val = bool_or(req_get("boot"), TRUE), br = int_or(req_get("boot_runs"), 200L)),
    error = function(e) fail("plspm_failed", conditionMessage(e)))

  written <- character()
  if (!is.null(pls$path_coefs)) {
    pc <- as.data.frame(pls$path_coefs); pc$to <- rownames(pc); rownames(pc) <- NULL
    written <- c(written, save_csv(pc, file.path(outdir, "plspm_path_coefs.csv")))
  }
  if (!is.null(pls$inner_summary)) {
    d <- as.data.frame(pls$inner_summary); d$block <- rownames(d); rownames(d) <- NULL
    written <- c(written, save_csv(d, file.path(outdir, "plspm_inner_summary.csv")))
  }
  if (!is.null(pls$outer_model)) {
    written <- c(written, save_csv(as.data.frame(pls$outer_model), file.path(outdir, "plspm_outer_model.csv")))
  }
  if (!length(written)) fail("plspm_empty", "plspm produced no output tables")

  emit(list(ok = TRUE, tool = "multiomics_plspm", files = written,
            blocks = names(blocks), n_indicators = length(used),
            path = path,
            code = sprintf('pls <- plspm::plspm(Data = data, path_matrix = inner, blocks = blocks, modes = c(%s))\n',
                           paste(sprintf('"%s"', modes), collapse = ", "))))
}

# ---- genome_download -------------------------------------------------------

do_genome_download <- function() {
  outdir <- pick_outdir()
  taxon <- as.character(req_get("taxon") %||% "")[1]
  if (!nzchar(taxon)) fail("no_taxon", "req.taxon is required, e.g. \"Escherichia coli\"")
  root <- req_get("out_dir") %||% file.path(outdir, "genomes")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)

  # genome_cache_dir(rv) only reads rv$workdir; without arguments it raises missing rv, so a minimal list is given here
  cache <- tryCatch(microecoshiny:::genome_cache_dir(list(workdir = outdir)),
                    error = function(e) NULL)
  cand <- tryCatch(
    microecoshiny:::ncbi_taxon_to_assemblies(
      taxon_name = taxon,
      refseq_only = bool_or(req_get("refseq_only"), TRUE),
      annotated_only = bool_or(req_get("annotated_only"), TRUE),
      limit = int_or(req_get("limit"), 5L),
      cache_dir = cache),
    error = function(e) fail("ncbi_query_failed", conditionMessage(e)))

  # ncbi_taxon_to_assemblies returns list(ok=, df=); unpack before checking emptiness
  if (is.list(cand) && !is.data.frame(cand) && !is.null(cand$df)) {
    if (isFALSE(cand$ok)) {
      fail("ncbi_query_failed", "NCBI assembly query returned ok = FALSE",
           "Check the taxon name or network access.")
    }
    cand <- cand$df
  }
  cand <- tryCatch(as.data.frame(cand, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(cand) || !nrow(cand) || !ncol(cand)) {
    fail("no_assembly", sprintf("no assembly returned for %s", taxon),
         "NCBI may be unreachable, or the filters are too strict. Try refseq_only=false.")
  }
  acc_hit <- intersect(c("accession", "Assembly_Accession", "assembly_accession", "Accession"),
                       colnames(cand))
  if (!length(acc_hit)) {
    fail("no_accession_col",
         sprintf("NCBI response has no accession column (got: %s)", paste(colnames(cand), collapse = ", ")))
  }
  acc_col <- acc_hit[1]

  accs <- utils::head(as.character(cand[[acc_col]]), int_or(req_get("limit"), 5L))
  # The GUI uses two steps: first list candidates/metadata, then download after user review; the skill also only lists candidates by default.
  if (!bool_or(req_get("download"), FALSE)) {
    emit(list(ok = TRUE, tool = "genome_download", out_dir = root,
              taxon = taxon, candidates = cand[, intersect(c(acc_col, "organism_name", "assembly_level"), colnames(cand)), drop = FALSE],
              downloaded = FALSE,
              hint = "Review the candidates, then resend with download=true to fetch the selected files."))
    return(invisible(NULL))
  }

  written <- character()
  failed <- character()
  for (a in accs) {
    r <- tryCatch(
      microecoshiny:::ncbi_download_genome(
        accession = a, include = as_chr(req_get("include")) %||% c("genome"),
        out_dir = root, timeout = int_or(req_get("timeout"), 600L)),
      error = function(e) { failed <<- c(failed, sprintf("%s: %s", a, conditionMessage(e))); NULL })
    if (!is.null(r)) written <- c(written, as.character(unlist(r)))
  }

  emit(list(ok = length(written) > 0L, tool = "genome_download", out_dir = root,
            taxon = taxon, n_requested = length(accs), files = written,
            failed = if (length(failed)) failed else NULL,
            error = if (!length(written)) "download_failed" else NULL,
            hint = "Use genome_annot on out_dir next."))
}

# ---- genome_annot ----------------------------------------------------------

do_genome_annot <- function() {
  outdir <- pick_outdir()
  dir_in <- req_get("genomes_dir")
  if (is.null(dir_in) || !nzchar(as.character(dir_in)[1])) {
    dir_in <- file.path(outdir, "genomes")
  }
  dir_in <- normalizePath(as.character(dir_in)[1], winslash = "/", mustWork = FALSE)
  if (!dir.exists(dir_in)) {
    fail("no_genomes_dir", sprintf("genome directory not found: %s", dir_in),
         "Run genome_download first, or pass genomes_dir.")
  }

  feats <- tryCatch(microecoshiny:::parse_gbff_dir(dir_in),
                    error = function(e) fail("gbff_parse_failed", conditionMessage(e)))
  if (is.null(feats) || !nrow(as.data.frame(feats))) {
    fail("no_gbff", "no parseable GBFF found in the directory",
         "genome_download must include the genome (GBFF) file.")
  }
  feats <- as.data.frame(feats)
  written <- c(save_csv(feats, file.path(outdir, "genome_features.csv")))

  ko <- tryCatch({
    # genome_cache_dir(rv) only reads rv$workdir; without arguments it raises missing rv, so a minimal list is given here
  cache <- tryCatch(microecoshiny:::genome_cache_dir(list(workdir = outdir)),
                    error = function(e) NULL)
    microecoshiny:::genome_ko_counts_from_genes(feats, ec_ko_df = NULL,
                                                organism_codes = NULL, cache_dir = cache)
  }, error = function(e) NULL)
  if (!is.null(ko)) {
    d <- as.data.frame(ko)
    if (nrow(d)) written <- c(written, save_csv(d, file.path(outdir, "genome_ko_counts.csv")))
  }

  emit(list(ok = TRUE, tool = "genome_annot", files = written,
            genomes_dir = dir_in, n_features = nrow(feats),
            columns = colnames(feats),
            preview = head_df(feats[, 1:min(6, ncol(feats)), drop = FALSE]),
            code = sprintf('feats <- parse_gbff_dir("%s")\n', dir_in)))
}

# ---- blast (corresponding to mod_blast) -------------------------------------------------

do_blast <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  if (!requireNamespace("Biostrings", quietly = TRUE)) {
    fail("no_biostrings", "Biostrings is required to read FASTA")
  }

  # query: use the explicitly given fasta, otherwise use the dataset's representative sequences
  qpath <- req_get("query_fasta")
  if (!is.null(qpath) && nzchar(as.character(qpath)[1]) && file.exists(as.character(qpath)[1])) {
    query <- as.character(Biostrings::readDNAStringSet(as.character(qpath)[1]))
    q_source <- as.character(qpath)[1]
  } else {
    if (is.null(mt$rep_fasta)) {
      fail("no_query", "dataset has no rep_fasta; pass query_fasta",
           "Import the QIIME2 sequences artifact, or provide req.query_fasta.")
    }
    query <- tryCatch(microecoshiny:::blast_rep_fasta_seqs(mt$rep_fasta),
                      error = function(e) as.character(mt$rep_fasta))
    q_source <- "dataset$rep_fasta"
  }

  rpath <- req_get("ref_fasta")
  if (is.null(rpath) || !nzchar(as.character(rpath)[1]) || !file.exists(as.character(rpath)[1])) {
    fail("no_ref", "req.ref_fasta is required and must exist")
  }
  ref <- as.character(Biostrings::readDNAStringSet(as.character(rpath)[1]))

  # BLAST+ location: user-specified > app bundle > PATH (same as the GUI)
  # Compatible with func_tax4fun2's legacy parameter name blast_tool_path (same semantics)
  blast_bin <- req_get("blast_bin") %||% req_get("blast_tool_path")
  if (is.null(blast_bin) || !nzchar(as.character(blast_bin)[1])) {
    bundle <- file.path(app_home(), "resources", "blast", "bin")
    if (!dir.exists(bundle)) bundle <- file.path(app_home(), "resources", "blast")
    blast_bin <- if (dir.exists(bundle)) bundle else NULL
  }
  # Windows executables carry .exe; system2 does not append the suffix to a full path automatically
  exe <- if (.Platform$OS.type == "windows") ".exe" else ""
  blastn <- if (is.null(blast_bin)) "blastn" else file.path(blast_bin, paste0("blastn", exe))
  makedb <- if (is.null(blast_bin)) "makeblastdb" else file.path(blast_bin, paste0("makeblastdb", exe))

  # Precheck: the BLAST+ binary may fail to start due to missing DLLs (on Windows this shows as a nonzero status with no output)
  probe <- suppressWarnings(system2(makedb, "-version", stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(probe, "status")) && attr(probe, "status") != 0) {
    fail("blast_not_runnable",
         sprintf("BLAST+ cannot start: %s (exit %s)", makedb, attr(probe, "status")),
         "The bundled copy may be missing DLLs. Point blast_bin at a working NCBI BLAST+ bin directory.")
  }

  wd <- file.path(outdir, "blast")
  dir.create(wd, recursive = TRUE, showWarnings = FALSE)

  res <- tryCatch(
    microecoshiny:::blast_run_alignment(
      query_seqs = query, ref_seqs = ref, work_dir = wd,
      blastn_bin = blastn, makeblastdb_bin = makedb,
      evalue = num_or(req_get("evalue"), 1e-5),
      max_target_seqs = int_or(req_get("max_target_seqs"), 5L),
      min_identity = num_or(req_get("min_identity"), 70),
      num_threads = int_or(req_get("num_threads"), 4L)),
    error = function(e) fail("blast_failed", conditionMessage(e)))

  if (!isTRUE(res$ok)) fail("blast_failed", res$error %||% "blast_run_alignment returned ok=false")
  written <- character()
  if (!is.null(res$hits) && nrow(as.data.frame(res$hits))) {
    written <- c(written, save_csv(as.data.frame(res$hits), file.path(wd, "blast_hits.csv")))
  }
  if (!is.null(res$best) && nrow(as.data.frame(res$best))) {
    written <- c(written, save_csv(as.data.frame(res$best), file.path(wd, "blast_best.csv")))
  }
  if (!length(written)) fail("blast_empty", "no hit table produced")

  emit(list(ok = TRUE, tool = "blast", dataset = x$path, files = written,
            query_source = q_source, ref_fasta = as.character(rpath)[1],
            n_query = res$n_query, n_ref = res$n_ref, n_hits = res$n_hits,
            preview = head_df(as.data.frame(res$best)),
            code = sprintf('res <- blast_run_alignment(query_seqs = query, ref_seqs = ref, work_dir = "%s", evalue = %s)\n',
                           wd, num_or(req_get("evalue"), 1e-5))))
}

# ---- metagenome_cor (corresponding to mod_multiomics ASV-Species correlation) ---------------

do_metagenome_cor <- function() {
  mb <- load_microb()
  outdir <- pick_outdir()
  mg_path <- req_get("metagenome_dataset")
  if (is.null(mg_path) || !nzchar(as.character(mg_path)[1]) ||
      !file.exists(as.character(mg_path)[1])) {
    fail("no_metagenome", "req.metagenome_dataset is required",
         "Run metagenome_import (or import a species abundance table) first.")
  }
  mg <- tryCatch(readRDS(as.character(mg_path)[1]), error = function(e) NULL)
  if (is.null(mg)) fail("metagenome_unreadable", sprintf("cannot read %s", mg_path))

  genus <- as.character(req_get("genus") %||% "")[1]
  if (!nzchar(genus)) fail("no_genus", "req.genus is required, e.g. \"Pseudomonas\"")

  clean <- function(x) gsub("^[kpcofgs]__", "", as.character(x))
  pick_genus <- function(mt, label) {
    if (is.null(mt$tax_table) || !"Genus" %in% colnames(mt$tax_table)) {
      fail("no_genus_column", sprintf("%s has no Genus column in tax_table", label))
    }
    g <- clean(mt$tax_table[["Genus"]])
    keep <- !is.na(g) & g == genus
    if (!any(keep)) {
      fail("genus_not_found", sprintf("genus '%s' not present in %s", genus, label),
           "Check the spelling; prefixes like g__ are stripped automatically.")
    }
    sub <- microeco::clone(mt)
    sub$tax_table <- sub$tax_table[keep, , drop = FALSE]
    tryCatch(sub$tidy_dataset(), error = function(e) NULL)
    sub
  }
  a <- pick_genus(mb$mt, "microbiome dataset")
  b <- pick_genus(mg, "metagenome dataset")

  common <- intersect(colnames(a$otu_table), colnames(b$otu_table))
  if (length(common) < 3L) {
    fail("no_shared_samples",
         sprintf("microbiome and metagenome share only %d samples", length(common)))
  }

  method <- as.character(req_get("method") %||% "spearman")[1]
  padj <- as.character(req_get("p_adjust") %||% "fdr")[1]

  t_env <- tryCatch(
    microeco::trans_env$new(
      dataset = NULL,
      add_data = t(as.matrix(b$otu_table[, common, drop = FALSE])),
      standardize = FALSE),
    error = function(e) fail("metagenome_cor_failed", conditionMessage(e)))
  tryCatch(
    t_env$cal_cor(method = method,
                  add_abund_table = t(as.matrix(a$otu_table[, common, drop = FALSE])),
                  p_adjust_method = padj),
    error = function(e) fail("metagenome_cor_failed", conditionMessage(e)))

  res <- as.data.frame(t_env$res_cor)
  csv <- save_csv(res, file.path(outdir, sprintf("metagenome_cor_%s.csv", gsub("[^A-Za-z0-9]", "_", genus))))

  written <- csv
  p <- tryCatch(t_env$plot_cor(), error = function(e) NULL)
  if (!is.null(p) && requireNamespace("ggplot2", quietly = TRUE)) {
    out <- file.path(outdir, sprintf("metagenome_cor_%s.png", gsub("[^A-Za-z0-9]", "_", genus)))
    tryCatch({ ggplot2::ggsave(out, p, width = 9, height = 7, dpi = 300); written <- c(written, out) },
             error = function(e) NULL)
  }

  emit(list(ok = TRUE, tool = "metagenome_cor", dataset = mb$path,
            metagenome_dataset = as.character(mg_path)[1], files = written,
            genus = genus, method = method,
            n_asv = nrow(a$otu_table), n_species = nrow(b$otu_table),
            n_shared_samples = length(common), n_rows = nrow(res),
            preview = head_df(res),
            code = sprintf('te <- microeco::trans_env$new(dataset = NULL, add_data = t(species_abund), standardize = FALSE)\nte$cal_cor(method = "%s", add_abund_table = t(asv_abund))\n',
                           method)))
}
