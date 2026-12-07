# analysis_env.R -- environment factors / network / null model
# Depends on lib.R

env_frame <- function(mt, cols = NULL) {
  st <- mt$sample_table
  if (is.null(st)) fail("no_sample_table", "sample_table is empty")
  all_num <- names(st)[vapply(st, is.numeric, logical(1))]
  if (is.null(cols) || !length(cols)) cols <- all_num
  cols <- intersect(as.character(cols), names(st))
  if (!length(cols)) fail("no_env_cols", "no usable environment columns in sample_table")
  d <- as.data.frame(st)[, cols, drop = FALSE]
  rownames(d) <- rownames(st)
  d
}

# ---- env_cor ---------------------------------------------------------------

do_env_cor <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  env <- env_frame(mt, as_chr(req_get("env_cols")))
  taxa_level <- taxa_col(mt, req_get("taxa_level"), "Genus")
  # microeco's use_data takes a taxonomic level name / "all" / "other", not env/taxa
  use_data <- as.character(req_get("use_data") %||% taxa_level)
  if (use_data %in% c("env", "taxa")) use_data <- taxa_level
  method <- as.character(req_get("method") %||% "pearson")
  padj <- as.character(req_get("p_adjust") %||% "fdr")
  use_num <- int_or(req_get("use_taxa_num"), 0L)

  if (!is.null(mt$tax_table) && !use_data %in% c("all", "other") &&
      !use_data %in% names(mt$taxa_abund) && !use_data %in% colnames(mt$tax_table)) {
    fail("bad_use_data", sprintf("use_data '%s' is not a taxonomic level in tax_table", use_data))
  }
  if (!is.null(mt$tax_table) && use_data %in% colnames(mt$tax_table) &&
      is.null(mt$taxa_abund)) {
    tryCatch(mt$cal_abund(), error = function(e) NULL)
  }

  te <- tryCatch(
    microeco::trans_env$new(dataset = mt, add_data = env),
    error = function(e) fail("env_failed", conditionMessage(e)))

  args <- list(use_data = use_data, method = method, p_adjust_method = padj)
  # The GUI has p_adjust_type (All / Taxa / Env), deciding which side FDR correction applies to
  if (!is.null(req_get("p_adjust_type")) && nzchar(as.character(req_get("p_adjust_type"))[1])) {
    args$p_adjust_type <- as.character(req_get("p_adjust_type"))[1]
  }
  if (use_num > 0) args$use_taxa_num <- use_num
  tryCatch(do.call(te$cal_cor, args),
           error = function(e) fail("env_cor_failed", conditionMessage(e)))

  res <- as.data.frame(te$res_cor)
  csv <- save_csv(res, file.path(outdir, sprintf("env_cor_%s.csv", use_data)))

  written <- csv
  p <- tryCatch(te$plot_cor(), error = function(e) NULL)
  if (!is.null(p) && requireNamespace("ggplot2", quietly = TRUE)) {
    out <- file.path(outdir, "env_cor.png")
    tryCatch({ ggplot2::ggsave(out, p, width = 8, height = 6, dpi = 300); written <- c(written, out) },
             error = function(e) NULL)
  }

  emit(list(ok = TRUE, tool = "env_cor", dataset = x$path, files = written,
            use_data = use_data, method = method, env_cols = colnames(env),
            p_adjust = padj, p_adjust_type = args$p_adjust_type %||% "All",
            n = nrow(res), preview = head_df(res),
            code = sprintf('te <- microeco::trans_env$new(dataset = mt, add_data = env)\nte$cal_cor(use_data = "%s", method = "%s", p_adjust_method = "%s")\nte$res_cor\n',
                           use_data, method, padj)))
}

# ---- env_ord (RDA / CCA / db-RDA) ------------------------------------------

do_env_ord <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  env <- env_frame(mt, as_chr(req_get("env_cols")))
  method <- as.character(req_get("method") %||% "RDA")[1]
  if (identical(method, "db-RDA")) method <- "dbRDA"
  taxa_level <- taxa_col(mt, req_get("taxa_level"), "Genus")

  te <- tryCatch(microeco::trans_env$new(dataset = mt, add_data = env),
                 error = function(e) fail("env_failed", conditionMessage(e)))

  tryCatch(te$cal_ordination(method = method, taxa_level = taxa_level),
           error = function(e) fail("env_ord_failed", conditionMessage(e)))
  # microeco 2.4.4: trans_ordination() only stores result tables in self (res_ordination_trans),
  # **returns self, not a ggplot**; plotting must use plot_ordination(). The old implementation passed the R6 object to
  # ggsave, and tryCatch swallowed the exception -- so env_ord never produced a plot.
  warnings <- character()
  written <- character()
  empty_or_null <- function(d) is.null(d) || nrow(d) == 0L || ncol(d) == 0L

  trans <- tryCatch({
    te$trans_ordination(show_taxa = int_or(req_get("show_taxa"), 10L), adjust_arrow_length = TRUE)
    te$res_ordination_trans
  }, error = function(e) { warnings <<- c(warnings, paste0("ord_trans_failed: ", conditionMessage(e))); NULL })

  # Ordination coordinates (samples / environmental arrows / taxa), more useful than a single plot
  if (!is.null(trans)) {
    for (nm in c("df_sites", "df_arrows", "df_species")) {
      d <- trans[[nm]]
      if (empty_or_null(d)) next
      written <- c(written, save_csv(as.data.frame(d),
                                     file.path(outdir, sprintf("env_%s_%s.csv", method,
                                                               gsub("^df_", "", nm)))))
    }
  }

  p <- tryCatch(te$plot_ordination(), error = function(e) NULL)
  if (is.null(p)) {
    warnings <- c(warnings, "ord_plot_failed: plot_ordination() returned no ggplot object")
  } else if (requireNamespace("ggplot2", quietly = TRUE)) {
    out <- file.path(outdir, sprintf("env_%s.png", method))
    ok <- tryCatch({ ggplot2::ggsave(out, p, width = 8, height = 6, dpi = 300); file.exists(out) },
                   error = function(e) FALSE)
    if (isTRUE(ok)) written <- c(written, out) else warnings <- c(warnings, "ord_plot_save_failed: ggsave could not write the PNG")
  }

  # anova results are in res_ordination_terms / res_ordination_axis (not res_ordination_anova)
  anova <- tryCatch({
    te$cal_ordination_anova()
    parts <- list(terms = te$res_ordination_terms, axis = te$res_ordination_axis)
    parts[vapply(parts, function(z) !empty_or_null(as.data.frame(z)), logical(1))]
  }, error = function(e) NULL)
  if (!length(anova)) {
    warnings <- c(warnings, sprintf("ord_anova_empty: cal_ordination_anova returned no table for %s", method))
  } else {
    for (nm in names(anova)) {
      written <- c(written, save_csv(as.data.frame(anova[[nm]]),
                                     file.path(outdir, sprintf("env_%s_anova_%s.csv", method, nm))))
    }
  }
  # envfit is meaningful only for **unconstrained** ordination; RDA/CCA already use all environmental variables as constrained axes, so envfit is naturally empty
  # microeco's values are RDA / dbRDA / CCA (note: not db-RDA)
  constrained <- toupper(method) %in% c("RDA", "CCA", "DBRDA")
  envfit <- if (constrained) NULL else tryCatch({
    te$cal_ordination_envfit(); as.data.frame(te$res_ordination_envfit)
  }, error = function(e) NULL)
  if (constrained) {
    # Not a problem; no warning
  } else if (empty_or_null(envfit)) {
    warnings <- c(warnings, sprintf("ord_envfit_empty: cal_ordination_envfit returned no table for %s", method))
  } else {
    written <- c(written, save_csv(envfit, file.path(outdir, sprintf("env_%s_envfit.csv", method))))
  }
  if (!length(written)) {
    fail("env_ord_empty", "ordination produced no output",
         paste0("Check that env_cols are numeric, taxa_level exists, and the sample count is > number of env variables. ",
                "Warnings: ", paste(warnings, collapse = " | ")))
  }

  emit(list(ok = TRUE, tool = "env_ord", dataset = x$path, files = written,
            method = method, taxa_level = taxa_level, env_cols = colnames(env),
            anova_terms = if (length(anova) && "terms" %in% names(anova)) head_df(anova$terms) else NULL,
            anova_axis = if (length(anova) && "axis" %in% names(anova)) head_df(anova$axis) else NULL,
            envfit = if (!is.null(envfit) && nrow(envfit)) head_df(envfit) else NULL,
            warnings = if (length(warnings)) warnings else NULL,
            code = sprintf('te <- microeco::trans_env$new(dataset = mt, add_data = env)\nte$cal_ordination(method = "%s", taxa_level = "%s")\nte$trans_ordination(show_taxa = 10)\nte$plot_ordination()\nte$cal_ordination_anova()\nte$res_ordination_terms\n',
                           method, taxa_level)))
}

# ---- env_mantel ------------------------------------------------------------

do_env_mantel <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  env <- env_frame(mt, as_chr(req_get("env_cols")))
  use_measure <- as.character(req_get("use_measure") %||% "bray")
  padj <- as.character(req_get("p_adjust") %||% "fdr")

  if (is.null(mt$beta_diversity) || !use_measure %in% names(mt$beta_diversity)) {
    tryCatch(mt$cal_betadiv(method = use_measure), error = function(e) NULL)
  }
  te <- tryCatch(microeco::trans_env$new(dataset = mt, add_data = env),
                 error = function(e) fail("env_failed", conditionMessage(e)))
  tryCatch(te$cal_mantel(use_measure = use_measure, method = "pearson", p_adjust_method = padj),
           error = function(e) fail("mantel_failed", conditionMessage(e)))

  res <- as.data.frame(te$res_mantel)
  csv <- save_csv(res, file.path(outdir, "env_mantel.csv"))
  emit(list(ok = TRUE, tool = "env_mantel", dataset = x$path, file = csv, files = csv,
            use_measure = use_measure, n = nrow(res), preview = head_df(res),
            code = sprintf('te$cal_mantel(use_measure = "%s", method = "pearson", p_adjust_method = "%s")\nte$res_mantel\n', use_measure, padj)))
}

# ---- env_vpa ---------------------------------------------------------------

do_env_vpa <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  env <- env_frame(mt, as_chr(req_get("env_cols")))
  groups <- req_get("env_group")
  if (is.null(groups) || !length(groups)) {
    fail("no_env_group", "req.env_group is required, e.g. {\"Soil\":[\"pH\",\"SOM\"],\"Nutrient\":[\"TN\",\"TP\"]}")
  }
  groups <- lapply(groups, as_chr)

  te <- tryCatch(microeco::trans_env$new(dataset = mt, add_data = env),
                 error = function(e) fail("env_failed", conditionMessage(e)))
  tryCatch(te$cal_vpa(env_group = groups),
           error = function(e) {
             msg <- conditionMessage(e)
             hint <- if (grepl("must be 2 to 4", msg)) {
               "env_group needs 2-4 groups, e.g. {\"Soil\":[\"pH\",\"SOM\"],\"Nutrient\":[\"TN\",\"TP\"]}"
             } else NULL
             fail("vpa_failed", msg, hint)
           })

  res <- tryCatch(as.data.frame(te$res_vpa), error = function(e) NULL)
  written <- character()
  if (!is.null(res)) written <- c(written, save_csv(res, file.path(outdir, "env_vpa.csv")))
  p <- tryCatch(te$plot_vpa(), error = function(e) NULL)
  if (!is.null(p) && requireNamespace("ggplot2", quietly = TRUE)) {
    out <- file.path(outdir, "env_vpa.png")
    tryCatch({ ggplot2::ggsave(out, p, width = 7, height = 5, dpi = 300); written <- c(written, out) },
             error = function(e) NULL)
  }

  emit(list(ok = TRUE, tool = "env_vpa", dataset = x$path, files = written,
            env_group = groups, preview = if (!is.null(res)) head_df(res) else NULL,
            code = "te$cal_vpa(env_group = list(...))\nte$res_vpa\n"))
}

# ---- env_autocor -----------------------------------------------------------

do_env_autocor <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  env <- env_frame(mt, as_chr(req_get("env_cols")))
  group <- group_pick(mt, req_get("group"))
  block <- as.character(req_get("block") %||% group)

  te <- tryCatch(microeco::trans_env$new(dataset = mt, add_data = env),
                 error = function(e) fail("env_failed", conditionMessage(e)))
  tryCatch(te$cal_autocor(group = group, block = mt$sample_table[[block]]),
           error = function(e) fail("autocor_failed", conditionMessage(e)))

  res <- tryCatch(as.data.frame(te$res_autocor), error = function(e) NULL)
  if (is.null(res) || nrow(res) == 0L || ncol(res) == 0L) {
    fail("autocor_empty", "cal_autocor returned no table",
         paste0("Autocorrelation needs spatial/temporal structure: the group and block columns must identify ",
                "repeated observations. If every sample is unique there is nothing to correlate - use env_cor instead."))
  }
  csv <- save_csv(res, file.path(outdir, "env_autocor.csv"))
  emit(list(ok = TRUE, tool = "env_autocor", dataset = x$path, file = csv,
            group = group, block = block, preview = head_df(res),
            code = sprintf('te$cal_autocor(group = "%s", block = mt$sample_table[["%s"]])\nte$res_autocor\n', group, block)))
}

# ---- network ---

# FlashWeave's Julia-side learn_network() defaults to n_obs_min = 20; with too few samples it directly
# aborts and writes no GML. microeco merely calls system("julia calculate_network.jl") without checking
# the exit code, so the next read_graph() throws "Cannot read GML file, File operation error".
# Therefore on failure Julia's stdout/stderr must be captured and translated into an actionable error.
fw_read_log <- function(path, n = 40L) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) return(character())
  ln <- tryCatch(readLines(path, warn = FALSE, encoding = "UTF-8"),
                 error = function(e) character())
  utils::tail(ln[!is.na(ln)], n)
}

fw_classify <- function(log) {
  txt <- paste(log, collapse = "\n")
  if (!nzchar(trimws(txt))) return(NULL)
  if (grepl("insufficient number of observations", txt, ignore.case = TRUE)) {
    return(list(
      code = "flashweave_too_few_samples",
      message = paste0("FlashWeave aborted: the effective observation count is below its n_obs_min",
                       " (default 20), so no GML was written."),
      hint = paste0("Conditioning subsets can drop usable observations below the total sample count. ",
                    "Either raise the sample number, switch to network_method COR / SpiecEasi / gcoda / beemStatic, ",
                    "or pass flashweave_other_para with a smaller n_obs_min / max_k (weaker test).")))
  }
  if (grepl("Julia language not found|julia:.*not found|not recognized as an internal", txt, ignore.case = TRUE)) {
    return(list(code = "julia_not_found",
                message = "Julia executable is not reachable from the analysis process.",
                hint = "Run every analysis through mec.py/mec.R so the bundled Julia is injected on PATH; do not call Rscript directly."))
  }
  if (grepl("Package FlashWeave.*(not found|not installed)|FlashWeave.*(not found|not installed)", txt, ignore.case = TRUE)) {
    return(list(code = "flashweave_not_installed",
                message = "The FlashWeave.jl package is missing from the Julia depot used by MecoToolkit.",
                hint = "Reinstall MecoToolkit (its resources/julia_depot ships FlashWeave.jl), or use another network method."))
  }
  NULL
}

# Rerun the Julia script once to retrieve the log (only on failure; costs about 1-2 minutes)
fw_capture <- function(tmp, outdir) {
  jl <- file.path(tmp, "calculate_network.jl")
  if (!file.exists(jl)) return(list(log = character(), path = NULL))
  oldwd <- getwd()
  out <- tryCatch({
    setwd(tmp)
    system2("julia", args = "calculate_network.jl", stdout = TRUE, stderr = TRUE)
  }, error = function(e) paste("julia invocation failed:", conditionMessage(e)))
  tryCatch(setwd(oldwd), error = function(e) NULL)
  path <- file.path(outdir, "flashweave.log")
  tryCatch(writeLines(as.character(out), path, useBytes = TRUE), error = function(e) NULL)
  list(log = utils::tail(as.character(out), 40L), path = if (file.exists(path)) path else NULL)
}

# ---- Julia network backend ----------------------------------------------------------
# GUI design (mod_network.r): sparcc / spearman / pearson / SpiecEasi /
# beemStatic / FlashWeave **prefer** the corresponding Julia packages in resources/julia when Julia is available,
# falling back to microeco's R implementation only when Julia is unavailable or a run fails.
# mec.py injects PATH=<resources>/julia/bin, like the Electron launcher,
# JULIA_DEPOT_PATH=<resources>/julia_depot、JULIA_PROJECT=<resources>/julia_env。

julia_runtime_ok <- function() {
  nzchar(tryCatch(Sys.which("julia"), error = function(e) ""))
}

jl_slash <- function(p) gsub("\\\\", "/", p)

# Run the generated Julia script; returns ok/status/log/tail. The script is deleted after use (same as the GUI).
jl_script_run <- function(lines, dir, tag, threads = 1L) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  script <- file.path(dir, sprintf("calculate_%s.jl", tag))
  writeLines(lines, script, useBytes = TRUE)
  out <- tryCatch(
    suppressWarnings(system2(
      "julia",
      args = c("-t", as.character(max(1L, as.integer(threads))), shQuote(script)),
      stdout = TRUE, stderr = TRUE)),
    error = function(e) {
      structure(paste("julia invocation failed:", conditionMessage(e)), status = 1L)
    })
  log_path <- file.path(dir, sprintf("%s_run.log", tag))
  writeLines(if (length(out) > 0) out else "(no output)", log_path)
  unlink(script)
  status <- attr(out, "status")
  list(ok = is.null(status) || identical(as.integer(status), 0L),
       status = if (is.null(status)) 0L else as.integer(status),
       log = log_path, tail = utils::tail(as.character(out), 40L))
}

# TSV parsing + matrix write-back from the GUI script (shared by SparCC / Pearson / Spearman)
jl_tsv_blocks <- function(input_tsv, cor_tsv, p_tsv) {
  list(
    paths = c(
      sprintf('const INPUT_TSV = "%s"', jl_slash(input_tsv)),
      sprintf('const COR_TSV = "%s"', jl_slash(cor_tsv)),
      sprintf('const P_TSV = "%s"', jl_slash(p_tsv))),
    parse = c(
      'lines = readlines(INPUT_TSV)',
      'taxa = String.(split(lines[1], Char(9)))[2:end]',
      'd = length(taxa); n = length(lines) - 1',
      'counts = zeros(Float64, n, d)',
      'for i in 1:n',
      '    parts = split(lines[i+1], Char(9))',
      '    for j in 1:d',
      '        counts[i, j] = parse(Float64, parts[j+1])',
      '    end',
      'end'),
    write_mat = c(
      'function write_mat(path, mat, taxa)',
      '    open(path, "w") do io',
      '        println(io, join(vcat([""], taxa), Char(9)))',
      '        for i in 1:length(taxa)',
      '            println(io, join(vcat([taxa[i]], string.(mat[i, :])), Char(9)))',
      '        end',
      '    end',
      'end'))
}

# sparcc / spearman / pearson: Julia computes the correlation matrix + p-value matrix.
# Parameter defaults exactly match the GUI numericInput widgets: iter 20, boot 100, perm 100,
# th 0.1、xiter 10、threads 1。
network_cor_julia <- function(tn, method, dir, p = list()) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  otu_path <- file.path(dir, sprintf("otu_table_%s.tsv", method))
  utils::write.table(tn$data_abund, otu_path, sep = "\t", quote = FALSE, col.names = NA)
  cor_path <- file.path(dir, sprintf("cor_%s.tsv", method))
  p_path <- file.path(dir, sprintf("p_%s.tsv", method))
  blocks <- jl_tsv_blocks(otu_path, cor_path, p_path)
  n_threads <- max(1L, as.integer(p$threads %||% 1L))

  jl <- if (identical(method, "sparcc")) {
    c('using SparCC',
      sprintf('const N_ITER = %d; const N_BOOT = %d; const N_PERM = %d',
              as.integer(p$iter %||% 20L), as.integer(p$boot %||% 100L),
              as.integer(p$perm %||% 100L)),
      sprintf('const TH = %s; const XITER = %d; const N_THREADS = %d',
              format(as.numeric(p$th %||% 0.1), scientific = FALSE),
              as.integer(p$xiter %||% 10L), n_threads),
      blocks$paths, blocks$parse,
      'res = sparcc_boot(counts; n_iter=N_ITER, n_boot=N_BOOT, n_perm=N_PERM,',
      '                  th=TH, xiter=XITER, n_threads=N_THREADS, verbose=true)',
      blocks$write_mat,
      'write_mat(COR_TSV, res.cor, taxa)',
      'write_mat(P_TSV, res.pvals, taxa)')
  } else if (identical(method, "pearson")) {
    c('using PearsonCor',
      sprintf('# threads: %d (set via -t)', n_threads),
      blocks$paths, blocks$parse,
      'res = pearson(counts; vars = :cols, pvalue = :student, diagonal = :zero, blas_threads = 1)',
      blocks$write_mat,
      'write_mat(COR_TSV, res.r, taxa)',
      'write_mat(P_TSV, res.p, taxa)')
  } else {
    c('using Spearman', 'using LinearAlgebra',
      sprintf('const N_THREADS = %d', n_threads),
      'LinearAlgebra.BLAS.set_num_threads(N_THREADS)',
      blocks$paths, blocks$parse,
      'res = spearman(counts; compute_p = true)',
      blocks$write_mat,
      'write_mat(COR_TSV, res.r, taxa)',
      'write_mat(P_TSV, res.p, taxa)')
  }

  run <- jl_script_run(jl, dir, method, n_threads)
  if (!run$ok) return(c(list(ok = FALSE), run))

  taxa_names <- colnames(tn$data_abund)
  cor_mat <- as.matrix(utils::read.delim(cor_path, row.names = 1, check.names = FALSE))
  p_mat <- as.matrix(utils::read.delim(p_path, row.names = 1, check.names = FALSE))
  cor_mat <- cor_mat[taxa_names, taxa_names, drop = FALSE]
  p_mat <- p_mat[taxa_names, taxa_names, drop = FALSE]
  p_mat[is.na(p_mat)] <- 1   # NaN (diagonal / constant columns / unstable CI) treated as not significant
  diag(p_mat) <- 0
  diag(cor_mat) <- 1
  list(ok = TRUE, cor = cor_mat, p = p_mat, log = run$log, tail = run$tail)
}

# Node post-processing aligned item by item with microeco::trans_network$cal_network:
# remove "__$"/uncultured, remove unlinked nodes, V(network)$taxa, add_taxa_name,
# RelativeAbundance, and finally rename nodes to taxonomic level names.
net_postprocess <- function(net, tn, taxa_level, add_taxa_name = "Phylum",
                            delete_unlinked = TRUE, warnings = character()) {
  taxa_table <- tn$tax_table
  use_taxa_level <- !is.null(taxa_table) && !identical(taxa_level, "OTU") &&
    taxa_level %in% colnames(taxa_table)
  if (use_taxa_level) {
    del <- rownames(taxa_table)[grepl("__$|uncultured", taxa_table[, taxa_level])]
    del <- del[del %in% igraph::V(net)$name]
    if (length(del) > 0) net <- igraph::delete_vertices(net, del)
  }
  if (isTRUE(delete_unlinked) && igraph::ecount(net) > 0) {
    ends <- igraph::ends(net, igraph::E(net))
    iso <- setdiff(igraph::V(net)$name, unique(as.character(c(ends[, 1], ends[, 2]))))
    if (length(iso) > 0) net <- igraph::delete_vertices(net, iso)
  }
  igraph::V(net)$taxa <- igraph::V(net)$name
  if (!is.null(add_taxa_name) && !is.null(taxa_table)) {
    for (lv in add_taxa_name) {
      if (lv %in% colnames(taxa_table)) {
        net <- igraph::set_vertex_attr(net, lv, value = gsub(
          "^.__", "", taxa_table[igraph::V(net)$name, lv]))
      }
    }
  }
  if (!is.null(tn$data_relabund)) {
    igraph::V(net)$RelativeAbundance <- tn$data_relabund[igraph::V(net)$name]
  }
  if (use_taxa_level) {
    tmp <- gsub("^.__", "", taxa_table[igraph::V(net)$name, taxa_level])
    if (any(is.na(tmp))) tmp[is.na(tmp)] <- igraph::V(net)$name[is.na(tmp)]
    net <- igraph::set_vertex_attr(net, "name", value = tmp)
  }
  net
}

# SpiecEasi: Julia computes the weight matrix, R builds the graph (script line-for-line identical to the GUI)
network_spieceasi_julia <- function(tn, dir, est_method = "glasso", n_threads = 1L) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  otu_path <- file.path(dir, "otu_table_spieceasi.tsv")
  wt_path <- file.path(dir, "weights_spieceasi.tsv")
  utils::write.table(tn$data_abund, otu_path, sep = "\t", quote = FALSE, col.names = NA)
  jl <- c(
    'using SpiecEasi, LinearAlgebra',
    sprintf('const INPUT_TSV = "%s"', jl_slash(otu_path)),
    sprintf('const WEIGHT_TSV = "%s"', jl_slash(wt_path)),
    sprintf('const N_THREADS = %d', as.integer(n_threads)),
    'lines = readlines(INPUT_TSV)',
    'taxa = String.(split(lines[1], Char(9)))[2:end]',
    'd = length(taxa); n = length(lines) - 1',
    'counts = zeros(Float64, n, d)',
    'for i in 1:n',
    '    parts = split(lines[i+1], Char(9))',
    '    for j in 1:d',
    '        counts[i, j] = parse(Float64, parts[j+1])',
    '    end',
    'end',
    'function cov2cor_like(S)',
    '    dd = sqrt.(diag(S)); C = S ./ (dd * dd\'); C[diagind(C)] .= 1.0; C',
    'end',
    'function write_mat(path, mat, taxa)',
    '    open(path, "w") do io',
    '        println(io, join(vcat([""], taxa), Char(9)))',
    '        for i in 1:length(taxa)',
    '            println(io, join(vcat([taxa[i]], string.(mat[i, :])), Char(9)))',
    '        end',
    '    end',
    'end',
    sprintf('res = spiec_easi(counts; method = :%s, seed = 1, n_threads = N_THREADS)',
            est_method),
    'W = res.method == :glasso ? cov2cor_like(res.sigma) .* Matrix(res.adj) : sym_beta(res.beta; mode = :ave)',
    'W[diagind(W)] .= 0.0',
    'write_mat(WEIGHT_TSV, W, taxa)')
  run <- jl_script_run(jl, dir, "spieceasi", n_threads)
  if (!run$ok) return(c(list(ok = FALSE), run))

  w_mat <- as.matrix(utils::read.delim(wt_path, row.names = 1, check.names = FALSE))
  tk <- colnames(tn$data_abund)
  if (!setequal(rownames(w_mat), tk)) {
    return(list(ok = FALSE, status = 0L, log = run$log, tail = run$tail,
                message = "SpiecEasi feature names of the weight matrix do not match the abundance table"))
  }
  w_mat <- w_mat[tk, tk, drop = FALSE]
  w_mat[is.na(w_mat)] <- 0
  diag(w_mat) <- 0
  if (sum(w_mat != 0) == 0) {
    return(list(ok = TRUE, empty = TRUE, log = run$log, tail = run$tail))
  }
  net <- igraph::graph_from_adjacency_matrix(w_mat, mode = "undirected",
                                             weighted = TRUE, diag = FALSE)
  list(ok = TRUE, empty = FALSE, network = net, log = run$log, tail = run$tail)
}

# beemStatic: Julia's func_EM -> b_est, R builds the graph (script line-for-line identical to the GUI)
network_beemstatic_julia <- function(tn, dir, t_strength = 0.01, n_threads = 1L) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  input_tsv <- file.path(dir, "otu_table_beemstatic.tsv")
  b_tsv <- file.path(dir, "b_beemstatic.tsv")
  a_tsv <- file.path(dir, "a_beemstatic.tsv")
  utils::write.table(t(tn$data_abund), input_tsv, sep = "\t", quote = FALSE, col.names = NA)
  jl <- c(
    'using BeemStatic',
    sprintf('const INPUT_TSV = "%s"', jl_slash(input_tsv)),
    sprintf('const B_TSV = "%s"', jl_slash(b_tsv)),
    sprintf('const A_TSV = "%s"', jl_slash(a_tsv)),
    sprintf('const N_THREADS = %d', as.integer(n_threads)),
    'data, taxa, _ = read_feature_table(INPUT_TSV; delim = Char(9))',
    'res = func_EM(data; nthreads = N_THREADS, verbose = true, spnames = taxa)',
    'a_est, b_est = beem2param(res)',
    'function write_named(path, mat, names)',
    '    open(path, "w") do io',
    '        println(io, join(vcat([""], names), Char(9)))',
    '        for i in 1:length(names)',
    '            println(io, join(vcat([names[i]], string.(mat[i, :])), Char(9)))',
    '        end',
    '    end',
    'end',
    'write_named(B_TSV, b_est, taxa)',
    'write_named(A_TSV, hcat(a_est), taxa)')
  run <- jl_script_run(jl, dir, "beemstatic", n_threads)
  if (!run$ok) return(c(list(ok = FALSE), run))

  tk <- colnames(tn$data_abund)
  b_est <- as.matrix(utils::read.delim(b_tsv, row.names = 1, check.names = FALSE))
  if (!setequal(rownames(b_est), tk)) {
    return(list(ok = FALSE, status = 0L, log = run$log, tail = run$tail,
                message = "beemStatic b_est feature names do not match the abundance table"))
  }
  b_mat <- t(b_est[tk, tk, drop = FALSE])
  diag(b_mat) <- 0
  b_mat[abs(b_mat) < t_strength] <- 0
  if (sum(b_mat != 0) == 0) {
    return(list(ok = TRUE, empty = TRUE, log = run$log, tail = run$tail))
  }
  net <- igraph::graph_from_adjacency_matrix(b_mat, mode = "directed", weighted = "weight")
  igraph::E(net)$label <- ifelse(igraph::E(net)$weight > 0, "+", "-")
  igraph::E(net)$weight <- abs(igraph::E(net)$weight)
  list(ok = TRUE, empty = FALSE, network = net, log = run$log, tail = run$tail)
}

# beemStatic pre-filtering (shares the same logic as both GUI paths, Julia and R):
# 1) When the feature count exceeds max_features, keep only the top N by total abundance (GUI default 500)
# 2) After TSS, zero out < 1e-5; drop features with <= 10 non-zero samples one by one until stable
beem_prepare <- function(tn, max_features = 500L) {
  notes <- character()
  ab <- tn$data_abund
  if (!is.null(max_features) && !is.na(max_features) && max_features > 0 &&
      ncol(ab) > max_features) {
    top <- order(colSums(ab), decreasing = TRUE)[seq_len(max_features)]
    notes <- c(notes, sprintf("beemStatic: trimmed %d -> %d features (max_features)",
                              ncol(ab), max_features))
    ab <- ab[, top, drop = FALSE]
  }
  m <- t(as.matrix(ab))
  removed <- character()
  repeat {
    cs <- colSums(m)
    if (any(cs <= 0)) {
      fail("beemstatic_zero_sample",
           "beemStatic: found samples with zero total abundance",
           "Please check the data / zero-total-abundance sample(s) detected")
    }
    tss <- sweep(m, 2, cs, "/")
    tss[tss < 1e-5] <- 0
    bad <- which(rowSums(tss > 0) <= 10)
    if (!length(bad)) break
    if ((nrow(m) - length(bad)) < 20) {
      fail("beemstatic_too_few_features",
           "beemStatic: fewer than 20 features remain after dropping low-abundance features",
           "Please raise filter_thres or lower max_features / auto-filtering left fewer than 20 features")
    }
    removed <- c(removed, rownames(m)[bad])
    m <- m[-bad, , drop = FALSE]
  }
  if (length(removed)) {
    notes <- c(notes, sprintf("beemStatic: dropped %d low-abundance features (%s)",
                              length(removed), paste(utils::head(removed, 5), collapse = ", ")))
  }
  tn$data_abund <- ab[, rownames(m), drop = FALSE]
  list(tn = tn, notes = notes)
}

do_network <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()

  warnings <- character()
  # Consistent with the GUI: FlashWeave by default; if Julia is unavailable, downgrade to COR with a warning rather than failing outright
  method_raw <- as.character(req_get("network_method") %||% "FlashWeave")[1]
  # The GUI's spearman/pearson/sparcc are separate radio items; the skill combines them internally as COR + cor_method.
  ui_cor_methods <- c("spearman", "pearson", "sparcc")
  method <- if (method_raw %in% ui_cor_methods) "COR" else method_raw
  allowed <- c("COR", "SpiecEasi", "gcoda", "FlashWeave", "beemStatic")
  if (!method %in% allowed) {
    fail("bad_network_method", sprintf("unknown network_method: %s", method_raw),
         paste0("Available GUI values: FlashWeave / SpiecEasi / sparcc / spearman / pearson / beemStatic"))
  }
  cor_method <- if (method_raw %in% ui_cor_methods) {
    method_raw
  } else {
    as.character(req_get("cor_method") %||% "spearman")[1]
  }
  # Allowed cor_method values of microeco::trans_network (bray is a distance, not a correlation, so it is excluded).
  # The GUI's network_cor_methods also lists kendall, but that uses a private backend inside the Shiny module and cannot be reused externally.
  cor_allowed <- c("pearson", "spearman", "sparcc", "bicor", "cclasso", "ccrepe")
  if (identical(method, "COR") && !cor_method %in% cor_allowed) {
    hint <- sprintf("Available: %s", paste(cor_allowed, collapse = " / "))
    if (identical(cor_method, "kendall")) {
      hint <- paste0(hint, ". kendall exists in the GUI only (private backend inside the Shiny module); ",
                     "use spearman for a rank-based alternative.")
    }
    fail("bad_cor_method", sprintf("unknown cor_method: %s", cor_method), hint)
  }
  # The GUI's taxonomic rank dropdown defaults to Phylum (network_default_rank); fall back to the first column only if Phylum is absent
  default_rank <- if (!is.null(mt$tax_table) && length(colnames(mt$tax_table))) {
    cn <- colnames(mt$tax_table)
    hit <- cn[tolower(cn) == "phylum"]
    if (length(hit)) hit[1] else cn[1]
  } else "OTU"
  taxa_level <- taxa_col(mt, req_get("taxa_level"), default_rank)
  # The GUI's 'add taxa name' is on by default, with rank from network_default_rank (Phylum first);
  # 'delete unlinked nodes' is on by default
  net_add_taxa <- if (bool_or(req_get("add_taxa_name"), TRUE) && !identical(default_rank, "OTU")) {
    default_rank
  } else NULL
  net_delete_unlinked <- bool_or(req_get("delete_unlinked_nodes"), TRUE)
  # The GUI's net_filter_thres defaults to 0.0001
  filter_thres <- num_or(req_get("filter_thres"), 0.0001)
  # The GUI numericInput widgets have min/max; out-of-range values raise an error rather than being silently clamped (clamping would make results differ from the interface)
  check_num <- function(val, name, lo, hi) {
    v <- suppressWarnings(as.numeric(unlist(val, use.names = FALSE)))
    v <- if (length(v) && !is.na(v[1])) v[1] else NA_real_
    if (is.na(v) || v < lo || v > hi) {
      fail("bad_param",
           sprintf("%s = %s is outside the GUI range [%s, %s]", name,
                   paste(val, collapse = ","), lo, hi),
           sprintf("The GUI input control restricts %s to %s–%s; please provide a value in that range.", name, lo, hi))
    }
    v
  }
  check_int <- function(val, name, lo, hi, default) {
    raw <- unlist(val, use.names = FALSE)
    v <- suppressWarnings(as.integer(raw))
    if (length(raw) && is.na(v[1])) {
      fail("bad_param", sprintf("%s = %s is not an integer", name, paste(raw, collapse = ",")),
           sprintf("%s must be an integer (%d–%d).", name, lo, hi))
    }
    v <- if (length(v) && !is.na(v[1])) v[1] else default
    if (v < lo || v > hi) {
      fail("bad_param",
           sprintf("%s = %d is outside the GUI range [%d, %d]", name, v, lo, hi),
           sprintf("The GUI input control restricts %s to %d–%d; please provide a value in that range.", name, lo, hi))
    }
    v
  }
  filter_thres <- check_num(filter_thres, "filter_thres", 0, 1)
  # These parameters are visible only for the correlation method (COR); other methods neither validate nor use them
  p_thres <- 0.05
  cor_cut <- 0.6
  padj <- "fdr"
  net_threads <- check_int(req_get("threads"), "threads", 1L, 64L, 1L)
  # GUI per-method thread defaults: sparcc/spearman/pearson=1, SpiecEasi=cores/2, beemStatic=4
  spiec_threads <- check_int(req_get("threads"), "threads", 1L, 64L,
                             max(1L, parallel::detectCores() %/% 2L))
  beem_threads <- check_int(req_get("threads"), "threads", 1L, 64L, 4L)
  sparcc_iter <- 20L
  sparcc_boot <- 100L
  sparcc_perm <- 100L
  sparcc_xiter <- 10L
  sparcc_th <- 0.1
  if (identical(method, "COR")) {
    p_thres <- check_num(num_or(req_get("p_thres"), 0.05), "p_thres", 0, 0.1)
    cor_cut <- check_num(num_or(req_get("cor_cut"), 0.6), "cor_cut", 0, 1)
    padj <- as.character(req_get("p_adjust") %||% "fdr")[1]
    if (!padj %in% c("fdr", "holm", "bonferroni", "none", "BH", "BY")) {
      fail("bad_param", sprintf("p_adjust = %s is not a GUI choice", padj),
           "GUI: fdr / holm / bonferroni / none / BH / BY")
    }
    if (identical(cor_method, "sparcc")) {
      sparcc_iter <- check_int(req_get("sparcc_iter"), "sparcc_iter", 1L, 200L, 20L)
      sparcc_boot <- check_int(req_get("sparcc_boot"), "sparcc_boot", 0L, 10000L, 100L)
      sparcc_perm <- check_int(req_get("sparcc_perm"), "sparcc_perm", 1L, 10000L, 100L)
      sparcc_xiter <- check_int(req_get("sparcc_xiter"), "sparcc_xiter", 1L, 100L, 10L)
      sparcc_th <- check_num(num_or(req_get("sparcc_th"), 0.1), "sparcc_th", 0, 1)
    }
  }

  # Julia availability: same judgment as the GUI (julia_available depends on the PATH/JULIA_* injected by mec.R)
  julia_ok <- tryCatch(microecoshiny:::julia_available(),
                       error = function(e) nzchar(Sys.which("julia")))
  n_s <- tryCatch(nrow(mt$sample_table), error = function(e) NA_integer_)
  # The GUI's mod_network defaults to net_network_method = "FlashWeave"
  fw_declared <- !is.null(req_get("network_method")) &&
    identical(as.character(req_get("network_method"))[1], "FlashWeave")
  # The parameter string maps one-to-one to the GUI's three flash inputs (net_flash_alpha / sensitive / heterogeneous),
  # while allowing pass-through of any learn_network() parameter (e.g. n_obs_min).
  fw_para <- as.character(req_get("flashweave_other_para") %||% "")[1]
  if (!nzchar(fw_para)) {
    fw_para <- sprintf("alpha=%s,sensitive=%s,heterogeneous=%s",
                       num_or(req_get("flash_alpha"), 0.01),
                       tolower(as.character(bool_or(req_get("flash_sensitive"), TRUE))),
                       tolower(as.character(bool_or(req_get("flash_heterogeneous"), TRUE))))
  }

  # FlashWeave has no R fallback: without Julia or with too few samples, the GUI stalls / leaves only a log.
  # When not explicitly specified, downgrade to COR with a marker; when explicitly specified, report an actionable error.
  fell_back_from <- NULL
  if (identical(method, "FlashWeave")) {
    reason <- if (!julia_ok) "julia_unavailable" else if (!is.na(n_s) && n_s < 20L) "too_few_samples" else NULL
    if (!is.null(reason)) {
      # GUI behavior: when FlashWeave is unavailable, it **stops and asks the user to change method** (in mod_network.r this is
      # an alert/notification, with no automatic substitution). Keep that here; only when the user explicitly
      # sets allow_fallback=true is a downgrade to the legacy behavior allowed.
      if (bool_or(req_get("allow_fallback"), FALSE)) {
        fell_back_from <- "FlashWeave"; method <- "COR"
        warnings <- c(warnings, sprintf(
          "fallback_allowed: %s, fell back to COR (user explicitly allowed fallback)", reason))
      } else {
        msg <- if (identical(reason, "too_few_samples")) {
          sprintf("FlashWeave requires at least 20 valid observations (Julia-side n_obs_min), but there are only %d samples; the GUI stops in this situation without switching methods automatically.", n_s)
        } else {
          "The current environment lacks the Julia components required by FlashWeave; the GUI stops in this situation without switching methods automatically."
        }
        decision_required(
          reason = reason,
          message = msg,
          options = list(
            list(id = "use_COR_spearman", label = "Switch to COR (spearman) and continue",
                 patch = list(network_method = "COR", cor_method = "spearman")),
            list(id = "use_COR_sparcc", label = "Switch to COR (sparcc, Julia's SparCC package)",
                 patch = list(network_method = "COR", cor_method = "sparcc")),
            list(id = "use_SpiecEasi", label = "Switch to SpiecEasi",
                 patch = list(network_method = "SpiecEasi")),
            list(id = "use_beemStatic", label = "Switch to beemStatic",
                 patch = list(network_method = "beemStatic")),
            list(id = "allow_fallback_to_COR",
                 label = "I understand the result is no longer FlashWeave and still want to downgrade to COR",
                 patch = list(allow_fallback = TRUE))
          ),
          gui_module = "mod_network",
          extra = list(julia_available = julia_ok, n_samples = n_s,
                       requested_method = "FlashWeave"))
      }
    }
  }

  # ---- Backend selection: consistent with the GUI, Julia first -----------------------------------
  # The GUI's sparcc/spearman/pearson/SpiecEasi/beemStatic all compute in Julia first,
  # falling back to microeco's R implementation only when Julia is unavailable. Here the user may use network_backend
  # to specify explicitly, but the default auto = Julia first.
  backend_req <- as.character(req_get("network_backend") %||% "auto")[1]
  if (!backend_req %in% c("auto", "julia", "r")) {
    fail("bad_network_backend", sprintf("unknown network_backend: %s", backend_req),
         "Available: auto (default, Julia first) / julia / r")
  }
  needs_julia <- identical(method, "FlashWeave") ||
    identical(method, "SpiecEasi") || identical(method, "beemStatic") ||
    (identical(method, "COR") && cor_method %in% c("sparcc", "spearman", "pearson"))

  # FlashWeave is Julia-only: specifying r has no effect (microeco still calls Julia internally),
  # and would make the backend field contradict the warning. Block it directly.
  if (identical(backend_req, "r") && identical(method, "FlashWeave")) {
    decision_required(
      reason = "unsupported_option",
      message = "FlashWeave is Julia-only (as in the GUI); network_backend=\"r\" has no effect.",
      options = list(
        list(id = "use_auto", label = "Use auto (use Julia if available)",
             patch = list(network_backend = "auto")),
        list(id = "use_COR_spearman", label = "Switch to COR (spearman)",
             patch = list(network_method = "COR", cor_method = "spearman",
                          network_backend = "auto")),
        list(id = "use_SpiecEasi", label = "Switch to SpiecEasi",
             patch = list(network_method = "SpiecEasi", network_backend = "auto"))
      ),
      gui_module = "mod_network",
      extra = list(network_method = method, network_backend = backend_req))
  }
  # Julia explicitly requested, but the method has no Julia implementation (non-GUI correlations such as bicor / cclasso / ccrepe)
  if (identical(backend_req, "julia") && !needs_julia) {
    decision_required(
      reason = "unsupported_option",
      message = sprintf("%s has no Julia implementation (the GUI has no such combination either); network_backend=\"julia\" has no effect.",
                        if (identical(method, "COR")) cor_method else method),
      options = list(
        list(id = "use_r_backend", label = "Switch to microeco's R implementation",
             patch = list(network_backend = "r")),
        list(id = "use_gui_cor", label = "Switch to spearman, which has a Julia implementation",
             patch = list(cor_method = "spearman", network_backend = "julia")),
        list(id = "stop", label = "Stop for now", patch = list())
      ),
      gui_module = "mod_network",
      extra = list(network_method = method, network_backend = backend_req,
                   cor_method = if (identical(method, "COR")) cor_method else NULL))
  }

  use_julia_net <- needs_julia && switch(backend_req,
    julia = TRUE,
    r = FALSE,
    auto = julia_ok)
  if (identical(backend_req, "julia") && needs_julia && !julia_ok) {
    decision_required(
      reason = "julia_unavailable",
      message = "You requested the Julia backend, but no julia was detected in the current environment (mec.py should inject resources/julia/bin).",
      options = list(
        list(id = "use_r_backend", label = "Switch to microeco's R implementation (results may differ from the GUI)",
             patch = list(network_backend = "r")),
        list(id = "install_julia", label = "Stop for now; I will install / repair MecoToolkit's Julia runtime", patch = list())
      ),
      gui_module = "mod_network",
      extra = list(julia_available = julia_ok, network_method = method))
  }

  # NetCoMi only serves the R fallback; the hint must name the current method, not hardcode sparcc/gcoda
  netcomi_hint <- function() {
    paste0(
      "The R fallback path requires NetCoMi (not on CRAN: github.com/stefpeschel/NetCoMi).",
      if (identical(method, "COR")) sprintf(" The R implementation of cor_method=%s goes through NetCoMi.", cor_method) else "",
      " The GUI's primary path is Julia: sparcc uses the SparCC package, spearman/pearson use Spearman/PearsonCor packages.",
      " Please check doctor.julia.packages, or use network_backend=\"julia\", or switch to spearman/pearson/FlashWeave.")
  }

  tn <- tryCatch(
    microeco::trans_network$new(dataset = mt,
                                cor_method = if (use_julia_net) NULL else cor_method,
                                use_sparcc_method = NULL,
                                taxa_level = taxa_level, filter_thres = filter_thres,
                                nThreads = 1),
    error = function(e) {
      msg <- conditionMessage(e)
      # On the R fallback path, sparcc needs NetCoMi at object construction time, failing earlier than cal_network
      if (grepl("NetCoMi", msg, ignore.case = TRUE)) {
        fail("no_netcomi",
             "The R fallback for this method is implemented through NetCoMi, which is not installed.",
             netcomi_hint())
      }
      fail("network_object_failed", msg)
    })

  # ---- Julia compute branch ------------------------------------------------------
  network_prebuilt <- NULL
  julia_log <- NULL
  if (identical(method, "beemStatic")) {
    bp <- beem_prepare(tn, int_or(req_get("max_features"), 500L))
    tn <- bp$tn
    if (length(bp$notes)) warnings <- c(warnings, bp$notes)
  }
  if (identical(method, "COR") && use_julia_net) {
    jr <- network_cor_julia(
      tn, cor_method, file.path(outdir, paste0(cor_method, "_cor_p")),
      list(iter = sparcc_iter, boot = sparcc_boot, perm = sparcc_perm,
           th = sparcc_th, xiter = sparcc_xiter, threads = net_threads))
    if (!jr$ok) {
      jl_err <- grep("^ERROR|^ArgumentError|^LoadError", jr$tail, value = TRUE)
      decision_required(
        reason = "julia_network_failed",
        message = sprintf("Julia's %s computation failed (exit %s)%s; the GUI also errors here and does not switch methods silently.",
                          cor_method, jr$status,
                          if (length(jl_err)) paste0("：", jl_err[1]) else ""),
        options = list(
          list(id = "use_r_backend",
               label = "Switch to microeco's R implementation (results may differ from the GUI)",
               patch = list(network_backend = "r")),
          list(id = "use_other_method", label = "Switch to FlashWeave / SpiecEasi / beemStatic",
               patch = list(network_method = "SpiecEasi")),
          list(id = "stop", label = "Stop for now; I will check the Julia environment", patch = list())
        ),
        gui_module = "mod_network",
        extra = list(julia_log = jr$log, julia_log_tail = jr$tail,
                     network_method = method, cor_method = cor_method))
    }
    tn$res_cor_p <- list(cor = jr$cor, p = jr$p)
    julia_log <- jr$log
  } else if (identical(method, "SpiecEasi") && use_julia_net) {
    sr <- network_spieceasi_julia(
      tn, file.path(outdir, "spieceasi_res"),
      est_method = as.character(req_get("spiecEasi_method") %||% "glasso")[1],
      n_threads = spiec_threads)
    if (!sr$ok) {
      decision_required(
        reason = "julia_network_failed",
        message = if (!is.null(sr$message) && nzchar(sr$message)) {
          paste0("Julia's SpiecEasi computation failed: ", sr$message)
        } else {
          sprintf("Julia's SpiecEasi computation failed (exit %s).", sr$status)
        },
        options = list(
          list(id = "use_r_backend", label = "Switch to microeco's R version of SpiecEasi (may be much slower)",
               patch = list(network_backend = "r")),
          list(id = "stop", label = "Stop for now; I will check the Julia environment", patch = list())
        ),
        gui_module = "mod_network",
        extra = list(julia_log = sr$log, julia_log_tail = sr$tail,
                     message_detail = sr$message))
    }
    if (isTRUE(sr$empty)) {
      fail("network_no_edge",
           "SpiecEasi finished but produced an empty graph.",
           paste0("Try spiecEasi_method=\"mb\", or lower preprocess(filter_thres) to keep more taxa."),
           list(julia_log = sr$log, julia_log_tail = sr$tail))
    }
    network_prebuilt <- net_postprocess(sr$network, tn, taxa_level,
                                        add_taxa_name = net_add_taxa,
                                        delete_unlinked = net_delete_unlinked)
    julia_log <- sr$log
  } else if (identical(method, "beemStatic") && use_julia_net) {
    br <- network_beemstatic_julia(
      tn, file.path(outdir, "beemstatic_res"),
      t_strength = num_or(req_get("beemStatic_t_strength"), 0.01),
      n_threads = beem_threads)
    if (!br$ok) {
      decision_required(
        reason = "julia_network_failed",
        message = if (!is.null(br$message) && nzchar(br$message)) {
          paste0("Julia's beemStatic computation failed: ", br$message)
        } else {
          sprintf("Julia's beemStatic computation failed (exit %s).", br$status)
        },
        options = list(
          list(id = "use_r_backend", label = "Switch to microeco's R version of beemStatic",
               patch = list(network_backend = "r")),
          list(id = "use_SpiecEasi", label = "Switch to SpiecEasi",
               patch = list(network_method = "SpiecEasi")),
          list(id = "stop", label = "Stop for now", patch = list())
        ),
        gui_module = "mod_network",
        extra = list(julia_log = br$log, julia_log_tail = br$tail,
                     message_detail = br$message))
    }
    if (isTRUE(br$empty)) {
      fail("network_no_edge",
           "beemStatic produced an empty graph.",
           "Lower beemStatic_t_strength, or preprocess(filter_thres) first.",
           list(julia_log = br$log, julia_log_tail = br$tail))
    }
    network_prebuilt <- net_postprocess(br$network, tn, taxa_level,
                                        add_taxa_name = net_add_taxa,
                                        delete_unlinked = net_delete_unlinked)
    julia_log <- br$log
  }

  # The GUI passes add_taxa_name / delete_unlinked_nodes for all methods (default Phylum / TRUE)
  args <- list(network_method = method,
               add_taxa_name = net_add_taxa,
               delete_unlinked_nodes = net_delete_unlinked)
  if (identical(method, "COR")) {
    args$COR_p_thres <- p_thres
    args$COR_cut <- cor_cut
    args$COR_p_adjust <- padj
    args$COR_weight <- TRUE
  }
  if (identical(method, "SpiecEasi")) {
    args$SpiecEasi_method <- as.character(req_get("spiecEasi_method") %||% "glasso")
  }
  if (identical(method, "FlashWeave")) {
    tmp <- file.path(outdir, "flashweave_tmp")
    dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
    args$FlashWeave_tempdir <- tmp
    args$FlashWeave_meta_data <- FALSE
    args$FlashWeave_other_para <- fw_para
  }
  # microeco's FlashWeave branch does not check Julia's exit code; failure only shows as "cannot read GML".
  # Here we catch the exception ourselves and retrieve the Julia log, translating it into an actionable error.
  build_err <- NULL
  if (!is.null(network_prebuilt)) {
    tn$res_network <- network_prebuilt
  } else {
    tryCatch(do.call(tn$cal_network, args),
             error = function(e) build_err <<- conditionMessage(e))
  }
  if (!is.null(build_err)) {
    extra <- list(original_error = build_err, n_samples = n_s,
                  network_method = method, network_method_requested = method_raw,
                  cor_method = if (identical(method, "COR")) cor_method else NULL)
    no_edge <- grepl("No edge found|no edges", build_err, ignore.case = TRUE)
    if (identical(method, "FlashWeave")) {
      gml <- file.path(outdir, "flashweave_tmp", "network_FlashWeave.gml")
      # Julia ran successfully (GML exists) but there are no edges: this is a result, not a crash.
      if (no_edge && file.exists(gml)) {
        fail("network_no_edge",
             "FlashWeave finished but produced no edge under the current thresholds.",
             paste0("Most common fix: relax the inference with flashweave_other_para=\"alpha=0.05,max_k=2\" ",
                    "(GUI default alpha=0.01 is strict on small samples). Also try sensitive=false, ",
                    "or lower preprocess(filter_thres). Zero edges is a valid result - report it, do not switch engines."),
             c(extra, list(flashweave_other_para = fw_para)))
      }
      cap <- fw_capture(file.path(outdir, "flashweave_tmp"), outdir)
      cls <- fw_classify(cap$log)
      if (!is.null(cls)) {
        # A Julia-side failure likewise does not switch methods automatically: give the user options
        decision_required(
          reason = cls$code,
          message = paste0(cls$message, " (the GUI does not substitute automatically)"),
          options = list(
            list(id = "use_COR_spearman", label = "Switch to COR (spearman)",
                 patch = list(network_method = "COR", cor_method = "spearman")),
            list(id = "use_SpiecEasi", label = "Switch to SpiecEasi",
                 patch = list(network_method = "SpiecEasi")),
            list(id = "retry_flashweave_relaxed",
                 label = "Keep FlashWeave but relax parameters (alpha=0.05,max_k=2)",
                 patch = list(network_method = "FlashWeave",
                              flashweave_other_para = "alpha=0.05,max_k=2"))
          ),
          gui_module = "mod_network",
          extra = c(extra, list(julia_log = cap$path, julia_log_tail = cap$log,
                                flashweave_other_para = fw_para, hint = cls$hint)))
      }
      fail("network_build_failed", build_err,
           "FlashWeave failed before writing a usable GML; see julia_log for the full Julia output.",
           c(extra, list(julia_log = cap$path, julia_log_tail = cap$log,
                         flashweave_other_para = fw_para)))
    }
    # beemStatic uses parallel::makeCluster internally; it may fail to start in restricted environments / behind a firewall
    if (grepl("Cluster setup failed|failed to connect|error reading from connection|makeCluster", build_err, ignore.case = TRUE)) {
      fail("beemstatic_cluster_failed", build_err,
           paste0("beemStatic needs a working parallel cluster. Run it outside restricted sandboxes ",
                  "(no firewall blocking localhost), or use COR / SpiecEasi / FlashWeave instead."),
           extra)
    }
    if (grepl('could not find function "infer"|could not find function .infer.', build_err)) {
      fail("beemstatic_internal_error", build_err,
           paste0("The installed beemStatic build does not expose its internal infer(); this is a package-level ",
                  "incompatibility, not a parameter problem. Use COR / SpiecEasi / FlashWeave instead."),
           extra)
    }
    # sparcc / gcoda go through NetCoMi; when the package is missing, microeco only throws "NetCoMi package is not installed"
    if (grepl("NetCoMi", build_err, ignore.case = TRUE)) {
      fail("no_netcomi",
           "This network method is implemented through NetCoMi, which is not installed.",
           paste0("sparcc / gcoda need NetCoMi (not on CRAN: github.com/stefpeschel/NetCoMi). ",
                  "Alternatives that work out of the box: COR with cor_method=spearman/pearson, ",
                  "or FlashWeave via Julia."),
           extra)
    }
    if (no_edge || grepl("not significant|smaller than the threshold", build_err)) {
      hint <- switch(method,
        COR = paste0("No edge passed both thresholds. Lower cor_cut and/or raise p_thres, ",
                     "or run preprocess(filter_thres=0.001~0.01) first to drop rare taxa."),
        SpiecEasi = paste0("SpiecEasi produced an empty graph. Try spiecEasi_method=\"mb\", ",
                           "or lower preprocess(filter_thres) to keep more taxa."),
        beemStatic = paste0("beemStatic produced an empty graph. Lower beemStatic_t_strength, ",
                            "or preprocess(filter_thres) first."),
        "No edge found under the current parameters; relax the method-specific thresholds or preprocess first.")
      fail("network_no_edge", build_err, hint, extra)
    }
    fail("network_build_failed", build_err, NULL, extra)
  }

  written <- character()
  # Export directly from the igraph object: get_node_table()'s return structure varies with the microeco version,
  # while res_network is always an igraph, which is the most robust
  nodes <- NULL; edges <- NULL
  g <- tryCatch(tn$res_network, error = function(e) NULL)
  if (inherits(g, "igraph") && requireNamespace("igraph", quietly = TRUE)) {
    nodes <- tryCatch(as.data.frame(igraph::as_data_frame(g, what = "vertices")),
                      error = function(e) NULL)
    edges <- tryCatch(as.data.frame(igraph::as_data_frame(g, what = "edges")),
                      error = function(e) NULL)
  }
  if (is.null(nodes)) {
    v <- tryCatch(tn$get_node_table(), error = function(e) NULL)
    if (is.data.frame(v)) nodes <- v
  }
  if (is.null(edges)) {
    v <- tryCatch(tn$get_edge_table(), error = function(e) NULL)
    if (is.data.frame(v)) edges <- v
  }
  if (!is.null(nodes) && !nrow(nodes)) nodes <- NULL
  if (!is.null(edges) && !nrow(edges)) edges <- NULL
  if (!is.null(nodes)) written <- c(written, save_csv(nodes, file.path(outdir, "network_nodes.csv")))
  if (!is.null(edges)) written <- c(written, save_csv(edges, file.path(outdir, "network_edges.csv")))

  attrs <- tryCatch({ tn$cal_network_attr(); as.data.frame(tn$res_network_attr) },
                    error = function(e) NULL)
  if (!is.null(attrs)) written <- c(written, save_csv(attrs, file.path(outdir, "network_attr.csv")))

  # Module detection algorithms: the GUI has 9 options (mod_network.r module_method), defaulting to igraph's fast_greedy
  module_method <- as.character(req_get("module_method") %||% "cluster_fast_greedy")[1]
  modules <- tryCatch({
    tn$cal_module(method = module_method)
    as.data.frame(tn$res_module)
  }, error = function(e) {
    warnings <<- c(warnings, sprintf("network_modules_failed: %s", conditionMessage(e)))
    NULL
  })
  if (is.null(modules) || nrow(modules) == 0L || ncol(modules) == 0L) {
    warnings <- c(warnings, "network_modules_empty: cal_module produced no modules (too few nodes/edges for community detection)")
  } else {
    written <- c(written, save_csv(modules, file.path(outdir, "network_modules.csv")))
  }

  # plot_network() draws directly to the current device and returns NULL (base graphics),
  # ggsave cannot obtain an object; a headless environment must open a png device explicitly
  net_png <- file.path(outdir, "network.png")
  ok_png <- FALSE
  tryCatch({
    grDevices::png(net_png, width = 9, height = 7, units = "in", res = 300)
    tn$plot_network()
    grDevices::dev.off()
    ok_png <- file.exists(net_png) && file.size(net_png) > 0
  }, error = function(e) {
    if (grDevices::dev.cur() > 1L) try(grDevices::dev.off(), silent = TRUE)
  })
  if (ok_png) written <- c(written, net_png)
  if (!length(written)) fail("network_empty", "network produced no output")

  backend <- if (identical(method, "FlashWeave")) "julia" else if (use_julia_net) "julia" else "r"
  note <- NULL
  degraded <- !is.null(fell_back_from)
  if (needs_julia && !use_julia_net) {
    # The user explicitly chose R, or Julia is absent from the environment: the GUI would use Julia for this method,
    # so this must be marked as degraded and must not be claimed equivalent to the GUI.
    degraded <- TRUE
    warnings <- c(warnings, sprintf(
      "network_backend: the GUI prefers Julia for this method (%s), but this run actually used microeco's R implementation, so results may differ.",
      if (identical(method, "COR")) cor_method else method))
  }

  emit(list(ok = TRUE, tool = "network", dataset = x$path, files = written,
            network_method = method, network_method_requested = method_raw,
            cor_method = if (identical(method, "COR")) cor_method else NULL,
            taxa_level = taxa_level, backend = backend, julia_available = julia_ok,
            julia_used = if (use_julia_net) {
              if (identical(method, "COR")) cor_method else method
            } else NULL,
            julia_log = julia_log,
            module_method = module_method, n_samples = n_s,
            flashweave_other_para = if (identical(method, "FlashWeave")) fw_para else NULL,
            # Structured degradation marker: callers can tell which path actually ran without parsing warnings
            degraded = degraded,
            degraded_from = fell_back_from,
            n_nodes = if (!is.null(nodes)) nrow(nodes) else NA,
            n_edges = if (!is.null(edges)) nrow(edges) else NA,
            attr = if (!is.null(attrs)) head_df(attrs) else NULL,
            warnings = if (length(warnings)) warnings else NULL,
            note = note,
            code = if (identical(method, "COR") && use_julia_net) {
              sprintf(paste0(
                'tn <- microeco::trans_network$new(dataset = mt, cor_method = NULL, taxa_level = "%s")\n',
                '# %s correlation coefficients computed by the Julia package (same implementation as the MecoToolkit GUI), results written to tn$res_cor_p\n',
                'tn$cal_network(network_method = "COR", COR_p_thres = %s, COR_cut = %s, COR_p_adjust = "%s")\n'),
                taxa_level, cor_method, p_thres, cor_cut, padj)
            } else if (identical(method, "COR")) {
              sprintf('tn <- microeco::trans_network$new(dataset = mt, cor_method = "%s", taxa_level = "%s")\ntn$cal_network(network_method = "COR", COR_p_thres = %s, COR_cut = %s, COR_p_adjust = "%s")\n',
                      cor_method, taxa_level, p_thres, cor_cut, padj)
            } else {
              sprintf('tn <- microeco::trans_network$new(dataset = mt, taxa_level = "%s")\ntn$cal_network(network_method = "%s"%s)\n',
                      taxa_level, method,
                      if (identical(method, "FlashWeave")) sprintf(', FlashWeave_other_para = "%s"', fw_para) else "")
            }))
}

# ---- null model ---

# Julia backend availability: same judgment as the GUI (including nm_julia_backend's package-level probe and global switch)
nullmodel_julia_ok <- function() {
  forced <- getOption("microecoshiny.nullmodel.engine",
                      Sys.getenv("MICROECOSHINY_NULLMODEL_ENGINE", ""))
  if (identical(forced, "r")) return(FALSE)
  be <- tryCatch(microecoshiny:::nm_julia_backend(), error = function(e) NULL)
  isTRUE(be$ok)
}

nm_tmpdir <- function(tag) {
  d <- file.path(tempdir(), sprintf("nm_julia_%s_%s", tag, format(Sys.time(), "%Y%m%d%H%M%S")))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

do_nullmodel <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  # The GUI's null_filter_thres defaults to 0.00001 (mod_nullmodel.r:164)
  filter_thres <- num_or(req_get("filter_thres"), 0.00001)
  # GUI defaults by metric: betaMPD/betaNTI = 1000, NRI/NTI = 999.
  # An explicit runs value from the user overrides uniformly.
  runs_req <- req_get("runs")
  runs_default_for <- function(metric) if (metric %in% c("NRI", "NTI")) 999L else 1000L
  runs_for <- function(metric) {
    if (is.null(runs_req)) runs_default_for(metric) else int_or(runs_req, runs_default_for(metric))
  }
  seed <- int_or(req_get("seed"), 123L)
  which <- as_chr(req_get("metrics"))
  if (!length(which)) which <- c("betaNTI", "NST", "Cscore")

  # Correspondence with microeco (easily confused, see references/params.md):
  #   betaNTI = SES of cal_ses_betamntd; betaMPD = SES of cal_ses_betampd
  known <- c("betaNTI", "betaMPD", "NST", "Cscore", "NRI", "NTI")
  bad <- setdiff(which, known)
  if (length(bad)) {
    fail("bad_metric", paste(bad, collapse = ", "),
         paste0("Available: ", paste(known, collapse = ", ")))
  }

  # Null-model algorithms: the GUI has 7 null_model_opts, defaulting to taxa.labels
  null_model_opts <- c("taxa.labels", "richness", "frequency",
                       "sample.pool", "phylogeny.pool", "independentswap", "trialswap")
  null_model <- as.character(req_get("null_model") %||% "taxa.labels")[1]
  if (!null_model %in% null_model_opts) {
    fail("bad_null_model", sprintf("unknown null_model: %s", null_model),
         paste0("Available: ", paste(null_model_opts, collapse = " / ")))
  }
  # Weighting switch: in the GUI, betaNTI/betaMPD default to TRUE and NRI/NTI to FALSE.
  # An explicit req_get("weighted") overrides uniformly.
  weighted_for <- function(metric) {
    dflt <- metric %in% c("betaNTI", "betaMPD")
    if (is.null(req_get("weighted"))) dflt else bool_or(req_get("weighted"), dflt)
  }
  iterations <- int_or(req_get("iterations"), 1000L)
  nthreads <- int_or(req_get("nthreads"), 1L)   # GUI default nworker = 1

  # Phylogenetic metrics require a tree: intercept early rather than letting the user get "no null-model metric succeeded"
  phylo_metrics <- intersect(which, c("betaNTI", "betaMPD", "NRI", "NTI"))
  has_tree_mt <- !is.null(tryCatch(mt$phylo_tree, error = function(e) NULL))
  if (length(phylo_metrics) && !has_tree_mt) {
    tree_free <- intersect(which, c("NST", "Cscore"))
    opts <- list(
      list(id = "use_tree_free", label = "Run only NST / Cscore, which need no tree",
           patch = list(metrics = if (length(tree_free)) tree_free else c("NST", "Cscore"))),
      list(id = "add_tree", label = "I will add the phylogenetic tree before running (include .nwk / QIIME2 tree at import)", patch = list())
    )
    decision_required(
      reason = "no_tree",
      message = sprintf("%s requires a phylogenetic tree but the dataset has no phylo_tree; the GUI does not silently skip these metrics.",
                        paste(phylo_metrics, collapse = ", ")),
      options = opts,
      gui_module = "mod_nullmodel")
  }

  group <- NULL; sel <- NULL
  if (!is.null(req_get("group")) && nzchar(as.character(req_get("group"))[1])) {
    group <- group_pick(mt, req_get("group"))
    levels_g <- unique(as.character(mt$sample_table[[group]]))
    levels_g <- levels_g[!is.na(levels_g)]
    sel <- as.character(req_get("select_group") %||% levels_g[1])
    if (!sel %in% levels_g) fail("bad_select_group", sprintf("'%s' is not a level of %s", sel, group))
  }

  tnm <- tryCatch({
    if (is.null(group)) {
      microeco::trans_nullmodel$new(dataset = mt, filter_thres = filter_thres)
    } else {
      microeco::trans_nullmodel$new(dataset = mt, group = group,
                                    select_group = sel, filter_thres = filter_thres)
    }
  }, error = function(e) fail("nullmodel_object_failed", conditionMessage(e)))

  # Backend selection matches the GUI: the GUI uses nm_use_julia() (Julia if the probe passes, otherwise R+iCAMP).
  # The skill allows explicit engine=julia/r, but **does not allow** silently switching to R after a Julia failure.
  engine <- as.character(req_get("engine") %||% "auto")[1]
  if (!engine %in% c("auto", "julia", "r")) {
    decision_required(reason = "bad_engine",
                      message = sprintf("unknown engine: %s", engine),
                      options = list(
                        list(id = "use_auto", label = "auto (GUI rule: Julia if available, otherwise R)", patch = list(engine = "auto")),
                        list(id = "use_julia", label = "Force Julia", patch = list(engine = "julia")),
                        list(id = "use_r", label = "Force R (the GUI's R branch, via iCAMP)", patch = list(engine = "r"))),
                      gui_module = "mod_nullmodel")
  }
  julia_ok_nm <- nullmodel_julia_ok()
  has_tree_tnm <- !is.null(tryCatch(tnm$data_tree, error = function(e) NULL))
  if (identical(engine, "julia") && !julia_ok_nm) {
    decision_required(reason = "julia_unavailable",
                      message = "The Julia backend was explicitly requested, but no usable Julia was detected; the GUI would mark that backend unavailable rather than switching to R automatically.",
                      options = list(
                        list(id = "use_r", label = "Switch to the R backend (the GUI's R branch)", patch = list(engine = "r")),
                        list(id = "use_auto", label = "Switch to auto (judge by GUI rules)", patch = list(engine = "auto"))),
                      gui_module = "mod_nullmodel",
                      extra = list(julia_available = julia_ok_nm))
  }
  use_julia <- switch(engine,
    julia = julia_ok_nm && has_tree_tnm,
    r = FALSE,
    auto = julia_ok_nm && has_tree_tnm)
  written <- character()
  # backend must reflect how it actually ran, not be fixed by an early judgment
  used_julia <- character()   # metrics that actually succeeded via Julia
  used_r <- character()       # metrics actually produced by R
  julia_failed <- FALSE
  out <- list(ok = TRUE, tool = "nullmodel", dataset = x$path,
              group = group, select_group = sel, metrics = which,
              null_model = null_model, engine = engine, nthreads = nthreads, iterations = iterations,
              backend = NULL, warnings = NULL)

  # SES value column: NRI/NTI are sample-level tables, so take only the metric column (the runs column always equals runs and cannot be used as a sentinel)
  ses_values <- function(d, nm) {
    if (nm %in% c("NRI", "NTI")) {
      col <- intersect(c(nm, "SES"), colnames(d))
      if (!length(col)) col <- utils::tail(colnames(d), 1)
      return(suppressWarnings(as.numeric(d[[col[1]]])))
    }
    suppressWarnings(as.numeric(as.matrix(d)))
  }
  metric_state <- list()

  save_one <- function(d, nm, label, src = "r") {
    if (is.null(d) || !nrow(d)) return(NULL)
    # Row names are sample IDs / row labels; losing them breaks the mapping (NRI is sample-level, so losing row names means losing the answer)
    p <- save_csv(d, file.path(outdir, sprintf("nullmodel_%s.csv", nm)), rn = TRUE)
    written <<- c(written, p)
    out[[label]] <<- head_df(d)
    if (identical(src, "julia")) used_julia <<- c(used_julia, nm) else used_r <<- c(used_r, nm)

    v <- ses_values(d, nm)
    n_finite <- sum(!is.na(v))
    n_total <- length(v)
    metric_state[[nm]] <<- list(finite = n_finite, total = n_total)
    if (n_total > 0 && n_finite == 0) {
      out$warnings <<- warn_push(out$warnings, sprintf(
        "%s: all values are NA - the data has no variation for this metric (e.g. every taxon occurs in every sample); check filter_thres or the dataset", nm))
    } else if (n_total > 0 && n_finite / n_total < 0.5) {
      out$warnings <<- warn_push(out$warnings, sprintf(
        "%s: %.0f%% of values are NA", nm, 100 * (1 - n_finite / n_total)))
    }
    p
  }

  # NST's res_NST is a list (index.pair/index.grp/...), not a data.frame;
  # write each table individually, using index.pair as the main table (that is what the GUI displays).
  save_nst_tables <- function(res) {
    keys <- c("index.pair", "index.grp", "index.pair.grp", "index.between")
    main <- NULL
    for (key in keys) {
      d <- tryCatch(res[[key]], error = function(e) NULL)
      if (is.null(d) || !is.data.frame(d) || !nrow(d)) next
      p <- save_csv(d, file.path(outdir, sprintf("nullmodel_NST_%s.csv", gsub("\\.", "_", key))), rn = TRUE)
      written <<- c(written, p)
      if (is.null(main)) main <- d
    }
    if (is.null(main)) fail("nst_empty", "cal_NST returned no index.pair / index.grp table")
    main
  }

  # --- betaNTI (SES based on MNTD): Julia first ---
  if ("betaNTI" %in% which) {
    r <- NULL; src <- "r"
    if (use_julia) {
      d <- nm_tmpdir("betamntd")
      on.exit(unlink(d, recursive = TRUE, force = TRUE), add = TRUE)
      r <- tryCatch({
        jr <- microecoshiny:::nm_julia_ses(
          comm = tnm$data_comm, tree = tnm$data_tree, stat = "betamntd",
          model = null_model, runs = runs_for("betaNTI"), weighted = weighted_for("betaNTI"),
          exclude_conspecifics = FALSE, iterations = iterations,
          seed = seed, nthreads = nthreads, dir = d)
        as.data.frame(jr$ses)
      }, error = function(e) {
        julia_failed <<- TRUE
        if (!bool_or(req_get("allow_fallback"), FALSE)) {
          decision_required(
            reason = "julia_metric_failed",
            message = paste0("Julia backend failed to run betaNTI: ", conditionMessage(e),
                             ". The GUI does not switch to the R backend automatically; please decide."),
            options = list(
              list(id = "use_r_engine", label = "Rerun with the R backend (results come from iCAMP/microeco, not Julia)",
                   patch = list(engine = "r")),
              list(id = "retry_smaller_runs", label = "Retry Julia with a smaller runs value",
                   patch = list(runs = 199L)),
              list(id = "allow_fallback", label = "Allow an automatic downgrade to R this time",
                   patch = list(allow_fallback = TRUE))
            ),
            gui_module = "mod_nullmodel")
        }
        out$warnings <<- warn_push(out$warnings, paste0("julia_betaNTI_failed: ", conditionMessage(e)))
        NULL
      })
      if (!is.null(r)) src <- "julia"
    }
    if (is.null(r)) {
      icamp_dir <- nm_tmpdir("icamp")
      on.exit(unlink(icamp_dir, recursive = TRUE, force = TRUE), add = TRUE)
      r <- tryCatch({
        # Aligned item by item with mod_nullmodel.r's R branch: set the RNG first, then pass iCAMP and nworker
        set.seed(seed)
        tnm$cal_ses_betamntd(runs = runs_for("betaNTI"), null.model = null_model,
                             abundance.weighted = weighted_for("betaNTI"),
                             exclude.conspecifics = FALSE,
                             use_iCAMP = TRUE, iCAMP_tempdir = icamp_dir,
                             nworker = nthreads)
        as.data.frame(tnm$res_ses_betamntd) },
                    error = function(e) { out$warnings <<- warn_push(out$warnings, conditionMessage(e)); NULL })
    }
    save_one(r, "betaNTI", "betaNTI", src = src)
  }

  # --- betaMPD (SES based on MPD): Julia first ---
  if ("betaMPD" %in% which) {
    r <- NULL; src <- "r"
    if (use_julia) {
      d <- nm_tmpdir("betampd")
      on.exit(unlink(d, recursive = TRUE, force = TRUE), add = TRUE)
      r <- tryCatch({
        jr <- microecoshiny:::nm_julia_ses(
          comm = tnm$data_comm, tree = tnm$data_tree, stat = "betampd",
          model = null_model, runs = runs_for("betaMPD"), weighted = weighted_for("betaMPD"),
          exclude_conspecifics = FALSE, iterations = iterations,
          seed = seed, nthreads = nthreads, dir = d)
        as.data.frame(jr$ses)
      }, error = function(e) {
        julia_failed <<- TRUE
        if (!bool_or(req_get("allow_fallback"), FALSE)) {
          decision_required(
            reason = "julia_metric_failed",
            message = paste0("Julia backend failed to run betaMPD: ", conditionMessage(e),
                             ". The GUI does not switch to the R backend automatically; please decide."),
            options = list(
              list(id = "use_r_engine", label = "Rerun with the R backend (results come from iCAMP/microeco, not Julia)",
                   patch = list(engine = "r")),
              list(id = "retry_smaller_runs", label = "Retry Julia with a smaller runs value",
                   patch = list(runs = 199L)),
              list(id = "allow_fallback", label = "Allow an automatic downgrade to R this time",
                   patch = list(allow_fallback = TRUE))
            ),
            gui_module = "mod_nullmodel")
        }
        out$warnings <<- warn_push(out$warnings, paste0("julia_betaMPD_failed: ", conditionMessage(e)))
        NULL
      })
      if (!is.null(r)) src <- "julia"
    }
    if (is.null(r)) {
      r <- tryCatch({
        set.seed(seed)
        tnm$cal_ses_betampd(runs = runs_for("betaMPD"), null.model = null_model,
                            abundance.weighted = weighted_for("betaMPD"))
        as.data.frame(tnm$res_ses_betampd) },
                    error = function(e) { out$warnings <<- warn_push(out$warnings, conditionMessage(e)); NULL })
    }
    save_one(r, "betaMPD", "betaMPD", src = src)
  }

  # --- NRI / NTI: Julia first (single-sample SES); NRI and NTI must each be written to disk ---
  for (pair in list(list(metric = "NRI", stat = "mpd"), list(metric = "NTI", stat = "mntd"))) {
    if (!pair$metric %in% which) next
    r <- NULL; src <- "r"
    if (use_julia) {
      d <- nm_tmpdir(pair$stat)
      on.exit(unlink(d, recursive = TRUE, force = TRUE), add = TRUE)
      r <- tryCatch(
        as.data.frame(microecoshiny:::nm_julia_alpha(
          comm = tnm$data_comm, tree = tnm$data_tree, stat = pair$stat,
          model = null_model, runs = runs_for(pair$metric), weighted = weighted_for(pair$metric),
          iterations = iterations, seed = seed, nthreads = nthreads, dir = d)),
        error = function(e) {
          julia_failed <<- TRUE
          if (!bool_or(req_get("allow_fallback"), FALSE)) {
            decision_required(
              reason = "julia_metric_failed",
              message = paste0("Julia backend run of ", pair$metric, " failed: ", conditionMessage(e),
                               ". The GUI does not switch to the R backend automatically; please decide."),
              options = list(
                list(id = "use_r_engine", label = "Rerun with the R backend (results come from microeco/iCAMP, not Julia)",
                     patch = list(engine = "r")),
                list(id = "retry_smaller_runs", label = "Retry Julia with a smaller runs value",
                     patch = list(runs = 199L)),
                list(id = "allow_fallback", label = "Allow an automatic downgrade to R this time",
                     patch = list(allow_fallback = TRUE))
              ),
              gui_module = "mod_nullmodel",
              extra = list(metric = pair$metric))
          }
          out$warnings <<- warn_push(out$warnings, paste0("julia_", pair$metric, "_failed: ", conditionMessage(e)))
          NULL
        })
      if (!is.null(r)) src <- "julia"
    }
    if (is.null(r)) {
      r <- tryCatch({
        set.seed(seed)
        if (identical(pair$metric, "NRI")) {
          tnm$cal_NRI(null.model = null_model, abundance.weighted = weighted_for("NRI"), runs = runs_for("NRI"))
          as.data.frame(tnm$res_NRI)
        } else {
          tnm$cal_NTI(null.model = null_model, abundance.weighted = weighted_for("NTI"), runs = runs_for("NTI"))
          as.data.frame(tnm$res_NTI)
        }
      }, error = function(e) { out$warnings <<- warn_push(out$warnings, conditionMessage(e)); NULL })
    }
    save_one(r, pair$metric, pair$metric, src = src)
  }

  # --- NST / Cscore: microeco R implementation, no Julia backend ---
  if ("NST" %in% which) {
    # cal_NST's method is match.arg(c("tNST","pNST")), not a distance measure name; pNST requires a tree
    nst_method <- as.character(req_get("nst_method") %||% "tNST")[1]
    if (!nst_method %in% c("tNST", "pNST")) {
      decision_required(reason = "bad_nst_method",
                        message = sprintf("nst_method accepts only tNST / pNST; received: %s", nst_method),
                        options = list(list(id = "use_tNST", label = "Switch to tNST", patch = list(nst_method = "tNST")),
                                       list(id = "use_pNST", label = "Switch to pNST (requires a phylogenetic tree)", patch = list(nst_method = "pNST"))),
                        gui_module = "mod_nullmodel")
    }
    if (identical(nst_method, "pNST") && is.null(tryCatch(tnm$data_tree, error = function(e) NULL))) {
      decision_required(reason = "pNST_needs_tree",
                        message = "pNST requires a phylogenetic tree but the dataset has no phylo_tree; the GUI marks pNST unavailable rather than switching to tNST automatically.",
                        options = list(list(id = "use_tNST", label = "Switch to tNST", patch = list(nst_method = "tNST")),
                                       list(id = "add_tree", label = "I will add the phylogenetic tree before running (include .nwk at import)", patch = list())),
                        gui_module = "mod_nullmodel")
    }
    nst_test_method <- as.character(req_get("nst_test_method") %||% "")[1]
    if (nzchar(nst_test_method)) {
      if (is.null(group)) {
        decision_required(
          reason = "nst_test_needs_group",
          message = "The NST significance test (nst.boot / nst.panova) requires a grouping column; the current request has no group.",
          options = list(
            list(id = "drop_nst_test", label = "Skip the significance test and output only NST", patch = list(nst_test_method = NULL)),
            list(id = "provide_group", label = "I will add group and resend", patch = list())
          ),
          gui_module = "mod_nullmodel")
      }
      test_rand <- int_or(req_get("nst_test_rand"), 999L)
      test_ses <- bool_or(req_get("nst_test_ses"), FALSE)
      test_rc <- bool_or(req_get("nst_test_rc"), FALSE)
      tryCatch({
        tnm$cal_NST(method = nst_method, group = group,
                    output.rand = TRUE, rand = test_rand)
      }, error = function(e) fail("nst_failed", conditionMessage(e)))
      nst_main <- save_nst_tables(tnm$res_NST)
      out$NST <- head_df(nst_main)
      test <- tryCatch(
        tnm$cal_NST_test(method = nst_test_method, rand = test_rand,
                         SES = test_ses, RC = test_rc),
        error = function(e) fail("nst_test_failed", conditionMessage(e)))
      test_df <- if (is.list(test) && !is.null(test$compare)) {
        as.data.frame(test$compare)
      } else if (is.list(test) && !is.null(test$summary)) {
        # In the current microeco, nst.boot has compare=NULL and the summary table is in summary;
        # a direct as.data.frame(list(summary=..., compare=NULL)) raises a row-count mismatch.
        as.data.frame(test$summary)
      } else {
        as.data.frame(test)
      }
      if (is.null(test_df) || !nrow(test_df)) fail("nst_test_empty", "NST significance test returned no rows")
      test_csv <- save_csv(test_df, file.path(outdir, "nullmodel_NST_test.csv"))
      written <- c(written, test_csv)
      out$NST_test <- head_df(test_df)
      out$nst_test_method <- nst_test_method
      out$nst_test_rand <- test_rand
      out$nst_test_ses <- test_ses
      out$nst_test_rc <- test_rc
    } else {
      tryCatch(tnm$cal_NST(method = nst_method),
               error = function(e) fail("nst_failed", conditionMessage(e)))
      nst_main <- save_nst_tables(tnm$res_NST)
      out$NST <- head_df(nst_main)
    }
    out$nst_method <- nst_method
    # NST goes through R (save_nst_tables bypasses save_one), so register it here:
    # (1) so backend is correctly summarized as mixed (NST=R + Cscore=Julia);
    # (2) so the "all metrics degenerate" check includes NST -- otherwise Cscore
    #     returning NaN for core taxa (a normal result with normalise=TRUE) would
    #     make the whole nullmodel run look degenerate.
    used_r <- c(used_r, "NST")
    num_col <- names(nst_main)[vapply(nst_main, is.numeric, logical(1))][1]
    if (!is.na(num_col)) {
      v_nst <- nst_main[[num_col]]
      metric_state[["NST"]] <- list(finite = sum(!is.na(v_nst)), total = length(v_nst))
    }
  }
  if ("Cscore" %in% which) {
    # 2026-12-06: the GUI's C-score now uses the built-in Julia kernel (bitset + popcount,
    # memory O(p·ceil(n/64)), no more n_taxa² Cmax matrix), with **no R fallback**.
    # Same rule as the GUI: without Julia, stop and let the user decide; never silently
    # fall back to the bipartite R implementation (thousands of times slower and OOM at 30k taxa).
    if (identical(engine, "r") || !julia_ok_nm) {
      decision_required(
        reason = "cscore_needs_julia",
        message = paste0(
          "Cscore now uses the built-in Julia kernel (the GUI also has only this path and no longer uses the bipartite R implementation); ",
          "current engine=", engine, ", Julia available=", julia_ok_nm, "."),
        options = list(
          list(id = "drop_cscore", label = "Skip Cscore and run only the other metrics",
               patch = list(metrics = setdiff(which, "Cscore"))),
          list(id = "use_julia", label = "Rerun with the Julia engine (engine=julia)",
               patch = list(engine = "julia"))),
        gui_module = "mod_nullmodel",
        extra = list(julia_available = julia_ok_nm))
    }
    cscore_group <- as.character(req_get("cscore_group") %||% "")[1]
    if (nzchar(cscore_group) && !cscore_group %in% colnames(mt$sample_table)) {
      fail("bad_group", sprintf("cscore_group '%s' is not a column of sample_table", cscore_group),
           "Pass cscore_group only when you want per-group C-score; omit it for the whole dataset.")
    }
    fn <- meco_fn("nm_julia_cscore")
    if (is.null(fn)) {
      fail("runtime_incompatible",
           "the installed microecoshiny has no C-score engine (added 2026-12-06)",
           "Reinstall / update MecoToolkit so that R/fct_nullmodel_julia.r::nm_julia_cscore ships with it.")
    }
    groups <- NULL
    if (nzchar(cscore_group)) {
      st_cs <- tryCatch(tnm$sample_table, error = function(e) mt$sample_table)
      groups <- as.character(st_cs[[cscore_group]])
      comm_cs <- tnm$data_comm
      if (length(groups) != nrow(comm_cs)) {
        # After filtering, data_comm may have fewer rows than sample_table: align by row names
        groups <- as.character(mt$sample_table[rownames(comm_cs), cscore_group])
      }
      if (anyNA(groups)) {
        fail("bad_group", sprintf("cscore_group '%s' contains missing values", cscore_group),
             "The GUI also blocks a grouping column with NA; fill it in before running.")
      }
    }
    cs_dir <- nm_tmpdir("cscore")
    on.exit(unlink(cs_dir, recursive = TRUE, force = TRUE), add = TRUE)
    v <- tryCatch(
      fn(comm = tnm$data_comm, groups = groups, normalise = TRUE, dir = cs_dir),
      error = function(e) {
        julia_failed <<- TRUE
        decision_required(
          reason = "julia_metric_failed",
          message = paste0("the built-in backend failed to compute C-score: ", conditionMessage(e),
                           ". C-score has no R fallback (nor does the GUI); please decide."),
          options = list(
            list(id = "drop_cscore", label = "Skip Cscore and keep the other metrics",
                 patch = list(metrics = setdiff(which, "Cscore"))),
            list(id = "retry_cscore", label = "Retry once unchanged", patch = list())),
          gui_module = "mod_nullmodel")
      })
    if (!is.null(v) && length(v)) {
      d <- if (length(v) == 1L) {
        data.frame(Cscore = as.numeric(v))
      } else {
        data.frame(Group = names(v), Cscore = as.numeric(v), stringsAsFactors = FALSE)
      }
      out$cscore_group <- if (nzchar(cscore_group)) cscore_group else NULL
      save_one(d, "Cscore", "Cscore", src = "julia")
    }
  }

  out$files <- written
  out$julia_metrics <- used_julia
  out$r_metrics <- used_r
  out$r_only_metrics <- intersect(which, "NST")
  # backend reflects the actual execution path: julia / r / r_fallback (Julia tried but fell back to R) / mixed
  out$backend <- if (length(used_julia) && length(used_r)) {
    "mixed"
  } else if (length(used_julia)) {
    "julia"
  } else if (julia_failed && length(used_r)) {
    "r_fallback"
  } else if (length(used_r)) {
    "r"
  } else {
    NA_character_
  }
  if (!length(written)) {
    out$ok <- FALSE; out$error <- "nullmodel_empty"
    out$message <- "no null-model metric succeeded"
    if (length(out$warnings)) out$hint <- "See warnings: the metric may need a tree, a grouping column, or less strict filter_thres."
  } else {
    # Do not report success when all metrics are degraded: all NA off the diagonal (e.g. only a zero diagonal) counts as degraded.
    # Exception: NaN from Cscore is a **legitimate result** (with normalise=TRUE, if any taxon occurs in
    # every sample the whole group becomes NaN, which is common for core taxa in real data; the GUI also
    # shows NaN directly), so it does not participate in the "all metrics degraded" check and only keeps an all-NA warning.
    nearly_empty <- function(s) s$total == 0 || (s$finite / s$total) < 0.1
    deg_states <- metric_state[setdiff(names(metric_state), "Cscore")]
    degenerate <- length(deg_states) > 0 && all(vapply(deg_states, nearly_empty, logical(1)))
    if (degenerate) {
      out$ok <- FALSE; out$error <- "nullmodel_degenerate"
      out$message <- "every requested metric returned almost only NA values"
      out$hint <- paste0("SES needs within-sample variation: if every taxon occurs in every sample, ",
                         "MNTD/MPD cannot be randomized. Check the dataset, or raise preprocess(filter_thres).")
      out$executed <- FALSE
    }
  }
  emit(out)
}
