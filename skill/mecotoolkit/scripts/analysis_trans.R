# analysis_trans.R -- transcriptome domain
# Depends on lib.R
#
# Alignment with the GUI (R/app_config.r): in module_omics, mod_trans_import/dataprep/qc/de/enrich/wgcna
# are all registered as "transcriptome"; datasets live in workspace and trans_active records the active name.
# trans_dataset.rds is used here as the equivalent representation.

load_trans <- function() {
  p <- req_get("trans_dataset") %||% req_get("dataset")
  if (is.null(p)) p <- file.path(pick_outdir(), "trans_dataset.rds")
  p <- normalizePath(as.character(p)[1], winslash = "/", mustWork = FALSE)
  if (!file.exists(p)) {
    fail("trans_dataset_not_found",
         sprintf("transcriptome dataset not found: %s", p),
         "Run import with domain=transcriptome first, or pass trans_dataset.")
  }
  mt <- tryCatch(readRDS(p), error = function(e) NULL)
  if (is.null(mt)) fail("trans_dataset_unreadable", sprintf("cannot read %s", p))
  list(mt = mt, path = p)
}

# Count matrix: the transcriptome's otu_table holds raw counts of genes × samples
trans_counts <- function(mt) {
  cnt <- tryCatch(as.matrix(mt$otu_table), error = function(e) NULL)
  if (is.null(cnt)) fail("no_count_matrix", "otu_table is not readable as a matrix")
  if (any(cnt < 0, na.rm = TRUE) || any(cnt %% 1 != 0, na.rm = TRUE)) {
    fail("not_counts", "the expression matrix is not integer counts",
         "DESeq2/edgeR need raw counts; VST/CPM-normalised values must not be passed here.")
  }
  cnt
}

trans_sample <- function(mt) {
  smp <- tryCatch(as.data.frame(mt$sample_table), error = function(e) NULL)
  if (is.null(smp) || !nrow(smp)) fail("no_sample_table", "sample_table is empty")
  smp
}

trans_summary <- function(mt) {
  s <- mt_summary(mt)
  s$n_genes <- s$n_features
  s$annotation_cols <- tryCatch(colnames(mt$tax_table), character(0), error = function(e) character(0))
  s
}

filter_lowexpr <- function(cnt, min_count = 10L, min_samples = 3L) {
  keep <- rowSums(cnt >= min_count, na.rm = TRUE) >= min_samples
  if (!any(keep)) fail("filter_too_strict",
                       sprintf("no gene passes count >= %d in at least %d samples", min_count, min_samples))
  cnt[keep, , drop = FALSE]
}

# Reuse the GUI's trans_vst_matrix(): it already switches between vst / VST based on nrow<1000.
# Do not write another fallback outside it, otherwise failures would silently switch methods and the response could not say which was used.
vst_expr <- function(cnt, smp) {
  r <- tryCatch(microecoshiny:::trans_vst_matrix(cnt, smp, blind = TRUE),
                error = function(e) fail("vst_failed", conditionMessage(e)))
  if (is.null(r$vsd_mat)) fail("vst_failed", "trans_vst_matrix() returned no matrix")
  list(mat = r$vsd_mat, method = r$method %||% NA_character_, code = r$code %||% NULL)
}

# ---- trans_qc --------------------------------------------------------------

do_trans_qc <- function() {
  x <- load_trans(); mt <- x$mt
  outdir <- pick_outdir()
  cnt <- trans_counts(mt)
  smp <- trans_sample(mt)
  group <- group_pick(mt, req_get("group"))

  cnt <- filter_lowexpr(cnt, int_or(req_get("min_count"), 10L), int_or(req_get("min_samples"), 3L))
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    fail("no_deseq2", "DESeq2 is required for VST normalisation")
  }

  vst_res <- vst_expr(cnt, smp)
  expr <- vst_res$mat

  written <- character()
  written <- c(written, save_csv(data.frame(gene_id = rownames(expr), expr, check.names = FALSE),
                                 file.path(outdir, "trans_vst_matrix.csv")))

  # Sample-level QC metrics
  qc <- data.frame(
    SampleID = colnames(cnt),
    total_counts = colSums(cnt),
    detected_genes = colSums(cnt > 0),
    Group = as.character(smp[[group]][match(colnames(cnt), rownames(smp))]),
    stringsAsFactors = FALSE
  )
  written <- c(written, save_csv(qc, file.path(outdir, "trans_qc_metrics.csv")))

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    pca <- stats::prcomp(t(expr), scale. = FALSE)
    pv <- round(100 * summary(pca)$importance[2, 1:2], 1)
    sc <- data.frame(SampleID = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                     Group = qc$Group[match(rownames(pca$x), qc$SampleID)])
    p1 <- ggplot2::ggplot(sc, ggplot2::aes(PC1, PC2, color = Group)) +
      ggplot2::geom_point(size = 2.6, alpha = 0.9) +
      ggplot2::labs(x = sprintf("PC1 (%.1f%%)", pv[1]), y = sprintf("PC2 (%.1f%%)", pv[2]),
                    title = "Sample PCA (VST)") +
      theme_mec()
    o1 <- file.path(outdir, "trans_qc_pca.png")
    tryCatch({ ggplot2::ggsave(o1, p1, width = 6, height = 4.5, dpi = 300); written <- c(written, o1) },
             error = function(e) NULL)

    d <- as.matrix(stats::dist(t(expr)))
    long <- data.frame(
      S1 = rep(rownames(d), times = ncol(d)),
      S2 = rep(colnames(d), each = nrow(d)),
      Distance = as.vector(d), stringsAsFactors = FALSE
    )
    p2 <- ggplot2::ggplot(long, ggplot2::aes(S1, S2, fill = Distance)) +
      ggplot2::geom_tile() +
      ggplot2::scale_fill_gradient(low = "white", high = "#185FA5") +
      ggplot2::labs(title = "Sample distance (VST, euclidean)") +
      theme_mec() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                     axis.title = ggplot2::element_blank())
    o2 <- file.path(outdir, "trans_qc_distance.png")
    tryCatch({ ggplot2::ggsave(o2, p2, width = 6.5, height = 5.5, dpi = 300); written <- c(written, o2) },
             error = function(e) NULL)
  }

  emit(list(ok = TRUE, tool = "trans_qc", dataset = x$path, files = written,
            n_genes_after_filter = nrow(cnt), n_samples = ncol(cnt),
            group = group, vst_method = vst_res$method,
            preview = head_df(qc),
            code = vst_res$code %||% sprintf('keep <- rowSums(cnt >= %d) >= %d\ncnt <- cnt[keep, ]\n',
                                              int_or(req_get("min_count"), 10L), int_or(req_get("min_samples"), 3L))))
}

# ---- trans_de --------------------------------------------------------------

do_trans_de <- function() {
  x <- load_trans(); mt <- x$mt
  outdir <- pick_outdir()
  cnt <- filter_lowexpr(trans_counts(mt), int_or(req_get("min_count"), 10L), int_or(req_get("min_samples"), 3L))
  smp <- trans_sample(mt)
  group <- group_pick(mt, req_get("group"))
  method <- as.character(req_get("method") %||% "DESeq2-Wald")
  alpha <- num_or(req_get("alpha"), 0.05)
  lfc <- num_or(req_get("lfc_cutoff"), 1)

  # Covariates (2026-12-17): fixed effects placed before the design variable; columns must exist and have no missing values
  covariates <- setdiff(as_chr(req_get("covariates")), group)
  miss <- setdiff(covariates, colnames(smp))
  if (length(miss)) {
    fail("bad_covariates", sprintf("covariate column(s) not in sample_table: %s", paste(miss, collapse = ", ")),
         paste0("Available columns: ", paste(colnames(smp), collapse = ", ")))
  }
  for (cv in covariates) {
    if (anyNA(smp[[cv]])) {
      fail("bad_covariates", sprintf("covariate '%s' contains missing values", cv),
           "Drop or impute missing values in that covariate before adding it to the model.")
    }
  }
  # GUI defaults to LFC shrinkage for DESeq2-Wald (lfcShrink type = "normal"); LRT does not support it
  lfc_shrink <- bool_or(req_get("lfc_shrink"), TRUE)

  levels_g <- unique(as.character(smp[[group]]))
  levels_g <- levels_g[!is.na(levels_g)]
  if (length(levels_g) < 2L) fail("bad_group", sprintf("column '%s' has fewer than 2 levels", group))
  ref_req <- as.character(req_get("ref_level") %||% "")[1]
  treat_req <- as.character(req_get("treat_level") %||% "")[1]
  if ((!nzchar(ref_req) || !nzchar(treat_req)) && length(levels_g) > 2L) {
    decision_required(
      reason = "contrast_required",
      message = sprintf("Grouping column '%s' has %d levels; the GUI requires an explicit ref_level / treat_level, and the skill will not automatically pick the first two.",
                        group, length(levels_g)),
      options = list(
        list(id = "choose_first_pair", label = sprintf("Use %s vs %s", levels_g[1], levels_g[2]),
             patch = list(ref_level = levels_g[1], treat_level = levels_g[2])),
        list(id = "provide_contrast", label = "I will specify ref_level / treat_level and resend", patch = list())
      ),
      gui_module = "mod_trans_de",
      extra = list(levels = levels_g))
  }
  ref <- if (nzchar(ref_req)) ref_req else levels_g[1]
  treat <- if (nzchar(treat_req)) treat_req else setdiff(levels_g, ref)[1]
  if (!ref %in% levels_g || !treat %in% levels_g) {
    fail("bad_contrast", sprintf("ref/treat must be levels of %s: %s", group, paste(levels_g, collapse = ", ")))
  }
  if (identical(ref, treat)) fail("bad_contrast", "ref_level and treat_level must differ")

  # Reuse the GUI's differential-expression functions (the same implementation in microecoshiny): covariates, LFC shrinkage and method details stay identical
  res <- NULL
  if (grepl("^DESeq2", method)) {
    if (!requireNamespace("DESeq2", quietly = TRUE)) fail("no_deseq2", "DESeq2 is not installed")
    test_type <- if (grepl("LRT", method)) "LRT" else "Wald"
    res <- microecoshiny:::trans_run_deseq2(
      count_mat = cnt, sample_df = smp, design_var = group, ref_level = ref, treat_level = treat,
      test = test_type, alpha = alpha, lfc_cutoff = lfc,
      lfc_shrink = if (identical(test_type, "Wald")) lfc_shrink else FALSE,
      covariates = covariates)
  } else if (grepl("^edgeR", method)) {
    if (!requireNamespace("edgeR", quietly = TRUE)) fail("no_edger", "edgeR is not installed")
    res <- microecoshiny:::trans_run_edger(
      count_mat = cnt, sample_df = smp, design_var = group, ref_level = ref, treat_level = treat,
      test = if (grepl("LRT", method)) "LRT" else "QLF",
      alpha = alpha, lfc_cutoff = lfc, covariates = covariates)
  } else if (grepl("^limma", method)) {
    if (!requireNamespace("limma", quietly = TRUE)) fail("no_limma", "limma is not installed")
    res <- microecoshiny:::trans_run_limma(
      count_mat = cnt, sample_df = smp, design_var = group, ref_level = ref, treat_level = treat,
      alpha = alpha, lfc_cutoff = lfc, covariates = covariates)
  } else {
    fail("bad_method", sprintf("unknown DE method: %s", method),
         "Use DESeq2-Wald / DESeq2-LRT / edgeR-QLF / edgeR-LRT / limma-voom")
  }

  # trans_run_*() returns list(table=, summary=, code=, used=); a direct as.data.frame would flatten it into
  # table.xxx / summary.xxx columns and copy code into every row
  de_summary <- NULL
  code <- NULL
  if (is.list(res) && !is.data.frame(res) && !is.null(res$table)) {
    de_summary <- res$summary
    code <- res$code
    if (!is.null(res$used)) {
      ref <- res$used$ref %||% ref
      treat <- res$used$treat %||% treat
    }
    res <- as.data.frame(res$table)
  }

  if (is.null(res) || !nrow(res)) fail("de_empty", "DE returned no rows")
  csv <- save_csv(res, file.path(outdir, sprintf("trans_de_%s.csv", gsub("[^A-Za-z0-9]", "", method))))

  pcol <- grep("^padj$|^PValue$|^FDR$|adj\\.P\\.Val", colnames(res), value = TRUE, ignore.case = TRUE)
  fcol <- grep("^log2FoldChange$|^logFC$", colnames(res), value = TRUE, ignore.case = TRUE)
  n_sig <- NA_integer_
  if (length(pcol)) {
    pv <- suppressWarnings(as.numeric(res[[pcol[1]]]))
    lv <- if (length(fcol)) suppressWarnings(as.numeric(res[[fcol[1]]])) else rep(NA_real_, length(pv))
    # Same criterion as the volcano plot: padj < alpha and |log2FC| >= lfc_cutoff
    n_sig <- sum(!is.na(pv) & pv < alpha & (is.na(lv) | abs(lv) >= lfc))
  }

  written <- csv
  if (requireNamespace("ggplot2", quietly = TRUE) && length(pcol) && length(fcol)) {
    d <- data.frame(gene_id = res$gene_id %||% rownames(res),
                    lfc = suppressWarnings(as.numeric(res[[fcol[1]]])),
                    p = suppressWarnings(as.numeric(res[[pcol[1]]])),
                    stringsAsFactors = FALSE)
    d <- d[is.finite(d$lfc) & is.finite(d$p) & d$p > 0, , drop = FALSE]
    if (nrow(d)) {
      d$sig <- ifelse(d$p < alpha & abs(d$lfc) >= lfc, ifelse(d$lfc > 0, "up", "down"), "ns")
      p <- ggplot2::ggplot(d, ggplot2::aes(lfc, -log10(p), color = sig)) +
        ggplot2::geom_point(size = 1.1, alpha = 0.75) +
        ggplot2::scale_color_manual(values = c(up = "#C0392B", down = "#185FA5", ns = "grey75")) +
        ggplot2::labs(x = "log2 fold change", y = "-log10(padj)", title = method) +
        theme_mec()
      out <- file.path(outdir, "trans_de_volcano.png")
      tryCatch({ ggplot2::ggsave(out, p, width = 6, height = 5, dpi = 300); written <- c(written, out) },
               error = function(e) NULL)
    }
  }

  emit(list(ok = TRUE, tool = "trans_de", dataset = x$path, file = csv, files = written,
            method = method, group = group, ref = ref, treat = treat,
            covariates = if (length(covariates)) covariates else NULL,
            lfc_shrink = if (identical(method, "DESeq2-Wald")) lfc_shrink else NULL,
            n_tested = nrow(res), n_significant = n_sig,
            summary = de_summary,
            preview = head_df(res[, intersect(c("gene_id", "log2FoldChange", "logFC", "padj", "PValue", "FDR"), colnames(res)), drop = FALSE]),
            code = code))
}

# ---- trans_enrich ----------------------------------------------------------

# Organism codes follow the GUI's KEGG codes (hsa/mmu/...); legacy names such as human/mouse/... are accepted too
trans_org_code <- function(x) {
  alias <- c(human = "hsa", mouse = "mmu", rat = "rno", zebrafish = "dre",
             yeast = "sce", arabidopsis = "ath")
  x <- as.character(x %||% "hsa")[1]
  if (x %in% names(alias)) unname(alias[[x]]) else x
}

# Build the GSEA ranked vector from a DE result table: adapts to the statistic columns actually present (same logic as the GUI)
trans_rank_vector <- function(tbl, metric = "auto") {
  if (!"gene_id" %in% colnames(tbl)) return(NULL)
  num <- function(col) if (col %in% colnames(tbl)) suppressWarnings(as.numeric(tbl[[col]])) else NULL
  lfc <- num("log2FoldChange"); if (is.null(lfc)) lfc <- num("logFC")
  if (is.null(lfc)) lfc <- rep(NA_real_, nrow(tbl))
  sgn <- sign(lfc); sgn[is.na(sgn)] <- 0
  avail <- character()
  if ("stat" %in% colnames(tbl)) avail <- c(avail, "stat")
  if ("t" %in% colnames(tbl)) avail <- c(avail, "t")
  if ("F" %in% colnames(tbl) && !is.null(num("log2FoldChange"))) avail <- c(avail, "signed_F")
  if ("LR" %in% colnames(tbl) && !is.null(num("log2FoldChange"))) avail <- c(avail, "signed_LR")
  if ("log2FoldChange" %in% colnames(tbl) || "logFC" %in% colnames(tbl)) avail <- c(avail, "log2FoldChange")
  if (!length(avail)) return(NULL)
  if (is.null(metric) || !nzchar(metric) || identical(metric, "auto")) metric <- avail[1]
  if (!metric %in% avail) return(NULL)
  v <- switch(metric,
    stat = num("stat"),
    t = num("t"),
    signed_F = { f <- num("F"); if (is.null(f)) NULL else sgn * sqrt(pmax(f, 0)) },
    signed_LR = { lr <- num("LR"); if (is.null(lr)) NULL else sgn * sqrt(pmax(lr, 0)) },
    log2FoldChange = lfc)
  if (is.null(v)) return(NULL)
  names(v) <- as.character(tbl$gene_id)
  v <- v[!is.na(v) & is.finite(v) & nzchar(names(v))]
  if (!length(v)) return(NULL)
  list(ranked = sort(v, decreasing = TRUE), metric = metric)
}

do_trans_enrich <- function() {
  x <- load_trans(); mt <- x$mt
  outdir <- pick_outdir()
  organism <- trans_org_code(req_get("organism") %||% "hsa")
  if (is.null(microecoshiny:::trans_org_map(organism))) {
    fail("bad_organism", sprintf("unsupported organism: %s", organism),
         "Use a KEGG organism code such as hsa / mmu / rno / dre / dme / cel / sce / gga / ssc / bta / ath / osa / zma.")
  }
  key_type <- as.character(req_get("key_type") %||% "SYMBOL")[1]
  ont <- toupper(as.character(req_get("ont") %||% "BP")[1])
  padj_method <- as.character(req_get("p_adjust") %||% "BH")[1]
  p_cut <- num_or(req_get("pvalue_cutoff"), 0.05)
  q_cut <- num_or(req_get("qvalue_cutoff"), 0.2)
  analysis_type <- tolower(as.character(req_get("analysis") %||% "ora")[1])
  if (!analysis_type %in% c("ora", "gsea")) {
    fail("bad_param", sprintf("analysis must be ora or gsea, got '%s'", analysis_type))
  }
  simplify_go <- bool_or(req_get("simplify"), FALSE)
  use_universe <- bool_or(req_get("use_universe"), TRUE)

  # Input: an explicit genes vector wins; otherwise read de_file (filter significant genes by alpha while keeping the full table for background / ranking)
  genes <- as_chr(req_get("genes"))
  de_tbl <- NULL
  csv_in <- req_get("de_file")
  if (!is.null(csv_in) && file.exists(as.character(csv_in)[1])) {
    de_tbl <- utils::read.csv(as.character(csv_in)[1], stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    if (!"gene_id" %in% colnames(de_tbl)) {
      gcol <- intersect(c("symbol", "Gene", "gene"), colnames(de_tbl))[1]
      if (!is.na(gcol)) de_tbl$gene_id <- as.character(de_tbl[[gcol]])
    }
  }
  if (!length(genes)) {
    if (is.null(de_tbl) || !"gene_id" %in% colnames(de_tbl)) {
      fail("no_genes", "req.genes is empty and req.de_file is not readable",
           "Pass a gene vector, or run trans_de first and pass its CSV.")
    }
    keep <- rep(TRUE, nrow(de_tbl))
    pcol <- grep("^padj$|^PValue$|^FDR$", colnames(de_tbl), value = TRUE, ignore.case = TRUE)[1]
    if (!is.na(pcol)) {
      pv <- suppressWarnings(as.numeric(de_tbl[[pcol]]))
      keep <- !is.na(pv) & pv < num_or(req_get("alpha"), 0.05)
    }
    genes <- unique(as.character(de_tbl$gene_id[keep]))
  }
  if (!length(genes) && identical(analysis_type, "ora")) fail("no_genes", "the significant gene list is empty")

  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    fail("no_clusterprofiler", "clusterProfiler is not installed")
  }
  orgdb_pkg <- microecoshiny:::trans_org_map(organism)$orgdb
  if (!requireNamespace(orgdb_pkg, quietly = TRUE)) {
    fail("no_orgdb", sprintf("%s is not installed", orgdb_pkg),
         "Install the organism annotation package, or choose an organism whose OrgDb package is installed.")
  }
  orgdb <- get(orgdb_pkg, envir = asNamespace(orgdb_pkg))

  # Background gene set (ORA universe): the full de_file (= genes actually tested) first, otherwise all dataset genes
  universe <- as_chr(req_get("universe"))
  if (!length(universe) && isTRUE(use_universe)) {
    universe <- if (!is.null(de_tbl) && "gene_id" %in% colnames(de_tbl)) {
      unique(as.character(de_tbl$gene_id))
    } else {
      tryCatch(unique(rownames(mt$tax_table)), error = function(e) character())
    }
  }

  # ID conversion (ENTREZID passes through)
  if (toupper(key_type) != "ENTREZID") {
    eg <- tryCatch(clusterProfiler::bitr(genes, fromType = key_type, toType = "ENTREZID", OrgDb = orgdb),
                   error = function(e) NULL)
    if (is.null(eg) || !nrow(eg)) fail("bitr_failed", "ID conversion returned nothing",
                                       sprintf("Check key_type (%s) and the organism annotation %s.", key_type, orgdb_pkg))
    entrez <- unique(eg$ENTREZID)
    if (length(universe)) {
      eg_u <- tryCatch(clusterProfiler::bitr(universe, fromType = key_type, toType = "ENTREZID", OrgDb = orgdb),
                       error = function(e) NULL)
      universe <- if (!is.null(eg_u) && nrow(eg_u)) unique(eg_u$ENTREZID) else NULL
    }
  } else {
    entrez <- genes
  }

  written <- character()
  out <- list(ok = TRUE, tool = "trans_enrich", dataset = x$path, organism = organism,
              key_type = key_type, analysis = analysis_type,
              n_input = if (identical(analysis_type, "ora")) length(entrez) else length(genes),
              n_universe = if (length(universe)) length(universe) else NULL,
              warnings = NULL)

  if (identical(analysis_type, "gsea")) {
    # GSEA: needs the result table written by trans_de (statistics for all genes); random seed 123 is fixed as in the GUI
    if (is.null(de_tbl) || !"gene_id" %in% colnames(de_tbl)) {
      fail("no_de_file", "GSEA needs req.de_file (the CSV written by trans_de) for the ranked statistic list.",
           "Run trans_de first and pass its CSV as de_file.")
    }
    rk <- trans_rank_vector(de_tbl, as.character(req_get("rank_metric") %||% "auto")[1])
    if (is.null(rk)) {
      fail("gsea_rank_failed", "cannot build a ranked vector from de_file",
           "de_file needs a gene_id column plus a statistic column (stat / t / F / LR / log2FoldChange).")
    }
    out$rank_metric <- rk$metric
    ranked <- rk$ranked
    if (toupper(key_type) != "ENTREZID") {
      eg_r <- tryCatch(clusterProfiler::bitr(names(ranked), fromType = key_type, toType = "ENTREZID", OrgDb = orgdb),
                       error = function(e) NULL)
      if (!is.null(eg_r) && nrow(eg_r)) {
        vv <- ranked[match(eg_r[[key_type]], names(ranked))]
        agg <- tapply(vv, eg_r$ENTREZID, function(v) v[which.max(abs(v))])
        ranked <- sort(as.numeric(agg), decreasing = TRUE)
        names(ranked) <- names(agg)
      }
    }
    if (tolower(ont) %in% c("bp", "mf", "cc", "all")) {
      gse <- tryCatch(microecoshiny:::trans_gsea_go(ranked, organism = organism, ont = ont,
                                                    pvalue_cutoff = p_cut, p_adjust_method = padj_method,
                                                    seed = 123L, lang = "en"),
                      error = function(e) {
                        out$warnings <- warn_push(out$warnings, paste0("gsea_go_failed: ", conditionMessage(e))); NULL
                      })
      if (!is.null(gse)) {
        d <- as.data.frame(gse)
        if (nrow(d)) written <- c(written, save_csv(d, file.path(outdir, sprintf("trans_enrich_GSEA_GO_%s.csv", ont))))
        out$n_go <- nrow(d)
      }
    }
    if (bool_or(req_get("kegg"), TRUE)) {
      gse_k <- tryCatch(microecoshiny:::trans_gsea_kegg(ranked, organism = organism, pvalue_cutoff = p_cut,
                                                        p_adjust_method = padj_method, seed = 123L, lang = "en"),
                        error = function(e) {
                          out$warnings <- warn_push(out$warnings, paste0("gsea_kegg_failed: ", conditionMessage(e))); NULL
                        })
      if (!is.null(gse_k)) {
        d <- as.data.frame(gse_k)
        if (nrow(d)) written <- c(written, save_csv(d, file.path(outdir, "trans_enrich_GSEA_KEGG.csv")))
        out$n_kegg <- nrow(d)
      }
    }
  } else {
    if (tolower(ont) %in% c("bp", "mf", "cc", "all")) {
      ego <- tryCatch(clusterProfiler::enrichGO(gene = entrez, universe = universe, OrgDb = orgdb,
                                                keyType = "ENTREZID", ont = ont,
                                                pAdjustMethod = padj_method, pvalueCutoff = p_cut,
                                                qvalueCutoff = q_cut, readable = TRUE),
                      error = function(e) {
                        out$warnings <- warn_push(out$warnings, paste0("go_failed: ", conditionMessage(e))); NULL
                      })
      if (!is.null(ego)) {
        # GO redundancy reduction (clusterProfiler::simplify; only for GO and not ALL, as in the GUI)
        if (isTRUE(simplify_go) && !identical(ont, "ALL")) {
          simp <- tryCatch(clusterProfiler::simplify(ego, cutoff = 0.7, by = "p.adjust", measure = "Wang"),
                           error = function(e) {
                             out$warnings <- warn_push(out$warnings, paste0("simplify_failed: ", conditionMessage(e))); NULL
                           })
          if (!is.null(simp)) ego <- simp
        }
        d <- as.data.frame(ego)
        if (nrow(d)) written <- c(written, save_csv(d, file.path(outdir, sprintf("trans_enrich_GO_%s.csv", ont))))
        out$n_go <- nrow(d)
      }
    }
    if (bool_or(req_get("kegg"), TRUE)) {
      ek <- tryCatch(clusterProfiler::enrichKEGG(gene = entrez, universe = universe,
                                                 organism = as.character(req_get("kegg_code") %||% organism),
                                                 pAdjustMethod = padj_method, pvalueCutoff = p_cut,
                                                 qvalueCutoff = q_cut),
                     error = function(e) {
                       out$warnings <- warn_push(out$warnings, paste0("kegg_failed: ", conditionMessage(e))); NULL
                     })
      if (!is.null(ek)) {
        d <- as.data.frame(ek)
        if (nrow(d)) written <- c(written, save_csv(d, file.path(outdir, "trans_enrich_KEGG.csv")))
        out$n_kegg <- nrow(d)
      }
    }
  }

  out$files <- written
  if (!length(written)) {
    out$ok <- FALSE; out$error <- "enrich_empty"
    out$message <- "no enrichment table produced"
  }
  emit(out)
}

# ---- trans_wgcna -----------------------------------------------------------

do_trans_wgcna <- function() {
  x <- load_trans(); mt <- x$mt
  outdir <- pick_outdir()
  if (!requireNamespace("WGCNA", quietly = TRUE)) fail("no_wgcna", "WGCNA is not installed")
  # Must be attached: blockwiseModules calls cor() internally with weights.x and other arguments,
  # with requireNamespace only, cor resolves to stats::cor and raises unused arguments
  suppressPackageStartupMessages(library(WGCNA))

  cnt <- filter_lowexpr(trans_counts(mt), int_or(req_get("min_count"), 10L), int_or(req_get("min_samples"), 3L))
  smp <- trans_sample(mt)
  group <- group_pick(mt, req_get("group"))
  min_module <- int_or(req_get("min_module_size"), 30L)
  merge_cut <- num_or(req_get("merge_cut_height"), 0.25)
  max_block <- int_or(req_get("max_block_size"), 5000L)
  deep_split <- int_or(req_get("deep_split"), 2L)

  # Defaults aligned with the GUI (2026-12-16/17): signed network, bicor correlation, top N = 5000, min_expr = 10
  net_type <- as.character(req_get("net_type") %||% "signed")[1]
  cor_type <- as.character(req_get("cor_type") %||% "bicor")[1]
  filter_by <- as.character(req_get("filter_by") %||% "variance")[1]
  min_expr <- num_or(req_get("min_expr"), 10)
  ntop <- int_or(req_get("ntop") %||% req_get("top_var_genes"), 5000L)
  power_max <- int_or(req_get("power_max"), 20L)
  r2_cut <- num_or(req_get("r2_cut"), 0.85)
  trait_cor <- as.character(req_get("trait_cor") %||% "bicor")[1]

  if (!net_type %in% c("unsigned", "signed", "signed hybrid")) {
    fail("bad_param", sprintf("net_type must be unsigned / signed / signed hybrid, got '%s'", net_type))
  }
  if (!cor_type %in% c("pearson", "bicor")) fail("bad_param", sprintf("cor_type must be pearson or bicor, got '%s'", cor_type))
  if (!filter_by %in% c("variance", "mad", "mean")) fail("bad_param", sprintf("filter_by must be variance / mad / mean, got '%s'", filter_by))
  if (!trait_cor %in% c("pearson", "bicor")) fail("bad_param", sprintf("trait_cor must be pearson or bicor, got '%s'", trait_cor))

  # Low-expression filter (mean-expression floor on raw counts): same as the GUI's VST preparation
  keep_expr <- rowMeans(cnt) >= min_expr
  if (any(keep_expr)) cnt <- cnt[keep_expr, , drop = FALSE]
  if (nrow(cnt) < 10) fail("filter_too_strict", "too few genes left after the mean-expression filter; lower min_expr")

  # Highly variable genes to control TOM memory (filter_by: variance / mad / mean)
  metric <- switch(filter_by,
                   variance = apply(cnt, 1, stats::var),
                   mad = apply(cnt, 1, stats::mad),
                   mean = rowMeans(cnt))
  top_n <- min(ntop, length(metric))
  keep <- order(metric, decreasing = TRUE)[seq_len(top_n)]
  cnt <- cnt[keep, , drop = FALSE]

  if (!requireNamespace("DESeq2", quietly = TRUE)) fail("no_deseq2", "DESeq2 is required for VST")
  expr <- vst_expr(cnt, smp)$mat
  dat_expr <- t(expr)  # WGCNA requires samples × genes

  WGCNA::disableWGCNAThreads()
  cor_fun <- if (identical(cor_type, "bicor")) WGCNA::bicor else stats::cor
  cor_arg <- if (identical(cor_type, "bicor")) "WGCNA::bicor" else "stats::cor"
  powers <- if (power_max <= 10) seq_len(power_max) else c(1:10, seq(12, power_max, by = 2))
  powers <- unique(powers)
  sft <- tryCatch(WGCNA::pickSoftThreshold(dat_expr, powerVector = powers, networkType = net_type,
                                           corFnc = cor_fun, verbose = 0),
                  error = function(e) fail("soft_threshold_failed", conditionMessage(e)))
  # Power selection matching the GUI: use the signed R² (-sign(slope) * SFT.R.sq) to pick the smallest power reaching r2_cut;
  # when none reaches it, take the highest signed R² as a compromise
  fit <- tryCatch(as.data.frame(sft$fitIndices), error = function(e) NULL)
  if (is.null(fit) || !nrow(fit)) fail("soft_threshold_failed", "pickSoftThreshold returned no fit indices")
  signed_r2 <- -sign(fit$slope) * fit$SFT.R.sq
  ok_power <- which(signed_r2 >= r2_cut)
  power <- if (length(ok_power)) fit$Power[min(ok_power)] else fit$Power[which.max(signed_r2)]
  compromise <- !length(ok_power)
  # An explicitly supplied power overrides the automatic choice
  if (!is.null(req_get("power"))) power <- int_or(req_get("power"), power)

  net <- tryCatch(
    WGCNA::blockwiseModules(dat_expr, power = power, networkType = net_type, corType = cor_type,
                            minModuleSize = min_module, mergeCutHeight = merge_cut,
                            deepSplit = deep_split, maxBlockSize = max_block,
                            numericLabels = TRUE, pamRespectsDendro = FALSE,
                            saveTOMs = FALSE, verbose = 0),
    error = function(e) fail("wgcna_failed", conditionMessage(e)))

  written <- character()
  colors <- WGCNA::labels2colors(net$colors)
  names(colors) <- colnames(dat_expr)
  mods <- data.frame(gene_id = names(colors), module = colors, stringsAsFactors = FALSE)
  written <- c(written, save_csv(mods, file.path(outdir, "trans_wgcna_modules.csv")))

  # Module-trait correlation: reuse the GUI's wgcna_module_trait() (drops grey, same bicor/pearson and p-value definitions)
  me <- net$MEs
  trait_vec <- as.character(smp[[group]][match(rownames(dat_expr), rownames(smp))])
  trait_num <- as.numeric(factor(trait_vec))
  mod_trait <- NULL
  if (!is.null(me) && ncol(me) && stats::sd(trait_num, na.rm = TRUE) != 0) {
    traits_df <- data.frame(trait_num = trait_num, row.names = rownames(dat_expr))
    mt_res <- tryCatch(
      microecoshiny:::wgcna_module_trait(dat_expr = dat_expr, colors = colors,
                                         traits_df = traits_df, cor_method = trait_cor,
                                         lang = "en", MEs = me),
      error = function(e) NULL)
    if (!is.null(mt_res)) {
      cm <- mt_res$cor_mat
      pm <- mt_res$p_mat
      mod_trait <- data.frame(module = rownames(cm), cor = as.numeric(cm[, 1]),
                              p = as.numeric(pm[, 1]), stringsAsFactors = FALSE)
    }
  }
  if (!is.null(mod_trait) && nrow(mod_trait)) {
    written <- c(written, save_csv(mod_trait, file.path(outdir, "trans_wgcna_module_trait.csv")))
  }

  if (requireNamespace("ggplot2", quietly = TRUE) && !is.null(mod_trait) && nrow(mod_trait)) {
    p <- ggplot2::ggplot(mod_trait, ggplot2::aes(stats::reorder(module, cor), cor, fill = cor)) +
      ggplot2::geom_col() +
      ggplot2::scale_fill_gradient2(low = "#185FA5", mid = "white", high = "#C0392B") +
      ggplot2::labs(x = "module", y = sprintf("cor with %s", group), title = "Module-trait correlation") +
      theme_mec() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
    out <- file.path(outdir, "trans_wgcna_module_trait.png")
    tryCatch({ ggplot2::ggsave(out, p, width = 7, height = 4.5, dpi = 300); written <- c(written, out) },
             error = function(e) NULL)
  }

  emit(list(ok = TRUE, tool = "trans_wgcna", dataset = x$path, files = written,
            n_genes = ncol(dat_expr), power = power, power_compromise = compromise,
            net_type = net_type, cor_type = cor_type, trait_cor = trait_cor,
            n_modules = length(unique(colors)),
            n_modules_no_grey = length(setdiff(unique(colors), "grey")),
            modules = as.data.frame(table(module = colors), stringsAsFactors = FALSE),
            module_trait = if (!is.null(mod_trait)) head_df(mod_trait) else NULL,
            code = sprintf('sft <- WGCNA::pickSoftThreshold(dat_expr, powerVector = c(%s), networkType = "%s", corFnc = %s)\nnet <- WGCNA::blockwiseModules(dat_expr, power = %s, networkType = "%s", corType = "%s", minModuleSize = %d, mergeCutHeight = %s, deepSplit = %d, maxBlockSize = %d)\n',
                           paste(powers, collapse = ", "), net_type, cor_arg, power, net_type,
                           cor_type, min_module, merge_cut, deep_split, max_block)))
}
