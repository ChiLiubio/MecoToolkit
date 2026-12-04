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

  res <- NULL
  code <- NULL

  if (grepl("^DESeq2", method)) {
    if (!requireNamespace("DESeq2", quietly = TRUE)) fail("no_deseq2", "DESeq2 is not installed")
    dds <- DESeq2::DESeqDataSetFromMatrix(
      countData = cnt, colData = smp,
      design = stats::as.formula(paste0("~", group)))
    test_type <- if (grepl("LRT", method)) "LRT" else "Wald"
    dds <- if (identical(test_type, "LRT")) {
      DESeq2::DESeq(dds, test = "LRT", reduced = ~1)
    } else {
      DESeq2::DESeq(dds)
    }
    r <- DESeq2::results(dds, contrast = c(group, treat, ref), alpha = alpha)
    res <- as.data.frame(r)
    res$gene_id <- rownames(res)
    code <- sprintf('dds <- DESeq2::DESeqDataSetFromMatrix(cnt, smp, design = ~ %s)\ndds <- DESeq2::DESeq(dds)\nres <- DESeq2::results(dds, contrast = c("%s", "%s", "%s"))\n',
                    group, group, treat, ref)
  } else if (grepl("^edgeR", method)) {
    if (!requireNamespace("edgeR", quietly = TRUE)) fail("no_edger", "edgeR is not installed")
    r <- microecoshiny:::trans_run_edger(
      count_mat = cnt, sample_df = smp, design_var = group,
      ref_level = ref, treat_level = treat,
      test = if (grepl("LRT", method)) "LRT" else "QLF",
      robust = TRUE, alpha = alpha, lfc_cutoff = lfc)
    res <- r
    code <- sprintf('res <- trans_run_edger(count_mat = cnt, sample_df = smp, design_var = "%s", ref_level = "%s", treat_level = "%s", test = "%s")\n',
                    group, ref, treat, if (grepl("LRT", method)) "LRT" else "QLF")
  } else if (grepl("^limma", method)) {
    if (!requireNamespace("limma", quietly = TRUE)) fail("no_limma", "limma is not installed")
    r <- microecoshiny:::trans_run_limma(
      count_mat = cnt, sample_df = smp, design_var = group,
      ref_level = ref, treat_level = treat,
      trend = TRUE, robust = TRUE, alpha = alpha, lfc_cutoff = lfc)
    res <- r
    code <- sprintf('res <- trans_run_limma(count_mat = cnt, sample_df = smp, design_var = "%s", ref_level = "%s", treat_level = "%s")\n',
                    group, ref, treat)
  } else {
    fail("bad_method", sprintf("unknown DE method: %s", method),
         "Use DESeq2-Wald / DESeq2-LRT / edgeR-QLF / edgeR-LRT / limma-voom")
  }

  # trans_run_edger() / trans_run_limma() return list(table=, summary=, code=),
  # a direct as.data.frame flattens into table.xxx / summary.xxx columns and duplicates code into every row
  de_summary <- NULL
  if (is.list(res) && !is.data.frame(res) && !is.null(res$table)) {
    de_summary <- res$summary
    if (!is.null(res$code) && length(res$code) && nzchar(as.character(res$code)[1])) {
      code <- as.character(res$code)[1]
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
            n_tested = nrow(res), n_significant = n_sig,
            summary = de_summary,
            preview = head_df(res[, intersect(c("gene_id", "log2FoldChange", "logFC", "padj", "PValue", "FDR"), colnames(res)), drop = FALSE]),
            code = code))
}

# ---- trans_enrich ----------------------------------------------------------

do_trans_enrich <- function() {
  x <- load_trans(); mt <- x$mt
  outdir <- pick_outdir()
  organism <- as.character(req_get("organism") %||% "human")
  key_type <- as.character(req_get("key_type") %||% "SYMBOL")
  ont <- as.character(req_get("ont") %||% "BP")
  padj_method <- as.character(req_get("p_adjust") %||% "BH")

  genes <- as_chr(req_get("genes"))
  if (!length(genes)) {
    csv_in <- req_get("de_file")
    if (is.null(csv_in) || !file.exists(as.character(csv_in)[1])) {
      fail("no_genes", "req.genes is empty and req.de_file is not readable",
           "Pass a gene vector, or run trans_de first and pass its CSV.")
    }
    d <- utils::read.csv(as.character(csv_in)[1], stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    gcol <- intersect(c("gene_id", "symbol", "Gene", "gene"), colnames(d))[1]
    pcol <- grep("^padj$|^PValue$|^FDR$", colnames(d), value = TRUE, ignore.case = TRUE)[1]
    if (is.na(gcol)) fail("no_gene_column", "cannot find a gene id column in de_file")
    keep <- rep(TRUE, nrow(d))
    if (!is.na(pcol)) {
      pv <- suppressWarnings(as.numeric(d[[pcol]]))
      keep <- !is.na(pv) & pv < num_or(req_get("alpha"), 0.05)
    }
    genes <- unique(as.character(d[[gcol]][keep]))
  }
  if (!length(genes)) fail("no_genes", "the significant gene list is empty")

  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    fail("no_clusterprofiler", "clusterProfiler is not installed")
  }
  org_map <- c(human = "org.Hs.eg.db", mouse = "org.Mm.eg.db", rat = "org.Rn.eg.db",
               arabidopsis = "org.At.tair.db", yeast = "org.Sc.sgd.db", zebrafish = "org.Dr.eg.db")
  org_pkg <- org_map[[organism]] %||% NA_character_
  if (is.na(org_pkg)) {
    fail("bad_organism", sprintf("unsupported organism: %s", organism),
         paste0("Supported: ", paste(names(org_map), collapse = ", ")))
  }
  if (!requireNamespace(org_pkg, quietly = TRUE)) {
    fail("no_orgdb", sprintf("%s is not installed", org_pkg),
         "Install the annotation package, or use key_type with a custom TERM2GENE table.")
  }
  orgdb <- get(org_pkg, envir = asNamespace(org_pkg))

  written <- character()
  out <- list(ok = TRUE, tool = "trans_enrich", dataset = x$path, organism = organism,
              key_type = key_type, n_input = length(genes), warnings = NULL)

  if (toupper(key_type) != "ENTREZID") {
    eg <- tryCatch(clusterProfiler::bitr(genes, fromType = key_type, toType = "ENTREZID", OrgDb = orgdb),
                   error = function(e) {
                     out$warnings <- warn_push(out$warnings, paste0("bitr_failed: ", conditionMessage(e))); NULL
                   })
    if (is.null(eg) || !nrow(eg)) fail("bitr_failed", "ID conversion returned nothing")
    entrez <- unique(eg$ENTREZID)
  } else {
    entrez <- genes
  }
  out$n_mapped <- length(entrez)

  if (tolower(ont) %in% c("bp", "mf", "cc", "all")) {
    ego <- tryCatch(clusterProfiler::enrichGO(gene = entrez, OrgDb = orgdb, keyType = "ENTREZID",
                                              ont = toupper(ont), pAdjustMethod = padj_method,
                                              readable = TRUE),
                    error = function(e) {
                      out$warnings <- warn_push(out$warnings, paste0("go_failed: ", conditionMessage(e))); NULL
                    })
    if (!is.null(ego)) {
      d <- as.data.frame(ego)
      if (nrow(d)) written <- c(written, save_csv(d, file.path(outdir, sprintf("trans_enrich_GO_%s.csv", toupper(ont)))))
      out$n_go <- nrow(d)
    }
  }
  if (bool_or(req_get("kegg"), TRUE)) {
    ek <- tryCatch(clusterProfiler::enrichKEGG(gene = entrez, organism = as.character(req_get("kegg_code") %||% "hsa"),
                                               pAdjustMethod = padj_method),
                   error = function(e) {
                     out$warnings <- warn_push(out$warnings, paste0("kegg_failed: ", conditionMessage(e))); NULL
                   })
    if (!is.null(ek)) {
      d <- as.data.frame(ek)
      if (nrow(d)) written <- c(written, save_csv(d, file.path(outdir, "trans_enrich_KEGG.csv")))
      out$n_kegg <- nrow(d)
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

  # Highly variable genes, to control TOM memory usage
  vars <- apply(cnt, 1, stats::var)
  top_n <- min(int_or(req_get("top_var_genes"), 2000L), length(vars))
  keep <- names(sort(vars, decreasing = TRUE))[seq_len(top_n)]
  cnt <- cnt[keep, , drop = FALSE]

  if (!requireNamespace("DESeq2", quietly = TRUE)) fail("no_deseq2", "DESeq2 is required for VST")
  expr <- vst_expr(cnt, smp)$mat
  dat_expr <- t(expr)  # WGCNA requires samples × genes

  WGCNA::disableWGCNAThreads()
  powers <- c(1:10, seq(12, 20, 2))
  sft <- tryCatch(WGCNA::pickSoftThreshold(dat_expr, powerVector = powers, verbose = 0),
                  error = function(e) fail("soft_threshold_failed", conditionMessage(e)))
  power <- sft$powerEstimate
  if (is.na(power)) power <- num_or(req_get("power"), 6)

  net <- tryCatch(
    WGCNA::blockwiseModules(dat_expr, power = power,
                            minModuleSize = min_module, mergeCutHeight = merge_cut,
                            maxBlockSize = max_block, numericLabels = TRUE,
                            pamRespectsDendro = FALSE, verbose = 0),
    error = function(e) fail("wgcna_failed", conditionMessage(e)))

  written <- character()
  colors <- net$colors
  mods <- data.frame(gene_id = colnames(dat_expr), module = colors, stringsAsFactors = FALSE)
  written <- c(written, save_csv(mods, file.path(outdir, "trans_wgcna_modules.csv")))

  # Module-trait correlation: structure varies with the number of modules; failure does not affect module table output
  me <- net$MEs
  trait_vec <- as.character(smp[[group]][match(rownames(dat_expr), rownames(smp))])
  trait_num <- as.numeric(factor(trait_vec))
  if (is.null(me) || !ncol(me) || stats::sd(trait_num, na.rm = TRUE) == 0) {
    mod_trait <- NULL
  } else {
    mod_trait <- tryCatch({
      r <- suppressWarnings(stats::cor(me, trait_num, use = "pairwise.complete.obs"))
      data.frame(module = rownames(r),
                 cor = as.numeric(r[, 1]),
                 p = vapply(seq_len(nrow(me)), function(i) {
                   if (stats::sd(me[[i]], na.rm = TRUE) == 0) return(NA_real_)
                   tryCatch(stats::cor.test(me[[i]], trait_num)$p.value, error = function(e) NA_real_)
                 }, numeric(1)),
                 stringsAsFactors = FALSE)
    }, error = function(e) NULL)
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
            n_genes = ncol(dat_expr), power = power,
            n_modules = length(unique(colors)),
            modules = as.data.frame(table(module = colors), stringsAsFactors = FALSE),
            module_trait = if (!is.null(mod_trait)) head_df(mod_trait) else NULL,
            code = sprintf('sft <- WGCNA::pickSoftThreshold(dat_expr, powerVector = c(1:10, seq(12, 20, 2)))\nnet <- WGCNA::blockwiseModules(dat_expr, power = %s, minModuleSize = %d, mergeCutHeight = %s)\n',
                           power, min_module, merge_cut)))
}
