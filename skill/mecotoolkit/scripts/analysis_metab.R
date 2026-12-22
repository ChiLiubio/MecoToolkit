# analysis_metab.R -- metabolome domain + metabolome-microbiome joint analysis
# Depends on lib.R
#
# Alignment with the GUI (source R/app_config.r):
#   module_omics: mod_metab_diff/mva/pathway -> "metabolome"
#   module_categories: mod_metab_microb -> "Multiomics" (module_omics deliberately not registered)
#   rv$workspace holds all datasets; metab_active / the active name decides which one a module uses
# Therefore this file has two groups: metab_* consume only metabolome datasets; joint_* need both metabolome and microbiome.

load_metab <- function() {
  p <- req_get("metab_dataset") %||% req_get("dataset")
  if (is.null(p)) {
    p <- file.path(pick_outdir(), "metab_dataset.rds")
  }
  p <- normalizePath(as.character(p)[1], winslash = "/", mustWork = FALSE)
  if (!file.exists(p)) {
    fail("metab_dataset_not_found",
         sprintf("metabolome dataset not found: %s", p),
         "Run import with domain=metabolome first, or pass metab_dataset.")
  }
  mt <- tryCatch(readRDS(p), error = function(e) NULL)
  if (is.null(mt)) fail("metab_dataset_unreadable", sprintf("cannot read %s", p))
  list(mt = mt, path = p)
}

load_microb <- function() {
  p <- req_get("microb_dataset") %||% req_get("dataset")
  if (is.null(p)) {
    p <- file.path(pick_outdir(), "dataset.rds")
  }
  p <- normalizePath(as.character(p)[1], winslash = "/", mustWork = FALSE)
  if (!file.exists(p)) {
    fail("dataset_not_found",
         sprintf("microbiome dataset not found: %s", p),
         "Run import (domain=microbiome) first, or pass microb_dataset.")
  }
  list(mt = readRDS(p), path = p)
}

metab_summary <- function(mt) {
  s <- mt_summary(mt)
  s$n_metabolites <- s$n_features
  s$taxonomy_cols <- tryCatch(colnames(mt$tax_table), error = function(e) character())
  s$id_cols <- intersect(c("HMDB_ID", "KEGG_ID", "CAS", "PubChem", "ID"), s$taxonomy_cols)
  s
}

metab_roles <- function(mt) {
  # The metabolome has no taxonomic ranks; taxa_level can only be OTU (the metabolite itself) or an annotation column
  cols <- tryCatch(colnames(mt$tax_table), error = function(e) character())
  c("OTU", cols)
}

metab_taxa_level <- function(mt, want = NULL, default = "OTU") {
  t <- as.character(want %||% default)[1]
  if (toupper(t) %in% c("OTU", "ASV")) return("OTU")
  if (!t %in% metab_roles(mt)) {
    fail("bad_taxa_level", sprintf("'%s' is not a metabolite annotation column", t),
         paste0("Available: ", paste(metab_roles(mt), collapse = ", ")))
  }
  t
}

metorigin_dir <- function(auto = FALSE) {
  root <- tryCatch(microecoshiny:::app_data_root(), error = function(e) NULL)
  st <- tryCatch(microecoshiny:::datapack_probe("metorigin_db", root), error = function(e) NULL)
  if (is.null(st) || !isTRUE(st$ready)) {
    if (!auto) {
      decision_required(
        reason = "datapack_required",
        message = "The MetOrigin database (metorigin_db, about 398 MB) is not ready; the skill does not download it by default.",
        options = list(
          list(id = "download_now", label = "Download metorigin_db now and continue",
               patch = list(auto_download = TRUE)),
          list(id = "provide_path", label = "I already have the database; I will add db_path and resend", patch = list()),
          list(id = "stop", label = "Stop for now", patch = list())
        ),
        gui_module = "mod_metab_microb",
        extra = list(datapack = "metorigin_db"))
    }
    got <- tryCatch(
      suppressMessages(microecoshiny:::datapack_prepare("metorigin_db", root = root, log = FALSE)),
      error = function(e) fail("datapack_download_failed", conditionMessage(e)))
    if (!isTRUE(got$ok)) fail("datapack_download_failed", got$error %||% "prepare failed")
    st <- tryCatch(microecoshiny:::datapack_probe("metorigin_db", root),
                   error = function(e) NULL)
  }
  if (is.null(st) || !isTRUE(st$ready)) fail("no_metorigin_db", "MetOrigin database still not ready")
  st$dir
}

# ---- metab_info ------------------------------------------------------------

do_metab_info <- function() {
  x <- load_metab()
  emit(list(ok = TRUE, tool = "metab_info", dataset = x$path, summary = metab_summary(x$mt)))
}

# ---- metab_diff ------------------------------------------------------------

do_metab_diff <- function() {
  x <- load_metab(); mt <- x$mt
  outdir <- pick_outdir()
  method_ui <- as.character(req_get("method") %||% "wilcox")[1]
  method_map <- c(
    "LEfSe" = "lefse", "lefse" = "lefse",
    "maaslin3" = "maaslin", "maaslin2" = "maaslin", "maaslin" = "maaslin",
    "ALDEx2" = "ALDEx2_t", "ALDEx2_t" = "ALDEx2_t", "ALDEx2_kw" = "ALDEx2_kw",
    "one-way anova" = "anova", "multi-anova" = "anova", "anova" = "anova"
  )
  method <- if (method_ui %in% names(method_map)) unname(method_map[method_ui]) else method_ui
  formula_methods <- c("lm", "betareg", "lme", "glmm", "glmm_beta", "multi-anova")
  formula <- as.character(req_get("formula") %||% "")[1]
  formula <- gsub("^~\\s*", "", trimws(formula))
  if (method_ui %in% formula_methods && !nzchar(formula)) {
    decision_required(
      reason = "formula_required",
      message = sprintf("The GUI's %s requires a model formula, which the current request did not provide; the GUI does not build formulas automatically.", method_ui),
      options = list(
        list(id = "use_wilcox", label = "Switch to wilcox (no formula needed)", patch = list(method = "wilcox")),
        list(id = "use_one_way_anova", label = "Switch to one-way anova (no formula needed)", patch = list(method = "one-way anova")),
        list(id = "provide_formula", label = "I will add the formula and resend (e.g. \"Metabolite ~ Group\")", patch = list())
      ),
      gui_module = "mod_metab_diff")
  }
  taxa_level <- metab_taxa_level(mt, req_get("taxa_level"), "OTU")
  group <- group_pick(mt, req_get("group"))
  pair <- as_chr(req_get("pair"))

  make_td <- function(use_pair) {
    a <- list(dataset = mt, method = method, group = group, taxa_level = taxa_level)
    if (use_pair) a$pair <- pair
    if (nzchar(formula)) a$formula <- formula
    if (!is.null(req_get("p_adjust_method")) && nzchar(as.character(req_get("p_adjust_method"))[1])) {
      a$p_adjust_method <- as.character(req_get("p_adjust_method"))[1]
    }
    if (identical(method_ui, "one-way anova")) {
      if (!is.null(req_get("anova_post_test"))) a$anova_post_test <- as.character(req_get("anova_post_test"))[1]
      if (!is.null(req_get("anova_varequal_test"))) a$anova_varequal_test <- bool_or(req_get("anova_varequal_test"), FALSE)
    }
    do.call(microeco::trans_diff$new, a)
  }
  td <- tryCatch(make_td(length(pair) == 2L), error = function(e) {
    if (length(pair) == 2L) {
      decision_required(
        reason = "pair_failed",
        message = "The specified pair comparison failed; the GUI does not silently fall back to an all-group comparison, please decide the next step.",
        options = list(
          list(id = "all_groups", label = "Fall back to an all-group comparison (results will no longer cover only these two groups)", patch = list(pair = NULL)),
          list(id = "stop", label = "I will stop and check the pair level names / sample sizes", patch = list())
        ),
        gui_module = "mod_metab_diff",
        extra = list(original_error = conditionMessage(e), pair = pair))
    } else fail("metab_diff_failed", conditionMessage(e))
  })

  res <- as.data.frame(td$res_diff)
  csv <- save_csv(res, file.path(outdir, sprintf("metab_diff_%s_%s.csv", method, taxa_level)))

  pcol <- grep("^P\\.adj$|^P\\.unadj$|p_value", colnames(res), value = TRUE, ignore.case = TRUE)
  pv <- if (length(pcol)) suppressWarnings(as.numeric(res[[pcol[1]]])) else numeric()
  sig <- if (length(pv)) sum(!is.na(pv) & pv < num_or(req_get("alpha"), 0.05)) else NA_integer_

  written <- csv
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    p <- tryCatch(td$plot_diff_bar(use_number = 1:min(20, max(1, nrow(res)))), error = function(e) NULL)
    if (!is.null(p)) {
      out <- file.path(outdir, "metab_diff_bar.png")
      tryCatch({ ggplot2::ggsave(out, p, width = 8, height = 6, dpi = 300); written <- c(written, out) },
               error = function(e) NULL)
    }
  }

  emit(list(ok = TRUE, tool = "metab_diff", dataset = x$path, file = csv, files = written,
            method = method_ui, method_backend = method, group = group, taxa_level = taxa_level,
            n = nrow(res), n_significant = sig, preview = head_df(res),
            code = sprintf('td <- microeco::trans_diff$new(dataset = mt, method = "%s", group = "%s", taxa_level = "%s")\ntd$res_diff\n',
                           method, group, taxa_level)))
}

# ---- metab_mva -------------------------------------------------------------

do_metab_mva <- function() {
  x <- load_metab(); mt <- x$mt
  outdir <- pick_outdir()
  method <- as.character(req_get("method") %||% "PCA")[1]
  ncomp_req <- int_or(req_get("ncomp"), 2L)
  # ncomp is clamped to the data limit (matching the GUI, 2026-12-17): min(n_samples-1, n_features, 10)
  n_max <- suppressWarnings(min(nrow(mt$sample_table) - 1L, nrow(mt$otu_table)))
  ncomp <- min(max(ncomp_req, 2L), max(2L, min(10L, n_max)))
  group <- if (method %in% c("PLS-DA", "OPLS-DA")) {
    group_pick(mt, req_get("group"))
  } else {
    NULL
  }
  if (identical(method, "OPLS-DA")) {
    levels_g <- unique(as.character(mt$sample_table[[group]]))
    levels_g <- levels_g[!is.na(levels_g)]
    if (length(levels_g) != 2L) {
      decision_required(
        reason = "oplsda_needs_two_groups",
        message = sprintf("OPLS-DA supports only two groups; the current group='%s' has %d levels.", group, length(levels_g)),
        options = list(
          list(id = "use_plsda", label = "Switch to PLS-DA (supports multiple groups)", patch = list(method = "PLS-DA")),
          list(id = "choose_two_group_column", label = "I will switch to a grouping column with only two levels and resend", patch = list())
        ),
        gui_module = "mod_metab_mva",
        extra = list(levels = levels_g))
    }
  }
  measure <- as.character(req_get("measure") %||% "euclidean")

  if (is.null(mt$beta_diversity) || !measure %in% names(mt$beta_diversity)) {
    tryCatch(mt$cal_betadiv(method = measure),
             error = function(e) fail("mva_distance_failed", conditionMessage(e)))
  }
  tb <- tryCatch(microeco::trans_beta$new(dataset = mt, group = group, measure = measure),
                 error = function(e) fail("mva_object_failed", conditionMessage(e)))

  # PCA-only parameters (matching the GUI): square-root transform / feature loading arrow scaling
  trans_pca <- bool_or(req_get("trans"), FALSE)
  scale_species <- bool_or(req_get("scale_species"), FALSE)
  scale_ratio <- num_or(req_get("scale_species_ratio"), 0.8)
  ord_args <- list(method = method, ncomp = ncomp)
  if (identical(method, "PCA")) {
    ord_args$trans <- trans_pca
    ord_args$scale_species <- scale_species
    ord_args$scale_species_ratio <- scale_ratio
  } else if (identical(method, "PLS-DA")) {
    # orthoI / predI are ropls parameters passed through trans_beta$cal_ordination via ... (not explicit in the signature)
    ord_args$orthoI <- 0
    ord_args$predI <- ncomp
  } else {
    # OPLS-DA: predI = 1 and orthogonal components orthoI = ncomp - 1 (the old code wrongly used the PLS-DA values orthoI=0, predI=ncomp)
    orthoI <- int_or(req_get("orthoI"), ncomp - 1L)
    if (orthoI < ncomp - 1L) {
      fail("bad_param", sprintf("orthoI must be >= ncomp - 1 (ncomp = %d, orthoI = %d)", ncomp, orthoI))
    }
    ord_args$orthoI <- orthoI
    ord_args$predI <- 1L
  }
  tryCatch(do.call(tb$cal_ordination, ord_args),
           error = function(e) fail("mva_failed", conditionMessage(e)))

  sc <- as.data.frame(tb$res_ordination$scores)
  sc$SampleID <- rownames(sc)
  sc$Group <- if (is.null(group)) NA_character_ else
    as.character(mt$sample_table[[group]][match(sc$SampleID, rownames(mt$sample_table))])
  if (ncol(sc) >= 3L) names(sc)[1:2] <- c("Axis1", "Axis2")
  csv <- save_csv(sc, file.path(outdir, sprintf("metab_%s_scores.csv", gsub("[^A-Za-z0-9]", "", method))))

  written <- csv
  # Plot it ourselves to ensure group coloring and a legend (tb$plot_ordination's color parameters vary by version and are unreliable)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    p <- ggplot2::ggplot(sc, ggplot2::aes(x = Axis1, y = Axis2))
    if (!is.null(group)) p <- p + ggplot2::aes(color = Group)
    p <- p + ggplot2::geom_point(size = 2.4, alpha = 0.85) +
      ggplot2::labs(title = method, color = group %||% NULL) +
      theme_mec()
    out <- file.path(outdir, sprintf("metab_%s.png", gsub("[^A-Za-z0-9]", "", method)))
    tryCatch({ ggplot2::ggsave(out, p, width = 7, height = 5, dpi = 300); written <- c(written, out) },
             error = function(e) NULL)
  }

  emit(list(ok = TRUE, tool = "metab_mva", dataset = x$path, files = written,
            method = method, group = group, measure = measure, n = nrow(sc),
            ncomp = ncomp, ncomp_requested = ncomp_req,
            preview = head_df(sc[, intersect(c("SampleID", "Axis1", "Axis2", "Group"), colnames(sc)), drop = FALSE]),
            code = sprintf('mt$cal_betadiv(method = "%s")\ntb <- microeco::trans_beta$new(dataset = mt, group = "%s", measure = "%s")\ntb$cal_ordination(method = "%s", ncomp = %d)\n',
                           measure, group, measure, method, ncomp)))
}

# ---- metab_pathway ---------------------------------------------------------

do_metab_pathway <- function() {
  x <- load_metab(); mt <- x$mt
  outdir <- pick_outdir()
  # microeco's cal_pathway uses match.arg(c("kegg","metacyc","reactome","custom")), so lowercase is required
  db_type <- tolower(as.character(req_get("db_type") %||% "kegg")[1])
  id_type <- as.character(req_get("id_type") %||% "KEGG_ID")[1]

  db <- req_get("db_path")
  if (is.null(db) || !nzchar(as.character(db)[1])) {
    if (!identical(db_type, "kegg")) {
      fail("no_db_path", sprintf("%s requires req.db_path pointing at an RData file", db_type))
    }
    db <- system.file("extdata", "kegg_pathway_db", "KEGG_pathway_db.RData",
                      package = "microecoshiny")
    if (!nzchar(db)) fail("no_bundled_kegg", "bundled KEGG snapshot not found in the package")
  }
  db <- as.character(db)[1]
  if (!id_type %in% colnames(mt$tax_table)) {
    fail("bad_id_type", sprintf("'%s' is not a column of the metabolite annotation table", id_type),
         paste0("Available: ", paste(colnames(mt$tax_table), collapse = ", ")))
  }

  tm <- tryCatch(microeco::trans_metab$new(metab = mt),
                 error = function(e) fail("metab_object_failed", conditionMessage(e)))
  tryCatch(tm$cal_pathway(db_type = db_type, db_path = db, id_type = id_type),
           error = function(e) fail("pathway_failed", conditionMessage(e)))

  written <- character()
  warnings <- character()
  # microeco 2.4.x puts the mapping result in res_pathway_map (data.frame), with res_pathway NULL;
  # Try both, to avoid version differences producing an empty table
  pw <- tryCatch({
    r <- tm$res_pathway_map
    if (is.null(r)) r <- tm$res_pathway
    if (is.data.frame(r)) r
    else if (is.list(r) && !is.null(r$pathway)) as.data.frame(r$pathway)
    else as.data.frame(unclass(r))
  }, error = function(e) NULL)
  if (!is.null(pw) && nrow(pw)) {
    written <- c(written, save_csv(pw, file.path(outdir, "metab_pathway.csv")))
  } else {
    warnings <- c(warnings, "no_pathway_mapping: cal_pathway returned no mapping rows")
  }

  target <- as_chr(req_get("target_metabs"))
  target_defaulted <- !length(target)
  if (target_defaulted) {
    target <- tryCatch(rownames(mt$otu_table), error = function(e) character())
    warnings <- c(warnings,
                  paste0("target_metabs_defaulted_all: enrichment uses every metabolite as target, ",
                         "so enrichment_factor is ~1 and p-values are not informative; ",
                         "pass target_metabs (e.g. significant metabolites from metab_diff)"))
  }
  enr <- tryCatch({
    tm$cal_pathway_enrich(target_metabs = target,
                          background_metabs = NULL,
                          p_adjust_method = as.character(req_get("p_adjust") %||% "fdr"),
                          p_cutoff = num_or(req_get("p_cutoff"), 0.05),
                          min_metab_count = int_or(req_get("min_count"), 2L))
    as.data.frame(tm$res_pathway_enrich)
  }, error = function(e) {
    fail("pathway_enrich_failed", conditionMessage(e))
  })
  written <- c(written, save_csv(enr, file.path(outdir, "metab_pathway_enrich.csv")))

  emit(list(ok = TRUE, tool = "metab_pathway", dataset = x$path, files = written,
            db_type = db_type, db_path = db, id_type = id_type,
            n_pathways = if (is.null(pw)) 0L else nrow(pw), n_enriched = nrow(enr),
            target_defaulted = target_defaulted,
            warnings = if (length(warnings)) warnings else NULL,
            top_enriched = head_df(enr),
            code = sprintf('tm <- microeco::trans_metab$new(metab = mt)\ntm$cal_pathway(db_type = "%s", db_path = "%s", id_type = "%s")\ntm$cal_pathway_enrich(target_metabs = target_metabs)\n',
                           db_type, db, id_type)))
}

# ---- metab_match -----------------------------------------------------------

do_metab_match <- function() {
  x <- load_metab(); mt <- x$mt
  outdir <- pick_outdir()
  db <- req_get("db_path")
  if (is.null(db) || !nzchar(as.character(db)[1])) db <- metorigin_dir(bool_or(req_get("auto_download"), FALSE))

  tm <- tryCatch(microeco::trans_metab$new(metab = mt),
                 error = function(e) fail("metab_object_failed", conditionMessage(e)))
  tryCatch(tm$cal_match(database_path = as.character(db)[1],
                        method = as.character(req_get("method") %||% "fuzzy"),
                        maxDist = num_or(req_get("max_dist"), 0.2)),
           error = function(e) fail("match_failed", conditionMessage(e)))

  res <- tryCatch(as.data.frame(tm$res_match), error = function(e) NULL)
  if (is.null(res)) fail("match_empty", "res_match is empty")
  csv <- save_csv(res, file.path(outdir, "metab_match.csv"))

  emit(list(ok = TRUE, tool = "metab_match", dataset = x$path, file = csv,
            database = as.character(db)[1], n = nrow(res),
            n_matched = sum(!is.na(res[[ncol(res)]]), na.rm = TRUE),
            preview = head_df(res),
            code = sprintf('tm <- microeco::trans_metab$new(metab = mt)\ntm$cal_match(database_path = "%s")\n', db)))
}

# ---- metab_origin ----------------------------------------------------------

do_metab_origin <- function() {
  x <- load_metab(); mt <- x$mt
  y <- load_microb()
  outdir <- pick_outdir()
  db <- req_get("db_path")
  if (is.null(db) || !nzchar(as.character(db)[1])) db <- metorigin_dir(bool_or(req_get("auto_download"), FALSE))

  match_col <- as_chr(req_get("match_col"))
  if (!length(match_col)) {
    match_col <- intersect(c("HMDB_ID", "KEGG_ID"), colnames(mt$tax_table))
    if (!length(match_col)) match_col <- colnames(mt$tax_table)[1]
  }
  bac_level <- as.character(req_get("bac_level") %||% "Genus")
  if (!bac_level %in% c("OTU", colnames(y$mt$tax_table))) {
    fail("bad_bac_level", sprintf("'%s' is not a microbial taxonomic level", bac_level))
  }

  tm <- tryCatch(microeco::trans_metab$new(metab = mt, microb = y$mt),
                 error = function(e) fail("metab_object_failed", conditionMessage(e)))
  tryCatch(tm$cal_origin(database_path = as.character(db)[1],
                         match_col = match_col,
                         match_names_distance = num_or(req_get("max_dist"), 0.2),
                         bac_level = bac_level),
           error = function(e) fail("origin_failed", conditionMessage(e)))

  res <- tryCatch(tm$res_origin_list, error = function(e) NULL)
  if (is.null(res)) fail("origin_empty", "res_origin_list is empty")

  written <- character()
  flat <- lapply(names(res), function(n) {
    d <- tryCatch(as.data.frame(res[[n]]), error = function(e) NULL)
    if (is.null(d) || !nrow(d)) return(NULL)
    d$Item <- n
    d
  })
  flat <- flat[!vapply(flat, is.null, logical(1))]
  if (length(flat)) written <- c(written, save_csv(do.call(rbind, flat), file.path(outdir, "metab_origin.csv")))

  emit(list(ok = TRUE, tool = "metab_origin", dataset = x$path, microb_dataset = y$path,
            files = written, database = as.character(db)[1],
            match_col = match_col, bac_level = bac_level,
            n_metabolites = tryCatch(nrow(mt$otu_table), error = function(e) NA),
            preview = if (length(flat)) head_df(flat[[1]]) else NULL,
            code = sprintf('tm <- microeco::trans_metab$new(metab = mt, microb = mt_microb)\ntm$cal_origin(database_path = "%s", match_col = c(%s), bac_level = "%s")\n',
                           db, paste(sprintf('"%s"', match_col), collapse = ", "), bac_level)))
}

# ---- metab_cor -------------------------------------------------------------

do_metab_cor <- function() {
  x <- load_metab(); mt <- x$mt
  y <- load_microb()
  outdir <- pick_outdir()
  top_n <- int_or(req_get("top_n"), 20L)
  method <- as.character(req_get("method") %||% "spearman")
  padj <- as.character(req_get("p_adjust") %||% "fdr")
  use_data <- metab_taxa_level(y$mt, req_get("microb_taxa_level"), "Genus")

  otu <- as.matrix(mt$otu_table)
  ord <- order(rowSums(otu, na.rm = TRUE), decreasing = TRUE)
  top <- rownames(otu)[utils::head(ord, top_n)]
  env <- as.data.frame(t(otu[top, , drop = FALSE]))
  rownames(env) <- colnames(otu)
  shared <- intersect(rownames(env), rownames(y$mt$sample_table))
  if (length(shared) < 3L) {
    fail("no_shared_samples", sprintf("metabolome and microbiome share only %d samples", length(shared)))
  }
  env <- env[shared, , drop = FALSE]

  sub <- microeco::clone(y$mt)
  sub$sample_table <- sub$sample_table[shared, , drop = FALSE]
  sub$tidy_dataset()
  if (!use_data %in% c("OTU") && is.null(sub$taxa_abund)) {
    tryCatch(sub$cal_abund(), error = function(e) NULL)
  }

  te <- tryCatch(microeco::trans_env$new(dataset = sub, add_data = env),
                 error = function(e) fail("env_failed", conditionMessage(e)))
  tryCatch(te$cal_cor(use_data = use_data, method = method, p_adjust_method = padj),
           error = function(e) fail("metab_cor_failed", conditionMessage(e)))

  res <- as.data.frame(te$res_cor)
  csv <- save_csv(res, file.path(outdir, "metab_microb_cor.csv"))

  written <- csv
  p <- tryCatch(te$plot_cor(), error = function(e) NULL)
  if (!is.null(p) && requireNamespace("ggplot2", quietly = TRUE)) {
    out <- file.path(outdir, "metab_microb_cor.png")
    tryCatch({ ggplot2::ggsave(out, p, width = 9, height = 7, dpi = 300); written <- c(written, out) },
             error = function(e) NULL)
  }

  emit(list(ok = TRUE, tool = "metab_cor", dataset = x$path, microb_dataset = y$path,
            files = written, top_n = top_n, method = method,
            n_shared_samples = length(shared), n_rows = nrow(res),
            preview = head_df(res),
            code = sprintf('te <- microeco::trans_env$new(dataset = mt_microb, add_data = env)\nte$cal_cor(use_data = "%s", method = "%s")\n',
                           use_data, method)))
}

# ---- metab_network ---------------------------------------------------------

do_metab_network <- function() {
  x <- load_metab(); mt <- x$mt
  y <- load_microb()
  outdir <- pick_outdir()
  db <- req_get("db_path")
  if (is.null(db) || !nzchar(as.character(db)[1])) db <- metorigin_dir(bool_or(req_get("auto_download"), FALSE))
  match_col <- as_chr(req_get("match_col"))
  if (!length(match_col)) match_col <- intersect(c("HMDB_ID", "KEGG_ID"), colnames(mt$tax_table))
  bac_level <- as.character(req_get("bac_level") %||% "Genus")

  tm <- tryCatch(microeco::trans_metab$new(metab = mt, microb = y$mt),
                 error = function(e) fail("metab_object_failed", conditionMessage(e)))
  tryCatch(tm$cal_origin(database_path = as.character(db)[1],
                         match_col = match_col,
                         match_names_distance = num_or(req_get("max_dist"), 0.2),
                         bac_level = bac_level),
           error = function(e) fail("origin_failed", conditionMessage(e)))
  tryCatch(tm$cal_origin_network(),
           error = function(e) fail("origin_network_failed", conditionMessage(e)))

  res <- tryCatch(tm$res_origin_network, error = function(e) NULL)
  if (is.null(res)) fail("origin_network_empty", "res_origin_network is empty")

  written <- character()
  edges <- tryCatch(as.data.frame(res$edges), error = function(e) NULL)
  nodes <- tryCatch(as.data.frame(res$nodes), error = function(e) NULL)
  if (!is.null(edges)) written <- c(written, save_csv(edges, file.path(outdir, "metab_origin_edges.csv")))
  if (!is.null(nodes)) written <- c(written, save_csv(nodes, file.path(outdir, "metab_origin_nodes.csv")))
  if (!length(written)) written <- c(written, save_csv(as.data.frame(unclass(res)), file.path(outdir, "metab_origin_network.csv")))
  if (!length(written)) fail("origin_network_empty", "network produced no table")

  emit(list(ok = TRUE, tool = "metab_network", dataset = x$path, microb_dataset = y$path,
            files = written,
            n_edges = if (!is.null(edges)) nrow(edges) else NA,
            n_nodes = if (!is.null(nodes)) nrow(nodes) else NA,
            code = sprintf('tm$cal_origin(database_path = "%s", bac_level = "%s")\ntm$cal_origin_network()\n',
                           db, bac_level)))
}

# ---- detect (top-level routing) -----------------------------------------------------

# Alignment with the GUI: the GUI uses a menu for domain selection (module_omics mapping); this tool adds a 'detect domain from data' layer.
# All evidence comes from the data structure itself, with no guessing:
#   microbiome  : has phylo_tree / rep_fasta, or tax_table contains Kingdom/Phylum
#   metabolome  : tax_table contains HMDB_ID/KEGG_ID/Super Class, or otu row names match KEGG/HMDB/mz/rt
DOMAIN_TOOLS <- list(
  microbiome = c("alpha", "alpha_diff", "beta", "core", "venn", "rarefy", "abund",
                 "composition", "diff", "env_cor", "env_ord", "env_mantel", "env_vpa",
                 "env_autocor", "network", "nullmodel", "func", "func_spe", "func_fr",
                 "func_tax4fun2", "phylo", "niche", "ml", "feast"),
  metabolome = c("metab_info", "metab_diff", "metab_mva", "metab_pathway"),
  joint = c("metab_match", "metab_origin", "metab_cor", "metab_network")
)

detect_domain <- function(mt) {
  tax_cols <- tryCatch(colnames(mt$tax_table), character(0), error = function(e) character(0))
  ids <- tryCatch(utils::head(rownames(mt$otu_table), 200), error = function(e) character())
  has_tree <- !is.null(mt$phylo_tree) || !is.null(mt$rep_fasta)
  rank_hit <- any(c("Kingdom", "Phylum", "Order", "Family", "Genus", "Species") %in% tax_cols)
  metab_hit <- any(c("HMDB_ID", "KEGG_ID", "Super Class", "Sub Class", "CAS", "PubChem") %in% tax_cols)
  id_hit <- any(grepl("^(HMDB\\d+|C\\d{5}|CHEM\\d+|LMDB\\d+)", ids)) ||
    any(grepl("(^|[_.])(mz|rt)\\d", ids, ignore.case = TRUE))

  # Metabolome evidence takes priority: HMDB/KEGG IDs are strong signals; the Class column exists on both sides and cannot be used as evidence
  if (metab_hit || id_hit) return("metabolome")
  if (has_tree || rank_hit) return("microbiome")
  # If none match: give a conservative judgment by row/column counts and note the confidence
  if (!length(tax_cols) && ncol(mt$otu_table) <= 500) return("metabolome")
  "microbiome"
}

do_detect <- function() {
  out <- list(ok = TRUE, tool = "detect", domains = character(0),
              datasets = list(), available = list(), joint = character(0),
              confidence = list(), note = NULL)

  d <- req_get("dataset") %||% file.path(pick_outdir(), "dataset.rds")
  m <- req_get("metab_dataset") %||% file.path(pick_outdir(), "metab_dataset.rds")
  d <- normalizePath(as.character(d)[1], winslash = "/", mustWork = FALSE)
  m <- normalizePath(as.character(m)[1], winslash = "/", mustWork = FALSE)

  if (file.exists(d)) {
    mt <- tryCatch(readRDS(d), error = function(e) NULL)
    if (!is.null(mt)) {
      dom <- detect_domain(mt)
      out$datasets$dataset <- list(path = d, guess = dom, summary = mt_summary(mt))
      if (!dom %in% out$domains) out$domains <- c(out$domains, dom)
      out$available[[dom]] <- unique(c(out$available[[dom]], DOMAIN_TOOLS[[dom]]))
      out$confidence$dataset <- "structural"
    }
  }
  if (file.exists(m)) {
    mt <- tryCatch(readRDS(m), error = function(e) NULL)
    if (!is.null(mt)) {
      dom <- detect_domain(mt)
      out$datasets$metab_dataset <- list(path = m, guess = dom, summary = metab_summary(mt))
      if (!dom %in% out$domains) out$domains <- c(out$domains, dom)
      out$available[[dom]] <- unique(c(out$available[[dom]], DOMAIN_TOOLS[[dom]]))
      out$confidence$metab_dataset <- "structural"
    }
  }

  if (!length(out$datasets)) {
    out$ok <- FALSE
    out$error <- "no_dataset"
    out$message <- "no dataset.rds / metab_dataset.rds found in outdir"
    out$hint <- "Run import first, or pass dataset / metab_dataset explicitly."
    emit(out); return(invisible(NULL))
  }

  # Joint analysis: enabled only when both metabolome and microbiome are present
  if (all(c("microbiome", "metabolome") %in% out$domains)) {
    out$joint <- DOMAIN_TOOLS$joint
    out$note <- "both domains detected; joint tools need metab_dataset + microb_dataset"
  } else if (identical(out$domains, "metabolome")) {
    out$note <- "metabolome only; joint tools stay locked until a microbiome dataset is provided"
  }

  out$tools_by_domain <- DOMAIN_TOOLS
  emit(out)
}
