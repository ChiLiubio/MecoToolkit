# analysis_div.R -- diversity / composition / differential abundance
# Depends on lib.R

# ---- alpha -----------------------------------------------------------------

do_alpha <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  measures <- as_chr(req_get("measures"))
  # Consistent with the GUI app_config$alpha_measures (9 items)
  if (!length(measures)) {
    measures <- c("Observed", "Chao1", "ACE", "Shannon", "Simpson",
                  "Pielou", "InvSimpson", "Fisher", "Coverage")
  }
  pd <- bool_or(req_get("pd"), FALSE)
  warnings <- character()

  if (pd && is.null(mt$phylo_tree)) {
    decision_required(
      reason = "no_tree",
      message = "PD (Faith's phylogenetic diversity) was requested but the dataset has no phylo_tree; the GUI does not silently disable PD, please choose the next step.",
      options = list(
        list(id = "pd_false", label = "Skip PD and use only the other alpha measures", patch = list(pd = FALSE)),
        list(id = "add_tree", label = "I will add the phylogenetic tree first, then rerun (include .nwk / QIIME2 tree at import)", patch = list())
      ),
      gui_module = "mod_alpha")
  }

  tryCatch(mt$cal_alphadiv(measures = measures, PD = pd),
           error = function(e) fail("alpha_failed", conditionMessage(e)))

  df <- as.data.frame(mt$alpha_diversity)
  df$SampleID <- rownames(df)
  group <- req_get("group")
  if (!is.null(group) && nzchar(as.character(group)[1])) {
    group <- group_pick(mt, group)
    df$Group <- as.character(mt$sample_table[[group]][match(df$SampleID, rownames(mt$sample_table))])
  }

  csv <- save_csv(df, file.path(outdir, "alpha_diversity.csv"))
  persist(mt, x$path)

  code <- sprintf('mt$cal_alphadiv(measures = c(%s), PD = %s)\nmt$alpha_diversity\n',
                  paste(sprintf('"%s"', measures), collapse = ", "), pd)

  emit(list(ok = TRUE, tool = "alpha", dataset = x$path, file = csv,
            n = nrow(df), columns = colnames(df), preview = head_df(df),
            warnings = if (length(warnings)) warnings else NULL, code = code))
}

# ---- alpha_diff ------------------------------------------------------------

do_alpha_diff <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  warnings <- character()
  # The GUI requires alpha first; do not silently recompute it inside alpha_diff, to avoid changing data the user believes is already saved.
  if (is.null(mt$alpha_diversity)) {
    fail("no_alpha", "alpha_diversity is empty; run tool=alpha first, as the GUI requires.")
  }
  group <- group_pick(mt, req_get("group"))
  measures <- as_chr(req_get("measure"))
  if (!length(measures)) measures <- as_chr(req_get("measures"))
  if (!length(measures)) {
    measures <- if ("Shannon" %in% colnames(mt$alpha_diversity)) "Shannon" else colnames(mt$alpha_diversity)[1]
  }

  # GUI single-factor default is wilcox; one-way anova / multi-anova map to upstream anova in the GUI.
  method_ui <- as.character(req_get("method") %||% "wilcox")[1]
  method_map <- c("one-way anova" = "anova", "multi-anova" = "anova")
  method <- if (method_ui %in% names(method_map)) unname(method_map[method_ui]) else method_ui
  formula_methods <- c("scheirerRayHare", "lm", "lme", "multi-anova")
  formula <- as.character(req_get("formula") %||% "")[1]
  formula <- gsub("^~\\s*", "", trimws(formula))
  if (method_ui %in% formula_methods && !nzchar(formula)) {
    decision_required(
      reason = "formula_required",
      message = sprintf("The GUI's %s requires a model formula, which the current request did not provide; the GUI does not build formulas automatically.", method_ui),
      options = list(
        list(id = "use_wilcox", label = "Switch to wilcox (single-factor, no formula needed)", patch = list(method = "wilcox")),
        list(id = "use_one_way_anova", label = "Switch to one-way anova (no formula needed)", patch = list(method = "one-way anova")),
        list(id = "provide_formula", label = "I will add the formula and resend (e.g. \"Shannon ~ Group\")", patch = list())
      ),
      gui_module = "mod_alpha")
  }

  by_group <- as.character(req_get("by_group") %||% "")[1]
  by_group <- if (nzchar(by_group)) group_pick(mt, by_group) else NULL
  by_id <- as.character(req_get("by_ID") %||% "")[1]
  by_id <- if (nzchar(by_id)) group_pick(mt, by_id) else NULL
  if (method_ui %in% formula_methods && !is.null(by_group)) {
    decision_required(
      reason = "formula_by_group_conflict",
      message = "Model-formula methods in the GUI (lm/lme/multi-anova/scheirerRayHare) cannot be used together with by_group; clear by_group or switch to a single-factor method.",
      options = list(
        list(id = "drop_by_group", label = "Clear by_group and keep the current method", patch = list(by_group = NULL)),
        list(id = "use_wilcox", label = "Switch to wilcox (can stratify by by_group)", patch = list(method = "wilcox"))
      ),
      gui_module = "mod_alpha")
  }

  ta <- tryCatch(
    microeco::trans_alpha$new(dataset = mt, group = group,
                              by_group = by_group, by_ID = by_id),
    error = function(e) fail("alpha_object_failed", conditionMessage(e)))

  padj <- as.character(req_get("p_adjust_method") %||% "none")[1]
  alpha <- num_or(req_get("alpha"), 0.05)
  res <- list()
  for (m in measures) {
    args <- list(measure = m, method = method, alpha = alpha, p_adjust_method = padj)
    if (method_ui %in% formula_methods) args$formula <- formula
    if (identical(method_ui, "KW_dunn")) {
      letter <- req_get("KW_dunn_letter")
      if (!is.null(letter)) args$KW_dunn_letter <- bool_or(letter, FALSE)
    }
    if (identical(method_ui, "one-way anova")) {
      if (!is.null(req_get("anova_post_test"))) args$anova_post_test <- as.character(req_get("anova_post_test"))[1]
      if (!is.null(req_get("anova_varequal_test"))) args$anova_varequal_test <- bool_or(req_get("anova_varequal_test"), FALSE)
    }
    r <- tryCatch({
      do.call(ta$cal_diff, args)
      as.data.frame(ta$res_diff)
    }, error = function(e) {
      fail("alpha_diff_failed", sprintf("%s: %s", m, conditionMessage(e)))
    })
    r$Measure <- m
    res[[m]] <- r
  }
  out <- do.call(rbind, res)
  rownames(out) <- NULL

  csv <- save_csv(out, file.path(outdir, "alpha_diff.csv"))
  code <- sprintf('ta <- microeco::trans_alpha$new(dataset = mt, group = "%s")\nta$cal_diff(measure = "%s", method = "%s")\nta$res_diff\n',
                  group, measures[1], method)

  emit(list(ok = TRUE, tool = "alpha_diff", dataset = x$path, file = csv,
            group = group, method = method_ui, method_backend = method,
            by_group = by_group, by_ID = by_id,
            p_adjust_method = padj, measures = measures,
            n = nrow(out), preview = head_df(out),
            warnings = if (length(warnings)) warnings else NULL, code = code))
}

# ---- beta ------------------------------------------------------------------

do_beta <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  methods <- as_chr(req_get("methods"))
  # Consistent with the GUI app_config$beta_measures (7 items)
  if (!length(methods)) {
    methods <- c("bray", "jaccard", "aitchison", "euclidean", "canberra", "manhattan", "gower")
  }
  unifrac <- bool_or(req_get("unifrac"), FALSE)
  warnings <- character()

  if (unifrac && is.null(mt$phylo_tree)) {
    decision_required(
      reason = "no_tree",
      message = "UniFrac was requested but the dataset has no phylo_tree; the GUI does not silently disable UniFrac, please choose the next step.",
      options = list(
        list(id = "unifrac_false", label = "Skip UniFrac and use only the other beta distances", patch = list(unifrac = FALSE)),
        list(id = "add_tree", label = "I will add the phylogenetic tree first, then rerun (include .nwk / QIIME2 tree at import)", patch = list())
      ),
      gui_module = "mod_beta")
  }

  tryCatch(mt$cal_betadiv(method = methods, unifrac = unifrac),
           error = function(e) fail("beta_failed", conditionMessage(e)))

  group <- group_pick(mt, req_get("group"))
  tb <- tryCatch(
    microeco::trans_beta$new(dataset = mt, group = group, measure = methods[1]),
    error = function(e) fail("beta_object_failed", conditionMessage(e)))

  ord <- as.character(req_get("ordination") %||% "PCoA")
  if (identical(ord, "NMDS")) set.seed(123)
  tryCatch(tb$cal_ordination(method = ord, ncomp = 2),
           error = function(e) fail("ordination_failed", conditionMessage(e)))

  sc <- as.data.frame(tb$res_ordination$scores)
  sc$SampleID <- rownames(sc)
  sc$Group <- as.character(mt$sample_table[[group]][match(sc$SampleID, rownames(mt$sample_table))])
  if (ncol(sc) >= 3L) names(sc)[1:2] <- c("Axis1", "Axis2")
  csv <- save_csv(sc, file.path(outdir, sprintf("beta_%s_%s.csv", methods[1], ord)))

  tests <- as_chr(req_get("tests"))
  if (!length(tests)) tests <- if (bool_or(req_get("permanova"), FALSE)) "permanova" else character()
  test_out <- list()
  test_errors <- list()

  if ("permanova" %in% tests) {
    test_out$permanova <- tryCatch({
      tb$cal_manova(manova_all = TRUE)
      v <- as.data.frame(tb$res_manova); rownames(v) <- NULL; v
    }, error = function(e) {
      test_errors$permanova <<- conditionMessage(e); NULL
    })
  }
  if ("anosim" %in% tests) {
    test_out$anosim <- tryCatch({
      tb$cal_anosim(permutations = int_or(req_get("permutations"), 999))
      v <- as.data.frame(tb$res_anosim); rownames(v) <- NULL; v
    }, error = function(e) {
      test_errors$anosim <<- conditionMessage(e); NULL
    })
  }
  if ("betadisper" %in% tests) {
    test_out$betadisper <- tryCatch({
      tb$cal_betadisper()
      v <- tb$res_betadisper
      # permutest.betadisper cannot be passed directly to as.data.frame; the permutation test table is in $tab
      v <- if (inherits(v, "permutest.betadisper")) as.data.frame(v$tab) else as.data.frame(v)
      rownames(v) <- NULL; v
    }, error = function(e) {
      test_errors$betadisper <<- conditionMessage(e); NULL
    })
  }
  if ("group_distance" %in% tests) {
    test_out$group_distance <- tryCatch({
      tb$cal_group_distance()
      v <- as.data.frame(tb$res_group_distance); rownames(v) <- NULL; v
    }, error = function(e) {
      test_errors$group_distance <<- conditionMessage(e); NULL
    })
  }

  # When a requested test fails, do not silently omit a table; let the user decide which test to drop or which parameter to fix.
  if (length(test_errors)) {
    decision_required(
      reason = "test_failed",
      message = sprintf("The following beta tests failed: %s. The GUI does not silently skip failed tests.",
                        paste(sprintf("%s (%s)", names(test_errors), unlist(test_errors)), collapse = "; ")),
      options = list(
        list(id = "drop_failed_tests",
             label = sprintf("Drop the failed tests (%s) and continue", paste(names(test_errors), collapse = ", ")),
             patch = list(tests = setdiff(tests, names(test_errors)))),
        list(id = "stop", label = "I will stop and check the grouping / distance / parameters", patch = list())
      ),
      gui_module = "mod_beta",
      extra = list(failed_tests = test_errors))
  }

  # Each test has a different column structure; write them individually rather than forcing an rbind
  written <- character()
  for (nm in names(test_out)) {
    d <- test_out[[nm]]
    if (is.null(d)) next
    d$Test <- nm
    written <- c(written, save_csv(d, file.path(outdir, sprintf("beta_%s_%s.csv", nm, methods[1]))))
  }

  written <- c(csv, written)

  saveRDS(tb, sub("\\.rds$", ".beta.rds", x$path))
  persist(mt, x$path)

  code <- sprintf(paste0(
    'mt$cal_betadiv(method = c(%s), unifrac = %s)\n',
    'tb <- microeco::trans_beta$new(dataset = mt, group = "%s", measure = "%s")\n',
    'tb$cal_ordination(method = "%s", ncomp = 2)\n'),
    paste(sprintf('"%s"', methods), collapse = ", "), unifrac, group, methods[1], ord)

  emit(list(ok = TRUE, tool = "beta", dataset = x$path, file = csv, files = written,
            group = group, ordination = ord, n = nrow(sc),
            tests = test_out,
            preview = head_df(sc[, intersect(c("SampleID", "Axis1", "Axis2", "Group"), colnames(sc)), drop = FALSE]),
            warnings = if (length(warnings)) warnings else NULL, code = code))
}

# ---- core ------------------------------------------------------------------

# Equivalent to the local function in GUI mod_core.r:299: remove taxa whose rank is empty / "k__" / NA.
# The package does not export this function, so a ::: call would fail; it is reproduced here.
drop_empty_taxa <- function(mt_obj, taxrank) {
  tax <- mt_obj$tax_table
  if (is.null(tax) || !(taxrank %in% colnames(tax))) return(mt_obj)
  vals <- as.character(tax[[taxrank]])
  is_empty <- is.na(vals) | vals == "" | grepl("^[a-z]__$", vals)
  if (any(is_empty)) {
    keep <- rownames(tax)[!is_empty]
    mt_obj$otu_table <- mt_obj$otu_table[rownames(mt_obj$otu_table) %in% keep, , drop = FALSE]
    mt_obj$tidy_dataset()
  }
  mt_obj
}


do_core <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  taxrank <- taxa_col(mt, req_get("taxa_level"), "OTU")
  freq <- num_or(req_get("freq"), 0.5)
  rel <- num_or(req_get("rel_abund"), 0.0005)   # Consistent with the GUI mod_core.r slider default
  include_lowest <- bool_or(req_get("include_lowest"), FALSE)
  group <- req_get("group")
  if (!is.null(group) && nzchar(as.character(group)[1])) group <- group_pick(mt, group) else group <- NULL

  n_to_freq <- function(n) if (freq <= 1) max(1L, ceiling(freq * n)) else as.integer(freq)
  core_one <- function(base) {
    work <- microeco::clone(base)
    if (!identical(taxrank, "OTU")) {
      work <- work$merge_taxa(taxa = taxrank)
      work <- tryCatch(drop_empty_taxa(work, taxrank), error = function(e) work)
    }
    work$filter_taxa(rel_abund = rel, freq = n_to_freq(ncol(work$otu_table)),
                     include_lowest = include_lowest)
    work
  }

  if (is.null(group)) {
    work <- tryCatch(core_one(mt), error = function(e) fail("core_failed", conditionMessage(e)))
    taxa <- work$taxa_names()
    out <- data.frame(Taxa = taxa, stringsAsFactors = FALSE)
    detail <- list(All = out)
  } else {
    groups <- unique(as.character(mt$sample_table[[group]]))
    groups <- groups[!is.na(groups)]
    detail <- list()
    for (g in groups) {
      sub <- microeco::clone(mt)
      sub$sample_table <- sub$sample_table[sub$sample_table[[group]] == g, , drop = FALSE]
      sub$tidy_dataset()
      w <- tryCatch(core_one(sub), error = function(e) NULL)
      if (is.null(w)) next
      d <- data.frame(Taxa = w$taxa_names(), Group = g, stringsAsFactors = FALSE)
      detail[[g]] <- d
    }
    out <- if (length(detail)) do.call(rbind, detail) else data.frame(Taxa = character(), Group = character())
    rownames(out) <- NULL
  }

  csv <- save_csv(out, file.path(outdir, sprintf("core_%s.csv", taxrank)))
  code <- sprintf(paste0(
    'tmp <- microeco::clone(mt)\n',
    if (!identical(taxrank, "OTU")) sprintf('tmp <- tmp$merge_taxa(taxa = "%s")\n', taxrank) else '',
    'tmp$filter_taxa(rel_abund = %s, freq = %s)\ntmp$taxa_names()\n'), rel, n_to_freq(ncol(mt$otu_table)))

  emit(list(ok = TRUE, tool = "core", dataset = x$path, file = csv,
            taxa_level = taxrank, freq = freq, rel_abund = rel, group = group,
            n_core = nrow(out),
            by_group = if (!is.null(group) && nrow(out)) as.data.frame(table(group = out$Group), stringsAsFactors = FALSE) else NULL,
            preview = head_df(out), code = code))
}

# ---- venn ------------------------------------------------------------------

do_venn <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  group <- group_pick(mt, req_get("group"))
  taxa_level <- taxa_col(mt, req_get("taxa_level"), "OTU")
  ratio <- req_get("ratio")
  if (!is.null(ratio) && !as.character(ratio)[1] %in% c("seqratio", "numratio", "both")) ratio <- NULL

  # trans_venn takes an abundance table with rows=taxa and columns=groups; first average by group into a group-level table.
  work <- microeco::clone(mt)
  if (!identical(taxa_level, "OTU")) {
    work <- tryCatch(work$merge_taxa(taxa = taxa_level),
                     error = function(e) fail("venn_prep_failed", conditionMessage(e)))
  }
  otu <- tryCatch(as.matrix(work$otu_table),
                  error = function(e) fail("venn_prep_failed", conditionMessage(e)))
  st <- work$sample_table[[group]]
  groups <- unique(as.character(st))
  groups <- groups[!is.na(groups)]
  gm <- vapply(groups, function(g) {
    idx <- which(as.character(st) == g)
    if (!length(idx)) return(rep(0, nrow(otu)))
    rowMeans(otu[, idx, drop = FALSE])
  }, numeric(nrow(otu)))
  gm <- matrix(gm, nrow = nrow(otu), dimnames = list(rownames(otu), groups))
  gm <- gm[rowSums(gm) > 0, , drop = FALSE]
  if (!nrow(gm)) fail("venn_empty", "no taxa left after group aggregation")

  tv <- tryCatch(microeco::trans_venn$new(dataset = gm, ratio = ratio),
                 error = function(e) fail("venn_failed", conditionMessage(e)))
  dat <- tryCatch(as.data.frame(tv$data_summary), error = function(e) NULL)
  written <- character()
  if (!is.null(dat)) written <- c(written, save_csv(dat, file.path(outdir, "venn_summary.csv")))
  written <- c(written, save_csv(data.frame(Taxa = rownames(gm), gm, check.names = FALSE),
                                 file.path(outdir, sprintf("venn_table_%s.csv", taxa_level))))

  p <- tryCatch(tv$plot_venn(), error = function(e) NULL)
  if (!is.null(p) && requireNamespace("ggplot2", quietly = TRUE)) {
    out <- file.path(outdir, "venn.png")
    tryCatch({ ggplot2::ggsave(out, p, width = 6, height = 5, dpi = 300); written <- c(written, out) },
             error = function(e) NULL)
  }
  if (!length(written)) fail("venn_empty", "venn produced no output")

  code <- sprintf('work <- microeco::clone(mt)\notu <- as.matrix(work$otu_table)\ngm <- sapply(unique(work$sample_table[["%s"]]), function(g) rowMeans(otu[, work$sample_table[["%s"]] == g]))\ntv <- microeco::trans_venn$new(dataset = gm)\ntv$plot_venn()\n',
                  group, group)
  emit(list(ok = TRUE, tool = "venn", dataset = x$path, group = group, taxa_level = taxa_level,
            sets = groups, n_taxa = nrow(gm), files = written,
            preview = if (!is.null(dat)) head_df(dat) else NULL, code = code))
}

# ---- rarefy curve ----------------------------------------------------------

do_rarefy <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  if (bool_or(req_get("pd"), FALSE)) {
    decision_required(
      reason = "unsupported_option",
      message = "The GUI rarefaction curve has no PD switch; the current request asks for pd=true, which the skill will not silently ignore.",
      options = list(list(id = "drop_pd", label = "Skip PD and continue the rarefaction curve", patch = list(pd = FALSE))),
      gui_module = "mod_rarefy")
  }
  warnings <- character()
  depth <- as_chr(req_get("depth"))
  if (!length(depth)) depth <- seq(1000, min(mt$sample_sums()), length.out = 8)
  measures <- as_chr(req_get("measures"))
  if (!length(measures)) measures <- as_chr(req_get("measure"))
  if (!length(measures)) measures <- "Shannon"
  method <- as.character(req_get("method") %||% "rarefy")[1]
  seed <- int_or(req_get("seed"), 123L)

  # Reuse the GUI's rarefy_run(): it handles method=rarefy/SRS, rngseed, Fisher low-depth exclusion,
  # avoiding silent loss of the method parameter if the skill used trans_rarefy$new() itself.
  res <- tryCatch(
    microecoshiny:::rarefy_run(mt, measures, depth, method = method, seed = seed, lang = "en"),
    error = function(e) fail("rarefy_failed", conditionMessage(e)))
  if (!isTRUE(res$success)) fail("rarefy_failed", res$error %||% "rarefy_run failed")

  dat <- res$data
  written <- character()
  written <- c(written, save_csv(dat, file.path(outdir, "rarefy_curve.csv")))
  p <- tryCatch(res$obj$plot_rarefy(), error = function(e) NULL)
  if (is.null(p)) {
    warnings <- "rarefy_plot_failed: plot_rarefy() returned no ggplot object"
  } else if (requireNamespace("ggplot2", quietly = TRUE)) {
    out <- file.path(outdir, "rarefy_curve.png")
    ok <- tryCatch({ ggplot2::ggsave(out, p, width = 6, height = 4, dpi = 300); file.exists(out) },
                   error = function(e) FALSE)
    if (isTRUE(ok)) written <- c(written, out) else warnings <- "rarefy_plot_save_failed: ggsave failed"
  }

  emit(list(ok = TRUE, tool = "rarefy", dataset = x$path, files = written,
            depth = as.integer(depth), method = method, seed = seed,
            measures = res$measures %||% measures,
            excluded_measures = res$excluded_measures %||% NULL,
            warnings = if (length(warnings)) warnings else NULL,
            preview = head_df(dat),
            code = sprintf('microeco::trans_rarefy$new(dataset = mt, alphadiv = c(%s), depth = c(%s), method = "%s", rngseed = %d)\n',
                           paste(sprintf('"%s"', res$measures %||% measures), collapse = ", "),
                           paste(depth, collapse = ", "), method, seed)))
}

# ---- abundance table -------------------------------------------------------

do_abund <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  levels <- as_chr(req_get("levels"))
  if (!length(levels)) levels <- intersect(c("Phylum", "Class", "Order", "Family", "Genus"),
                                           colnames(mt$tax_table))
  if (!length(levels)) fail("no_taxa_level", "tax_table has no recognised rank")

  tryCatch(mt$cal_abund(), error = function(e) fail("abund_failed", conditionMessage(e)))
  written <- character()
  for (lv in levels) {
    d <- tryCatch(as.data.frame(mt$taxa_abund[[lv]]), error = function(e) NULL)
    if (is.null(d)) next
    d$Taxa <- rownames(d); rownames(d) <- NULL
    written <- c(written, save_csv(d, file.path(outdir, sprintf("abund_%s.csv", lv))))
  }
  persist(mt, x$path)
  if (!length(written)) fail("abund_empty", "no abundance table produced")

  emit(list(ok = TRUE, tool = "abund", dataset = x$path, files = written,
            levels = levels,
            code = "mt$cal_abund()\nmt$taxa_abund[[\"Genus\"]]\n"))
}

# ---- composition -----------------------------------------------------------

do_composition <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  taxrank <- taxa_col(mt, req_get("taxa_level"), "Genus")
  ntaxa <- int_or(req_get("ntaxa"), 10L)
  show <- num_or(req_get("show"), 0)
  group <- group_pick(mt, req_get("group"))
  plots <- as_chr(req_get("plots"))
  if (!length(plots)) plots <- "bar"

  ta <- tryCatch(
    microeco::trans_abund$new(dataset = mt, taxrank = taxrank, ntaxa = ntaxa,
                              show = show, groupmean = group),
    error = function(e) fail("composition_failed", conditionMessage(e)))

  written <- character()
  dat <- tryCatch(as.data.frame(ta$data_abund), error = function(e) NULL)
  if (!is.null(dat)) {
    written <- c(written, save_csv(dat, file.path(outdir, sprintf("composition_%s.csv", taxrank))))
  }

  draw <- function(kind) {
    p <- tryCatch({
      if (kind == "bar") ta$plot_bar(others_color = "grey90", legend_text_italic = FALSE)
      else if (kind == "heatmap") ta$plot_heatmap(facet = group, xtext_keep = FALSE, withmargin = FALSE)
      else if (kind == "pie") ta$plot_pie(facet_nrow = 2)
      else if (kind == "donut") ta$plot_donut()
      else if (kind == "box") ta$plot_box(group = group)
      else NULL
    }, error = function(e) NULL)
    if (is.null(p)) return(NULL)
    out <- file.path(outdir, sprintf("composition_%s_%s.png", taxrank, kind))
    tryCatch({ ggplot2::ggsave(out, p, width = 8, height = 5, dpi = 300); out },
             error = function(e) NULL)
  }
  for (k in plots) {
    f <- draw(k)
    if (!is.null(f)) written <- c(written, f)
  }

  emit(list(ok = TRUE, tool = "composition", dataset = x$path, files = written,
            taxa_level = taxrank, group = group, plots = plots,
            preview = if (!is.null(dat)) head_df(dat[, 1:min(6, ncol(dat)), drop = FALSE]) else NULL,
            code = sprintf('ta <- microeco::trans_abund$new(dataset = mt, taxrank = "%s", ntaxa = %d, groupmean = "%s")\nta$plot_bar()\n',
                           taxrank, ntaxa, group)))
}

# ---- diff ------------------------------------------------------------------

do_diff <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  method_ui <- as.character(req_get("method") %||% "wilcox")[1]
  # GUI UI names -> microeco upstream names. This must match mod_diff.r's method_map:
  # one-way anova / multi-anova -> anova，maaslin3 -> maaslin2 -> maaslin。
  method_map <- c(
    "LEfSe" = "lefse", "lefse" = "lefse",
    "maaslin3" = "maaslin", "maaslin2" = "maaslin", "maaslin" = "maaslin",
    "ALDEx2" = "ALDEx2_t", "ALDEx2_t" = "ALDEx2_t", "ALDEx2_kw" = "ALDEx2_kw",
    "one-way anova" = "anova", "multi-anova" = "anova", "anova" = "anova"
  )
  method <- if (method_ui %in% names(method_map)) unname(method_map[method_ui]) else method_ui
  canonical <- c("lefse", "rf", "metastat", "metagenomeSeq", "KW", "KW_dunn", "wilcox", "t.test",
                 "anova", "scheirerRayHare", "lm", "ancombc2", "ALDEx2_t", "ALDEx2_kw",
                 "DESeq2", "edgeR", "linda", "maaslin", "betareg", "lme", "glmm", "glmm_beta", "VIP")
  if (!method %in% canonical) {
    hit <- canonical[tolower(canonical) == tolower(method)]
    if (!length(hit)) {
      fail("bad_method", sprintf("unknown diff method: %s", method_ui),
           paste0("Available GUI values: see references/method-contract.md"))
    }
    method <- hit[1]
  }
  requested_method <- method_ui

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
        list(id = "provide_formula", label = "I will add the formula and resend (e.g. \"Taxon ~ Group\")", patch = list())
      ),
      gui_module = "mod_diff")
  }

  taxa_level <- taxa_col(mt, req_get("taxa_level"), "Genus")
  group <- group_pick(mt, req_get("group"))

  # Give concrete alternatives for common fixable errors instead of echoing the raw microeco message
  diff_fail <- function(msg) {
    if (grepl("only 2 groups", msg, ignore.case = TRUE)) {
      fail("bad_method", msg,
           "KW / KW_dunn need >= 3 groups; for two groups use wilcox / t.test / anova.")
    }
    if (grepl("No significant feature", msg, ignore.case = TRUE)) {
      fail("diff_no_significant", msg,
           paste0("LEfSe needs enough replicates (and usually >2 groups); with small samples nothing survives ",
                  "even after relaxing FDR. Prefer wilcox / t.test / anova for two groups, or add replicates. ",
                  "To loosen FDR anyway, pass p_adjust_method=\"none\"."))
    }
    if (grepl("ANCOMBC|ancombc2", msg) && grepl("group", msg, ignore.case = TRUE)) {
      fail("diff_failed", msg, "ancombc2 needs >= 3 groups and enough replicates per group.")
    }
    fail("diff_failed", msg)
  }

  pair <- as_chr(req_get("pair"))
  make_td <- function(use_pair) {
    a <- list(dataset = mt, method = method, group = group, taxa_level = taxa_level)
    if (use_pair) a$pair <- pair
    # p_adjust_method is a trans_diff parameter: LEfSe / ancombc2 can be completely killed by FDR with small samples
    if (!is.null(req_get("p_adjust_method")) && nzchar(as.character(req_get("p_adjust_method"))[1])) {
      a$p_adjust_method <- as.character(req_get("p_adjust_method"))[1]
    }
    if (!is.null(req_get("p_adjust"))) a$p_adjust <- as.numeric(req_get("p_adjust"))
    if (nzchar(formula)) a$formula <- formula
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
        gui_module = "mod_diff",
        extra = list(original_error = conditionMessage(e), pair = pair))
    } else diff_fail(conditionMessage(e))
  })

  res <- as.data.frame(td$res_diff)
  csv <- save_csv(res, file.path(outdir, sprintf("diff_%s_%s.csv", method, taxa_level)))

  pcol <- grep("^P\\.adj$|^p\\.adj$|^P\\.unadj$|^p\\.unadj$|p_value", colnames(res),
               value = TRUE, ignore.case = TRUE)
  pv <- if (length(pcol)) suppressWarnings(as.numeric(res[[pcol[1]]])) else numeric()
  sig <- if (length(pv)) sum(!is.na(pv) & pv < num_or(req_get("alpha"), 0.05)) else NA_integer_

  written <- csv
  plots <- as_chr(req_get("plots"))
  if (length(plots) && requireNamespace("ggplot2", quietly = TRUE)) {
    if ("bar" %in% plots) {
      p <- tryCatch(td$plot_diff_bar(use_number = 1:min(20, length(td$res_diff[[1]]))), error = function(e) NULL)
      if (!is.null(p)) {
        out <- file.path(outdir, "diff_bar.png")
        tryCatch({ ggplot2::ggsave(out, p, width = 8, height = 6, dpi = 300); written <- c(written, out) },
                 error = function(e) NULL)
      }
    }
    if ("volcano" %in% plots) {
      p <- tryCatch(td$plot_volcano(), error = function(e) NULL)
      if (!is.null(p)) {
        out <- file.path(outdir, "diff_volcano.png")
        tryCatch({ ggplot2::ggsave(out, p, width = 6, height = 5, dpi = 300); written <- c(written, out) },
                 error = function(e) NULL)
      }
    }
  }

  code <- sprintf('td <- microeco::trans_diff$new(dataset = mt, method = "%s", group = "%s", taxa_level = "%s")\ntd$res_diff\n',
                  method, group, taxa_level)

  emit(list(ok = TRUE, tool = "diff", dataset = x$path, file = csv, files = written,
            method = method,
            method_requested = if (!identical(requested_method, method)) requested_method else NULL,
            group = group, taxa_level = taxa_level,
            n = nrow(res), n_significant = sig,
            columns = colnames(res), preview = head_df(res), code = code))
}

# ---- summary_tables (corresponding to mod_sampletable / mod_skills_taxatable) -----------

do_summary_tables <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  what <- as_chr(req_get("tables"))
  if (!length(what)) what <- c("sample", "taxa")
  written <- character()
  out <- list(ok = TRUE, tool = "summary_tables", dataset = x$path, tables = what)

  otu <- tryCatch(as.matrix(mt$otu_table), error = function(e) NULL)
  if (is.null(otu)) fail("no_otu", "otu_table is not readable as a matrix")

  if ("sample" %in% what) {
    st <- as.data.frame(mt$sample_table)
    d <- data.frame(SampleID = colnames(otu),
                    total_reads = as.numeric(colSums(otu)),
                    detected_taxa = as.integer(colSums(otu > 0)),
                    stringsAsFactors = FALSE)
    keep <- intersect(colnames(st), names(st)[vapply(st, function(z) {
      u <- unique(as.character(z)); length(u) > 1 && length(u) <= 20
    }, logical(1))])
    if (length(keep)) {
      d <- cbind(d, st[match(d$SampleID, rownames(st)), keep, drop = FALSE])
    }
    written <- c(written, save_csv(d, file.path(outdir, "summary_samples.csv")))
    out$sample_preview <- head_df(d)
    out$n_samples <- nrow(d)
  }

  if ("taxa" %in% what) {
    ranks <- intersect(c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
                       colnames(mt$tax_table))
    rows <- list()
    rs_all <- rowSums(otu)
    for (rk in ranks) {
      vals <- as.character(mt$tax_table[[rk]])
      present <- !(is.na(vals) | vals == "" | grepl("^[a-z]__$", vals))
      if (!any(present)) next
      v <- vals[present]
      rs <- rs_all[present]
      # Both come from the same tapply, keeping names and lengths consistent (mixing in table would misalign NA names)
      agg <- tapply(rs, v, sum)
      nf <- tapply(rs, v, length)
      nms <- names(agg)
      if (is.null(nms) || !length(nms)) next
      rows[[rk]] <- data.frame(Rank = rk, Taxa = nms,
                               n_features = as.integer(nf[nms]),
                               total_abundance = as.numeric(agg),
                               stringsAsFactors = FALSE)
    }
    if (length(rows)) {
      tab <- do.call(rbind, rows)
      rownames(tab) <- NULL
      tab <- tab[order(tab$Rank, -tab$total_abundance), ]
      written <- c(written, save_csv(tab, file.path(outdir, "summary_taxa.csv")))
      out$taxa_preview <- head_df(tab)
      out$n_ranks <- length(ranks)
    }
  }

  if (!length(written)) fail("nothing_written", "no summary table produced")
  out$files <- written
  emit(out)
}
