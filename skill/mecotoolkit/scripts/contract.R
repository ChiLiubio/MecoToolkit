# contract.R -- GUI method contract (single source of truth)
#
# Every entry must cite a source in microecoshiny's mod_*.r (src field).
# Important: the GUI's radio/select choices are not always the same as app_config$*
#       (for example, the diff UI has one-way anova / maaslin3, while app_config has anova / maaslin2).
#       This file follows UI choices + the server-side method_map, not app_config.
#
# Rules:
#   1) Values outside the contract -> decision_required(reason="not_in_gui"); allowed only when the user sets allow_non_gui=true;
#   2) Inside the contract but implemented=FALSE -> decision_required(reason="not_implemented");
#      silently accepting and then ignoring is not allowed;
#   3) When a method/backend change is needed at runtime, also return decision_required; never substitute on your own.

MEC_GUI_CONTRACT <- list(

  # ---- alpha / alpha_diff：mod_alpha.r ----
  alpha = list(
    measures = list(
      values = c("Observed", "Chao1", "ACE", "Shannon", "Simpson",
                 "Pielou", "InvSimpson", "Fisher", "Coverage"),
      src = "app_config.r: alpha_measures；mod_alpha.r measure selectize"
    )
  ),
  alpha_diff = list(
    method = list(
      values = c("KW", "KW_dunn", "wilcox", "t.test", "one-way anova",
                 "multi-anova", "scheirerRayHare", "lm", "lme"),
      src = "mod_alpha.r: diff_method_multi (multi-anova/scheirerRayHare/lm/lme) + diff_method_single (KW/KW_dunn/wilcox/t.test/one-way anova)"
    ),
    p_adjust_method = list(
      values = c("none", "bonferroni", "holm", "BH", "BY", "hochberg"),
      src = "mod_alpha.r: p_adjust_method"
    )
  ),

  # ---- beta：mod_beta.r ----
  beta = list(
    methods = list(
      values = c("bray", "jaccard", "aitchison", "euclidean",
                 "canberra", "manhattan", "gower"),
      src = "app_config.r: beta_measures；mod_beta.r beta measure selectize"
    ),
    ordination = list(
      values = c("PCoA", "NMDS", "PCA", "DCA"),
      src = "app_config.r: ordination_methods；mod_beta.r ordination tabs"
    ),
    tests = list(
      values = c("permanova", "anosim", "betadisper", "group_distance"),
      src = "mod_beta.r: perMANOVA / ANOSIM / BETADISPER / group distance tabs"
    )
  ),

  # ---- Network: mod_network.r ----
  network = list(
    network_method = list(
      values = c("FlashWeave", "SpiecEasi", "sparcc", "spearman", "pearson",
                 "beemStatic", "COR"),
      src = "mod_network.r: net_network_method = FlashWeave/SpiecEasi/sparcc/spearman/pearson/beemStatic; COR is the skill's internal combination of the three correlation methods, not a standalone UI item; gcoda is not in the UI"
    ),
    cor_method = list(
      values = c("pearson", "spearman", "sparcc"),
      src = "mod_network.r: the three correlation methods of net_network_method (mapped to COR)"
    ),
    spiecEasi_method = list(
      values = c("mb", "glasso"),
      src = "mod_network.r: net_spieceasi_method"
    ),
    # Not a GUI control, but an explicit backend choice in the skill: the GUI uses Julia first for sparcc/spearman/pearson/
    # SpiecEasi/beemStatic/FlashWeave; auto reproduces that behavior; r is allowed
    # only when the user explicitly chooses it at a decision point (the result is marked degraded).
    network_backend = list(
      values = c("auto", "julia", "r"),
      src = "mod_network.r: julia_available() decides the backend; the skill uses network_backend for explicit control"
    ),
    module_method = list(
      values = c("cluster_fast_greedy", "cluster_walktrap", "cluster_edge_betweenness",
                 "cluster_infomap", "cluster_label_prop", "cluster_leading_eigen",
                 "cluster_louvain", "cluster_spinglass", "cluster_optimal"),
      src = "mod_network.r: module_method"
    )
  ),

  # ---- Null models: mod_nullmodel.r ----
  nullmodel = list(
    metrics = list(
      values = c("betaNTI", "betaMPD", "NRI", "NTI", "NST", "Cscore", "rcBray"),
      # rcBray is provided separately by mod_skills_assembly in the GUI; this tool does not implement it yet.
      # Classify it as not_implemented (not not_in_gui) so users do not think the GUI lacks this capability.
      not_implemented_values = c("rcBray"),
      src = "mod_nullmodel.r: betaMPD/betaNTI/NRI/NTI/NST/Cscore tabs; rcBray is computed separately in mod_skills_assembly and is not in this tool"
    ),
    null_model = list(
      values = c("taxa.labels", "richness", "frequency", "sample.pool",
                 "phylogeny.pool", "independentswap", "trialswap"),
      src = "mod_nullmodel.r: null_model_opts"
    ),
    nst_method = list(
      values = c("tNST", "pNST"),
      src = "mod_nullmodel.r: null_nst_method"
    ),
    nst_test_method = list(
      values = c("nst.boot", "nst.panova"),
      src = "mod_nullmodel.r: null_nst_test_method",
      implemented = TRUE
    )
  ),

  # ---- Source tracking (feast): mod_feast.r (built-in SourceTrack engine since 2026-12-06) ----
  # Among the GUI's adjustable parameters only different_sources_flag is a finite enum;
  # coverage / id_col / env_col / source_sink_col are column names or numbers and have no value contract.
  feast = list(
    different_sources_flag = list(
      values = c("0", "1"),
      src = "mod_feast.r: feast_different_sources (GUI default 1; =1 requires an id column)"
    )
  ),

  # ---- Environmental factors: mod_env.r ----
  env_cor = list(
    method = list(
      values = c("pearson", "spearman", "kendall", "maaslin"),
      src = "mod_env.r: cor_method；microeco trans_env$cal_cor match.arg"
    ),
    p_adjust_method = list(
      values = c("fdr", "holm", "bonferroni", "none", "BH", "BY"),
      src = "mod_env.r: cor_p_adjust_method"
    ),
    p_adjust_type = list(
      values = c("All", "Taxa", "Env"),
      src = "mod_env.r: cor_p_adjust_type"
    ),
    p_adjust = list(
      values = c("fdr", "holm", "bonferroni", "none", "BH", "BY"),
      src = "mod_env.r: cor_p_adjust_method (named p_adjust in the skill)"
    )
  ),
  env_ord = list(
    method = list(
      values = c("RDA", "dbRDA", "CCA"),
      src = "mod_env.r: ord_method (note the upstream spelling is dbRDA, not db-RDA)"
    )
  ),
  env_mantel = list(
    method = list(
      values = c("pearson", "spearman", "kendall"),
      src = "mod_env.r: mantel_method"
    )
  ),

  # ---- Differential abundance: mod_diff.r ----
  diff = list(
    method = list(
      values = c("KW", "KW_dunn", "wilcox", "t.test", "scheirerRayHare",
                 "one-way anova", "multi-anova", "lefse", "rf", "metastat",
                 "metagenomeSeq", "ALDEx2_t", "ALDEx2_kw", "DESeq2", "edgeR",
                 "lm", "betareg", "lme", "glmm", "glmm_beta", "ancombc2",
                 "linda", "maaslin3"),
      src = "mod_diff.r: diff_method radioButtons；server method_map: one-way anova/multi-anova -> anova, maaslin3 -> maaslin2"
    ),
    p_adjust_method = list(
      values = c("fdr", "holm", "bonferroni", "none", "BH", "BY"),
      src = "mod_diff.r: p_adjust_method"
    )
  ),

  # ---- Metabolome differential: mod_metab_diff.r (the design page shares method names with diff)----
  metab_diff = list(
    method = list(
      values = c("KW", "KW_dunn", "wilcox", "t.test", "scheirerRayHare",
                 "one-way anova", "multi-anova", "lefse", "rf", "metastat",
                 "metagenomeSeq", "ALDEx2_t", "ALDEx2_kw", "DESeq2", "edgeR",
                 "lm", "betareg", "lme", "glmm", "glmm_beta", "ancombc2",
                 "linda", "maaslin3"),
      src = "mod_metab_diff.r: design-page method; shares UI method names with mod_diff.r"
    ),
    p_adjust_method = list(
      values = c("fdr", "holm", "bonferroni", "none", "BH", "BY"),
      src = "mod_metab_diff.r: p_adjust_method"
    )
  ),

  # ---- Niche: mod_niche.r ----
  niche = list(
    method_breadth = list(
      values = c("levins", "OMI", "hypervolume", "TPD"),
      src = "mod_niche.r: niche_breadth_method"
    ),
    method_overlap = list(
      values = c("pianka", "OMI", "hypervolume", "TPD"),
      src = "mod_niche.r: niche_overlap_method"
    )
  ),

  # ---- Rarefaction / normalization / machine learning ----
  rarefy = list(
    method = list(
      values = c("rarefy", "SRS"),
      src = "mod_rarefy.r: rarefy_method；rarefy_run(method=)"
    ),
    measures = list(
      values = c("Observed", "Chao1", "ACE", "Shannon", "Simpson",
                 "Pielou", "InvSimpson", "Fisher", "Coverage"),
      src = "mod_rarefy.r: alpha_measure selectize（app_config$alpha_measures）"
    )
  ),
  preprocess = list(
    norm = list(
      values = c("rarefy", "SRS", "clr", "rclr", "GMPR", "CSS", "TSS",
                 "eBay", "TMM", "DESeq2", "Wrench", "RLE"),
      src = "mod_norm.r + app_config$norm_methods"
    ),
    transform = list(
      values = c("log", "AST", "total", "max", "frequency", "normalize", "range", "standardize",
                 "pa", "chi.square", "hellinger", "log10", "log1p", "pareto"),
      src = "mod_norm.r + app_config$trans_methods / metab_trans_methods"
    )
  ),
  # ---- batch_correct: the "Batch correction" tab of data preparation (mod_batchcorr.r) ----
  # All values come from radio/select choices in mod_batchcorr.r; the three taus presets are in
  # taus_choices (standard 199 / fast 99 / fine 399), and a raw "a:b:c" string is also accepted.
  batch_correct = list(
    run_mode = list(
      values = c("standard", "tune"),
      src = "mod_batchcorr.r: batch_run_mode radioButtons"
    ),
    mode = list(
      values = c("conqur", "conqur_libsize"),
      src = "mod_batchcorr.r: batch_mode radioButtons"
    ),
    quantile_type = list(
      values = c("standard", "lasso"),
      src = "mod_batchcorr.r: batch_quantile_type radioButtons"
    ),
    lambda_quantile = list(
      values = c("2p/n", "2p/logn"),
      src = "mod_batchcorr.r: batch_lambda selectInput"
    ),
    taus = list(
      values = c("standard", "fast", "fine",
                 "0.005:0.005:0.995", "0.01:0.01:0.99", "0.0025:0.0025:0.9975"),
      src = "mod_batchcorr.r: batch_taus / tune_taus (taus_choices)"
    )
  ),
  ml = list(
    method = list(
      values = c("rf", "svmRadial", "svmLinear", "logreg", "xgbLinear", "lasso",
                 "enet", "gbm", "nb", "knn", "rpart", "bstTree"),
      src = "mod_ml.r: ml_train_method"
    ),
    tc_method = list(
      values = c("repeatedcv", "cv", "boot", "LOOCV", "LGOCV", "none"),
      src = "mod_ml.r: ml_tc_method"
    )
  ),

  # ---- Transcriptome / metabolome ----
  trans_de = list(
    method = list(
      values = c("DESeq2-Wald", "DESeq2-LRT", "edgeR-QLF", "edgeR-LRT", "limma-voom"),
      src = "mod_trans_de.r: trans_de_method_ui / methods"
    )
  ),
  trans_enrich = list(
    analysis = list(
      values = c("ora", "gsea"),
      src = "mod_trans_enrich.r: ora_tab / gsea_tab"
    )
  ),
  trans_wgcna = list(
    net_type = list(
      values = c("unsigned", "signed", "signed hybrid"),
      src = "mod_trans_wgcna.r: wgcna_net_type"
    ),
    cor_type = list(
      values = c("pearson", "bicor"),
      src = "mod_trans_wgcna.r: wgcna_cor_type"
    ),
    trait_cor = list(
      values = c("pearson", "bicor"),
      src = "mod_trans_wgcna.r: wgcna_mt_cor"
    ),
    filter_by = list(
      values = c("variance", "mad", "mean"),
      src = "mod_trans_wgcna.r: wgcna_filter_by"
    )
  ),
  metab_mva = list(
    method = list(
      values = c("PCA", "PLS-DA", "OPLS-DA"),
      src = "mod_metab_mva.r: mva_method"
    )
  ),
  metab_pathway = list(
    db_type = list(
      values = c("kegg", "metacyc", "reactome", "custom"),
      src = "mod_metab_pathway.r: pathway_db_type"
    )
  ),

  # ---- Function prediction: mod_func.r ----
  func_tax4fun2 = list(
    database_mode = list(
      values = c("Ref99NR", "Ref100NR"),
      src = "mod_func.r: func_t2k_database_mode"
    )
  ),
  func_faprotax2 = list(
    mode = list(
      values = c("taxonomy", "sequence"),
      src = "mod_func.r: func_fa2_mode"
    ),
    normalize = list(
      values = c("none", "binarize_before_collapsing", "columns_before_collapsing",
                 "rows_before_collapsing", "columns_before_collapsing_excluding_unassigned",
                 "columns_after_collapsing", "rows_after_collapsing",
                 "binarize_after_collapsing"),
      src = "mod_func.r: func_fa2_normalize"
    ),
    hsp_algorithm = list(
      values = c("config", "Markov", "binomial", "empirical_probabilities",
                 "max_parsimony", "nearest_neighbor", "naive"),
      src = "mod_func.r: func_fa2_algorithm"
    ),
    unknown_ref_states = list(
      values = c("config", "omit", "absent", "present"),
      src = "mod_func.r: func_fa2_urs"
    ),
    placement_failure = list(
      values = c("omit_otus", "error"),
      src = "mod_func.r: func_fa2_placement_failure"
    ),
    placement_rate_model = list(
      values = c("mean", "free"),
      src = "mod_func.r: func_fa2_rate_model"
    )
  )
)

# For normalization: different spellings of the same concept in the GUI and microeco.
# Note: Only validation-oriented normalization happens here; the request itself is unchanged; handlers still need their own method_map.
MEC_GUI_ALIASES <- list(
  diff = list(
    "LEfSe" = "lefse", "lefse" = "lefse",
    "maaslin" = "maaslin3", "maaslin2" = "maaslin3", "maaslin3" = "maaslin3",
    "ALDEx2" = "ALDEx2_t", "ALDEx2_t" = "ALDEx2_t", "ALDEx2_kw" = "ALDEx2_kw",
    "anova" = "one-way anova",
    "KW" = "KW", "KW_dunn" = "KW_dunn"
  ),
  alpha_diff = list(
    "anova" = "one-way anova",
    "KW" = "KW", "KW_dunn" = "KW_dunn"
  ),
  network = list(
    # The three correlation methods are separate radio items in the GUI but are combined into COR + cor_method in the skill.
    "spearman" = "spearman", "pearson" = "pearson", "sparcc" = "sparcc"
  )
)

contract_canon <- function(tool, param, value) {
  al <- MEC_GUI_ALIASES[[tool]][[param]]
  if (is.null(al)) return(value)
  hit <- al[[value]]
  if (is.null(hit)) value else hit
}

# A length-0 return means compliant; otherwise a list of violations is returned.
# Each item contains type = "not_in_gui" | "not_implemented".
contract_violations <- function(tool, req) {
  spec <- MEC_GUI_CONTRACT[[tool]]
  if (is.null(spec)) return(list())
  out <- list()
  for (p in names(spec)) {
    v <- req[[p]]
    if (is.null(v) || !length(v)) next
    vals <- as.character(unlist(v, use.names = FALSE))
    allowed <- spec[[p]]$values
    vals <- vapply(vals, function(x) contract_canon(tool, p, x), character(1), USE.NAMES = FALSE)
    bad <- vals[!tolower(vals) %in% tolower(allowed)]
    if (length(bad)) {
      out[[p]] <- list(
        type = "not_in_gui", param = p, value = bad,
        allowed = allowed, src = spec[[p]]$src)
      next
    }
    # Value-level "not implemented": the value exists in the GUI but the current skill does not implement it.
    # It must be reported as not_implemented, not not_in_gui (otherwise users think the GUI lacks the capability).
    ni_vals <- spec[[p]]$not_implemented_values
    if (length(ni_vals)) {
      hit <- vals[tolower(vals) %in% tolower(ni_vals)]
      if (length(hit)) {
        out[[p]] <- list(
          type = "not_implemented", param = p, value = hit,
          allowed = allowed, src = spec[[p]]$src)
        next
      }
    }
    if (isFALSE(spec[[p]]$implemented)) {
      out[[p]] <- list(
        type = "not_implemented", param = p, value = vals,
        allowed = allowed, src = spec[[p]]$src)
    }
  }
  out
}

# Generate options for a violation.
contract_options <- function(violations) {
  opts <- list()
  for (nm in names(violations)) {
    v <- violations[[nm]]
    if (identical(v$type, "not_implemented")) {
      opts[[length(opts) + 1L]] <- list(
        id = sprintf("unsupported_%s", v$param),
        label = sprintf("This capability is not available in the current skill yet (supported by the GUI: %s); stopping rather than using an approximation",
                        v$param),
        patch = list()
      )
      next
    }
    for (a in v$allowed) {
      opts[[length(opts) + 1L]] <- list(
        id = sprintf("use_%s_%s", v$param, gsub("[^A-Za-z0-9]+", "_", a)),
        label = sprintf("Switch to %s = \"%s\" (supported by the GUI)", v$param, a),
        patch = stats::setNames(list(a), v$param)
      )
    }
    opts[[length(opts) + 1L]] <- list(
      id = sprintf("confirm_%s_non_gui", v$param),
      label = sprintf("I confirm I want %s = \"%s\", which is outside the GUI, and will mark the result non_gui", v$param,
                      paste(v$value, collapse = ", ")),
      patch = list(allow_non_gui = TRUE)
    )
  }
  opts
}

# Unified exit point for decisions required from the user
decision_required <- function(reason, message, options = list(), gui_module = NULL,
                             extra = list()) {
  fail("decision_required", message,
       paste0("Choose one of the options (or edit the request parameters directly) and resend; the skill will not substitute methods on its own."),
       c(list(decision_required = TRUE, reason = reason, gui_module = gui_module,
              options = options), extra))
}
