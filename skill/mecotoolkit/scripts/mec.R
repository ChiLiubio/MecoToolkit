#!/usr/bin/env Rscript
# MecoToolkit headless runner (B route)
# Preferred entry point (runtime discovery + doctor):
#   python mec.py <tool> --request req.json --out res.json [--outdir DIR]
# Direct entry (only when the Rscript path is already known):
#   Rscript mec.R <tool> --request req.json --out res.json [--outdir DIR]
# Tools: probe datapack import info preprocess export load_session
#        alpha alpha_diff beta core venn rarefy abund composition diff
#        env_cor env_ord env_mantel env_vpa env_autocor network nullmodel
#        func func_spe func_fr func_tax4fun2 func_faprotax2 phylo niche ml feast
#
# Convention: always return the ok field, keep the process exit code at 0, and let the caller judge success from the JSON.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  cat('{"ok":false,"error":"usage","message":"mec.R <tool> --request <file> --out <file>"}\n')
  quit(save = "no", status = 0L)
}
TOOL <- args[[1L]]

# On Windows, Rscript defaults to LC_CTYPE=C, and jsonlite::toJSON escapes non-ASCII paths/messages into
# <U+XXXX>，<U+XXXX>, making errors unreadable. Switch to UTF-8 at startup (without changing collation).
for (.loc in c(".UTF-8", "en_US.UTF-8", "zh_CN.UTF-8")) {
  if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", .loc)))) break
}
rm(.loc)

argval <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i >= length(args)) return(default)
  args[[i + 1L]]
}

REQ_FILE <- argval("--request")
OUT_FILE <- argval("--out")
CLI_OUTDIR <- argval("--outdir")

req <- list()
if (!is.null(REQ_FILE) && nzchar(REQ_FILE) && file.exists(REQ_FILE)) {
  req <- tryCatch(jsonlite::fromJSON(REQ_FILE, simplifyVector = FALSE),
                  error = function(e) list())
}

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
SCRIPT_DIR <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE))
} else {
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

# Consistent with the environment injected by src/r-launcher.js: portable Julia / BLAST are not on the system PATH,
# unless explicitly prepended, microecoshiny:::julia_available() returns FALSE,
# the null-model betaNTI/betaMPD/NRI/NTI and network FlashWeave methods all degrade or fail.
.mec_home <- Sys.getenv("MECOTOOLKIT_HOME")
if (!nzchar(.mec_home) || !dir.exists(.mec_home)) {
  .mec_home <- normalizePath(file.path(R.home(), "../.."), winslash = "/", mustWork = FALSE)
} else {
  .mec_home <- normalizePath(.mec_home, winslash = "/", mustWork = FALSE)
}
for (.pair in list(
  list(bin = file.path(.mec_home, "resources", "julia", "bin"),
       env = list(JULIA_DEPOT_PATH = file.path(.mec_home, "resources", "julia_depot"),
                  JULIA_PROJECT = file.path(.mec_home, "resources", "julia_env"))),
  list(bin = file.path(.mec_home, "resources", "blast", "bin"), env = list())
)) {
  if (dir.exists(.pair$bin)) {
    .cur <- Sys.getenv("PATH")
    if (!grepl(.pair$bin, .cur, fixed = TRUE)) {
      Sys.setenv(PATH = paste(.pair$bin, .cur, sep = .Platform$path.sep))
    }
    for (.k in names(.pair$env)) {
      if (dir.exists(.pair$env[[.k]])) do.call(Sys.setenv, stats::setNames(list(.pair$env[[.k]]), .k))
    }
  }
}
rm(.pair, .cur, .k, .mec_home)

for (f in c("lib.R", "contract.R", "analysis_div.R", "analysis_env.R", "analysis_func.R",
            "analysis_batch.R", "analysis_metab.R", "analysis_trans.R", "analysis_multi.R")) {
  p <- file.path(SCRIPT_DIR, f)
  if (!file.exists(p)) {
    cat(sprintf('{"ok":false,"error":"missing_module","message":"%s not found"}\n', f))
    quit(save = "no", status = 0L)
  }
  source(p, local = FALSE)
}

# ---- probe -----------------------------------------------------------------

do_probe <- function() {
  home <- app_home()
  # With skip_julia=TRUE, no Julia probe is started: probe drops from 20-50 s to 2-3 s,
  # at the cost of julia_version / nullmodel_julia returning null (field julia_skipped=true)
  skip_julia <- bool_or(req_get("skip_julia"), FALSE)
  ver <- tryCatch(as.character(utils::packageVersion("microecoshiny")),
                  error = function(e) NA_character_)
  meco <- tryCatch(as.character(utils::packageVersion("microeco")),
                   error = function(e) NA_character_)
  f2m <- tryCatch(as.character(utils::packageVersion("file2meco")),
                  error = function(e) NA_character_)
  have_pkg <- !is.na(ver) && nzchar(ver)
  have_meco <- !is.na(meco) && nzchar(meco)
  too_old <- have_pkg && utils::compareVersion(ver, "0.4.3") < 0
  too_old_meco <- have_meco && utils::compareVersion(meco, "2.4.4") < 0
  packs <- tryCatch(names(microecoshiny:::app_config$data_packs), error = function(e) character())
  rscript_env <- Sys.getenv("MECOTOOLKIT_RSCRIPT")
  rscript_actual <- if (nzchar(rscript_env)) {
    rscript_env
  } else {
    file.path(home, "resources/R-runtime/bin/x64/Rscript.exe")
  }
  runtime_source <- Sys.getenv("MECOTOOLKIT_RUNTIME_SOURCE")

  # Julia: the GUI's FlashWeave / sparcc / spearman / pearson / SpiecEasi / beemStatic
  # all prefer resources/julia. Report the actual visibility after launcher injection here,
  # and use Base.identify_package to verify whether packages are in that project (without loading; returns in seconds).
  julia_bin <- {
    b <- tryCatch(Sys.which("julia"), error = function(e) "")
    if (nzchar(b)) unname(b) else NULL
  }
  julia_packages <- NULL
  if (!skip_julia && !is.null(julia_bin)) {
    jl_names <- c("FlashWeave", "SparCC", "Spearman", "PearsonCor", "SpiecEasi",
                  "BeemStatic", "FAPROTAX", "NullModel", "SourceTrack", "ConQuR")
    code <- sprintf(paste0(
      "for p in [%s]\n",
      "  print(p, \"\\t\", Base.identify_package(p) === nothing ? \"MISSING\" : \"OK\", \"\\n\")\n",
      "end"), paste(sprintf('"%s"', jl_names), collapse = ", "))
    jl_out <- tryCatch(
      suppressWarnings(system2(julia_bin, c("-e", shQuote(code)), stdout = TRUE, stderr = FALSE)),
      error = function(e) character())
    if (length(jl_out)) {
      jl_out <- jl_out[grepl("\t(OK|MISSING)$", jl_out)]
      if (length(jl_out)) {
        parts <- strsplit(jl_out, "\t", fixed = TRUE)
        # as.list(): a named logical vector is serialized by jsonlite as an array, losing package names
        julia_packages <- as.list(stats::setNames(
          vapply(parts, function(p) identical(p[2], "OK"), logical(1)),
          vapply(parts, function(p) p[1], character(1))))
      }
    }
  }

  emit(list(
    ok = have_pkg && !too_old && have_meco && !too_old_meco,
    tool = "probe",
    home = home,
    exe = file.path(home, "MecoToolkit.exe"),
    exe_exists = file.exists(file.path(home, "MecoToolkit.exe")),
    rscript = rscript_actual,
    runtime = list(
      rscript = rscript_actual,
      source = if (nzchar(runtime_source)) runtime_source else "r_home",
      home = home,
      r_version = R.version.string,
      parity_verified = identical(tolower(Sys.getenv("MECOTOOLKIT_RUNTIME_PARITY")), "true")
    ),
    r_version = R.version.string,
    pkg_version = if (have_pkg) ver else "missing",
    microeco = if (have_meco) meco else "missing",
    file2meco = if (!is.na(f2m) && nzchar(f2m)) f2m else "missing",
    has_tree_support = requireNamespace("ape", quietly = TRUE),
    has_julia = !is.null(julia_bin),
    julia_bin = julia_bin,
    julia_project = {
      p <- Sys.getenv("JULIA_PROJECT", "")
      if (nzchar(p)) p else NULL
    },
    julia_depot = {
      d <- Sys.getenv("JULIA_DEPOT_PATH", "")
      if (nzchar(d)) d else NULL
    },
    julia_packages = julia_packages,
    julia_version = if (skip_julia) NULL else {
      if (!is.null(julia_bin)) {
        v <- tryCatch(system2(julia_bin, "--version", stdout = TRUE, stderr = FALSE)[1],
                      error = function(e) NA_character_)
        if (is.na(v)) NULL else unname(v)
      } else NULL
    },
    julia_skipped = skip_julia,
    # Actual availability of the Julia backend for null models (including package-level probing, stricter than Sys.which)
    nullmodel_julia = if (skip_julia) NULL else tryCatch(
      isTRUE(microecoshiny:::nm_julia_backend()$ok),
      error = function(e) FALSE),
    # All six GUI network methods have Julia implementations (FlashWeave is Julia-only)
    network_julia_methods = c("FlashWeave", "sparcc", "spearman", "pearson",
                              "SpiecEasi", "beemStatic"),
    has_blast = dir.exists(file.path(home, "resources/blast")),
    # Source tracking (feast) uses the built-in SourceTrack engine since 2026-12-06 and no longer
    # depends on the FEAST R package. This is a real load probe (same rule as nullmodel_julia);
    # with --no-julia it returns NULL, meaning unknown, so unavailability must not be asserted.
    has_sourcetrack = if (skip_julia) NULL else {
      fn <- meco_fn("st_julia_backend")
      if (is.null(fn)) FALSE else tryCatch(isTRUE(fn()$ok), error = function(e) FALSE)
    },
    # Batch correction (batch_correct) has only the built-in ConQuR kernel and no R fallback;
    # probe it with a real load, the same way as nullmodel_julia / has_sourcetrack.
    has_conqur = if (skip_julia) NULL else {
      fn <- meco_fn("cq_julia_backend")
      if (is.null(fn)) FALSE else tryCatch(isTRUE(fn()$ok), error = function(e) FALSE)
    },
    datapacks = packs,
    tools = c("probe", "datapack", "import", "info", "preprocess", "split", "merge", "export", "load_session",
              "alpha", "alpha_diff", "beta", "core", "venn", "rarefy", "abund",
              "composition", "diff", "env_cor", "env_ord", "env_mantel", "env_vpa",
              "env_autocor", "network", "nullmodel", "func", "func_spe",
              "func_fr", "func_tax4fun2", "func_faprotax2", "phylo", "niche", "ml", "feast",
              "batch_correct",
              "detect", "metab_info", "metab_diff", "metab_mva", "metab_pathway",
              "metab_match", "metab_origin", "metab_cor", "metab_network",
              "trans_qc", "trans_de", "trans_enrich", "trans_wgcna",
              "metagenome_import", "multiomics_integrate", "multiomics_plspm",
              "genome_download", "genome_annot", "blast", "summary_tables",
              "metagenome_cor"),
    error = if (!have_pkg || !have_meco) "pkg_not_found" else
      if (too_old || too_old_meco) "pkg_too_old" else NULL,
    message = if (!have_pkg || !have_meco) {
      "microecoshiny / microeco is not visible to this R runtime"
    } else if (too_old || too_old_meco) {
      sprintf("microecoshiny %s / microeco %s do not meet the minimum versions", ver, meco)
    } else NULL
  ))
  quit(save = "no", status = 0L)
}

if (identical(TOOL, "probe")) do_probe()

suppressPackageStartupMessages({
  ok_pkg <- requireNamespace("microecoshiny", quietly = TRUE)
  ok_meco <- requireNamespace("microeco", quietly = TRUE)
})
if (!ok_pkg || !ok_meco) {
  fail("pkg_not_found",
       "microecoshiny / microeco not loadable in this R runtime",
       "Run `python scripts/mec.py doctor`; use the Rscript it reports. Do not assume a fixed install path.")
}

# ---- import ----------------------------------------------------------------

do_import <- function() {
  files <- as_chr(req_get("files"))
  dir_in <- as.character(req_get("dir") %||% "")[1]
  if (nzchar(dir_in)) {
    if (!dir.exists(dir_in)) fail("dir_not_found", sprintf("directory not found: %s", dir_in))
    extra <- list.files(dir_in, full.names = TRUE, recursive = FALSE)
    files <- c(files, extra[!dir.exists(extra)])
  }
  if (!length(files)) fail("no_files", "req.files is empty")
  dirs <- files[dir.exists(files)]
  if (length(dirs)) {
    fail("is_directory", paste(dirs, collapse = "; "),
         "Pass the individual files in req.files, or use req.dir to expand a directory.")
  }
  miss <- files[!file.exists(files)]
  if (length(miss)) fail("file_not_found", paste(miss, collapse = "; "))

  outdir <- pick_outdir()
  domain <- as.character(req_get("domain") %||% "microbiome")[1]
  if (!domain %in% c("microbiome", "metabolome", "transcriptome")) {
    fail("bad_domain", sprintf("unknown domain: %s", domain),
         "Use microbiome / metabolome / transcriptome.")
  }

  # Non-ASCII path workaround: all inputs are first copied to an ASCII staging directory, keeping original filenames (needed as a fallback for role detection)
  stage <- file.path(tempdir(), "mec_stage")
  dir.create(stage, recursive = TRUE, showWarnings = FALSE)
  datapaths <- character(length(files))
  for (i in seq_along(files)) {
    dest <- file.path(stage, basename(files[i]))
    if (file.exists(dest)) dest <- file.path(stage, sprintf("%02d_%s", i, basename(files[i])))
    if (!file.copy(files[i], dest, overwrite = TRUE)) {
      fail("stage_failed", sprintf("cannot copy %s", files[i]))
    }
    datapaths[i] <- dest
  }

  names_override <- as_chr(req_get("names"))
  fdf <- data.frame(
    name = if (length(names_override) == length(files)) names_override else basename(datapaths),
    datapath = datapaths,
    stringsAsFactors = FALSE
  )

  roles <- tryCatch(microecoshiny:::detect_file_roles(fdf),
                    error = function(e) NULL)
  role_path <- function(role) {
    if (is.null(role)) return(NULL)
    if (!is.data.frame(role) || nrow(role) == 0L) return(NULL)
    p <- as.character(role$datapath %||% "")[1]
    if (is.na(p) || !nzchar(p)) NULL else p
  }
  feature_path <- role_path(roles$feature)
  if (is.null(feature_path)) {
    fail("no_feature_table",
         "detect_file_roles() found no feature table",
         "Rename the abundance file to contain 'feature', or pass names explicitly.")
  }

  warn_bag <- character()
  import_method <- NULL

  if (identical(tolower(tools::file_ext(feature_path)), "qza")) {
    if (!requireNamespace("file2meco", quietly = TRUE)) {
      fail("no_file2meco", "file2meco is required for .qza input")
    }
    sample_tbl <- NULL
    sp <- role_path(roles$sample)
    if (!is.null(sp)) {
      sample_tbl <- tryCatch(
        microecoshiny:::read_table_auto(sp, force_numeric = FALSE, lang = "en"),
        error = function(e) {
          warn_bag <- c(warn_bag, paste0("sample_table_read_failed: ", conditionMessage(e)))
          NULL
        })
    }
    mt <- tryCatch(
      file2meco::qiime2meco(
        feature_table = feature_path,
        taxonomy_table = role_path(roles$taxonomy),
        phylo_tree = role_path(roles$tree),
        rep_fasta = role_path(roles$seq),
        match_table = NULL
      ),
      error = function(e) fail("build_failed", conditionMessage(e)))
    if (!inherits(mt, "microtable")) fail("build_failed", "qiime2meco returned no microtable")
    # After attaching the sample table, tidy must run; otherwise 210 columns against 90 rows produces wrong data (DEF-003)
    if (!is.null(sample_tbl) && is.data.frame(sample_tbl)) {
      mt$sample_table <- sample_tbl
      tryCatch(mt$tidy_dataset(), error = function(e) NULL)
    }
    import_method <- "qiime2"
  } else if (identical(domain, "transcriptome")) {
    # Transcriptome tables must be built manually: the annotation table's first column is gene_id, and read_taxonomy_file does not make it the row names;
    # passing it directly to microtable$new(auto_tidy=TRUE) trims genes down to single digits because otu/tax row names do not intersect.
    feat <- tryCatch(
      microecoshiny:::read_table_auto(feature_path, force_numeric = TRUE, remove_dup_rows = TRUE),
      error = function(e) fail("build_failed", conditionMessage(e)))
    tax <- NULL
    tp <- role_path(roles$taxonomy)
    if (!is.null(tp)) {
      tax <- tryCatch(microecoshiny:::read_taxonomy_file(tp, lang = "en"),
                      error = function(e) NULL)
      # Exactly the same as the GUI's trans_register_microtable(): rebuild row names -> deduplicate
      # -> fill in missing annotations (otherwise tidy_dataset silently drops unannotated genes) -> reorder to match count rows
      if (!is.null(tax) && nrow(tax)) {
        id_col <- colnames(tax)[1]
        ids <- as.character(tax[[id_col]])
        if (length(intersect(ids, rownames(feat))) >= 0.5 * nrow(feat)) {
          tax <- tax[!duplicated(ids), , drop = FALSE]
          rownames(tax) <- as.character(tax[[id_col]])
          missing_ids <- setdiff(rownames(feat), rownames(tax))
          if (length(missing_ids)) {
            add <- tax[rep(NA_integer_, length(missing_ids)), , drop = FALSE]
            rownames(add) <- missing_ids
            add[[id_col]] <- missing_ids
            tax <- rbind(tax, add)
            warn_bag <- c(warn_bag,
                           sprintf("%d gene(s) had no annotation; kept with NA annotation",
                                   length(missing_ids)))
          }
          tax <- tax[rownames(feat), , drop = FALSE]
        }
      }
    }
    smp <- NULL
    sp2 <- role_path(roles$sample)
    if (!is.null(sp2)) {
      smp <- tryCatch(microecoshiny:::read_table_auto(sp2, force_numeric = FALSE, lang = "en"),
                      error = function(e) NULL)
    }
    mt <- tryCatch(
      microeco::microtable$new(otu_table = feat, tax_table = tax,
                               sample_table = smp, auto_tidy = TRUE),
      error = function(e) fail("build_failed", conditionMessage(e)))
    if (!is.null(smp)) tryCatch(mt$tidy_dataset(), error = function(e) NULL)
    import_method <- "transcriptome"
  } else {
    built <- tryCatch(
      microecoshiny::build_microtable_from_roles(roles, fdf, lang = "en"),
      error = function(e) fail("build_failed", conditionMessage(e)))
    mt <- built$mt
    warn_bag <- built$feature_messages %||% character()
    if (!is.null(mt$sample_table) && ncol(mt$sample_table) > 1L) {
      tryCatch(mt$tidy_dataset(), error = function(e) NULL)
    }
    import_method <- "regular"
  }

  s <- mt_summary(mt)
  expect <- req_get("expect")
  validation <- list(
    status = "not_checked",
    expect = NULL,
    summary = list(n_samples = s$n_samples, n_features = s$n_features)
  )
  if (!is.null(expect)) {
    # Normalize aliases of expect keys: users/agents naturally write samples, taxa, asvs, while internal keys are n_samples / n_features.
    # The old implementation read got[names(want)] directly, so different key names produced NA and even correct data raised baseline_mismatch.
    alias <- c(
      samples = "n_samples", sample = "n_samples", n_sample = "n_samples", n_samples = "n_samples",
      taxa = "n_features", taxon = "n_features", features = "n_features", feature = "n_features",
      asvs = "n_features", asv = "n_features", otus = "n_features", otu = "n_features",
      genes = "n_features", gene = "n_features", metabolites = "n_features", metab = "n_features",
      n_features = "n_features")
    want_raw <- unlist(expect, use.names = TRUE)
    if (is.null(names(want_raw)) || any(!nzchar(names(want_raw)))) {
      fail("bad_expect_key", "expect must be a named object, e.g. {\"samples\": 12, \"taxa\": 30}",
           "Use named counts: samples + taxa/asvs/features (or n_samples + n_features).")
    }
    want <- suppressWarnings(as.numeric(want_raw))
    names(want) <- names(want_raw)
    mapped <- alias[names(want)]
    mapped[is.na(mapped)] <- names(want)[is.na(mapped)]
    unknown <- unique(names(want)[!mapped %in% c("n_samples", "n_features")])
    if (length(unknown)) {
      fail("bad_expect_key", sprintf("unknown expect key: %s", paste(unknown, collapse = ", ")),
           "Allowed: samples + taxa (aliases: asvs / features / otus / genes / metabolites).")
    }
    got <- c(n_samples = s$n_samples, n_features = s$n_features)
    bad <- which(is.na(want) | is.na(got[mapped]) | got[mapped] != want)
    validation$expect <- as.list(stats::setNames(want, names(want)))
    validation$expect_internal <- as.list(stats::setNames(as.numeric(got[mapped]), mapped))
    if (length(bad)) {
      validation$status <- "failed"
      fail("baseline_mismatch",
           sprintf("expected %s, got %s",
                   paste(sprintf("%s=%s", names(want)[bad], format(want[bad])), collapse = ", "),
                   paste(sprintf("%s=%s", mapped[bad], format(as.numeric(got[mapped][bad]))), collapse = ", ")),
           "Do not retry blindly: compare validation.summary with expect, check the sample table is attached and tidy_dataset() ran.",
           list(validation = validation))
    }
    validation$status <- "passed"
  }

  ds_file <- switch(domain,
    metabolome = "metab_dataset.rds",
    transcriptome = "trans_dataset.rds",
    "dataset.rds")
  ds <- file.path(outdir, ds_file)
  persist(mt, ds)

  roles_out <- lapply(roles, function(r) {
    if (!is.data.frame(r) || nrow(r) == 0L) return(NULL)
    as.character(r$name)[1]
  })
  roles_out <- roles_out[!vapply(roles_out, is.null, logical(1))]

  orig_of <- function(p) {
    if (is.null(p)) return(NULL)
    i <- match(basename(p), basename(datapaths))
    if (is.na(i)) p else files[i]
  }
  code <- if (identical(import_method, "qiime2")) {
    paste0(
      '# QIIME2 import\nmt <- file2meco::qiime2meco(\n',
      sprintf('  feature_table = "%s"', orig_of(feature_path)),
      if (!is.null(role_path(roles$taxonomy))) sprintf(',\n  taxonomy_table = "%s"', orig_of(role_path(roles$taxonomy))) else "",
      if (!is.null(role_path(roles$tree))) sprintf(',\n  phylo_tree = "%s"', orig_of(role_path(roles$tree))) else "",
      if (!is.null(role_path(roles$seq))) sprintf(',\n  rep_fasta = "%s"', orig_of(role_path(roles$seq))) else "",
      '\n)\n',
      if (!is.null(role_path(roles$sample))) sprintf('mt$sample_table <- microecoshiny:::read_table_auto("%s")\n', orig_of(role_path(roles$sample))) else "",
      'mt$tidy_dataset()\n')
  } else {
    paste0(
      'files <- data.frame(name = c(', paste(sprintf('"%s"', basename(files)), collapse = ", "), '),\n',
      '                     datapath = c(', paste(sprintf('"%s"', files), collapse = ", "), '))\n',
      'roles <- microecoshiny:::detect_file_roles(files)\n',
      'mt <- microecoshiny::build_microtable_from_roles(roles, files, lang = "en")$mt\n',
      'mt$tidy_dataset()\n')
  }

  writeLines(jsonlite::toJSON(roles_out, auto_unbox = TRUE, pretty = TRUE),
             file.path(outdir, "roles.json"), useBytes = TRUE)
  if (!is.null(code)) writeLines(code, file.path(outdir, "import_code.R"), useBytes = TRUE)

  emit(list(ok = TRUE, tool = "import", dataset = ds, outdir = outdir,
            domain = domain, import_method = import_method, summary = s, roles = roles_out,
            validation = validation,
            warnings = if (length(warn_bag)) warn_bag else NULL, code = code))
}

# ---- info ------------------------------------------------------------------

do_info <- function() {
  x <- load_mt()
  emit(list(ok = TRUE, tool = "info", dataset = x$path, summary = mt_summary(x$mt)))
}

# ---- preprocess ------------------------------------------------------------

do_preprocess <- function() {
  x <- load_mt(); mt <- x$mt
  steps <- character()
  warnings <- character()

  ft <- num_or(req_get("filter_thres"), NA_real_)
  if (!is.na(ft) && ft > 0) {
    mt$filter_taxa(rel_abund = ft)
    steps <- c(steps, sprintf("filter_taxa(rel_abund = %s)", ft))
  }
  rd <- num_or(req_get("rarefy_depth"), NA_real_)
  if (!is.na(rd) && rd > 0) {
    mt$rarefy_samples(sample.size = rd)
    steps <- c(steps, sprintf("rarefy_samples(sample.size = %d)", as.integer(rd)))
  }

  # Shared normalization / transform executor: microeco::trans_norm norm methods return a new object
  apply_norm <- function(obj, method) {
    # Metabolome-specific methods (2026-12-17): log1p / pareto are not in upstream trans_norm;
    # same app-layer implementation as the GUI
    if (method %in% c("log1p", "pareto")) {
      o <- microeco::clone(obj)
      m <- as.matrix(o$otu_table)
      if (identical(method, "log1p")) {
        m <- log1p(m)
      } else {
        mu <- rowMeans(m, na.rm = TRUE)
        sdev <- apply(m, 1, stats::sd, na.rm = TRUE)
        den <- sqrt(sdev)
        den[!is.finite(den) | den == 0] <- NA_real_
        m <- sweep(sweep(m, 1, mu, "-"), 1, den, "/")
        m[!is.finite(m)] <- 0
      }
      o$otu_table <- as.data.frame(m, check.names = FALSE)
      o$tidy_dataset()
      return(o)
    }
    # A microtable has no cal_norm method: normalization must go through the trans_norm class, and $norm() returns a **new object**.
    # The old implementation called mt$cal_norm() -> "attempt to apply non-function".
    tn <- tryCatch(microeco::trans_norm$new(dataset = obj),
                   error = function(e) fail("norm_object_failed", conditionMessage(e)))
    tryCatch(tn$norm(method = method),
             error = function(e) fail("bad_norm_method", sprintf("%s: %s", method, conditionMessage(e)),
                                      "See app_config$norm_methods / trans_methods for the accepted values."))
  }

  norm <- req_get("norm")
  if (!is.null(norm) && nzchar(as.character(norm))) {
    nrm <- as.character(norm)[1]
    mt <- apply_norm(mt, nrm)
    steps <- c(steps, sprintf('microeco::trans_norm$new(dataset = mt)$norm(method = "%s")', nrm))
  }

  # Data transformation (2026-12-17): trans_methods (microbiome) / metab_trans_methods (metabolome)
  tr <- req_get("transform") %||% req_get("trans_method")
  if (!is.null(tr) && nzchar(as.character(tr)[1])) {
    trm <- as.character(tr)[1]
    mt <- apply_norm(mt, trm)
    step_txt <- if (identical(trm, "log1p")) "log1p(as.matrix(mt$otu_table))" else if (identical(trm, "pareto")) "pareto scaling on mt$otu_table" else sprintf('microeco::trans_norm$new(dataset = mt)$norm(method = "%s")', trm)
    steps <- c(steps, step_txt)
  }

  # Missing-value imputation (2026-12-17, common for metabolome): fill NA per feature row and write a new dataset <stem>_imputed.rds
  out_path <- x$path
  if (isTRUE(bool_or(req_get("impute"), FALSE))) {
    impute_method <- as.character(req_get("impute_method") %||% "half_min")[1]
    if (!impute_method %in% c("half_min", "min", "median", "mean", "zero")) {
      fail("bad_param", sprintf("impute_method must be half_min / min / median / mean / zero, got '%s'", impute_method))
    }
    m <- as.matrix(mt$otu_table)
    if (anyNA(m)) {
      for (i in which(rowSums(is.na(m)) > 0L)) {
        v <- m[i, ]
        na_idx <- is.na(v)
        pos <- v[!na_idx & is.finite(v) & v > 0]
        fill <- switch(impute_method,
          half_min = if (length(pos)) min(pos) / 2 else 0,
          min      = if (length(pos)) min(pos) else 0,
          median   = stats::median(v[!na_idx & is.finite(v)], na.rm = TRUE),
          mean     = mean(v[!na_idx & is.finite(v)], na.rm = TRUE),
          zero     = 0,
          0)
        if (!is.finite(fill)) fill <- 0
        v[na_idx] <- fill
        m[i, ] <- v
      }
      mt$otu_table <- as.data.frame(m, check.names = FALSE)
      mt$tidy_dataset()
      steps <- c(steps, sprintf('impute NAs per feature row (method = "%s")', impute_method))
    } else {
      warnings <- c(warnings, "impute: no missing values found in otu_table; nothing was changed")
    }
    out_path <- file.path(dirname(x$path),
                          paste0(tools::file_path_sans_ext(basename(x$path)), "_imputed.rds"))
  }

  if (!length(steps)) fail("no_steps", "none of filter_thres / rarefy_depth / norm / transform / impute was provided")

  persist(mt, out_path)
  emit(list(ok = TRUE, tool = "preprocess", dataset = out_path, steps = steps,
            warnings = if (length(warnings)) warnings else NULL,
            summary = mt_summary(mt)))
}

# ---- split / merge (corresponding to mod_split / mod_merge)-----------------------------

do_split <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  group <- group_pick(mt, req_get("group"))
  st <- mt$sample_table
  lv <- unique(as.character(st[[group]]))
  lv <- lv[!is.na(lv)]
  if (length(lv) < 2L) {
    fail("nothing_to_split", sprintf("column '%s' has fewer than 2 levels", group))
  }

  sub_dir <- file.path(outdir, "split")
  dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
  written <- character()
  rows <- list()
  for (g in lv) {
    sub <- microeco::clone(mt)
    sub$sample_table <- sub$sample_table[as.character(sub$sample_table[[group]]) == g, , drop = FALSE]
    tryCatch(sub$tidy_dataset(), error = function(e) NULL)
    f <- file.path(sub_dir, sprintf("split_%s.rds", gsub("[^A-Za-z0-9_.-]", "_", g)))
    saveRDS(sub, f)
    written <- c(written, f)
    rows[[g]] <- data.frame(Group = g, n_samples = nrow(sub$sample_table),
                            n_features = nrow(sub$otu_table), stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, rows)
  rownames(tab) <- NULL
  written <- c(written, save_csv(tab, file.path(sub_dir, "split_summary.csv")))

  emit(list(ok = TRUE, tool = "split", dataset = x$path, group = group,
            levels = lv, files = written, preview = head_df(tab),
            code = sprintf('for (g in unique(mt$sample_table[["%s"]])) {\n  sub <- mt$clone()\n  sub$sample_table <- sub$sample_table[sub$sample_table[["%s"]] == g, ]\n  sub$tidy_dataset()\n}\n', group, group)))
}

do_merge <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  mode <- as.character(req_get("mode") %||% "samples")[1]

  if (identical(mode, "samples")) {
    group <- group_pick(mt, req_get("group"))
    # merge_samples() returns a new microtable (not in-place), so the return value must be captured
    mt <- tryCatch(mt$merge_samples(group = group),
                   error = function(e) fail("merge_failed", conditionMessage(e)))
    tag <- sprintf("samples_by_%s", group)
    code <- sprintf('mt$merge_samples(group = "%s")\n', group)
  } else if (identical(mode, "taxa")) {
    level <- taxa_col(mt, req_get("taxa_level"), "Genus")
    r <- tryCatch(mt$merge_taxa(taxa = level),
                  error = function(e) fail("merge_failed", conditionMessage(e)))
    if (inherits(r, "microtable")) mt <- r
    tag <- sprintf("taxa_to_%s", level)
    code <- sprintf('mt$merge_taxa(taxa = "%s")\n', level)
  } else {
    fail("bad_mode", sprintf("unknown mode: %s", mode), "Use samples or taxa")
  }

  ds <- file.path(outdir, sprintf("merged_%s.rds", gsub("[^A-Za-z0-9_-]", "_", tag)))
  persist(mt, ds)
  emit(list(ok = TRUE, tool = "merge", dataset = ds, files = ds, mode = mode,
            summary = mt_summary(mt), code = code))
}

# ---- export ----------------------------------------------------------------

do_export <- function() {
  x <- load_mt(); mt <- x$mt
  outdir <- pick_outdir()
  tables <- as_chr(req_get("tables"))
  if (!length(tables)) tables <- c("otu", "tax", "sample")
  plots <- as_chr(req_get("plots"))

  known_tables <- c("otu", "tax", "sample", "alpha")
  known_plots <- c("alpha_box", "beta_pcoa")
  if (length(tables)) {
    bad <- setdiff(tables, known_tables)
    if (length(bad)) {
      fail("bad_table_key", paste(bad, collapse = ", "),
           paste0("Available tables: ", paste(known_tables, collapse = ", ")))
    }
  }
  if (length(plots)) {
    bad <- setdiff(plots, known_plots)
    if (length(bad)) {
      fail("bad_plot_key", paste(bad, collapse = ", "),
           paste0("Available plots: ", paste(known_plots, collapse = ", ")))
    }
  }

  written <- character()
  add <- function(df, name, rn = TRUE) {
    p <- file.path(outdir, paste0(name, ".csv"))
    utils::write.csv(as.data.frame(df), p, row.names = rn, fileEncoding = "UTF-8")
    written <<- c(written, p)
  }

  if ("otu" %in% tables) add(mt$otu_table, "otu_table")
  if ("tax" %in% tables) add(mt$tax_table, "tax_table")
  if ("sample" %in% tables) add(mt$sample_table, "sample_table", rn = FALSE)
  if ("alpha" %in% tables && !is.null(mt$alpha_diversity)) {
    add(mt$alpha_diversity, "alpha_diversity", rn = FALSE)
  }

  if (length(plots) && requireNamespace("ggplot2", quietly = TRUE)) {
    st <- mt$sample_table
    group <- req_get("group") %||% {
      s <- mt_summary(mt)
      if (length(s$group_cols)) s$group_cols[1] else NULL
    }
    if (!is.null(group)) group <- as.character(group)

    if ("alpha_box" %in% plots && !is.null(mt$alpha_diversity) && !is.null(group)) {
      df <- as.data.frame(mt$alpha_diversity)
      df$SampleID <- rownames(df)
      df$Group <- as.character(st[[group]][match(df$SampleID, rownames(st))])
      measure <- setdiff(colnames(mt$alpha_diversity), "Group")[1]
      p <- ggplot2::ggplot(df, ggplot2::aes(x = Group, y = .data[[measure]], fill = Group)) +
        ggplot2::geom_boxplot(outlier.size = 0.8) +
        ggplot2::labs(y = measure, title = sprintf("Alpha diversity: %s", measure)) +
        theme_mec() +
        ggplot2::theme(legend.position = "none",
                       axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
      out <- file.path(outdir, sprintf("alpha_%s_box.png", measure))
      ggplot2::ggsave(out, p, width = 6, height = 4, dpi = 300)
      written <- c(written, out)
    }

    beta_path <- sub("\\.rds$", ".beta.rds", x$path)
    if ("beta_pcoa" %in% plots && file.exists(beta_path) && !is.null(group)) {
      tb <- readRDS(beta_path)
      sc <- as.data.frame(tb$res_ordination$scores)
      sc$SampleID <- rownames(sc)
      sc$Group <- as.character(st[[group]][match(sc$SampleID, rownames(st))])
      names(sc)[1:2] <- c("Axis1", "Axis2")
      p <- ggplot2::ggplot(sc, ggplot2::aes(x = Axis1, y = Axis2, color = Group)) +
        ggplot2::geom_point(size = 2.4, alpha = 0.85) +
        ggplot2::labs(title = "PCoA", color = group) +
        theme_mec()
      out <- file.path(outdir, "beta_pcoa.png")
      ggplot2::ggsave(out, p, width = 6, height = 4.5, dpi = 300)
      written <- c(written, out)
    }
  }

  if (!length(written)) fail("nothing_written", "no table or plot matched the request")
  emit(list(ok = TRUE, tool = "export", dataset = x$path, files = written))
}

# ---- load_session ----------------------------------------------------------

do_load_session <- function() {
  workdir <- req_get("workdir")
  if (is.null(workdir)) fail("bad_request", "req.workdir is required")
  src <- file.path(workdir, ".MecoToolkit", "session_data.RData")
  if (!file.exists(src)) {
    fail("session_not_found", sprintf("no session file at %s", src),
         "Open the GUI once and import data, or use the import tool instead.")
  }
  e <- new.env(parent = emptyenv())
  load(src, envir = e)
  mt <- NULL
  for (nm in ls(e)) {
    if (inherits(e[[nm]], "microtable")) { mt <- e[[nm]]; break }
  }
  if (is.null(mt)) {
    for (nm in ls(e)) {
      v <- tryCatch(e[[nm]], error = function(err) NULL)
      if (is.list(v)) {
        for (k in names(v)) if (inherits(v[[k]], "microtable")) { mt <- v[[k]]; break }
      }
      if (!is.null(mt)) break
    }
  }
  if (is.null(mt)) fail("session_no_microtable", "session_data.RData has no microtable object")
  outdir <- pick_outdir()
  ds_file <- switch(domain,
    metabolome = "metab_dataset.rds",
    transcriptome = "trans_dataset.rds",
    "dataset.rds")
  ds <- file.path(outdir, ds_file)
  persist(mt, ds)
  emit(list(ok = TRUE, tool = "load_session", dataset = ds, source = src,
            summary = mt_summary(mt)))
}

# ---- dispatch --------------------------------------------------------------

handlers <- list(
  import = do_import, info = do_info, preprocess = do_preprocess,
  split = do_split, merge = do_merge,
  export = do_export, load_session = do_load_session, datapack = do_datapack,
  alpha = do_alpha, alpha_diff = do_alpha_diff, beta = do_beta, core = do_core,
  venn = do_venn, rarefy = do_rarefy, abund = do_abund,
  composition = do_composition, diff = do_diff,
  env_cor = do_env_cor, env_ord = do_env_ord, env_mantel = do_env_mantel,
  env_vpa = do_env_vpa, env_autocor = do_env_autocor,
  network = do_network, nullmodel = do_nullmodel,
  func = do_func, func_spe = do_func_spe, func_fr = do_func_fr,
  func_tax4fun2 = do_func_tax4fun2, func_faprotax2 = do_func_faprotax2,
  phylo = do_phylo, niche = do_niche,
  ml = do_ml, feast = do_feast,
  batch_correct = do_batch_correct,
  detect = do_detect,
  metab_info = do_metab_info, metab_diff = do_metab_diff, metab_mva = do_metab_mva,
  metab_pathway = do_metab_pathway, metab_match = do_metab_match,
  metab_origin = do_metab_origin, metab_cor = do_metab_cor,
  metab_network = do_metab_network,
  trans_qc = do_trans_qc, trans_de = do_trans_de,
  trans_enrich = do_trans_enrich, trans_wgcna = do_trans_wgcna,
  metagenome_import = do_metagenome_import,
  multiomics_integrate = do_multiomics_integrate,
  multiomics_plspm = do_multiomics_plspm,
  genome_download = do_genome_download, genome_annot = do_genome_annot,
  blast = do_blast, summary_tables = do_summary_tables,
  metagenome_cor = do_metagenome_cor
)

h <- handlers[[TOOL]]
if (is.null(h)) {
  fail("unknown_tool", sprintf("unknown tool: %s", TOOL),
       paste0("Available: ", paste(names(handlers), collapse = ", ")))
}

# ---- GUI method contract gate -------------------------------------------------------
# When a value is not in the GUI: do not execute by default; return decision_required for the user to choose;
# Only explicit user confirmation (allow_non_gui=true) allows it, with non_gui marked in the response.
non_gui_confirmed <- FALSE
if (!TOOL %in% c("probe", "datapack")) {
  viol <- contract_violations(TOOL, req)
  if (length(viol)) {
    # A named vector plus an existence check: an unregistered tool must not trigger subscript out of bounds
    gui_map <- c(network = "mod_network", nullmodel = "mod_nullmodel",
                 env_cor = "mod_env", env_ord = "mod_env", env_mantel = "mod_env",
                 diff = "mod_diff", metab_diff = "mod_metab_diff",
                 alpha_diff = "mod_alpha", alpha = "mod_alpha",
                 beta = "mod_beta", niche = "mod_niche", rarefy = "mod_rarefy",
                 preprocess = "mod_norm", ml = "mod_ml",
                 metab_mva = "mod_metab_mva", metab_pathway = "mod_metab_pathway",
                 trans_de = "mod_trans_de",
                 func_tax4fun2 = "mod_func", func_faprotax2 = "mod_func")
    gui_mod <- if (TOOL %in% names(gui_map)) unname(gui_map[[TOOL]]) else NULL
    hard_unsupported <- Filter(function(v) identical(v$type, "not_implemented"), viol)
    if (length(hard_unsupported)) {
      first <- hard_unsupported[[1L]]
      decision_required(
        reason = "not_implemented",
        message = sprintf("The GUI supports %s = \"%s\", but the current skill has not implemented this capability; no approximation will be used.",
                          first$param, paste(first$value, collapse = ", ")),
        options = contract_options(viol),
        gui_module = gui_mod,
        extra = list(violations = viol, gui_reference = "references/method-contract.md"))
    }
    if (!bool_or(req_get("allow_non_gui"), FALSE)) {
      first <- viol[[1L]]
      decision_required(
        reason = "not_in_gui",
        message = sprintf("%s = \"%s\" is not a value offered by the MecoToolkit GUI (%s)",
                          first$param, paste(first$value, collapse = ", "),
                          if (is.null(gui_mod)) "see references/method-contract.md" else gui_mod),
        options = contract_options(viol),
        gui_module = gui_mod,
        extra = list(violations = viol, gui_reference = "references/method-contract.md"))
    }
    non_gui_confirmed <- TRUE
    req[["non_gui_confirmed"]] <- TRUE
  }
}

tryCatch(h(), error = function(e) fail("unhandled", conditionMessage(e)))
