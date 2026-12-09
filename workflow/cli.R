abort <- function(message) {
  stop(message, call. = FALSE)
}

parse_bool <- function(value, name) {
  normalized <- tolower(value)
  if (normalized %in% c("true", "1", "yes")) return(TRUE)
  if (normalized %in% c("false", "0", "no")) return(FALSE)
  abort(sprintf("%s must be true or false", name))
}

parse_number <- function(value, name, minimum = -Inf, maximum = Inf, integer = FALSE) {
  parsed <- suppressWarnings(as.numeric(value))
  if (length(parsed) != 1L || is.na(parsed) || parsed < minimum || parsed > maximum) {
    abort(sprintf("%s must be between %s and %s", name, minimum, maximum))
  }
  if (integer && parsed != as.integer(parsed)) abort(sprintf("%s must be an integer", name))
  if (integer) as.integer(parsed) else parsed
}

parse_non_tree_ids <- function(value) {
  values <- strsplit(value, ",", fixed = TRUE)[[1L]]
  parsed <- suppressWarnings(as.numeric(trimws(values)))
  if (anyNA(parsed)) abort("--non-tree-ids must be a comma-separated list of numbers")
  unique(parsed)
}

# Working columns the tool adds to the point table; no requested dimension
# may use them.
# Coordinates and the stem geometry features are working columns too: they
# are overwritten (heights above ground, geometry) before measurement.
reserved_dimensions <- c("X", "Y", "Z", "Zref", "source_order__", "partition__",
                         "Planarity", "Linearity", "Verticality")

validate_dimension <- function(value, label) {
  if (value %in% reserved_dimensions) abort(sprintf("Reserved dimension for %s: %s is a working column of the tool", label, value))
  if (!grepl("^[A-Za-z][A-Za-z0-9_]*$", value)) {
    abort(sprintf("%s is not a valid LAS dimension name: %s", label, value))
  }
  value
}

# One segmentation: its instance attribute and, optionally, the species and
# species-probability attributes that go with it (both or neither) and the
# list that names its species IDs (DetailView by default, a file, or none), its
# prediction score attribute and its non-tree IDs (default 0).
segmentation_spec <- function(instance, species = NULL, species_prob = NULL, score = NULL, non_tree_ids = 0,
                              species_names = NULL) {
  if (xor(is.null(species), is.null(species_prob))) {
    abort(sprintf("--species-attribute and --species-probability-attribute must be supplied together for %s", instance))
  }
  if (!is.null(species_names) && is.null(species)) {
    abort(sprintf("--species-names needs --species-attribute for %s", instance))
  }
  instance <- validate_dimension(instance, "Instance attribute")
  list(
    instance = instance,
    source = sub("^PredInstance_", "", instance),
    species = if (!is.null(species)) validate_dimension(species, "Species attribute"),
    species_prob = if (!is.null(species_prob)) validate_dimension(species_prob, "Species probability attribute"),
    score = if (!is.null(score)) validate_dimension(score, "Score attribute"),
    non_tree_ids = non_tree_ids,
    names_list = if (!is.null(species)) (if (is.null(species_names)) "detailview" else species_names)
  )
}

validate_owned_config <- function(config) {
  if (config$enable_csp) abort("Owned COPC inventory cannot be combined with --enable-csp")
  if (config$inventory_workers + config$inventory_decode_threads > 20L) {
    abort("Owned inventory workers + shared decode threads must be at most 20 CPUs")
  }
  invisible(config)
}

# COPC requires its info VLR first, right after the 375-byte LAS 1.4 header.
# COPC is LAS 1.4 with a 375-byte header whose first VLR has user ID "copc".
# Compared as raw bytes, so point data at that offset of an older LAS file
# (which may contain NUL) cannot break the check.
input_is_copc <- function(path) {
  bytes <- readBin(path, raw(), 395L)
  length(bytes) == 395L && identical(bytes[1:4], charToRaw("LASF")) &&
    as.integer(bytes[[25L]]) == 1L && as.integer(bytes[[26L]]) == 4L &&
    sum(as.integer(bytes[95:96]) * c(1L, 256L)) == 375L &&
    sum(as.integer(bytes[101:104]) * 256^(0:3)) >= 1 &&
    identical(bytes[378:393], c(charToRaw("copc"), as.raw(rep(0L, 12L)))) &&
    sum(as.integer(bytes[394:395]) * c(1L, 256L)) == 1L
}

# Point count from the LAS public header: the 64-bit count of LAS 1.4 (offset
# 247), else the legacy 32-bit count (offset 107). lidR's header reader stops
# at 2^31 points, which merged TLS plots exceed.
input_point_count <- function(input) {
  header <- readBin(input, raw(), 255L)
  uint32 <- function(offset) sum(as.numeric(header[offset + 1:4]) * 256^(0:3))
  if (length(header) >= 255L && as.integer(header[[26L]]) >= 4L) {
    uint32(247L) + uint32(251L) * 2^32
  } else uint32(107L)
}

# Partitions slow down superlinearly at about 7 M points each (925.7 M-point
# benchmark, Sep 2026), so aim for about 3 M.
default_inventory_partitions <- function(points) {
  wanted <- max(64, ceiling(points / 3e6))
  as.integer(min(4096, 2^ceiling(log2(wanted))))
}

# CSP holds the whole cloud in memory; otherwise a COPC file is read by owned
# windows and any other LAS/LAZ by one sequential scan.
resolve_inventory_read_mode <- function(config, input) {
  if (config$enable_csp) {
    config$inventory_read_mode <- "in-memory"
  } else if (identical(config$inventory_read_mode, "auto")) {
    config$inventory_read_mode <- if (input_is_copc(input)) "copc-owned" else "sequential"
  }
  if (config$inventory_read_mode == "copc-owned") validate_owned_config(config)
  if (is.na(config$inventory_partitions)) {
    config$inventory_partitions <- default_inventory_partitions(input_point_count(input))
  }
  if (is.na(config$inventory_index_workers)) {
    config$inventory_index_workers <- if (config$inventory_read_mode == "copc-owned") 8L else 0L
  }
  if (config$inventory_index_workers > 0L && config$inventory_read_mode != "copc-owned") {
    abort("--inventory-index-workers requires a COPC input read with copc-owned")
  }
  config
}

# Every option once: its config field, default, parser and help line. The
# parser and usage() both read this table, so they cannot drift apart.
option_number <- function(minimum = -Inf, maximum = Inf, integer = FALSE) {
  function(value, key) parse_number(value, key, minimum, maximum, integer)
}
option_choice <- function(...) {
  allowed <- c(...)
  wording <- if (length(allowed) == 2L) paste(allowed, collapse = " or ") else
    paste0(paste(allowed[-length(allowed)], collapse = ", "), ", or ", allowed[[length(allowed)]])
  function(value, key) {
    if (!value %in% allowed) abort(sprintf("%s must be %s", key, wording))
    value
  }
}
option_text <- function(value, key) value
option_bool <- function(value, key) parse_bool(value, key)

option <- function(flag, field, default, parse, argument, help, group = "Common options") {
  list(flag = flag, field = field, default = default, parse = parse, argument = argument, help = help, group = group)
}

cli_options <- list(
  option("--input", "input", NULL, option_text, "FILE", "One merged LAS/LAZ or COPC point cloud"),
  option("--output-dir", "output_dir", NULL, option_text, "DIR", "New or empty output directory"),
  option("--inventory-attributes", "inventory_attributes", character(), function(value, key) {
    values <- trimws(strsplit(value, ",", fixed = TRUE)[[1L]])
    if (!length(values) || any(!nzchar(values)) || endsWith(value, ",")) abort("--inventory-attributes requires dimension names")
    vapply(values, validate_dimension, character(1), label = "Inventory attribute", USE.NAMES = FALSE)
  }, "LIST", "Additional numeric LAS attributes (comma-separated; default: none)"),
  option("--enable-csp", "enable_csp", FALSE, option_bool, "true|false", "Create PredInstance_CSP (default: false)"),
  option("--seed-mode", "seed_mode", "automatic", option_choice("automatic", "supplied"), "automatic|supplied", "CSP seed source (default: automatic)"),
  option("--seed-file", "seed_file", NULL, option_text, "TSV", "X/Y/Z/TreeID table for supplied seeds"),
  option("--dtm", "dtm", NULL, option_text, "GEOTIFF", "Use this DTM; otherwise generate one"),
  option("--dtm-crs-local-ok", "dtm_crs_local_ok", FALSE, option_bool, "true|false",
         "Treat a projected metre DTM as already in the local cloud frame (default: false)"),
  option("--dtm-lookup", "dtm_lookup", "bilinear", option_choice("nearest", "bilinear"), "bilinear|nearest", "Terrain sampling (default: bilinear)"),
  option("--dtm-fill-max-distance", "dtm_fill_max_distance", 5, option_number(0), "METRES",
         "Fill DTM NoData under points from cells within this distance (default: 5; 0 = strict)"),
  option("--dtm-resolution", "dtm_resolution", 0.2, option_number(0.001), "METRES", "Generated DTM cell size (default: 0.2)"),
  option("--random-seed", "random_seed", 42L, option_number(0, .Machine$integer.max, TRUE), "INTEGER", "RANSAC seed (default: 42)"),
  option("--dbh-evidence", "dbh_evidence", TRUE, option_bool, "true|false", "Fill dbh_fits, dbh_slices and crown_hull (default: true)"),
  option("--debug-outputs", "debug_outputs", FALSE, option_bool, "true|false",
         "Also write manifest.json, run_metadata.json, resource_summary.json and instance_index.json (default: false)"),
  option("--scratch-dir", "scratch_dir", NULL, option_text, "DIR", "Intermediate files (default: $TMPDIR, else next to output)"),

  option("--dtm-workers", "dtm_workers", 10L, option_number(1, 256, TRUE), "INTEGER", "Parallel DTM tiles (default: 10)", "Resources"),
  option("--inventory-workers", "inventory_workers", 1L, option_number(1, 20, TRUE), "INTEGER", "Parallel inventory workers (default: 1)", "Resources"),
  option("--routing-workers", "routing_workers", 1L, option_number(1, 256, TRUE), "INTEGER", "CSP routing workers (default: 1)", "Resources"),
  option("--geometry-threads", "geometry_threads", 1L, option_number(1, 256, TRUE), "INTEGER", "Geometry threads (default: 1)", "Resources"),

  option("--read-chunk-size", "read_chunk_size", 300, option_number(1), "METRES", "DTM tile size (default: 300)", "Reader tuning"),
  option("--chunk-buffer", "chunk_buffer", 5, option_number(0), "METRES", "DTM tile buffer (default: 5)", "Reader tuning"),
  option("--dtm-strategy", "dtm_strategy", "auto", option_choice("auto", "spatial", "streaming"), "auto|spatial|streaming",
         "DTM from tiles or from streamed ground candidates (default: auto)", "Reader tuning"),
  option("--dtm-candidate-resolution", "dtm_candidate_resolution", 0.1, option_number(0.001), "METRES",
         "Streaming low-surface grid (default: 0.1)", "Reader tuning"),
  option("--dtm-streaming-threshold", "dtm_streaming_threshold", 50000000L, option_number(1, Inf, TRUE), "POINTS",
         "Points from which auto streams the DTM (default: 50000000)", "Reader tuning"),
  option("--inventory-read-mode", "inventory_read_mode", "auto", option_choice("auto", "sequential", "copc-owned"),
         "auto|sequential|copc-owned", "Inventory reader (default: auto: copc-owned for COPC, else sequential)", "Reader tuning"),
  option("--inventory-partitions", "inventory_partitions", NA_integer_, option_number(1, 4096, TRUE), "COUNT",
         "Sequential reader partitions (default: about 3 M points each, a power of two from 64 to 4096)", "Reader tuning"),
  option("--inventory-index-workers", "inventory_index_workers", NA_integer_, option_number(0, 8, TRUE), "COUNT",
         "COPC index workers (0..8; default: 8 for COPC, else 0)", "Reader tuning"),
  option("--inventory-index-queue-mb", "inventory_index_queue_mb", 256L, option_number(32, 1024, TRUE), "MIB",
         "Compressed COPC index queue (default: 256)", "Reader tuning"),
  option("--inventory-core-size", "inventory_core_size", 50, option_number(0.001), "METRES", "Owned COPC core width (default: 50)", "Reader tuning"),
  option("--inventory-buffer", "inventory_buffer", 20, option_number(0), "METRES", "Owned COPC window initial buffer (default: 20)", "Reader tuning"),
  option("--inventory-batch-points", "inventory_batch_points", 2000000L, option_number(1, 10000000, TRUE), "COUNT",
         "Max COPC node batch (default: 2000000)", "Reader tuning"),
  option("--inventory-prefetch-mb", "inventory_prefetch_mb", 256L, option_number(1, 16384, TRUE), "MIB",
         "Shared in-memory queue (default: 256)", "Reader tuning"),
  option("--inventory-decode-threads", "inventory_decode_threads", 4L, option_number(1, 19, TRUE), "COUNT",
         "COPC decoder processes (default: 4)", "Reader tuning"),

  option("--voxel-resolution", "voxel_resolution", 0.3, option_number(0.001), "METRES", "CSP routing voxel (default: 0.3)", "Algorithm"),
  option("--geometry-k", "geometry_k", 10L, option_number(1, 1000, TRUE), "INTEGER", "Geometry neighbours (default: 10)", "Algorithm"),
  option("--verticality-weight", "verticality_weight", 0, option_number(0, 1), "NUMBER", "CSP V_w (default: 0)", "Algorithm"),
  option("--linearity-weight", "linearity_weight", 0, option_number(0, 1), "NUMBER", "CSP L_w (default: 0)", "Algorithm"),
  option("--sphericity-weight", "sphericity_weight", 0, option_number(0, 1), "NUMBER", "CSP S_w (default: 0)", "Algorithm"),
  option("--seed-resolution", "seed_resolution", 0.1, option_number(0.001), "METRES", "Raster seed cell size (default: 0.1)", "Algorithm"),
  option("--seed-z-min", "seed_z_min", 0.5, option_number(), "METRES", "Seed slice minimum (default: 0.5)", "Algorithm"),
  option("--seed-z-max", "seed_z_max", 2, option_number(), "METRES", "Seed slice maximum (default: 2)", "Algorithm"),
  option("--seed-quantile", "seed_quantile", 0.975, option_number(0, 1), "NUMBER", "Seed density quantile (default: 0.975)", "Algorithm"),
  option("--seed-eps", "seed_eps", 0.2, option_number(0.001), "METRES", "Seed clustering radius (default: 0.2)", "Algorithm"),
  option("--slice-min", "slice_min", 0.3, option_number(0), "METRES", "Inventory slice minimum (default: 0.3)", "Algorithm"),
  option("--slice-max", "slice_max", 4, option_number(0), "METRES", "Inventory slice maximum (default: 4)", "Algorithm"),
  option("--slice-increment", "slice_increment", 0.2, option_number(0.001), "METRES", "Inventory slice step (default: 0.2)", "Algorithm"),
  option("--slice-width", "slice_width", 0.1, option_number(0.001), "METRES", "Inventory slice width (default: 0.1)", "Algorithm"),
  option("--max-dbh", "max_dbh", 1, option_number(0.001), "METRES", "Maximum accepted DBH (default: 1)", "Algorithm"),
  option("--dbh-runs", "dbh_runs", 5L, option_number(1, 99, TRUE), "N", "Upstream DBH fits per tree; the median is reported (default: 5)", "Algorithm"),
  option("--metrics-grid", "metrics_grid", 0.01, option_number(0, 1), "METRES",
         "DBH, height, crown and position use the first point per tree and grid cell; 0 = every point (default: 0.01)", "Algorithm")
)

# Options that describe the segmentation named by the preceding
# --instance-attribute, with the spec field each one sets.
segmentation_options <- list(
  "--species-attribute" = list(field = "species", argument = "NAME",
                               help = "Species ID dimension (e.g. species_id_FM; optional)"),
  "--species-probability-attribute" = list(field = "species_prob", argument = "NAME",
                                           help = "Species probability dimension (e.g. species_prob_FM; with species)"),
  "--species-names" = list(field = "names_list", argument = "detailview|none|FILE",
                           help = "Names for its species IDs (default: detailview, DetailView's 33 classes)"),
  "--score-attribute" = list(field = "score", argument = "NAME", help = "Prediction score dimension (e.g. PredScore_FM)"),
  "--non-tree-ids" = list(field = "non_tree_ids", argument = "IDS", help = "IDs that are not trees, comma-separated (default: 0)")
)

usage <- function() {
  line <- function(flag, argument, help) sprintf("  %-46s %s", paste(flag, argument), help)
  segmentation <- c("Segmentations (repeat per instance dimension):",
                    line("--instance-attribute", "NAME", "Instance dimension (e.g. PredInstance_FM)"),
                    unlist(Map(function(flag, entry) line(paste(" ", flag), entry$argument, entry$help),
                               names(segmentation_options), segmentation_options), use.names = FALSE))
  groups <- unique(vapply(cli_options, `[[`, character(1), "group"))
  sections <- lapply(groups, function(group) {
    entries <- Filter(function(entry) identical(entry$group, group), cli_options)
    c("", paste0(group, ":"), vapply(entries, function(entry) line(entry$flag, entry$argument, entry$help), character(1)))
  })
  paste(c("Usage: run.R --input FILE --output-dir DIR --instance-attribute NAME [options]", "",
          segmentation, unlist(sections)), collapse = "\n")
}

parse_cli_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  config <- stats::setNames(lapply(cli_options, `[[`, "default"), vapply(cli_options, `[[`, character(1), "field"))
  config$segmentation_specs <- list()
  by_flag <- stats::setNames(cli_options, vapply(cli_options, `[[`, character(1), "flag"))

  if (any(args %in% c("--help", "-h"))) {
    cat(usage(), "\n")
    quit(status = 0L)
  }

  segmentations <- list()
  # Species, score and non-tree options belong to the most recent --instance-attribute.
  set_option <- function(field, key, value) {
    last <- length(segmentations)
    if (!last) abort(sprintf("%s must follow an --instance-attribute", key))
    if (!is.null(segmentations[[last]][[field]])) abort(sprintf("%s given twice for %s", key, segmentations[[last]]$instance))
    segmentations[[last]][[field]] <<- value
  }
  i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    if (!startsWith(key, "--")) abort(sprintf("Unexpected argument: %s", key))
    if (i == length(args)) abort(sprintf("Missing value for %s", key))
    value <- args[[i + 1L]]
    i <- i + 2L

    if (key == "--instance-attribute") {
      segmentations[[length(segmentations) + 1L]] <- list(instance = value)
    } else if (key %in% names(segmentation_options)) {
      field <- segmentation_options[[key]]$field
      set_option(field, key, if (field == "non_tree_ids") parse_non_tree_ids(value) else value)
    } else if (key %in% names(by_flag)) {
      entry <- by_flag[[key]]
      parsed <- entry$parse(value, key)
      config[[entry$field]] <- if (entry$field == "inventory_attributes") unique(c(config[[entry$field]], parsed)) else parsed
    } else abort(sprintf("Unknown option: %s", key))
  }

  if (is.null(config$input)) abort("--input is required")
  if (is.null(config$output_dir)) abort("--output-dir is required")
  if (!is.finite(config$dtm_fill_max_distance)) abort("--dtm-fill-max-distance must be finite")
  if (isTRUE(config$inventory_index_workers > 0L) &&
      !config$inventory_read_mode %in% c("auto", "copc-owned")) {
    abort("--inventory-index-workers requires --inventory-read-mode copc-owned")
  }
  if (config$inventory_read_mode == "copc-owned") validate_owned_config(config)
  if (config$dtm_candidate_resolution > config$dtm_resolution) {
    abort("--dtm-candidate-resolution may not exceed --dtm-resolution")
  }
  if (config$enable_csp && config$seed_mode == "supplied" && is.null(config$seed_file)) {
    abort("--seed-file is required when --seed-mode supplied")
  }
  if (config$seed_z_min >= config$seed_z_max) abort("--seed-z-min must be lower than --seed-z-max")
  if (config$slice_min >= config$slice_max) abort("--slice-min must be lower than --slice-max")
  if (config$slice_width > config$slice_increment / 2) {
    abort("--slice-width may not exceed half of --slice-increment")
  }
  config$segmentation_specs <- lapply(segmentations, function(value) {
    # [[ ]] matches exactly: value$species would return species_prob when
    # only a probability dimension was given.
    spec <- segmentation_spec(value[["instance"]], value[["species"]], value[["species_prob"]], value[["score"]],
                              if (is.null(value[["non_tree_ids"]])) 0 else value[["non_tree_ids"]],
                              value[["names_list"]])
    spec$attributes <- config$inventory_attributes
    spec
  })
  dimensions <- vapply(config$segmentation_specs, `[[`, character(1), "instance")
  if (anyDuplicated(dimensions)) abort("Each instance dimension may only be supplied once")
  sources <- vapply(config$segmentation_specs, `[[`, character(1), "source")
  if (any(!nzchar(sources)) || anyDuplicated(sources)) {
    abort("Each segmentation must have a distinct, non-empty output source name")
  }
  if (config$enable_csp && ("PredInstance_CSP" %in% dimensions || "CSP" %in% sources)) {
    abort("Do not supply PredInstance_CSP or CSP when CSP is enabled; the tool creates them")
  }
  if (!config$enable_csp && !length(config$segmentation_specs)) {
    abort("Provide at least one --instance-attribute or enable CSP")
  }
  config
}
