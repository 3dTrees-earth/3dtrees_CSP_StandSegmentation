.csp_workflow_dir <- dirname(normalizePath(sys.frame(1)$ofile, mustWork = TRUE))

# The entry point run_tool() and the run lifecycle (scratch, stage, publish);
# every other concern lives in its own module.
for (.csp_module in c("outputs.R", "crs.R", "point_cloud_input.R", "dtm.R", "terrain.R", "stand_summary.R",
                      "table_formats.R", "dbh_evidence.R", "instance_inventory.R", "partition_inventory.R",
                      "owned_inventory.R", "inventory_readers.R", "inventory_run.R", "csp.R")) {
  source(file.path(.csp_workflow_dir, .csp_module), local = TRUE)
}

rm(.csp_workflow_dir, .csp_module)

inventory_standard_attributes <- jsonlite::fromJSON(
  file.path(dirname(normalizePath(sys.frame(1)$ofile)), "inventory_standard_attributes.json"))

process_peak_rss_kb <- function() {
  status <- tryCatch(readLines("/proc/self/status", warn = FALSE), error = function(error) character())
  line <- grep("^VmHWM:", status, value = TRUE)
  if (!length(line)) return(NA_real_)
  as.numeric(sub("^VmHWM:\\s+([0-9]+).*", "\\1", line[[1L]]))
}

# Intermediates (DTM tiles, partitions, indexes, logs) go to --scratch-dir,
# else $TMPDIR (Galaxy and HPC point it at job-local storage), else next to
# the output. Final outputs are staged beside the output folder so the last
# step is a same-filesystem rename, which also holds on network storage.
scratch_parent <- function(config, output_parent) {
  usable <- function(path) {
    nzchar(path) && (dir.exists(path) || dir.create(path, recursive = TRUE, showWarnings = FALSE)) &&
      file.access(path, 2L) == 0L
  }
  if (!is.null(config$scratch_dir)) {
    if (!usable(config$scratch_dir)) abort(sprintf("--scratch-dir is not writable: %s", config$scratch_dir))
    return(normalizePath(config$scratch_dir))
  }
  tmp <- Sys.getenv("TMPDIR", "")
  if (usable(tmp)) normalizePath(tmp) else output_parent
}

# Named pipes carry no data on disk, but some network filesystems refuse to
# create them. Keep them in local memory when available.
fifo_parent <- function() {
  if (dir.exists("/dev/shm") && file.access("/dev/shm", 2L) == 0L) "/dev/shm" else tempdir()
}

# The stage is a sibling of the output directory, so one rename publishes the
# whole result or nothing. An existing empty output directory is replaced.
# rename(2) replaces an existing empty directory and refuses a non-empty one,
# so a concurrent run that published first is never deleted or merged into.
publish_stage <- function(stage_dir, output_dir) {
  if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE, no.. = TRUE))) {
    abort(sprintf("Output directory is not empty: %s", output_dir))
  }
  if (!suppressWarnings(file.rename(stage_dir, output_dir))) {
    abort(sprintf("Failed to publish staged outputs to %s (is it no longer empty?)", output_dir))
  }
}

run_tool <- function(config) {
  started <- Sys.time()
  # No .aux.xml side files next to the published rasters.
  terra::setGDALconfig("GDAL_PAM_ENABLED", "NO")
  set.seed(config$random_seed)
  lidR::set_lidr_threads(config$geometry_threads)
  input <- resolve_input(config$input)
  config <- resolve_inventory_read_mode(config, input)
  config$coordinate_frame <- coordinate_frame(input)
  message(sprintf("CSP workflow: %s DTM lookup", config$dtm_lookup))
  output_parent <- dirname(config$output_dir)
  dir.create(output_parent, recursive = TRUE, showWarnings = FALSE)
  stage_dir <- tempfile("csp-stage-", tmpdir = output_parent)
  dir.create(stage_dir)
  published <- FALSE
  on.exit(if (!published) unlink(stage_dir, recursive = TRUE, force = TRUE), add = TRUE)
  if (isTRUE(config$dbh_evidence)) {
    config$dbh_evidence_dir <- file.path(stage_dir, ".dbh-evidence")
    dir.create(config$dbh_evidence_dir)
  }

  run <- if (config$enable_csp) run_csp_inventory else run_chunked_inventory
  resources <- run(config, input, stage_dir, output_parent, started)
  publish_stage(stage_dir, config$output_dir)
  published <- TRUE
  message(sprintf("Completed CSP stand inventory in %.1f seconds", resources$elapsed_seconds))
  invisible(resources)
}

# The shared end of both runners: tables, metadata, resource summary and the
# manifest that checks every requested segmentation is present.
finish_run <- function(config, input, stage_dir, started, inventories, area, crs, dtm_result, metadata, input_points) {
  if (all(vapply(inventories, function(inventory) !nrow(inventory), logical(1)))) {
    abort("No valid tree instances in any requested segmentation")
  }
  export_started <- Sys.time()
  exports <- write_outputs(inventories, area, stage_dir, config, crs)
  metadata$export_elapsed_seconds <- as.numeric(difftime(Sys.time(), export_started, units = "secs"))
  input_bytes <- unname(file.info(input)$size)
  write_inventory_run_metadata(config, c(list(
    tool = "3Dtrees: CSP StandSegmentation",
    package_version = as.character(utils::packageVersion("CspStandSegmentation")),
    input_files = input, input_bytes = input_bytes,
    segmentation_dimensions = vapply(config$segmentation_specs, `[[`, character(1), "instance"),
    species_dimensions_supplied = any(vapply(config$segmentation_specs, function(spec) !is.null(spec$species), logical(1))),
    ground_method = dtm_result$method, dtm_resolution_m = as.numeric(terra::res(dtm_result$dtm)),
    area_source = area$area_source, area_m2 = area$area_m2,
    random_seed = config$random_seed, routing_workers = config$routing_workers,
    geometry_threads = config$geometry_threads, voxel_resolution_m = config$voxel_resolution
  ), metadata), dtm_result, stage_dir)
  resources <- list(
    elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
    process_peak_rss_kb = process_peak_rss_kb(), input_bytes = input_bytes,
    input_points = input_points, routing_workers = config$routing_workers,
    inventory_workers = config$inventory_workers, geometry_threads = config$geometry_threads,
    note = "Process-local VmHWM only; container/cgroup telemetry is recorded by benchmark runs."
  )
  write_debug_json(config, resources, file.path(stage_dir, "resource_summary.json"))
  write_inventory_manifest(exports, config, crs, dtm_result, stage_dir)
  resources
}
