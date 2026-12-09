# Disk-backed inventory reader; measurements live in instance_inventory.R.

partition_layouts <- function(specs, work_dir, create_directories = TRUE) {
  layouts <- inventory_layouts(specs)
  for (slug in names(layouts)) {
    directory <- file.path(work_dir, "partitions", slug)
    if (create_directories) dir.create(directory, recursive = TRUE)
    layouts[[slug]]$directory <- directory
  }
  layouts
}

# One sequential pass of the Python scanner writes every tree point into its
# ID partition file.
stream_inventory_partitions_python <- function(input, specs, config, work_dir) {
  layouts <- partition_layouts(specs, work_dir, create_directories = FALSE)
  script <- file.path(repository_root, "workflow", "stream_inventory_partitions.py")
  hull_path <- file.path(work_dir, "stand_hull_xy.bin")
  config_path <- file.path(work_dir, "sequential_config.json")
  metadata_path <- file.path(work_dir, "sequential_metadata.json")
  log_path <- file.path(work_dir, "sequential.log")
  helper_config <- list(
    input = input, output_dir = file.path(work_dir, "partitions"),
    hull_path = hull_path, partitions = config$inventory_partitions,
    chunk_points = 1000000L,
    layouts = lapply(names(layouts), function(slug) list(
      slug = slug, instance = layouts[[slug]]$spec$instance,
      non_tree_ids = as.list(as.numeric(layouts[[slug]]$spec$non_tree_ids)),
      columns = layouts[[slug]]$columns
    ))
  )
  jsonlite::write_json(helper_config, config_path, auto_unbox = TRUE, pretty = TRUE, na = "null")
  status <- system2("python3", shQuote(c(script, "--config", config_path, "--metadata", metadata_path)),
                    stdout = log_path, stderr = log_path)
  if (!identical(status, 0L) || !file.exists(metadata_path)) {
    detail <- if (file.exists(log_path)) paste(tail(readLines(log_path, warn = FALSE), 20L), collapse = "\n") else ""
    abort(sprintf("Sequential inventory scan failed%s",
                  if (nzchar(detail)) paste0(":\n", detail) else ""))
  }
  metadata <- jsonlite::fromJSON(metadata_path, simplifyVector = TRUE)
  hull_started <- Sys.time()
  values <- readBin(hull_path, numeric(), n = file.info(hull_path)$size / 8,
                    size = 8L, endian = "little")
  if (length(values) %% 2L != 0L || !length(values)) abort("Invalid sequential hull vertices")
  xy <- matrix(values, ncol = 2L, byrow = TRUE)
  hull <- update_streaming_hull(NULL, xy[, 1L], xy[, 2L])
  hull_elapsed_seconds <- as.numeric(difftime(Sys.time(), hull_started, units = "secs"))
  unlink(hull_path)
  list(
    layouts = layouts, point_count = metadata$input_points, hull = hull,
    loaded_dimensions = metadata$loaded_dimensions,
    dropped_dimensions = metadata$dropped_dimensions,
    decompressed_groups = metadata$decompressed_groups,
    selectors = stats::setNames(metadata$selector, basename(input)),
    source_point_reads = metadata$source_point_reads,
    spatial_read_seconds = metadata$input_read_seconds,
    partition_write_seconds = metadata$partition_write_seconds,
    hull_elapsed_seconds = hull_elapsed_seconds + metadata$hull_seconds,
    sequential_elapsed_seconds = metadata$elapsed_seconds,
    sequential_peak_rss_kb = metadata$process_peak_rss_kb
  )
}

# Reads one instance partition in batches and collects every tree in it.
# A tree always lands in exactly one partition (ID modulo the partition count).
collect_partition_trees <- function(path, columns, dtm, spec, config,
                                    batch_points = inventory_batch_points, fill = new_terrain_fill(dtm, config)) {
  instance <- spec$instance
  if (file.info(path)$size %% (8L * length(columns)) != 0L) abort(sprintf("Invalid inventory partition: %s", path))
  connection <- file(path, open = "rb")
  on.exit(close(connection), add = TRUE)
  trees <- list()
  frame <- tree_frame(config, dtm, fill)
  repeat {
    values <- readBin(connection, numeric(), n = as.integer(batch_points * length(columns)),
                      size = 8L, endian = "little")
    if (!length(values)) break
    if (length(values) %% length(columns) != 0L) abort(sprintf("Truncated inventory partition: %s", path))
    points <- data.table::as.data.table(matrix(values, ncol = length(columns), byrow = TRUE,
                                               dimnames = list(NULL, columns)))
    points <- normalize_inventory_points(points, dtm, config$dtm_lookup, fill)
    points <- tree_points(take_rows(points, is.finite(points$Z)), spec)
    # Row indices per tree, computed outside data.table so an instance column
    # named like a local variable (id, instance) cannot change the subset.
    for (rows in split(seq_len(nrow(points)), points[[instance]])) {
      key <- instance_key(points[[instance]][[rows[[1L]]]])
      tree <- if (is.null(trees[[key]])) new_tree(frame) else trees[[key]]
      trees[[key]] <- add_tree_points(tree, take_rows(points, rows), spec, config)
    }
  }
  trees
}

inventory_from_partitions <- function(stream, dtm, config) {
  inventories <- fills <- list()
  for (slug in names(stream$layouts)) {
    layout <- stream$layouts[[slug]]
    # Largest partitions first so they do not become the single-worker tail.
    paths <- list.files(layout$directory, pattern = "\\.bin$", full.names = TRUE)
    paths <- paths[order(file.info(paths)$size, decreasing = TRUE)]
    workers <- min(config$inventory_workers, length(paths))
    dtm_source <- terra::sources(dtm)
    if (workers > 1L && (length(dtm_source) != 1L || !file.exists(dtm_source))) {
      abort("Parallel inventory requires a file-backed DTM")
    }
    # Every measurement seeds itself from the tree's identity, so the worker
    # count and partition order do not change any value.
    process_partition <- function(path) {
      local_dtm <- if (workers > 1L) terra::rast(dtm_source) else dtm
      if (workers > 1L) lidR::set_lidr_threads(1L)
      fill <- new_terrain_fill(local_dtm, config)
      trees <- collect_partition_trees(path, layout$columns, local_dtm, layout$spec, config, fill = fill)
      rows <- lapply(names(trees), function(key) {
        finish_tree(trees[[key]], as.numeric(key), layout$spec, config)
      })
      list(inventory = data.table::rbindlist(rows, use.names = TRUE, fill = TRUE),
           terrain_fills = terrain_fill_distances(fill))
    }
    partials <- if (workers > 1L) {
      parallel::mclapply(paths, process_partition, mc.cores = workers,
                         mc.preschedule = FALSE, mc.set.seed = FALSE)
    } else {
      lapply(paths, process_partition)
    }
    failed <- which(vapply(partials, function(result) is.null(result) || inherits(result, "try-error"), logical(1)))
    if (length(failed)) {
      detail <- if (inherits(partials[[failed[[1L]]]], "try-error")) as.character(partials[[failed[[1L]]]]) else
        "worker returned no result"
      abort(sprintf("Inventory worker failed for %s partition %s: %s", layout$spec$instance,
                    basename(paths[[failed[[1L]]]]), detail))
    }
    fills[[slug]] <- merge_terrain_fills(lapply(partials, `[[`, "terrain_fills"))
    inventory <- inventory_table(lapply(partials, `[[`, "inventory"), layout$spec)
    inventories[[slug]] <- inventory
  }
  attr(inventories, "terrain_fills") <- merge_terrain_fills(fills)
  inventories
}
