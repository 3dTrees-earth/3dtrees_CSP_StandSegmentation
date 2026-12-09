# The input point cloud: header, CRS-independent reading, requested
# dimensions and bounds.

inventory_canonical_names <- function(names) {
  native <- vapply(inventory_standard_attributes, `[[`, character(1), "python")
  matched <- match(names, native)
  names[!is.na(matched)] <- names(inventory_standard_attributes)[matched[!is.na(matched)]]
  names
}

# The input's LAS scale and offset when every file shares them, else NULL
# (grid points are then kept as doubles).
coordinate_frame <- function(input) {
  header <- lidR::readLASheader(input)@PHB
  list(scale = c(X = header[["X scale factor"]], Y = header[["Y scale factor"]], Z = header[["Z scale factor"]]),
       offset = c(X = header[["X offset"]], Y = header[["Y offset"]], Z = header[["Z offset"]]))
}

# The tool reads one merged LAS/LAZ or COPC file, as Galaxy hands it over.
resolve_input <- function(path) {
  if (dir.exists(path)) abort(sprintf("Input must be one LAS/LAZ or COPC file, not a directory: %s", path))
  if (!file.exists(path)) abort(sprintf("Input does not exist: %s", path))
  normalizePath(path, mustWork = TRUE)
}

inventory_spec_dimensions <- function(spec) {
  unique(c(spec$instance, spec$species, spec$species_prob, spec$score, spec$attributes))
}

inventory_read_dimensions <- function(specs) {
  unique(unlist(lapply(specs, inventory_spec_dimensions), use.names = FALSE))
}

extra_byte_names <- function(header) {
  extra_bytes <- header@VLR$Extra_Bytes[["Extra Bytes Description"]]
  if (is.null(extra_bytes)) character() else names(extra_bytes)
}

build_read_selector <- function(dimensions, extra_dimensions) {
  standard_codes <- vapply(inventory_standard_attributes, `[[`, character(1), "selector")
  standard <- unname(standard_codes[intersect(dimensions, names(standard_codes))])
  positions <- sort(match(intersect(dimensions, extra_dimensions), extra_dimensions))

  # LASlib can address only the first nine extra-byte records individually.
  # If a requested dimension is later, load all extra bytes rather than risk
  # silently omitting a requested inventory field.
  extra <- if (any(positions > 9L)) "0" else as.character(positions)
  paste0(unique(c("xyz", standard, extra)), collapse = "")
}

read_selector <- function(file, specs) {
  header <- lidR::readLASheader(file)
  build_read_selector(inventory_read_dimensions(specs), extra_byte_names(header))
}

project_inventory_dimensions <- function(las, specs) {
  validate_specs(las, specs)
  available <- names(las@data)
  keep <- unique(c(
    "X", "Y", "Z",
    intersect(inventory_read_dimensions(specs), available)
  ))
  dropped <- setdiff(available, keep)
  las@data <- las@data[, ..keep]

  extra_bytes <- las@header@VLR$Extra_Bytes[["Extra Bytes Description"]]
  if (!is.null(extra_bytes)) {
    for (dimension in setdiff(names(extra_bytes), keep)) {
      las@header@VLR$Extra_Bytes[["Extra Bytes Description"]][[dimension]] <- NULL
    }
  }
  attr(las, "dropped_dimensions") <- dropped
  las
}

read_point_cloud <- function(input, specs) {
  selector <- read_selector(input, specs)
  las <- suppressWarnings(lidR::readLAS(input, select = selector))
  if (is.null(las) || lidR::is.empty(las)) abort("The input point cloud is empty")
  las <- project_inventory_dimensions(las, specs)
  attr(las, "read_selectors") <- stats::setNames(selector, basename(input))
  if (is.null(attr(las, "dropped_dimensions"))) attr(las, "dropped_dimensions") <- character()
  las
}

validate_specs <- function(las, specs) {
  available <- names(las@data)
  for (spec in specs) {
    required <- inventory_spec_dimensions(spec)
    missing <- setdiff(required[!vapply(required, is.null, logical(1))], available)
    if (length(missing)) {
      abort(sprintf("Requested dimensions are missing: %s", paste(missing, collapse = ", ")))
    }
  }
}

point_cloud_bounds <- function(input) {
  header <- lidR::readLASheader(input)
  list(
    xmin = header@PHB[["Min X"]], xmax = header@PHB[["Max X"]],
    ymin = header@PHB[["Min Y"]], ymax = header@PHB[["Max Y"]],
    zmin = header@PHB[["Min Z"]], zmax = header@PHB[["Max Z"]],
    headers = list(header),
    crs = point_cloud_crs(header)
  )
}

point_cloud_bounds_python <- function(file, work_dir) {
  root <- if (exists("repository_root", inherits = TRUE)) {
    get("repository_root", inherits = TRUE)
  } else normalizePath(getwd(), mustWork = TRUE)
  script <- file.path(root, "workflow", "copc_header.py")
  output <- file.path(work_dir, "copc_header.json")
  log <- file.path(work_dir, "copc_header.log")
  status <- system2("python3", c(shQuote(script), "--input", shQuote(file),
                                "--output", shQuote(output)),
                    stdout = log, stderr = log)
  if (!identical(status, 0L) || !file.exists(output)) {
    detail <- if (file.exists(log)) paste(tail(readLines(log, warn = FALSE), 20L), collapse = "\n") else ""
    abort(sprintf("Cannot read the 64-bit point-cloud header%s",
                  if (nzchar(detail)) paste0(":\n", detail) else ""))
  }
  header <- jsonlite::fromJSON(output, simplifyVector = TRUE)
  parsed <- lapply(as.character(unlist(header$crs_wkts)), function(wkt) {
    tryCatch(suppressWarnings(sf::st_crs(wkt)), error = function(error) sf::NA_crs_)
  })
  valid <- Filter(function(crs) !is.na(crs), parsed)
  if (length(valid) > 1L && any(vapply(valid[-1L], function(crs) crs != valid[[1L]], logical(1)))) {
    abort("Point cloud header contains conflicting valid CRS records")
  }
  crs <- if (length(valid)) valid[[1L]] else point_cloud_bounds(file)$crs
  list(xmin = header$xmin, xmax = header$xmax,
       ymin = header$ymin, ymax = header$ymax,
       zmin = header$zmin, zmax = header$zmax,
       crs = crs,
       point_count = as.numeric(header$point_count),
       available_dimensions = header$available_dimensions,
       headers = NULL)
}
