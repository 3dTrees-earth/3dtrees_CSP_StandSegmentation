#!/usr/bin/env Rscript

all_arguments <- commandArgs(trailingOnly = FALSE)
test_file <- sub("^--file=", "", grep("^--file=", all_arguments, value = TRUE)[[1L]])
root <- normalizePath(file.path(dirname(test_file), "..", ".."), mustWork = TRUE)
source(file.path(root, "workflow", "cli.R"))
source(file.path(root, "workflow", "tool.R"))

expect_error <- function(expression, pattern) {
  message <- tryCatch({ force(expression); NULL }, error = conditionMessage)
  stopifnot(!is.null(message), grepl(pattern, message))
}

spec <- segmentation_spec("PredInstance_FM", "species_id_FM", "species_prob_FM", "PredScore_FM")
stopifnot(
  identical(spec$source, "FM"),
  identical(spec$species, "species_id_FM"),
  identical(spec$species_prob, "species_prob_FM")
)
expect_error(segmentation_spec("PredInstance_FM", "species_id_FM"), "supplied together")
expect_error(segmentation_spec("bad-name"), "valid LAS dimension")
# Score and non-tree IDs belong to the --instance-attribute before them.
own <- parse_cli_args(c("--input", "input.laz", "--output-dir", "output",
                        "--instance-attribute", "PredInstance_SAT", "--non-tree-ids", "0,-1",
                        "--instance-attribute", "PredInstance_FM", "--score-attribute", "PredScore_FM"))$segmentation_specs
stopifnot(identical(own[[1L]]$non_tree_ids, c(0, -1)), is.null(own[[1L]]$score),
          identical(own[[2L]]$non_tree_ids, 0), identical(own[[2L]]$score, "PredScore_FM"))
expect_error(parse_cli_args(c("--input", "input.laz", "--output-dir", "output", "--non-tree-ids", "0",
                              "--instance-attribute", "PredInstance_SAT")), "must follow an --instance-attribute")
# Species options belong to the --instance-attribute before them.
paired <- parse_cli_args(c("--input", "input.laz", "--output-dir", "output",
                           "--instance-attribute", "PredInstance_RCT",
                           "--species-attribute", "species_id_FM",
                           "--species-probability-attribute", "species_prob_FM",
                           "--instance-attribute", "PredInstance_SAT"))$segmentation_specs
stopifnot(identical(paired[[1L]]$species, "species_id_FM"), identical(paired[[1L]]$species_prob, "species_prob_FM"),
          is.null(paired[[2L]]$species), is.null(paired[[2L]]$species_prob))
expect_error(parse_cli_args(c("--input", "input.laz", "--output-dir", "output",
                              "--species-attribute", "species_id_FM")), "must follow an --instance-attribute")
expect_error(parse_cli_args(c("--input", "input.laz", "--output-dir", "output",
                              "--instance-attribute", "PredInstance_FM",
                              "--species-attribute", "species_id_FM")), "supplied together")

config <- parse_cli_args(c(
  "--input", "input.laz",
  "--output-dir", "output",
  "--instance-attribute", "PredInstance_SAT",
  "--instance-attribute", "PredInstance_FM", "--species-attribute", "species_id_FM", "--species-probability-attribute", "species_prob_FM",
  "--score-attribute", "PredScore_FM", "--non-tree-ids", "0,9",
  "--inventory-attributes", "PredSemantic_FM",
  "--dtm-resolution", "0.2",
  "--routing-workers", "1"
))
stopifnot(
  length(config$segmentation_specs) == 2L,
  identical(config$dtm_resolution, 0.2),
  identical(config$routing_workers, 1L),
  identical(config$read_chunk_size, 300),
  identical(config$chunk_buffer, 5),
  is.na(config$inventory_partitions),
  identical(config$inventory_read_mode, "auto"),
  is.na(config$inventory_index_workers),
  identical(config$inventory_workers, 1L),
  identical(config$dtm_workers, 10L),
  identical(config$dtm_strategy, "auto"),
  identical(config$dtm_candidate_resolution, 0.1),
  identical(config$dtm_streaming_threshold, 50000000L),
  isTRUE(config$dbh_evidence),
  !config$enable_csp
)
stopifnot(!parse_cli_args(c("--input", "input.laz", "--output-dir", "output",
                             "--instance-attribute", "PredInstance_SAT",
                             "--dbh-evidence", "false"))$dbh_evidence)

dtm_config <- parse_cli_args(c(
  "--input", "merged.copc.laz", "--output-dir", "output",
  "--instance-attribute", "PredInstance_SAT", "--dtm", "terrain.tif"
))
stopifnot(identical(dtm_config$dtm, "terrain.tif"), identical(dtm_config$dtm_lookup, "bilinear"),
          is.null(dtm_config$dtm_fill_radius), identical(dtm_config$dtm_fill_max_distance, 5),
          identical(dtm_config$dtm_crs_local_ok, FALSE))
dtm_args <- c("--input", "merged.copc.laz", "--output-dir", "output",
              "--instance-attribute", "PredInstance_SAT", "--dtm", "terrain.tif")
opt_in <- parse_cli_args(c(dtm_args, "--dtm-crs-local-ok", "true", "--dtm-lookup", "bilinear",
                           "--dtm-fill-radius", "16", "--dtm-fill-max-distance", "2.5"))
stopifnot(isTRUE(opt_in$dtm_crs_local_ok), identical(opt_in$dtm_lookup, "bilinear"),
          identical(opt_in$dtm_fill_radius, 16L), identical(opt_in$dtm_fill_max_distance, 2.5))
expect_error(parse_cli_args(c(dtm_args, "--dtm-crs-local-ok", "maybe")), "dtm-crs-local-ok")
expect_error(parse_cli_args(c(dtm_args, "--dtm-lookup", "cubic")), "dtm-lookup")
for (radius in c("-1", "17", "1.5")) {
  expect_error(parse_cli_args(c(dtm_args, "--dtm-fill-radius", radius)), "dtm-fill-radius")
}
for (distance in c("-1", "Inf", "NaN")) {
  expect_error(parse_cli_args(c(dtm_args, "--dtm-fill-max-distance", distance)), "dtm-fill-max-distance")
}
# The result files are fixed: there is no format choice any more.
expect_error(parse_cli_args(c("--input", "input.laz", "--output-dir", "output",
                              "--instance-attribute", "PredInstance_SAT", "--output-formats", "csv")),
             "Unknown option")

worker_pids <- unlist(parallel_chunk_map(
  as.list(seq_len(4L)),
  workers = 2L,
  fun = function(value) {
    Sys.sleep(0.05)
    Sys.getpid()
  }
))
stopifnot(length(unique(worker_pids)) == 2L)

edge_chunks <- spatial_chunks(list(xmin = 0, xmax = 25, ymin = 0, ymax = 25), 25)
stopifnot(
  length(edge_chunks) == 4L,
  any(vapply(edge_chunks, function(chunk) chunk[["xmin"]] == 25, logical(1))),
  any(vapply(edge_chunks, function(chunk) chunk[["ymin"]] == 25, logical(1)))
)

dimensions <- inventory_read_dimensions(config$segmentation_specs)
stopifnot(
  setequal(
    dimensions,
    c(
      "PredInstance_SAT", "PredInstance_FM", "species_id_FM",
      "species_prob_FM", "PredScore_FM", "PredSemantic_FM"
    )
  ),
  identical(
    build_read_selector(
      dimensions,
      c(
        "unused", "PredInstance_FM", "species_id_FM", "species_prob_FM",
        "PredScore_FM", "PredSemantic_FM", "PredInstance_SAT"
      )
    ),
    "xyz234567"
  ),
  identical(build_read_selector("late_dimension", c(rep("unused", 9L), "late_dimension")), "xyz0")
)

expect_error(
  parse_cli_args(c("--input", "input.laz", "--output-dir", "output")),
  "instance-attribute"
)
expect_error(
  parse_cli_args(c("--input", "input.laz", "--output-dir", "output",
                   "--instance-attribute", "PredInstance_SAT",
                   "--instance-attribute", "SAT")),
  "distinct"
)
expect_error(
  parse_cli_args(c(
    "--input", "input.laz", "--output-dir", "output",
    "--instance-attribute", "PredInstance_SAT", "--dtm-strategy", "invalid"
  )),
  "dtm-strategy"
)
stopifnot(identical(parse_cli_args(c(
  "--input", "input.laz", "--output-dir", "output",
  "--instance-attribute", "PredInstance_SAT", "--inventory-workers", "4"
))$inventory_workers, 4L))
expect_error(parse_cli_args(c(
  "--input", "input.laz", "--output-dir", "output",
  "--instance-attribute", "PredInstance_SAT", "--inventory-workers", "21"
)), "inventory-workers")
expect_error(parse_cli_args(c(
  "--input", "input.laz", "--output-dir", "output",
  "--instance-attribute", "PredInstance_SAT", "--inventory-read-mode", "invalid"
)), "inventory-read-mode")
expect_error(
  parse_cli_args(c(
    "--input", "input.laz", "--output-dir", "output",
    "--instance-attribute", "PredInstance_SAT", "--dtm-resolution", "0.2",
    "--dtm-candidate-resolution", "0.3"
  )),
  "candidate-resolution"
)
expect_error(
  parse_cli_args(c(
    "--input", "input.laz", "--output-dir", "output",
    "--enable-csp", "true", "--seed-mode", "supplied"
  )),
  "seed-file"
)

points <- data.table::data.table(
  PredInstance_FM = c(1, 1, 1, 2),
  species_id_FM = c(4, 4, 7, -1),
  species_prob_FM = c(0.8, 0.6, 0.9, -1),
  PredScore_FM = c(0.9, 0.9, 0.2, -1)
)
points[, `:=`(X = 0, Y = 0, Z = 0)]
collect <- function(id) add_tree_points(new_tree(), points[PredInstance_FM == id], spec, list(metrics_grid = 0))
species <- species_vote(collect(1))
stopifnot(species[[1L]] == 4, species[[2L]] == 0.7, abs(species[[3L]] - 1 / 3) < 1e-12)
stopifnot(
  identical(tree_scores(collect(1)), '[{"score":0.9,"point_count":2},{"score":0.2,"point_count":1}]'),
  is.na(tree_scores(collect(2)))
)

header <- lidR::readLASheader(file.path(root, "tests", "tool", "fixtures", "multi-instance.copc.laz"))
valid_wkt <- header@VLR[["WKT OGC CS"]][["WKT OGC COORDINATE SYSTEM"]]
header@EVLR[["WKT OGC CS"]] <- header@VLR[["WKT OGC CS"]]
header@VLR[["WKT OGC CS"]][["WKT OGC COORDINATE SYSTEM"]] <- "COMPD_CS[\"broken\""
stopifnot(point_cloud_crs(header)$epsg == 32632L)
header@EVLR[["WKT OGC CS"]][["WKT OGC COORDINATE SYSTEM"]] <- sf::st_crs(32633)$wkt
header@VLR[["WKT OGC CS"]][["WKT OGC COORDINATE SYSTEM"]] <- valid_wkt
expect_error(point_cloud_crs(header), "conflicting valid CRS")

cat("tool helper tests passed\n")

owned_config <- parse_cli_args(c("--input", "fixture.copc.laz", "--output-dir", "out", "--instance-attribute", "PredInstance_FM",
                                  "--inventory-read-mode", "copc-owned", "--inventory-workers", "16",
                                  "--inventory-decode-threads", "4"))
stopifnot(owned_config$inventory_workers == 16L)
expect_error(parse_cli_args(c("--input", "fixture.copc.laz", "--output-dir", "out", "--instance-attribute", "PredInstance_FM",
                             "--inventory-read-mode", "copc-owned", "--inventory-workers", "17",
                             "--inventory-decode-threads", "4")), "at most 20")

expect_error(parse_cli_args(c("--input", "input.laz", "--output-dir", "output",
                               "--enable-csp", "true", "--inventory-read-mode", "copc-owned")),
             "cannot be combined")

minimal <- parse_cli_args(c("--input", "input.laz", "--output-dir", "out",
                           "--instance-attribute", "PredInstance_FM"))
stopifnot(identical(inventory_read_dimensions(minimal$segmentation_specs), "PredInstance_FM"),
          identical(inventory_layouts(minimal$segmentation_specs)$FM$columns,
                    c("X", "Y", "Z", "PredInstance_FM")))
expect_error(parse_cli_args(c("--input", "input.laz", "--output-dir", "out",
                             "--instance-attribute", "PredInstance_FM",
                             "--inventory-attributes", "Zref")), "Reserved")
expect_error(parse_cli_args(c("--input", "input.laz", "--output-dir", "out",
                             "--instance-attribute", "PredInstance_FM",
                             "--inventory-attributes", "Intensity,")), "requires dimension")

index_args <- c("--input", "input.copc.laz", "--output-dir", "out",
                "--instance-attribute", "PredInstance_FM")
index_config <- parse_cli_args(c(index_args, "--inventory-read-mode", "copc-owned",
                                 "--inventory-index-workers", "8", "--inventory-index-queue-mb", "256"))
stopifnot(index_config$inventory_index_workers == 8L, index_config$inventory_index_queue_mb == 256L,
          is.na(parse_cli_args(index_args)$inventory_index_workers))
expect_error(parse_cli_args(c(index_args, "--inventory-read-mode", "sequential",
                              "--inventory-index-workers", "8")), "requires")
expect_error(parse_cli_args(c(index_args, "--inventory-index-workers", "9")), "inventory-index-workers")
expect_error(parse_cli_args(c(index_args, "--inventory-index-queue-mb", "31")), "inventory-index-queue-mb")

# auto resolves to a reader whose memory does not grow with the cloud.
copc <- file.path(root, "tests", "tool", "fixtures", "multi-instance.copc.laz")
plain_dir <- tempfile("csp-plain-laz-")
dir.create(plain_dir)
plain <- file.path(root, "inst", "extdata", "beech.las")
stopifnot(input_is_copc(copc), !input_is_copc(plain))
auto <- parse_cli_args(c("--input", copc, "--output-dir", "out", "--instance-attribute", "PredInstance_FM"))
owned <- resolve_inventory_read_mode(auto, copc)
stopifnot(identical(owned$inventory_read_mode, "copc-owned"), owned$inventory_index_workers == 8L,
          owned$inventory_partitions == 64L)
stopifnot(default_inventory_partitions(29011) == 64L, default_inventory_partitions(192e6) == 64L,
          default_inventory_partitions(668e6) == 256L, default_inventory_partitions(4.26e9) == 2048L,
          default_inventory_partitions(1e11) == 4096L)
explicit_partitions <- parse_cli_args(c("--input", copc, "--output-dir", "out", "--instance-attribute", "PredInstance_FM",
                                        "--inventory-partitions", "16"))
stopifnot(resolve_inventory_read_mode(explicit_partitions, copc)$inventory_partitions == 16L)
sequential <- resolve_inventory_read_mode(auto, plain)
stopifnot(identical(sequential$inventory_read_mode, "sequential"), sequential$inventory_index_workers == 0L)
stopifnot(identical(resolve_inventory_read_mode(auto, c(plain, plain))$inventory_read_mode, "spatial"))
csp_auto <- parse_cli_args(c("--input", copc, "--output-dir", "out", "--enable-csp", "true"))
stopifnot(identical(resolve_inventory_read_mode(csp_auto, copc)$inventory_read_mode, "spatial"))
explicit <- parse_cli_args(c("--input", copc, "--output-dir", "out", "--instance-attribute", "PredInstance_FM",
                             "--inventory-read-mode", "spatial"))
stopifnot(identical(resolve_inventory_read_mode(explicit, copc)$inventory_read_mode, "spatial"))
indexed <- parse_cli_args(c("--input", plain, "--output-dir", "out", "--instance-attribute", "PredInstance_FM",
                            "--inventory-index-workers", "4"))
expect_error(resolve_inventory_read_mode(indexed, plain), "requires a COPC input")
# A DTM tile whose points all lie in its buffer is skipped, not cropped.
grid <- expand.grid(X = seq(0, 9.95, by = 0.05), Y = seq(0, 9.95, by = 0.05))
ground <- lidR::LAS(data.table::data.table(grid, Z = 0, Classification = 2L))
sf::st_crs(ground) <- 32632
ground_file <- file.path(plain_dir, "ground.laz")
lidR::writeLAS(ground, ground_file)
dtm_work <- file.path(plain_dir, "dtm-work")
dtm_stage <- file.path(plain_dir, "dtm-stage")
dir.create(dtm_work)
dir.create(dtm_stage)
tiles <- list(c(xmin = 0, xmax = 10, ymin = 0, ymax = 10), c(xmin = 10, xmax = 20, ymin = 0, ymax = 10))
buffered <- chunked_dtm(ground_file, tiles, 2, 0.5, dtm_work, dtm_stage)
stopifnot(buffered$chunk_count == 2L, buffered$valid_chunk_count == 1L)
unlink(plain_dir, recursive = TRUE)
cat("read mode resolution tests passed\n")

# lidR's spatial index snapped 4021833.4 to 4021833.4000000004 at 0.1 m and
# rejected the point that set its own bounds (patches/lidR-grid-bounds.patch).
set.seed(1)
edge <- data.table::data.table(X = 4021833.4 + c(0, runif(499, 0, 2)), Y = 5300000 + runif(500, 0, 2),
                               Z = runif(500, 0, 3))
edge <- suppressMessages(lidR::LAS(edge))
stopifnot(sprintf("%.6f", min(edge@data$X)) == "4021833.400000",
          nrow(CspStandSegmentation::add_geometry(edge, n_cores = 1)@data) == 500L)
cat("spatial index bounds test passed\n")
# A 3D projected CRS (as written by some production COPCs) is demoted to 2D
# before a DTM is written, so the GeoTIFF carries the right projected CRS.
crs_3d <- "PROJCRS[\"WGS84 / UTM zone 16N\",BASEGEOGCRS[\"WGS84 / UTM zone 16N\",DATUM[\"WGS84\",ELLIPSOID[\"WGS84\",6378137,298.257223563,LENGTHUNIT[\"metre\",1]],ID[\"EPSG\",6326]],PRIMEM[\"Greenwich\",0,ANGLEUNIT[\"Degree\",0.0174532925199433],ID[\"EPSG\",8901]]],CONVERSION[\"UTM zone 16N\",METHOD[\"Transverse Mercator\",ID[\"EPSG\",9807]],PARAMETER[\"Latitude of natural origin\",0,ANGLEUNIT[\"Degree\",0.0174532925199433],ID[\"EPSG\",8801]],PARAMETER[\"Longitude of natural origin\",-87,ANGLEUNIT[\"Degree\",0.0174532925199433],ID[\"EPSG\",8802]],PARAMETER[\"Scale factor at natural origin\",0.9996,SCALEUNIT[\"unity\",1],ID[\"EPSG\",8805]],PARAMETER[\"False easting\",500000,LENGTHUNIT[\"Meter\",1],ID[\"EPSG\",8806]],PARAMETER[\"False northing\",0,LENGTHUNIT[\"Meter\",1],ID[\"EPSG\",8807]],ID[\"EPSG\",16016]],CS[Cartesian,3],AXIS[\"easting\",east,ORDER[1],LENGTHUNIT[\"Meter\",1,ID[\"EPSG\",9001]]],AXIS[\"northing\",north,ORDER[2],LENGTHUNIT[\"Meter\",1,ID[\"EPSG\",9001]]],AXIS[\"ellipsoidal height (h)\",up,ORDER[3],LENGTHUNIT[\"Meter\",1,ID[\"EPSG\",9001]]],REMARK[\"Promoted to 3D from EPSG:32616\"]]"
stopifnot(grepl("CS[Cartesian,2]", horizontal_wkt(crs_3d), fixed = TRUE),
          !grepl("ellipsoidal height", horizontal_wkt(crs_3d), fixed = TRUE))
terra::setGDALconfig("GDAL_PAM_ENABLED", "NO")
dtm_3d <- terra::rast(xmin = 300000, xmax = 300010, ymin = 1700000, ymax = 1700010, resolution = 1, crs = crs_3d)
terra::values(dtm_3d) <- 1
dtm_path <- tempfile(fileext = ".tif")
write_geotiff(dtm_3d, dtm_path)
stopifnot(identical(sf::st_crs(terra::crs(terra::rast(dtm_path)))$epsg, 32616L), !file.exists(paste0(dtm_path, ".aux.xml")))
cat("3D CRS DTM test passed\n")


named <- parse_cli_args(c("--input", "in.laz", "--output-dir", "out",
                          "--instance-attribute", "PredInstance_FM", "--species-attribute", "species_id_FM",
                          "--species-probability-attribute", "species_prob_FM", "--species-names", "fm.csv",
                          "--instance-attribute", "PredInstance_SAT", "--species-attribute", "species_id_SAT",
                          "--species-probability-attribute", "species_prob_SAT",
                          "--instance-attribute", "PredInstance_ULS"))$segmentation_specs
stopifnot(identical(named[[1L]]$names_list, "fm.csv"), identical(named[[2L]]$names_list, "detailview"),
          is.null(named[[3L]]$names_list))
expect_error(parse_cli_args(c("--input", "in.laz", "--output-dir", "out", "--instance-attribute", "PredInstance_FM",
                              "--species-names", "none")), "needs --species-attribute")
