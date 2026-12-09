#!/usr/bin/env Rscript

# Regression tests for the 9 Dec 2026 review findings: each block names the
# defect it guards against.

arguments <- commandArgs(trailingOnly = FALSE)
test_file <- sub("^--file=", "", grep("^--file=", arguments, value = TRUE)[[1L]])
root <- normalizePath(file.path(dirname(test_file), "..", ".."), mustWork = TRUE)
source(file.path(root, "workflow", "cli.R"))
source(file.path(root, "workflow", "tool.R"))
source(file.path(root, "workflow", "outputs.R"))
# One lidR thread, as in the tool's workers; upstream's TIN step is not
# reliable with several threads on these small synthetic trees.
lidR::set_lidr_threads(1L)
data.table::setDTthreads(1L)

expect_error <- function(expression, pattern) {
  message <- tryCatch({ force(expression); NULL }, error = conditionMessage)
  if (is.null(message) || !grepl(pattern, message)) {
    stop(sprintf("Expected error matching '%s', got: %s", pattern, if (is.null(message)) "no error" else message))
  }
}

config <- list(slice_min = 0.3, slice_max = 4, slice_increment = 0.2, slice_width = 0.1, max_dbh = 1,
               geometry_threads = 1L, non_tree_ids = 0, random_seed = 42L, dbh_runs = 5L,
               geometry_k = 10L, metrics_grid = 0, dtm_lookup = "nearest", dtm_fill_max_distance = 0)

# A 40 cm stem on flat ground plus a loose crown.
stem <- function(id, cx, cy, column = "PredInstance_SAT") {
  set.seed(id)
  grid <- expand.grid(angle = seq(0, 2 * pi, length.out = 121)[-121], z = seq(0, 6, by = 0.02))
  points <- data.table::data.table(
    X = c(cx + 0.2 * cos(grid$angle), cx + stats::runif(2000, -2, 2)),
    Y = c(cy + 0.2 * sin(grid$angle), cy + stats::runif(2000, -2, 2)),
    Z = c(grid$z, stats::runif(2000, 6, 12)))
  data.table::set(points, j = column, value = id)
  points
}

# 1. An instance dimension named "id" must not mix trees in the partition reader.
work <- tempfile("review-fixes-")
dir.create(work)
trees <- data.table::rbindlist(list(stem(1, 5, 5, "id"), stem(65, 15, 15, "id")))
columns <- c("X", "Y", "Z", "id")
partition <- file.path(work, "partition.bin")
writeBin(as.vector(t(as.matrix(trees[, ..columns]))), partition, size = 8L, endian = "little")
dtm <- terra::rast(xmin = 0, xmax = 20, ymin = 0, ymax = 20, resolution = 1, crs = "EPSG:32632")
terra::values(dtm) <- 0
collected <- collect_partition_trees(partition, columns, dtm, list(instance = "id", non_tree_ids = 0), config)
stopifnot(setequal(names(collected), c("1", "65")),
          collected[["1"]]$count == nrow(stem(1, 5, 5)),
          collected[["65"]]$count == nrow(stem(65, 15, 15)))
named_id <- tree_points(data.table::data.table(id = c(0, 1, 2, -1, NA)), list(instance = "id", non_tree_ids = 0))
stopifnot(identical(named_id$id, c(1, 2)))
# Columns named like the helper's locals (ids, keep, rows, spec) cannot change the mask.
shadowing <- data.table::data.table(Label = c(0, 7), ids = c(3, 0), keep = c(TRUE, FALSE),
                                    rows = c(2L, 1L), spec = c(1, 2))
stopifnot(identical(tree_points(shadowing, list(instance = "Label", non_tree_ids = 0))$Label, 7))
expect_error(tree_points(data.table::data.table(Label = c(1.1, 1.2)), list(instance = "Label", non_tree_ids = 0)),
             "whole numbers")

# 3. A failed upstream run counts in the DBH vote; a lost fork aborts.
points <- stem(7, 10, 10)
real_upstream <- upstream_inventory
calls <- 0L
upstream_inventory <- function(las, instance, config) {
  calls <<- calls + 1L
  if (calls > 1L) return(NULL)
  real_upstream(las, instance, config)
}
voted <- measure_tree(data.table::copy(points), "PredInstance_SAT", 7, config)
stopifnot(voted$dbh_runs == 5L, voted$dbh_runs_fitted <= 1L, is.na(voted$DBH))
# With evidence on, a DBH the inventory does not report has no reported run.
evidence_dir <- file.path(work, "evidence")
dir.create(evidence_dir)
calls <- 0L
measure_tree(data.table::copy(points), "PredInstance_SAT", 7, modifyList(config, list(dbh_evidence_dir = evidence_dir)))
runs <- read_evidence(evidence_dir, "dbh_runs")
stopifnot(nrow(runs) == 5L, !any(runs$reported))
upstream_inventory <- real_upstream

# 20. Seeds next to the integer maximum do not overflow.
overflow_seed <- 351980299L
stopifnot(instance_inventory_seed(overflow_seed, "PredInstance_FM", 1) == 2147483646L)
overflowing <- measure_tree(stem(1, 10, 10, "PredInstance_FM"), "PredInstance_FM", 1,
                            modifyList(config, list(random_seed = overflow_seed)))
stopifnot(!is.null(overflowing), overflowing$dbh_runs == 5L)

# 6. A DTM worker that exits without a result is an error, not an empty tile.
expect_error(parallel_chunk_map(as.list(1:4), 2L, function(index) {
  if (index == 3L) tools::pskill(Sys.getpid(), tools::SIGKILL)
  list(path = NA_character_)
}), "worker exited without a result")

# 7. A requested CSP segmentation cannot collide with the generated one.
expect_error(parse_cli_args(c("--input", "in.laz", "--output-dir", "out", "--enable-csp", "true",
                              "--instance-attribute", "CSP")), "tool creates them")

# 9. Publishing renames the stage as a whole.
stage <- file.path(work, "stage")
dir.create(file.path(stage, ".hidden"), recursive = TRUE)
writeLines("x", file.path(stage, "inventory.csv"))
published <- file.path(work, "published")
dir.create(published)
publish_stage(stage, published)
stopifnot(!dir.exists(stage), file.exists(file.path(published, "inventory.csv")))
dir.create(stage)
expect_error(publish_stage(stage, published), "not empty")
# A run that saw an empty target but lost the race must not delete the winner.
writeLines("loser", file.path(stage, "inventory.csv"))
race <- file.path(work, "race")
dir.create(race)
winner <- file.path(work, "winner")
dir.create(winner)
writeLines("winner", file.path(winner, "inventory.csv"))
real_list_files <- list.files
list.files <- function(...) { result <- real_list_files(...); file.rename(winner, race); result }
expect_error(publish_stage(stage, race), "Failed to publish")
list.files <- real_list_files
stopifnot(identical(readLines(file.path(race, "inventory.csv")), "winner"))

# 11. Working column names are reserved for every dimension role.
expect_error(parse_cli_args(c("--input", "in.laz", "--output-dir", "out", "--instance-attribute", "PredInstance_FM",
                              "--score-attribute", "Zref")), "Reserved dimension")

# 12. A probability dimension alone is not taken as species IDs.
expect_error(parse_cli_args(c("--input", "in.laz", "--output-dir", "out", "--instance-attribute", "PredInstance_FM",
                              "--species-probability-attribute", "species_prob_FM")), "supplied together")

# 13. COPC detection reads raw bytes and needs a LAS 1.4 header.
legacy <- file.path(work, "legacy.las")
bytes <- as.raw(c(charToRaw("LASF"), rep(0L, 20L), 1L, 2L, rep(0L, 400L)))
bytes[378:381] <- as.raw(c(0x41, 0x00, 0x42, 0x00))
writeBin(bytes, legacy)
stopifnot(!input_is_copc(legacy))
stopifnot(input_is_copc(file.path(root, "tests", "tool", "fixtures", "multi-instance.copc.laz")))

# 19. A segmentation without trees gets an empty, typed inventory.
empty <- inventory_from_points(data.table::data.table(X = 1, Y = 1, Z = 1, PredInstance_SAT = 0),
                               list(source = "SAT", instance = "PredInstance_SAT", non_tree_ids = 0), config)
stopifnot(nrow(empty) == 0L, identical(attr(empty, "instance_dimension"), "PredInstance_SAT"),
          is.numeric(empty$dbh_m), is.character(empty$dbh_quality_label))
summary <- stand_summary_for_inventory(empty, list(area_m2 = 100, area_source = "point_cloud_convex_hull"))
stopifnot(summary$tree_count == 0L, identical(summary$instance_dimension, "PredInstance_SAT"))
# Through the species join and the tables, the empty segmentation keeps its identity and types.
species_spec <- list(source = "FM", instance = "PredInstance_FM", species = "species_id_FM",
                     species_prob = "species_prob_FM", non_tree_ids = 0, names_list = "detailview")
measured <- inventory_from_points(stem(3, 10, 10, "PredInstance_SAT"),
                                  list(source = "SAT", instance = "PredInstance_SAT", non_tree_ids = 0), config)
empty_fm <- inventory_table(list(), species_spec)
out_stage <- file.path(work, "empty-stage")
dir.create(out_stage)
exports <- write_outputs(list(SAT = measured, FM = empty_fm), list(area_m2 = 100, area_source = "point_cloud_convex_hull"),
                         out_stage, list(segmentation_specs = list(list(source = "SAT", instance = "PredInstance_SAT"), species_spec)),
                         sf::st_crs(32632))
written <- data.table::fread(file.path(out_stage, "stand_summary.csv"))
stopifnot(setequal(written$instance_dimension, c("PredInstance_SAT", "PredInstance_FM")),
          written[instance_dimension == "PredInstance_FM", tree_count] == 0L,
          is.integer(exports$tables$inventory$dbh_runs))

# 5. IDs up to 2^53 stay exact in the CSV.
big <- data.table::data.table(instance_id = c(9007199254740991, 9007199254740992), x = 1)
csv <- file.path(work, "big.csv")
write_csv_table(big, csv)
stopifnot(identical(readLines(csv)[-1L], c("9007199254740991,1", "9007199254740992,1")))

# 8. Heights need metres: declared foot units or different vertical datums are refused.
feet <- sf::st_crs("EPSG:6360")
metres <- sf::st_crs("EPSG:5703")
expect_error(validate_vertical_compatibility(sf::st_crs(32632), feet), "vertical units")
expect_error(validate_vertical_compatibility(sf::st_crs("EPSG:7837"), sf::st_crs("EPSG:5703")), "vertical datum")
stopifnot(isTRUE(validate_vertical_compatibility(sf::st_crs(32632), sf::st_crs(32632))))
expect_error(validate_vertical_compatibility(sf::st_crs(32632), sf::st_crs(32632), "ft"), "band declares")
stopifnot(isTRUE(validate_vertical_compatibility(sf::st_crs(32632), sf::st_crs(32632), "m ")))
# A 3D projected CRS whose up axis is in feet (no separate vertical CRS).
feet_3d <- sf::st_crs(sub('AXIS\\["\\(N\\)",north,ORDER\\[2\\],LENGTHUNIT\\["metre",1\\]\\]',
                          'AXIS["(N)",north,ORDER[2],LENGTHUNIT["metre",1]],AXIS["(H)",up,ORDER[3],LENGTHUNIT["foot",0.3048]]',
                          gsub("CS\\[Cartesian,2\\]", "CS[Cartesian,3]", gsub("\n\\s*", "", sf::st_crs(32632)$wkt))))
stopifnot(!is.na(feet_3d))
expect_error(validate_vertical_compatibility(feet_3d), "vertical units")

message("review fix tests passed")
