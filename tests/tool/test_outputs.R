#!/usr/bin/env Rscript

arguments <- commandArgs(trailingOnly = FALSE)
test_file <- sub("^--file=", "", grep("^--file=", arguments, value = TRUE)[[1L]])
root <- normalizePath(file.path(dirname(test_file), "..", ".."), mustWork = TRUE)
source(file.path(root, "workflow", "cli.R"))
source(file.path(root, "workflow", "tool.R"))
source(file.path(root, "workflow", "outputs.R"))

expect_error <- function(expression, pattern) {
  message <- tryCatch({ force(expression); NULL }, error = conditionMessage)
  stopifnot(!is.null(message), grepl(pattern, message))
}

work <- tempfile("csp-outputs-")
dir.create(work)
crs <- sf::st_crs(32632)
bounds <- list(xmin = 500000, xmax = 500100, ymin = 5300000, ymax = 5300100)
compound <- sf::st_crs("EPSG:32632+5773")
stopifnot(same_horizontal_crs(compound, crs, bounds),
          !same_horizontal_crs(compound, sf::st_crs(32633), bounds))
provided <- file.path(work, "provided.tif")
raster <- terra::rast(xmin = 499900, xmax = 500200, ymin = 5299900, ymax = 5300200,
                      resolution = 10, crs = crs$wkt)
terra::values(raster) <- 100
terra::writeRaster(raster, provided)
stage <- file.path(work, "stage")
dir.create(stage)
dtm <- load_supplied_dtm(provided, crs,
                         bounds, stage)
stopifnot(identical(dtm$method, "supplied"), file.exists(file.path(stage, "dtm_full.tif")))
expect_error(load_supplied_dtm(provided, sf::st_crs(4326),
                               list(xmin = 500000, xmax = 500100, ymin = 5300000, ymax = 5300100),
                               stage), "same valid CRS")
expect_error(load_supplied_dtm(provided, crs,
                               list(xmin = 500000, xmax = 500300, ymin = 5300000, ymax = 5300100),
                               stage), "cover the full")

lookup_path <- file.path(work, "species.tsv")
data.table::fwrite(data.table::data.table(
  segmentation_source = "SAT", species_id = 10,
  scientific_name = "Fagus sylvatica", common_name = "European beech",
  taxonomy_version = "taxonomy-v1", model_version = "model-v1"
), lookup_path, sep = "\t")
inventory <- data.table::data.table(
  segmentation_source = "SAT", instance_dimension = "PredInstance_SAT",
  instance_id = c(1, 2), x = c(500000, 500010), y = c(5300000, 5300010),
  z = c(100, 101), dbh_m = c(0.3, NA_real_), height_m = c(20, 18),
  convex_hull_area_m2 = c(4, 5), point_count = c(20L, 30L),
  species_id = c(10, 10), species_prob = c(0.8, 0.9),
  dbh_quality_code = c(4L, 9L), dbh_quality_label = c("spline_fit", "dbh_unavailable")
)
summary <- stand_summary_for_inventory(inventory,
                                       list(area_m2 = 10000, area_source = "point_cloud_convex_hull"))
stopifnot(summary$dbh_measured_tree_count == 1L,
          summary$dbh_coverage_fraction == 0.5,
          is.na(summary$basal_area_m2_per_ha))
config <- list(
  dtm_lookup = "nearest", dtm_fill_radius = 0L,
  segmentation_specs = list(list(instance = "PredInstance_SAT", source = "SAT",
                                 species = "species_id_SAT", species_prob = "species_prob_SAT",
                                 names_list = lookup_path))
)
exports <- write_outputs(list(SAT = inventory), list(area_m2 = 10000, area_source = "point_cloud_convex_hull"),
                         stage, config, crs)
csv <- utils::read.csv(file.path(stage, "inventory.csv"))
stopifnot(
  all(file.exists(file.path(stage, c("inventory.csv", "inventory.parquet", "stand_summary.csv")))),
  identical(exports$inventories$SAT$scientific_name, rep("Fagus sylvatica", 2L)),
  all(is.finite(exports$inventories$SAT$longitude)),
  all(is.finite(exports$inventories$SAT$latitude)),
  nrow(csv) == 2L, all(c("x", "y", "z", "longitude", "latitude", "dbh_quality_code",
                         "dbh_quality_label", "scientific_name", "dbh_fits",
                         "dbh_slices") %in% names(csv))
)
writeLines("{}", file.path(stage, "run_metadata.json"))
writeLines("{}", file.path(stage, "resource_summary.json"))
written <- write_inventory_manifest(exports, modifyList(config, list(debug_outputs = TRUE)), crs, dtm, stage)
manifest <- jsonlite::fromJSON(file.path(stage, "manifest.json"), simplifyVector = FALSE)
stopifnot(identical(manifest$schema_version, "1.0.0"),
          identical(manifest$dtm$source, "supplied"),
          identical(manifest$dtm$terrain_lookup, "nearest"),
          identical(manifest$dtm$fill_radius_cells, 0L),
          identical(manifest$dtm$fill_cap_m, 0L),
          identical(manifest$dtm$filled_cells, 0L),
          identical(manifest$dtm$max_fill_distance_m, 0L),
          identical(manifest$segmentations[[1L]]$potree_instance_dimension, "PredInstance_SAT"))
invalid <- written
invalid$schema_version <- "0.0.0"
expect_error(validate_inventory_manifest(invalid, stage), "schema version")
invalid <- written
invalid$segmentations[[1L]]$potree_instance_dimension <- "missing_dimension"
expect_error(validate_inventory_manifest(invalid, stage), "incomplete segmentation")
invalid <- written
invalid$segmentations[[1L]]$technical_name <- "missing_dimension"
invalid$segmentations[[1L]]$potree_instance_dimension <- "missing_dimension"
expect_error(validate_inventory_manifest(invalid, stage, "PredInstance_SAT"), "do not match")
invalid <- written
invalid$coordinate_reference$wgs84_epsg <- 3857L
expect_error(validate_inventory_manifest(invalid, stage), "unsafe coordinate metadata")
invalid <- written
invalid$coordinate_reference$source_epsg <- 32633L
expect_error(validate_inventory_manifest(invalid, stage), "source EPSG")
invalid <- written
invalid$artifacts <- invalid$artifacts[-1L]
expect_error(validate_inventory_manifest(invalid, stage), "artifact keys")
unlink(file.path(stage, "stand_summary.csv"))
invalid <- written
invalid$artifacts <- Filter(function(artifact) !identical(artifact$key, "stand_summary.csv"), invalid$artifacts)
expect_error(validate_inventory_manifest(invalid, stage), "missing an inventory or stand summary")

unlink(work, recursive = TRUE, force = TRUE)
cat("output contract tests passed\n")

# Species lists per segmentation: SAT from DetailView (default), FM from its own
# file with DetailView's column layout, ULS without names.
default_stage <- tempfile("csp-species-lists-")
dir.create(default_stage)
fm_names <- tempfile(fileext = ".csv")
writeLines(c("species,species_id", "Pinus_sylvestris,0", "Larix_decidua,7"), fm_names)
per_source <- function(source, ids) {
  data.table::copy(inventory)[, `:=`(segmentation_source = source, instance_dimension = paste0("PredInstance_", source),
                                     species_id = ids)]
}
lists_config <- config
lists_config$segmentation_specs <- (list(
  list(instance = "PredInstance_SAT", source = "SAT", species = "species_id_SAT", names_list = "detailview"),
  list(instance = "PredInstance_FM", source = "FM", species = "species_id_FM", names_list = fm_names),
  list(instance = "PredInstance_ULS", source = "ULS", species = "species_id_ULS", names_list = "none")))
lists <- write_outputs(list(SAT = per_source("SAT", c(0, 255)), FM = per_source("FM", c(0, 7)),
                            ULS = per_source("ULS", c(0, 7))),
                       list(area_m2 = 10000, area_source = "point_cloud_convex_hull"), default_stage, lists_config, crs)
named <- data.table::rbindlist(lists$inventories, use.names = TRUE, fill = TRUE)[order(segmentation_source, species_id)]
stopifnot(
  identical(named[segmentation_source == "SAT", scientific_name], c("Abies alba", NA)),
  identical(named[segmentation_source == "SAT", taxonomy_version], c("DetailView lookup.csv (33 classes)", NA)),
  identical(named[segmentation_source == "FM", scientific_name], c("Pinus sylvestris", "Larix decidua")),
  identical(named[segmentation_source == "FM", taxonomy_version], rep(basename(fm_names), 2L)),
  all(is.na(named[segmentation_source == "ULS", scientific_name])),
  nrow(data.table::fread(detailview_species_lookup_path)) == 33L
)
