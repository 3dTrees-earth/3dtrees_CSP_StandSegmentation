# Stand outline, area and the per-segmentation stand summary.

# Convex hull vertices of everything seen so far; readers build the stand
# outline batch by batch from it.
update_streaming_hull <- function(hull, x, y) {
  candidate <- data.table::data.table(x = x, y = y)
  if (nrow(candidate) > 3L) candidate <- candidate[chull(x, y)]
  if (!is.null(hull)) candidate <- data.table::rbindlist(list(hull, candidate))
  if (nrow(candidate) > 3L) candidate <- candidate[chull(x, y)]
  candidate
}

polygon_area <- function(x, y) {
  if (length(x) < 3L) return(NA_real_)
  indices <- chull(x, y)
  # Shifted to the first vertex: projected coordinates cancel in the shoelace sum.
  xx <- x[indices] - x[indices[1L]]
  yy <- y[indices] - y[indices[1L]]
  0.5 * abs(sum(xx * c(yy[-1L], yy[1L]) - yy * c(xx[-1L], xx[1L])))
}

determine_area <- function(las) {
  list(
    area_m2 = polygon_area(las@data$X, las@data$Y),
    area_source = "point_cloud_convex_hull"
  )
}

safe_stat <- function(values, function_) {
  values <- values[is.finite(values)]
  if (length(values)) function_(values) else NA_real_
}

safe_quantile <- function(values, probability) {
  safe_stat(values, function(x) as.numeric(stats::quantile(x, probability, names = FALSE)))
}

stand_summary_for_inventory <- function(inventory, area) {
  area_ha <- area$area_m2 / 10000
  measured_dbh <- is.finite(inventory$dbh_m)
  source <- if (nrow(inventory)) unique(inventory$segmentation_source) else attr(inventory, "segmentation_source")
  dimension <- if (nrow(inventory)) unique(inventory$instance_dimension) else attr(inventory, "instance_dimension")
  data.table::data.table(
    segmentation_source = source,
    instance_dimension = dimension,
    area_source = area$area_source,
    area_m2 = area$area_m2,
    tree_count = nrow(inventory),
    dbh_measured_tree_count = sum(measured_dbh),
    dbh_coverage_fraction = if (nrow(inventory)) mean(measured_dbh) else NA_real_,
    trees_per_ha = if (is.finite(area_ha) && area_ha > 0) nrow(inventory) / area_ha else NA_real_,
    basal_area_m2_per_ha = if (is.finite(area_ha) && area_ha > 0 &&
                               nrow(inventory) > 0L && all(measured_dbh)) {
      sum(pi * (inventory$dbh_m / 2)^2) / area_ha
    } else NA_real_,
    mean_dbh_m = safe_stat(inventory$dbh_m, mean),
    median_dbh_m = safe_stat(inventory$dbh_m, stats::median),
    dbh_p05_m = safe_quantile(inventory$dbh_m, 0.05),
    dbh_p25_m = safe_quantile(inventory$dbh_m, 0.25),
    dbh_p75_m = safe_quantile(inventory$dbh_m, 0.75),
    dbh_p95_m = safe_quantile(inventory$dbh_m, 0.95),
    mean_height_m = safe_stat(inventory$height_m, mean),
    median_height_m = safe_stat(inventory$height_m, stats::median),
    height_p05_m = safe_quantile(inventory$height_m, 0.05),
    height_p25_m = safe_quantile(inventory$height_m, 0.25),
    height_p75_m = safe_quantile(inventory$height_m, 0.75),
    height_p95_m = safe_quantile(inventory$height_m, 0.95)
  )
}
