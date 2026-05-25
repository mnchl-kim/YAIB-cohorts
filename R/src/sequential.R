


map_to_grid <- function(x) {
  grid <- ricu::expand(patients)
  merge(grid, x, all.x = TRUE)
}


# Sparse counterpart of map_to_grid: keeps only rows where >=1 variable was
# measured, but still restricts to included patients and their (possibly
# truncated) stay window. Avoids materializing the dense (patient x all-timesteps)
# grid, which is required for fine-grained intervals (e.g. 1-minute).
#
# Returns a plain data.table (ts_tbl / id_tbl classes are stripped). The result
# carries the same column names as the input but no longer responds to ricu's
# meta-aware S3 methods. Downstream callers in YAIB-cohorts only need column
# access, so this is fine.
map_to_grid_sparse <- function(x) {
  ids <- id_vars(x)
  idx <- index_var(x)
  itv <- ricu::interval(x)
  win <- as.data.table(patients)[, c(ids, "start", "end"), with = FALSE]
  res <- merge(as.data.table(x), win, by = ids)
  res <- res[get(idx) >= start & get(idx) <= end]
  res[, c("start", "end") := NULL]
  # Re-cast to ts_tbl so meta_vars / id_vars / index_var keep working downstream
  ricu::as_ts_tbl(res, id_vars = ids, index_var = idx,
                  interval = itv, by_ref = TRUE)
}


# Restrict outc to the timestamps present in dyn_fmt (Option B: fully sparse).
# Negative labels (no event observed) become 0 / FALSE.
# Used by dynamic-outcome tasks (AKI, sepsis, LoS) so outc.parquet has the same
# (stay_id, time) keys as dyn.parquet.
restrict_to_dyn <- function(outc, dyn, label_col = "label", fill_value = 0L) {
  ids <- intersect(id_vars(outc), id_vars(dyn))
  idx <- intersect(index_var(outc), index_var(dyn))
  keys <- dyn[, .SD, .SDcols = c(ids, idx)]
  res <- merge(keys, outc, by = c(ids, idx), all.x = TRUE, all.y = FALSE)
  res[is.na(get(label_col)), c(label_col) := fill_value]
  res
}


pad_rollind <- function(x, n, ...) {
  assert_that(all(is.na(x)) || !any(x < 0, na.rm = TRUE))
  pad_rollsum(x, n, ...) > 0
}

pad_rollsum <- function(x, n, ...) {
  dots <- rlang::dots_list(...)
  if (dots$align == "left") {
    xpad <- c(x, rep(NA, n))
    idx <- 1:length(x)
  } else if (dots$align == "right") {
    xpad <- c(rep(NA, n), x)
    idx <- (n+1):length(xpad)
  } else if (dots$align == "center") {
    xpad <- c(rep(NA, floor(n / 2)), x, rep(NA, ceiling(n / 2)))
    idx <- (floor(n / 2)+1):(length(xpad)-ceiling(n / 2))
  }
  
  res <- frollsum(xpad, n, ...)
  res[idx]
}


outcome_window <- function(x, window = 0L) {
  assert_that(all(window >= 0), length(window) <= 2, !has_gaps(x))
  
  if (length(window) == 1)
    window <- rep(window, 2L)
  
  id <- id_vars(x)
  val <- data_var(x)
  
  if (sum(window) > 0){
    # TODO: think about moving this into a separate function
    x[, c(val) := pad_rollind(.SD[[val]], window[1] + 1L, align = "left", na.rm = TRUE), by = c(id)]
    x[, c(val) := pad_rollind(.SD[[val]], window[2] + 1L, align = "right", na.rm = TRUE), by = c(id)]
  }
}


set_window <- function(x, value = NA, window = 0L) {
  assert_that(all(window >= 0), length(window) <= 2, !has_gaps(x))
  
  if (length(window) == 1)
    window <- rep(window, 2L)
  
  id <- id_vars(x)
  ind <- index_var(x)
  val <- data_var(x)
  
  if (sum(window) > 0){
    # TODO: think about moving this into a separate function
    x[window[1] <= get(ind) & get(ind) < window[2], c(val) := value]
  }
}


