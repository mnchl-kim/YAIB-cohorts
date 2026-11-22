library(argparser)
library(assertthat)
library(rlang)
library(data.table)
library(vctrs)
library(yaml)

source(".load_ricu.R")
source("src/misc.R")
source("src/steps.R")
source("src/sequential.R")
source("src/obs_time.R")


# Create a parser
p <- arg_parser("Extract and preprocess ICU mortality data")
p <- add_argument(p, "--src", help="source database", default="mimic_demo")
p <- add_argument(p, "--n_chunks", help="number of patient chunks used to build dyn", default=20L)
argv <- parse_args(p)

src <- argv$src 
n_chunks <- as.integer(argv$n_chunks)
conf <- yaml.load_file("../config.yaml")
path <- file.path(conf$out_dir, "base")
out_path <- paste0(path, "/", src)
tmp_dir <- file.path(out_path, "tmp_dyn")


cncpt_env <- new.env()

# Task description
time_flow <- "sequential" # sequential / continuous
time_unit <- mins
freq <- 1L
max_len <- 7 * 24  # = 7 days (expressed in hours; wrapped in `hours(...)` below)

static_vars <- c("age", "sex", "ethnic", "adm", "los_icu", "los_hosp")

dynamic_vars <- c("alb", "alp", "alt", "ast", "be", "bicar", "bili", "bili_dir",
                  "bnd", "bun", "ca", "cai", "ck", "ckmb", "cl", "crea", "crp", 
                  "dbp", "fgn", "fio2", "glu", "hgb", "hr", "inr_pt", "k", "lact",
                  "lymph", "map", "mch", "mchc", "mcv", "methb", "mg", "na", "neut", 
                  "o2sat", "pco2", "ph", "phos", "plt", "po2", "ptt", "resp", "sbp", 
                  "temp", "tnt", "urine", "wbc")

# cross-sectional vs longitudinal
predictor_type <- "dynamic" # static / dynamic
outcome_type <- NULL



patients <- stay_windows(src, interval = time_unit(freq))
patients <- as_win_tbl(patients, index_var = "start", dur_var = "end", interval = time_unit(freq))


# Define outcome ----------------------------------------------------------

# No outcome for the base cohort, which is meant to describe differences between 
# databases. 



# Define observation times ------------------------------------------------

stop_obs_at(patients, offset = ricu:::re_time(hours(max_len), time_unit(freq)), by_ref = TRUE)




# Load dynamic concepts one at a time ------------------------------------

# Loading all dynamic concepts at once and merging them into a wide table does
# not fit in memory at 1-min resolution (OOM on eICU). Instead, each concept is
# loaded separately: its (id, time) keys are kept for exclusion criteria 3/4 and
# its in-window rows are spilled to disk per patient chunk. The wide table is
# assembled chunk by chunk when writing dyn.parquet.
pat_id <- id_var(patients)
win <- as.data.table(patients)[, c(pat_id, "start", "end"), with = FALSE]

chunk_of <- data.table(id = sort(unique(win[[pat_id]])))
chunk_of[, chunk := cut(seq_len(.N), min(n_chunks, .N), labels = FALSE)]
setnames(chunk_of, "id", pat_id)
n_chunks <- max(chunk_of$chunk)

unlink(tmp_dir, recursive = TRUE)
dir.create(tmp_dir, recursive = TRUE)
chunk_file <- function(v, k) file.path(tmp_dir, sprintf("%s_%03d.rds", v, k))

keys <- list()
for (v in dynamic_vars) {
  x <- load_step(dict[[v]], interval = time_unit(freq))
  assert_that(identical(id_var(x), pat_id))
  idx <- index_var(x)
  x <- as.data.table(x)
  setnames(x, idx, "time")

  # All timestamps (unrestricted) where this concept was measured
  keys[[v]] <- unique(x[, c(pat_id, "time"), with = FALSE])

  # Restrict to the (possibly truncated) stay window, as map_to_grid_sparse did
  x <- merge(x, win, by = pat_id)
  x <- x[time >= start & time <= end]
  x[, c("start", "end") := NULL]
  x <- merge(x, chunk_of, by = pat_id)

  # Always write one file per chunk (possibly 0 rows) so column types are kept.
  # Loop var must not be `k`: it would be masked by the potassium column `k`
  # inside data.table's i-expression.
  for (chunk_i in seq_len(n_chunks)) {
    saveRDS(x[chunk == chunk_i, !"chunk"], chunk_file(v, chunk_i),
            compress = FALSE)
  }

  rm(x)
  gc()
}

# One row per (id, time) where >=1 dynamic var was measured. This equals the
# rows of the former wide merge of all dynamic concepts.
keys <- unique(rbindlist(keys, use.names = TRUE))
gc()


# Apply exclusion criteria ------------------------------------------------

# 1. Invalid LoS
excl1 <- patients[end < 0, id_vars(patients), with = FALSE]

# 2. Stay <6h
x <- load_step("los_icu")
x <- filter_step(x, ~ . < 6 / 24)

excl2 <- unique(x[, id_vars(x), with = FALSE])


# 3. Less than 4 measurements
n_obs_per_row <- function(x, ...) {
  # TODO: make sure this does not change by reference if a single concept is provided
  obs <- data_vars(x)
  x[, n := as.vector(rowSums(!is.na(.SD))), .SDcols = obs]
  x[, .SD, .SDcols = !c(obs)]
}

# Counts timestamps with >=1 measurement, same as summary_step(x, "count") on
# the wide table, but computed from the per-concept keys.
excl3 <- keys[, .(n = .N), by = c(pat_id)][n < 4, pat_id, with = FALSE]


# 4. More than 12 hour gaps between measurements
# Sparse rewrite: instead of expanding to a dense (patient x timestep) grid
# and finding the longest run of empty bins, we look at the time difference
# between consecutive non-empty measurement timestamps (with stay start/end
# added as virtual entries). This is mathematically equivalent up to a single
# timestep at grid boundaries and avoids materializing the dense grid, which
# is infeasible at minute-level intervals.
gap_ids <- pat_id
gap_idx <- "time"

# Strip ts_tbl / win_tbl classes before column-renaming gymnastics: the
# subclasses cache the index-var name in their attributes and will fail
# validation after `setnames`. Plain data.table is sufficient here.

# All timestamps where >=1 dynamic var was measured (one row per (id, time)).
# Restrict to the patient's stay window: ricu returns measurements that may
# pre-date ICU admission (negative offsets) or extend past stop_obs_at end;
# the original `map_to_grid`-based logic implicitly dropped these by densifying
# only [start, end], so we must do the same here.
gap_bounds <- as.data.table(patients)[, c(gap_ids, "start", "end"), with = FALSE]
gap_times <- merge(keys, gap_bounds, by = gap_ids)
gap_times <- gap_times[get(gap_idx) >= start & get(gap_idx) <= end]
gap_times[, c("start", "end") := NULL]

# Augment with stay boundaries so leading/trailing gaps are detected too
gap_start <- gap_bounds[, c(gap_ids, "start"), with = FALSE]
setnames(gap_start, "start", gap_idx)
gap_end <- gap_bounds[, c(gap_ids, "end"), with = FALSE]
setnames(gap_end, "end", gap_idx)

gap_all <- rbindlist(list(gap_times, gap_start, gap_end), use.names = TRUE)
setorderv(gap_all, c(gap_ids, gap_idx))

gap_all[, gap := c(NA, diff(as.numeric(get(gap_idx)))), by = c(gap_ids)]
gap_max <- gap_all[, .(max_gap = max(gap, na.rm = TRUE)), by = c(gap_ids)]

# Threshold = 12 hours expressed in the current grid's units
gap_threshold <- as.numeric(ricu:::re_time(hours(12), time_unit(freq)))

excl4 <- gap_max[max_gap > gap_threshold, .SD, .SDcols = gap_ids]

rm(keys, gap_times, gap_all, gap_max, gap_bounds, gap_start, gap_end)
gc()


# 5. Age < 18
x <- load_step("age")
x <- filter_step(x, ~ . < 18)

excl5 <- unique(x[, id_vars(x), with = FALSE])



# Apply exclusions
patients <- exclude(patients, mget(paste0("excl", 1:5)))
attrition <- as.data.table(patients[c("incl_n", "excl_n_total", "excl_n")])
patients <- patients[['incl']]
patient_ids <- patients[, .SD, .SDcols = id_var(patients)]


# Prepare data ------------------------------------------------------------

sta <- load_step(dict[static_vars], cache = TRUE)

sta_fmt <- sta[patient_ids]  # TODO: make into step
rename_cols(sta_fmt, c("stay_id"), id_vars(sta), by_ref = TRUE)


# Write to disk -----------------------------------------------------------

if (!dir.exists(out_path)) {
  dir.create(out_path, recursive = TRUE)
}

# Assemble the wide dynamic table per patient chunk and append each chunk to a
# single dyn.parquet. Chunks are contiguous, sorted id ranges and merge() sorts
# by (id, time), so the file is globally sorted like before.
incl_ids <- patient_ids[[pat_id]]
sink <- arrow::FileOutputStream$create(paste0(out_path, "/dyn.parquet"))
writer <- NULL

for (chunk_i in seq_len(n_chunks)) {
  parts <- lapply(dynamic_vars, function(v) readRDS(chunk_file(v, chunk_i)))
  dyn_k <- Reduce(function(a, b) merge(a, b, by = c(pat_id, "time"), all = TRUE),
                  parts)
  dyn_k <- dyn_k[get(pat_id) %in% incl_ids]
  setnames(dyn_k, pat_id, "stay_id")

  tbl <- arrow::arrow_table(dyn_k)
  if (is.null(writer)) {
    writer <- arrow::ParquetFileWriter$create(
      tbl$schema, sink,
      properties = arrow::ParquetWriterProperties$create(names(tbl))
    )
  }
  writer$WriteTable(tbl, chunk_size = 1e6)

  rm(parts, dyn_k, tbl)
  gc()
}

writer$Close()
sink$close()
unlink(tmp_dir, recursive = TRUE)

arrow::write_parquet(sta_fmt, paste0(out_path, "/sta.parquet"))
fwrite(attrition, paste0(out_path, "/attrition.csv"))
