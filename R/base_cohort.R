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
argv <- parse_args(p)

src <- argv$src 
conf <- yaml.load_file("../config.yaml")
path <- file.path(conf$out_dir, "base")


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

x <- load_step(dict[dynamic_vars], interval=time_unit(freq), cache = TRUE)
x <- summary_step(x, "count", drop_index = TRUE)
x <- filter_step(x, ~ . < 4)

excl3 <- unique(x[, id_vars(x), with = FALSE])


# 4. More than 12 hour gaps between measurements
# Sparse rewrite: instead of expanding to a dense (patient x timestep) grid
# and finding the longest run of empty bins, we look at the time difference
# between consecutive non-empty measurement timestamps (with stay start/end
# added as virtual entries). This is mathematically equivalent up to a single
# timestep at grid boundaries and avoids materializing the dense grid, which
# is infeasible at minute-level intervals.
x <- load_step(dict[dynamic_vars], interval=time_unit(freq), cache = TRUE)

gap_ids <- id_vars(x)
gap_idx <- index_var(x)

# Strip ts_tbl / win_tbl classes before column-renaming gymnastics: the
# subclasses cache the index-var name in their attributes and will fail
# validation after `setnames`. Plain data.table is sufficient here.

# All timestamps where >=1 dynamic var was measured (one row per (id, time)).
# Restrict to the patient's stay window: ricu returns measurements that may
# pre-date ICU admission (negative offsets) or extend past stop_obs_at end;
# the original `map_to_grid`-based logic implicitly dropped these by densifying
# only [start, end], so we must do the same here.
gap_bounds <- as.data.table(patients)[, c(gap_ids, "start", "end"), with = FALSE]
gap_times <- unique(as.data.table(x)[, c(gap_ids, gap_idx), with = FALSE])
gap_times <- merge(gap_times, gap_bounds, by = gap_ids)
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

# Get predictors
dyn <- load_step(dict[dynamic_vars], interval=time_unit(freq), cache = TRUE)
sta <- load_step(dict[static_vars], cache = TRUE)

# Transform all variables into the target format
# Use sparse mapper: keeps only rows where >=1 dynamic var was measured.
dyn_fmt <- function_step(dyn, map_to_grid_sparse)
rename_cols(dyn_fmt, c("stay_id", "time"), meta_vars(dyn_fmt), by_ref = TRUE)

sta_fmt <- sta[patient_ids]  # TODO: make into step
rename_cols(sta_fmt, c("stay_id"), id_vars(sta), by_ref = TRUE)


# Write to disk -----------------------------------------------------------

out_path <- paste0(path, "/", src)

if (!dir.exists(out_path)) {
  dir.create(out_path, recursive = TRUE)
}

arrow::write_parquet(dyn_fmt, paste0(out_path, "/dyn.parquet"))
arrow::write_parquet(sta_fmt, paste0(out_path, "/sta.parquet"))
fwrite(attrition, paste0(out_path, "/attrition.csv"))


