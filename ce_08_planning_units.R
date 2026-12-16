# New in Review Round 1.
# The surgeon effect in planning terms: expected transfusions and RBC units that move between
# surgeons' lists when surgeon identity is added to the patient + procedure model (Results).
#
# Test set only. Scaled to a hospital with 10,000 surgical transfusions a year.

library(data.table)
library(catboost)

model_tag <- "final"

MIN_TRANSFUSED_GRP <- 10L  # groups with fewer transfused training procedures use the overall mean units

# Paths are relative to the project root
resultspath <- "results"
objpath     <- file.path(resultspath, "model_objects")
outdir      <- file.path(resultspath, "hierarchical")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Everything printed also goes to this log
log_file <- file.path(outdir, paste0("ce_08_output_", model_tag, ".txt"))
sink(log_file, split = TRUE)

# Tables go to outdir as CSV and into the log
save_tab <- function(dt, name) {
    fwrite(dt, file.path(outdir, paste0(name, "_", model_tag, ".csv")))
    print(dt, nrows = 200L)
}

# Probabilities of one model for any rows (pool built as in ce_03)
predict_bundle <- function(bundle, dt) {
    cols     <- bundle$feature_names
    cat_cols <- bundle$cat_feature_names
    x <- copy(dt[, ..cols])
    x[, (cat_cols) := lapply(.SD, as.factor), .SDcols = cat_cols]
    pool <- catboost.load_pool(data = as.data.frame(x))
    catboost.predict(bundle$model, pool, prediction_type = "Probability")
}

# ---------------------------------------------------------------------------
# Data and predictions
# ---------------------------------------------------------------------------
dtbin    <- readRDS(file.path(objpath, "dtbin.rds"))
train_dt <- dtbin[set == "train"]
test_dt  <- dtbin[set == "test"]
rm(dtbin); gc()

# E0 without surgeon identity (patient + procedure model), E1 with it (full model)
b_proc <- readRDS(file.path(objpath, paste0("model_cb_proc_", model_tag, ".rds")))
b_full <- readRDS(file.path(objpath, paste0("model_cb_both_", model_tag, ".rds")))
test_dt[, `:=`(E0 = predict_bundle(b_proc, test_dt), E1 = predict_bundle(b_full, test_dt))]
rm(b_proc, b_full); gc()

# Mean units per transfused procedure, by procedure group (training set)
u_grp <- train_dt[transfused == TRUE, .(n_tr = .N, u_mean = mean(rbc_units)), by = procedure_group]
u_all <- train_dt[transfused == TRUE, mean(rbc_units)]
test_dt <- merge(test_dt, u_grp[n_tr >= MIN_TRANSFUSED_GRP, .(procedure_group, u_mean)],
                 by = "procedure_group", all.x = TRUE, sort = FALSE)
test_dt[is.na(u_mean), u_mean := u_all]

# ---------------------------------------------------------------------------
# Expected transfusions and units moved between surgeons
# ---------------------------------------------------------------------------
# Each surgeon's expected count without and with surgeon identity
s <- test_dt[, .(E0 = sum(E0), E1 = sum(E1), E0_u = sum(E0 * u_mean), E1_u = sum(E1 * u_mean)),
             by = toimenpide_tekija_id]

# A transfusion that leaves one list lands on another, so half of the summed change counts each once
observed    <- sum(test_dt$transfused)
moved       <- sum(abs(s$E1 - s$E0)) / 2
moved_units <- sum(abs(s$E1_u - s$E0_u)) / 2

save_tab(data.table(
    observed                         = observed,
    expected_without_surgeon         = sum(s$E0),
    expected_with_surgeon            = sum(s$E1),
    moved                            = moved,
    moved_share                      = moved / observed,
    moved_per_10000_transfused       = 1e4 * moved / observed,
    moved_units_per_10000_transfused = 1e4 * moved_units / observed
), "planning_moved")

sink()
