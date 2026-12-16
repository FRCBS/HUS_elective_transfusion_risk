# New in Review Round 1.
# Between-surgeon variation in a hierarchical (mixed) logistic model.
#
# Cross-fitted patient-level risk from CatBoost, random intercepts for procedure group and surgeon,
# surgeon estimates for Figure 4, and the sensitivity analyses of the Results and
# Supplementary Methods 10. Saves the risks, the main model and the surgeon estimates for ce_07.

library(data.table)
library(catboost)
library(parallel)
library(lme4)
library(ggplot2)

model_tag <- "final"
n_cores   <- detectCores()

MIN_N_SURGEON <- 15L   # surgeons shown in Figure 4 need at least this many procedures
MIN_EXPECTED  <- 10    # ... and at least this many expected transfusions without the surgeon term
SEED_SPLIT    <- 2061L # split of the training patients into four subsets

# Paths are relative to the project root
resultspath <- "results"
objpath     <- file.path(resultspath, "model_objects")
outdir      <- file.path(resultspath, "hierarchical")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# model_variants() and make_cb_pool(), shared with ce_02
source(file.path("src", "ele", "ce_00_shared.R"))

# Everything printed also goes to this log
log_file <- file.path(outdir, paste0("ce_06_output_", model_tag, ".txt"))
sink(log_file, split = TRUE)

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
# Section banner in the log
section <- function(title) {
    cat("\n\n", strrep("=", 78), "\n", title, "\n", strrep("=", 78), "\n", sep = "")
}

# Tables go to outdir as CSV and into the log
save_tab <- function(dt, name) {
    fwrite(dt, file.path(outdir, paste0(name, "_", model_tag, ".csv")))
    print(dt, nrows = 200L)
}

# Logit of a probability kept away from 0 and 1, so it stays finite
clip_logit <- function(p) {
    qlogis(pmin(pmax(p, 1e-8), 1 - 1e-8))
}

# Median odds ratio between two random surgeons, from the SD of their effects
mor <- function(sd) {
    exp(sqrt(2) * sd * qnorm(0.75))
}

# SD of one random intercept ("surg", "grp" or "grp:surg")
sd_of <- function(m, comp) {
    as.data.table(VarCorr(m))[grp == comp & is.na(var2), sdcor]
}

# Profile-likelihood CI of one random-intercept SD, from confint(signames = FALSE)
sd_ci <- function(ci, comp) {
    ci[grep(paste0("\\|", comp, "$"), rownames(ci)), ]
}

# Likelihood-ratio test for one variance; halved, because the null value lies on the boundary
lrt_p <- function(m0, m1) {
    anova(m0, m1)[["Pr(>Chisq)"]][2] / 2
}

# bobyqa with tight tolerances for the models with profile CIs (the default stops too early for profiling)
ctrl       <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
ctrl_tight <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6, rhoend = 1e-10),
                           tolPwrss = 1e-10)

# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
dtbin         <- readRDS(file.path(objpath, "dtbin.rds"))
fe_predictors <- readRDS(file.path(objpath, paste0("fe_predictors_", model_tag, ".rds")))
variants      <- model_variants(fe_predictors)

# ---------------------------------------------------------------------------
# Cross-fitted patient-level risk
# ---------------------------------------------------------------------------
section("1. CROSS-FITTED RISK (patient-only and patient + procedure models)")

# Every procedure gets a prediction from a model not trained on it:
# training rows by their tuning fold (1-5), the test set as a sixth fold
dtbin[, cf_fold := fifelse(set == "test", 6L, as.integer(cv_fold))]

# Same tuned settings as the final models (ce_02)
load_tuned_cb <- function(variant) {
    tuned <- readRDS(file.path(objpath, paste0("tuned_params_cb_", variant, "_", model_tag, ".rds")))
    params               <- tuned$params
    params$iterations    <- tuned$nrounds
    params$random_seed   <- 123
    params$thread_count  <- n_cores
    params$logging_level <- "Silent"
    params
}

cross_fit <- function(variant) {
    fc     <- variants[[variant]]$feature_cols
    cn     <- variants[[variant]]$cat_names
    params <- load_tuned_cb(variant)
    p      <- rep(NA_real_, nrow(dtbin))
    for (k in sort(unique(dtbin$cf_fold))) {
        held <- dtbin$cf_fold == k
        m <- catboost.train(make_cb_pool(dtbin[!held], fc, cn, as.numeric(dtbin$transfused[!held])), params = params)
        p[held] <- catboost.predict(m, make_cb_pool(dtbin[held], fc, cn, as.numeric(dtbin$transfused[held])),
                                    prediction_type = "Probability")
    }
    p
}

dtbin[, p_patient := cross_fit("patient")]
dtbin[, p_proc    := cross_fit("proc")]
cat(sprintf("Observed rate %.4f; mean cross-fitted risk: patient-only %.4f, patient + procedure %.4f\n",
            mean(dtbin$transfused), mean(dtbin$p_patient), mean(dtbin$p_proc)))

# Saved for ce_07
saveRDS(dtbin[, .(set, cf_fold, p_patient, p_proc)],
        file.path(objpath, paste0("cross_fitted_risk_", model_tag, ".rds")))

# Model columns: the risks enter as logit offsets
dt <- dtbin[, .(
    y          = as.integer(transfused),
    grp        = factor(procedure_group),
    surg       = factor(toimenpide_tekija_id),
    set, patient_idx,
    lp_patient = clip_logit(p_patient),
    lp_proc    = clip_logit(p_proc)
)]
rm(dtbin); gc()

# ---------------------------------------------------------------------------
# Main model and its sensitivity analyses
# ---------------------------------------------------------------------------
section("2. HIERARCHICAL MODEL (whole cohort, crossed random intercepts)")

# Main: patient-only offset; procedure group and surgeon as random intercepts
m_main   <- glmer(y ~ 1 + offset(lp_patient) + (1 | grp) + (1 | surg), data = dt, family = binomial, control = ctrl_tight)
m_nosurg <- glmer(y ~ 1 + offset(lp_patient) + (1 | grp),              data = dt, family = binomial, control = ctrl)

# Sensitivity: patient + procedure offset, as in Supplementary Table S7
m_proc    <- glmer(y ~ 1 + offset(lp_proc) + (1 | grp) + (1 | surg), data = dt, family = binomial, control = ctrl_tight)
m_proc_ns <- glmer(y ~ 1 + offset(lp_proc) + (1 | grp),              data = dt, family = binomial, control = ctrl)

# Do surgeon effects differ between procedure groups? Adds a surgeon x procedure group intercept
m_gs <- glmer(y ~ 1 + offset(lp_patient) + (1 | grp) + (1 | surg) + (1 | grp:surg),
              data = dt, family = binomial, control = ctrl)

# Profile-likelihood CIs of the SDs (slow)
ci_main <- confint(m_main, parm = "theta_", method = "profile", signames = FALSE)
ci_proc <- confint(m_proc, parm = "theta_", method = "profile", signames = FALSE)

variance <- rbindlist(lapply(list(
    list("main: patient-only offset",               m_main, ci_main, m_nosurg),
    list("sensitivity: patient + procedure offset", m_proc, ci_proc, m_proc_ns)
), function(a) {
    s <- sd_of(a[[2]], "surg"); ci <- sd_ci(a[[3]], "surg")
    data.table(model = a[[1]],
               surgeon_sd = s, sd_lo = ci[1], sd_hi = ci[2],
               mor = mor(s), mor_lo = mor(ci[1]), mor_hi = mor(ci[2]),
               lrt_p = lrt_p(a[[4]], a[[2]]),
               group_sd = sd_of(a[[2]], "grp"))
}))
save_tab(variance, "surgeon_variance")

gs <- data.table(model = "main + surgeon x procedure group",
                 surgeon_sd = sd_of(m_gs, "surg"), surgeon_x_group_sd = sd_of(m_gs, "grp:surg"))
gs[, surgeon_x_group_share := surgeon_x_group_sd^2 / (surgeon_sd^2 + surgeon_x_group_sd^2)]
save_tab(gs, "surgeon_x_group")

# Saved for ce_07 (Supplementary Table S6, main-model row)
saveRDS(list(model = m_main, ci = ci_main), file.path(objpath, paste0("hierarchical_main_", model_tag, ".rds")))

# ---------------------------------------------------------------------------
# Surgeon estimates and Figure 4
# ---------------------------------------------------------------------------
section("3. SURGEON ESTIMATES (Figure 4)")

# Conditional modes with 95% intervals, on the log-odds scale
r <- ranef(m_main, condVar = TRUE)$surg
surgeons <- data.table(surg = rownames(r), blup = r[, 1], cond_sd = sqrt(as.numeric(attr(r, "postVar"))))
surgeons[, `:=`(lo = blup - 1.96 * cond_sd, hi = blup + 1.96 * cond_sd)]
surgeons[, category := fifelse(lo > 0, "Above average", fifelse(hi < 0, "Below average", "Interval includes average"))]

# Expected transfusions without the surgeon term: how much information a surgeon's estimate rests on
dt[, p_nosurg := predict(m_main, re.form = ~ (1 | grp), type = "response")]
surgeons <- merge(surgeons, dt[, .(n_ops = .N, expected = sum(p_nosurg)), by = .(surg = as.character(surg))], by = "surg")

# Saved for ce_07 (Supplementary Figure S4)
saveRDS(surgeons, file.path(objpath, paste0("surgeon_estimates_", model_tag, ".rds")))

shown <- surgeons[n_ops >= MIN_N_SURGEON & expected >= MIN_EXPECTED]
save_tab(shown[, .N, by = category], "figure4_counts")

setorder(shown, blup)
shown[, rank := seq_len(.N)]
or_breaks <- c(0.25, 0.5, 1, 2, 4, 8)
or_breaks <- or_breaks[log(or_breaks) >= min(shown$lo) - 0.2 & log(or_breaks) <= max(shown$hi) + 0.2]
cols <- c("Above average" = "#C0392B", "Below average" = "#2E86C1", "Interval includes average" = "grey65")

g <- ggplot(shown, aes(x = rank, y = blup, colour = category)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.3, alpha = 0.7) +
    geom_point(size = 0.8) +
    scale_colour_manual(values = cols, name = NULL) +
    scale_y_continuous(breaks = log(or_breaks), labels = format(or_breaks, drop0trailing = TRUE)) +
    labs(x = "Surgeons, ranked by estimated effect",
         y = "Estimated surgeon effect\n(odds ratio vs average surgeon, log scale)") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
for (ext in c("png", "pdf"))
    ggsave(file.path(outdir, paste0("figure4_", model_tag, ".", ext)), g, width = 7, height = 4.5, dpi = 300)

# ---------------------------------------------------------------------------
# Surgeon SD by sample size (Supplementary Methods 10)
# ---------------------------------------------------------------------------
section("4. SURGEON SD BY SAMPLE SIZE (patient + procedure offset, as Table S7)")

# Share of surgeons with no transfusion in the test set
cat(sprintf("Test set: share of surgeons with no transfusion %.2f\n",
            dt[set == "test", .(ev = sum(y)), by = surg][, mean(ev == 0)]))

# Four disjoint subsets of the training patients, each about the size of the test set
set.seed(SEED_SPLIT)
tr_pat     <- unique(dt[set == "train", patient_idx])
quarter_of <- setNames(rep_len(1:4, length(tr_pat))[sample.int(length(tr_pat))], tr_pat)
dt[set == "train", quarter := quarter_of[as.character(patient_idx)]]

subsets <- list(
    "training subset 1" = dt$set == "train" & dt$quarter == 1,
    "training subset 2" = dt$set == "train" & dt$quarter == 2,
    "training subset 3" = dt$set == "train" & dt$quarter == 3,
    "training subset 4" = dt$set == "train" & dt$quarter == 4,
    "all training rows" = dt$set == "train",
    "whole cohort"      = rep(TRUE, nrow(dt))
)
by_size <- rbindlist(lapply(names(subsets), function(nm) {
    d <- dt[subsets[[nm]]]
    d[, `:=`(grp = droplevels(grp), surg = droplevels(surg))]
    m1 <- glmer(y ~ 1 + offset(lp_proc) + (1 | grp) + (1 | surg), data = d, family = binomial, control = ctrl)
    m2 <- glmer(y ~ 1 + offset(lp_proc) + (1 | grp) + (1 | surg) + (1 | grp:surg), data = d, family = binomial, control = ctrl)
    data.table(subset = nm, n_procedures = nrow(d), n_transfused = sum(d$y),
               surgeon_sd = sd_of(m1, "surg"),
               surgeon_sd_with_interaction = sd_of(m2, "surg"), surgeon_x_group_sd = sd_of(m2, "grp:surg"))
}))
save_tab(by_size, "surgeon_sd_by_sample_size")

# ---------------------------------------------------------------------------
# Session
# ---------------------------------------------------------------------------
section("SESSION")
cat(R.version.string, "\n")
cat("lme4", as.character(packageVersion("lme4")), "\n")
cat("Outputs in:", outdir, "\n")
sink()
