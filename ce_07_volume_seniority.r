# New in Review Round 1.
# Surgeon volume and seniority in the hierarchical model of ce_06.
#
# Both enter as surgeon-level fixed effects, alone and together (Supplementary Table S6), and the
# surgeon estimates are plotted against volume (Supplementary Figure S4).

library(data.table)
library(lme4)
library(ggplot2)

model_tag <- "final"

MIN_N_SURGEON <- 15L   # surgeons shown in Figure S4 need at least this many procedures
MIN_EXPECTED  <- 10    # surgeons with fewer expected transfusions are shown without intervals

# Paths are relative to the project root
resultspath <- "results"
objpath     <- file.path(resultspath, "model_objects")
outdir      <- file.path(resultspath, "hierarchical")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Everything printed also goes to this log
log_file <- file.path(outdir, paste0("ce_07_output_", model_tag, ".txt"))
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

# SD of one random intercept, and its profile CI from confint(signames = FALSE)
sd_of <- function(m, comp) {
    as.data.table(VarCorr(m))[grp == comp & is.na(var2), sdcor]
}
sd_ci <- function(ci, comp) {
    ci[grep(paste0("\\|", comp, "$"), rownames(ci)), ]
}

# Same tight bobyqa settings as the main model in ce_06
ctrl_tight <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6, rhoend = 1e-10),
                           tolPwrss = 1e-10)

# Surgeon title -> seniority (as in ce_03); titles not listed are Unknown
title_map <- c(
    "ylilääkäri" = "Senior", "osastonylilääkäri" = "Senior", "apulaisylilääkäri" = "Senior",
    "apulaisylihammaslääkäri" = "Senior", "erikoislääkäri" = "Senior", "erikoishammaslääkäri" = "Senior",
    "osastonlääkäri" = "Not Senior", "osastonhammaslääkäri" = "Not Senior", "erikoistuva lääkäri" = "Not Senior",
    "erikoistuva hammaslääkäri" = "Not Senior", "lääkäri" = "Not Senior", "päivystävä lääkäri" = "Not Senior",
    "amanuenssi" = "Not Senior", "lääketieteen kandidaatti" = "Not Senior", "lääketieteen opiskelija" = "Not Senior",
    "kätilö" = "Not Senior", "tutkija" = "Not Senior", "tutkimusassistentti" = "Not Senior"
)

# ---------------------------------------------------------------------------
# Data: same rows and offset as the main model of ce_06
# ---------------------------------------------------------------------------
dtbin <- readRDS(file.path(objpath, "dtbin.rds"))
cf    <- readRDS(file.path(objpath, paste0("cross_fitted_risk_", model_tag, ".rds")))
main  <- readRDS(file.path(objpath, paste0("hierarchical_main_", model_tag, ".rds")))

dt <- dtbin[, .(
    y          = as.integer(transfused),
    grp        = factor(procedure_group),
    surg       = factor(toimenpide_tekija_id),
    title      = toimenpide_tekija_ammatti_selite,
    lp_patient = clip_logit(cf$p_patient)
)]
rm(dtbin, cf); gc()

# Volume: the surgeon's number of procedures in the study period, log2 and centred over surgeons
dt[, volume := .N, by = surg]
centre <- dt[, .(v = log2(volume[1])), by = surg][, mean(v)]
dt[, log2_vol := log2(volume) - centre]

# Seniority: each surgeon's title (the most frequent, ties alphabetically)
titles <- dt[, .N, by = .(surg, title)][order(surg, -N, title)][, .SD[1L], by = surg]
titles[, seniority := fcoalesce(unname(title_map[title]), "Unknown")]
dt[titles, seniority := factor(i.seniority, levels = c("Senior", "Not Senior", "Unknown")), on = "surg"]
save_tab(titles[, .(surgeons = .N), by = seniority][order(seniority)], "seniority_levels")

# ---------------------------------------------------------------------------
# Models
# ---------------------------------------------------------------------------
section("1. VOLUME AND SENIORITY AS SURGEON-LEVEL FIXED EFFECTS")

m_main <- main$model
m_vol  <- glmer(y ~ 1 + offset(lp_patient) + log2_vol + (1 | grp) + (1 | surg),             data = dt, family = binomial, control = ctrl_tight)
m_sen  <- glmer(y ~ 1 + offset(lp_patient) + seniority + (1 | grp) + (1 | surg),            data = dt, family = binomial, control = ctrl_tight)
m_both <- glmer(y ~ 1 + offset(lp_patient) + log2_vol + seniority + (1 | grp) + (1 | surg), data = dt, family = binomial, control = ctrl_tight)

# The seniority models are refitted from their own estimates (Nelder-Mead, then bobyqa again),
# which brings them close enough to the optimum for the likelihood profile
refit <- function(m) {
    start <- function(x) list(theta = getME(x, "theta"), fixef = fixef(x))
    nm <- glmerControl(optimizer = "Nelder_Mead", optCtrl = list(maxfun = 1e6), nAGQ0initStep = FALSE)
    bq <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6, rhoend = 1e-10),
                       tolPwrss = 1e-10, nAGQ0initStep = FALSE)
    m1 <- glmer(formula(m), data = dt, family = binomial, control = nm, start = start(m))
    m2 <- glmer(formula(m), data = dt, family = binomial, control = bq, start = start(m1))
    if (deviance(m2) < deviance(m)) m2 else m
}
m_sen  <- refit(m_sen)
m_both <- refit(m_both)

# Profile CIs of the SDs and the fixed effects (slow)
prof <- function(m) {
    nth <- length(getME(m, "theta"))
    confint(m, parm = c(seq_len(nth), nth + which(names(fixef(m)) != "(Intercept)")),
            method = "profile", signames = FALSE)
}
ci <- list(main = main$ci, volume = prof(m_vol), seniority = prof(m_sen), `volume + seniority` = prof(m_both))
models <- list(main = m_main, volume = m_vol, seniority = m_sen, `volume + seniority` = m_both)

# ---------------------------------------------------------------------------
# Supplementary Table S6
# ---------------------------------------------------------------------------
section("2. SUPPLEMENTARY TABLE S6")

# Odds ratios with profile CIs: per doubling of volume, and against senior surgeons
effects <- rbindlist(lapply(names(models)[-1], function(nm) {
    b <- fixef(models[[nm]]); b <- b[names(b) != "(Intercept)"]
    data.table(model = nm, term = names(b), or = exp(b),
               or_lo = exp(ci[[nm]][names(b), 1]), or_hi = exp(ci[[nm]][names(b), 2]))
}))
save_tab(effects, "volume_seniority_effects")

# Residual surgeon SD and MOR, and PCV: the share of the main model's surgeon variance explained
s_main <- sd_of(m_main, "surg")
variance <- rbindlist(lapply(names(models), function(nm) {
    s <- sd_of(models[[nm]], "surg"); sci <- sd_ci(ci[[nm]], "surg")
    data.table(model = nm, surgeon_sd = s, sd_lo = sci[1], sd_hi = sci[2],
               mor = mor(s), mor_lo = mor(sci[1]), mor_hi = mor(sci[2]),
               pcv = 1 - s^2 / s_main^2)
}))
# Likelihood-ratio tests: against the main model, and seniority added to volume
variance[, lrt_p := c(NA,
                      anova(m_main, m_vol)[["Pr(>Chisq)"]][2],
                      anova(m_main, m_sen)[["Pr(>Chisq)"]][2],
                      anova(m_vol, m_both)[["Pr(>Chisq)"]][2])]
save_tab(variance, "volume_seniority_variance")

# ---------------------------------------------------------------------------
# Supplementary Figure S4
# ---------------------------------------------------------------------------
section("3. SUPPLEMENTARY FIGURE S4")

# Main-model surgeon estimates (ce_06) against volume
s <- readRDS(file.path(objpath, paste0("surgeon_estimates_", model_tag, ".rds")))[n_ops >= MIN_N_SURGEON]
s[, informative := expected >= MIN_EXPECTED]
s[, shade := fifelse(!informative, "Fewer than 10 expected transfusions", category)]
save_tab(s[, .N, by = shade], "figureS4_counts")

# Volume line from the volume model, with its 95% band
b    <- fixef(m_vol)[["log2_vol"]]
b_ci <- ci$volume["log2_vol", ]
line <- data.table(volume = exp(seq(log(min(s$n_ops)), log(max(s$n_ops)), length.out = 100)))
line[, x := log2(volume) - centre]
line[, `:=`(fit = b * x, lo = pmin(b_ci[1] * x, b_ci[2] * x), hi = pmax(b_ci[1] * x, b_ci[2] * x))]

or_breaks <- c(0.25, 0.5, 1, 2, 4, 8)
or_breaks <- or_breaks[log(or_breaks) >= min(s[informative == TRUE, lo], s$blup) - 0.2 &
                       log(or_breaks) <= max(s[informative == TRUE, hi], s$blup) + 0.2]
cols <- c("Above average" = "#C0392B", "Below average" = "#2E86C1",
          "Interval includes average" = "grey35", "Fewer than 10 expected transfusions" = "grey75")

g <- ggplot(s, aes(x = n_ops, y = blup)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_point(data = s[informative == FALSE], aes(colour = shade), size = 0.6, alpha = 0.6) +
    geom_linerange(data = s[informative == TRUE], aes(ymin = lo, ymax = hi, colour = shade), linewidth = 0.3, alpha = 0.7) +
    geom_point(data = s[informative == TRUE], aes(colour = shade), size = 0.9) +
    geom_ribbon(data = line, aes(x = volume, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "black", alpha = 0.12) +
    geom_line(data = line, aes(x = volume, y = fit), inherit.aes = FALSE, linewidth = 0.6) +
    scale_colour_manual(values = cols, name = NULL, breaks = names(cols)) +
    scale_x_log10() +
    scale_y_continuous(breaks = log(or_breaks), labels = format(or_breaks, drop0trailing = TRUE)) +
    labs(x = "Surgeon volume (operations in the study period, log scale)",
         y = "Estimated surgeon effect\n(odds ratio vs average surgeon, log scale)") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank()) +
    guides(colour = guide_legend(nrow = 2))
for (ext in c("png", "pdf"))
    ggsave(file.path(outdir, paste0("figureS4_", model_tag, ".", ext)), g, width = 7, height = 4.8, dpi = 300)

# ---------------------------------------------------------------------------
# Session
# ---------------------------------------------------------------------------
section("SESSION")
cat(R.version.string, "\n")
cat("lme4", as.character(packageVersion("lme4")), "\n")
cat("Outputs in:", outdir, "\n")
sink()
