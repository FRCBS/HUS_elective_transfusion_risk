# Builds a clean record of transfused blood units.
#
# Removes records without a unit number and duplicates of the same unit,
# imputes missing transfusion times, and adds product type and ABO/RhD group.
# Saves transfusions_clean.rds for ce_01.

library(data.table)
library(lubridate)

# Paths are relative to the project root
datapath    <- "data"
resultspath <- "results"

MAX_DURATION_MIN <- 360  # expert's maximum transfusion duration (6 h)

# ---------------------------------------------------------------------------
# Read in data
# ---------------------------------------------------------------------------
vv <- readRDS(file.path(datapath, "apotti_verivalmisteet.rds"))

# Only timestamped events (at least a start or an end time)
ts <- (
    vv
    [!is.na(veri_alku_aika) | !is.na(veri_loppu_aika)]
    [, -c("toimenpide_aloitusaika", "valmistelu_maara", "transfuse_maara", "zero_order")]
)

# ---------------------------------------------------------------------------
# Missing unit IDs and duplicates
# ---------------------------------------------------------------------------
# The unit number (veri_admin_tuote_numero) is sometimes missing, often with the expiry date, type and ABO code
# Exploration: orders (maarays_numero) with several rows
setkey(ts, maarays_numero)
multiorder <- ts[, multi := .N > 1, by = key(ts)][multi == TRUE]

# Findings:
# 1) plenty of duplicate transfusions (same unit number)
# 2) rows without a unit number are mostly duplicates of rows that have one
# -> drop rows without a unit number, keep one row per unit
prodid <- (
    ts
    [!is.na(veri_admin_tuote_numero)]
    [, .SD[1], by = veri_admin_tuote_numero]
)

# Exploration: orders still with several rows
# (67 left, but they look like real transfusions, so the order number just isn't unique for these units)
setkey(prodid, maarays_numero)
multiorder <- prodid[, multi := .N > 1, by = key(prodid)][multi == TRUE]

# ---------------------------------------------------------------------------
# Timestamp completeness
# ---------------------------------------------------------------------------
sum(is.na(prodid$veri_alku_aika))   # 1504 starts missing
sum(is.na(prodid$veri_loppu_aika))  # 2338 ends missing

# Imputation scheme from compile_transfusions.qmd (HUS_blood_use project):
# - A unit counts as transfused if it has at least one timestamp
# - Missing end time: random data-entry error, so end = start + a duration drawn from all transfusions
# - Missing start time: by expert opinion mostly extremely urgent transfusions where logging wasn't possible
#   (systematic, not random!), so start = end - a duration drawn from transfusions around urgent operations
# - Expert's theoretical maximum duration is 6 h

# Durations of all units with both timestamps
durations_all <- data.table(duration = difftime(prodid$veri_loppu_aika, prodid$veri_alku_aika, units = "mins"))[!is.na(duration)]

# ---------------------------------------------------------------------------
# Durations around urgent operations
# ---------------------------------------------------------------------------
# Extremely urgent ("Violetti") operations of the same patients
cohort <- unique(prodid$henkilotunnus)
ops <- (
    readRDS(file.path(datapath, "apotti_leikkaus_operaatio.rds"))
    [henkilotunnus %in% cohort]
    [!is.na(potilas_saliin_hetki)]
    [, c("henkilotunnus", "leikkaus_kiireellisyysluokka_selite", "potilas_saliin_hetki", "potilas_salista_hetki")]
    [leikkaus_kiireellisyysluokka_selite == "Violetti"]
)

# Pre- and intraoperative transfusions: from 6 h before OR entry to OR exit
sixh <- 6 * 60 * 60
ops[, `:=`(
    start = potilas_saliin_hetki - sixh,
    end   = potilas_salista_hetki
)]
setkey(ops, henkilotunnus, start, end)

transf <- (
    copy(prodid)
    [!is.na(veri_alku_aika) & !is.na(veri_loppu_aika)]
    [, `:=`(
        start = veri_alku_aika,
        end   = veri_loppu_aika
    )]
)
setkey(transf, henkilotunnus, start, end)

# Units overlapping an urgent operation's window
violet_transf <- foverlaps(ops, transf, type = "any")

violet_durations <- data.table(
    duration = difftime(violet_transf$veri_loppu_aika, violet_transf$veri_alku_aika, units = "mins")
)[!is.na(duration)]

# ---------------------------------------------------------------------------
# Duration distributions
# ---------------------------------------------------------------------------
# Seeded, so every draw below (incl. the imputation) is reproducible
set.seed(20261006)

# Kernel density of log durations (minutes), all units and urgent-operation units
kde_all <- density(log(as.numeric(durations_all$duration)))
samples_all <- data.table(sample = sample(kde_all$x, 100000, prob = kde_all$y, replace = TRUE))

kde_violet <- density(log(as.numeric(violet_durations$duration)))
samples_violet <- data.table(sample = sample(kde_violet$x, 100000, prob = kde_violet$y, replace = TRUE))

# Density grid back on the minute scale, used as sampling weights
# Cut at the 6 h maximum, so no imputed duration can exceed it
kde_all_tdiff    <- data.table(dur = exp(kde_all$x),    prob = kde_all$y)[dur <= MAX_DURATION_MIN]
kde_violet_tdiff <- data.table(dur = exp(kde_violet$x), prob = kde_violet$y)[dur <= MAX_DURATION_MIN]

# ---------------------------------------------------------------------------
# Impute missing times
# ---------------------------------------------------------------------------
# One duration drawn per unit (seeded above, capped at 6 h), as in the method notes
# Draws n durations (minutes) from a density grid
draw_minutes <- function(kde_tdiff, n) {
    sample(kde_tdiff$dur, n, replace = TRUE, prob = kde_tdiff$prob)
}

imputed <- copy(prodid)
imputed[, `:=`(alku_is_imputed = is.na(veri_alku_aika), loppu_is_imputed = is.na(veri_loppu_aika))]

# Missing start: end minus an urgent-operation duration (minutes -> seconds)
imputed[
    is.na(veri_alku_aika) & !is.na(veri_loppu_aika),
    veri_alku_aika := veri_loppu_aika - draw_minutes(kde_violet_tdiff, .N) * 60
]

# Missing end: start plus a duration from all units
# (a unit can't be missing both, so these are different rows from the step above)
imputed[
    is.na(veri_loppu_aika) & !is.na(veri_alku_aika),
    veri_loppu_aika := veri_alku_aika + draw_minutes(kde_all_tdiff, .N) * 60
]

# ---------------------------------------------------------------------------
# Product type
# ---------------------------------------------------------------------------
# ISBT 128 product codes per product type
RBC       <- c("E3846V00", "E3847V00", "E7668V00", "E7673V00", "A0092VA0", "A0092VB0", "E4683V00")
WBC       <- c("E3989V00")
platelets <- c(
    "E6860V00", "E6953V00", "E6875V00", "E6875VA0", "E6875VB0",
    "E6874V00", "E6874VA0", "E6874VB0", "A0088V00", "A0088VA0",
    "A0088VB0", "A0090V00", "A0090VA0", "A0090VB0", "A0089V00",
    "A0089VA0", "A0089VB0", "E6782V00", "E6783V00"
)
plasma    <- c("X0001000", "X0002000", "X0003000", "X0004000")

typed <- imputed[, product_type := fcase(
    veri_admin_tyyppi_koodi %in% RBC,       "RBC",
    veri_admin_tyyppi_koodi %in% WBC,       "WBC",
    veri_admin_tyyppi_koodi %in% platelets, "PLT",
    veri_admin_tyyppi_koodi %in% plasma,    "FFP"
)]

# Exploration: units left without a type
# (mostly two platelet codes, all "Trombosyyttien siirto", plus a few rare codes)
natype <- typed[is.na(product_type)]

# Untyped units are typed from the procedure name instead
# (Tromb = platelets, Puna = red cells, Valko = white cells, Jää = frozen plasma)
typed2 <- typed[is.na(product_type), product_type := fcase(
    grepl("Tromb", toimenpide_nayttonimi, ignore.case = TRUE), "PLT",
    grepl("Puna",  toimenpide_nayttonimi, ignore.case = TRUE), "RBC",
    grepl("Valko", toimenpide_nayttonimi, ignore.case = TRUE), "WBC",
    grepl("Jää",   toimenpide_nayttonimi, ignore.case = TRUE), "FFP"
)]

# Exploration: still untyped
# (all "Hätäverensiirto", emergency transfusion; over 100 stay unknown and are kept as NA)
natype2 <- typed2[is.na(product_type)]

# ---------------------------------------------------------------------------
# ABO group
# ---------------------------------------------------------------------------
# First two characters of the ABO code give the group and RhD
ABO_A_unit  <- c("06", "62", "66")
ABO_B_unit  <- c("17", "73", "77")
ABO_O_unit  <- c("51", "95", "55")
ABO_AB_unit <- c("84", "28", "88")

RhD_neg_unit <- c("06", "95", "17", "28")
RhD_pos_unit <- c("51", "62", "84", "73")

grouped <- (
    typed2
    [, abo := fcase(
        substr(veri_admin_abo_ryhma_koodi, start = 1, stop = 2) %in% ABO_A_unit,  "A",
        substr(veri_admin_abo_ryhma_koodi, start = 1, stop = 2) %in% ABO_B_unit,  "B",
        substr(veri_admin_abo_ryhma_koodi, start = 1, stop = 2) %in% ABO_O_unit,  "O",
        substr(veri_admin_abo_ryhma_koodi, start = 1, stop = 2) %in% ABO_AB_unit, "AB"
    )]
    [, rhd := fcase(
        substr(veri_admin_abo_ryhma_koodi, start = 1, stop = 2) %in% RhD_pos_unit, "pos",
        substr(veri_admin_abo_ryhma_koodi, start = 1, stop = 2) %in% RhD_neg_unit, "neg"
    )]
)

# ---------------------------------------------------------------------------
# Cleanup and save
# ---------------------------------------------------------------------------
out <- (
    grouped
    [, -c("multi")]
    [, `:=`(
        tilaava_kayttaja_ID = as.factor(tilaava_kayttaja_ID),
        product_type        = as.factor(product_type),
        abo                 = as.factor(abo),
        rhd                 = as.factor(rhd)
    )]
)

saveRDS(out, file.path(resultspath, "transfusions_clean.rds"))
