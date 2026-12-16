# Health status, health care use and expenditures among adults treated with levothyroxine
# in the United States: Medical Expenditure Panel Survey (MEPS) 2021-2023
# Analysis code for the manuscript submitted to Clinical Endocrinology (version 1.2)
#
# Author: Alae-Eddine Abbassi (ORCID 0000-0002-2692-5162)
#
# Usage:
#   1. Download from https://meps.ahrq.gov the Stata (.dta) files h233, h229a, h231 (2021),
#      h243, h239a, h241 (2022) and h251, h248a, h249 (2023) and put them in data/
#   2. install.packages(c("survey", "haven", "dplyr", "ggplot2"))
#   3. Rscript analysis_clinendo.R      (tables and figures written to results/)
#
# Design: Taylor linearisation with the annual VARSTR/VARPSU as released (AHRQ HC-036
# guidance for pooling 2019 and later years), weights divided by 3, analytic samples as
# subpopulations of the full design. Expenditures in 2023 US$ (PCE-Health; CPI-M for
# out-of-pocket), index values from the AHRQ MEPS price index page.

suppressPackageStartupMessages({library(survey); library(haven); library(dplyr); library(ggplot2)})
options(survey.lonely.psu = "adjust")
here <- if (nzchar(Sys.getenv("REPO_DIR"))) Sys.getenv("REPO_DIR") else "."
dd <- file.path(here, "data"); out <- file.path(here, "results"); dir.create(out, showWarnings = FALSE)

years <- list(`2021` = c("h233", "h229a", "h231"), `2022` = c("h243", "h239a", "h241"), `2023` = c("h251", "h248a", "h249"))
comorb <- c("HIBPDX", "CHDDX", "STRKDX", "CANCERDX", "DIABDX_M18", "ARTHDX", "ASTHDX")
pce  <- c(`2021` = 107.572, `2022` = 110.240, `2023` = 113.120)   # AHRQ MEPS Table 3, PCE-Health
cpim <- c(`2021` = 525.276, `2022` = 546.554, `2023` = 549.084)   # AHRQ MEPS Table 3, CPI medical care
rxpi <- c(`2021` = 100.199, `2022` = 102.824, `2023` = 106.494)   # BEA PCE pharmaceutical products, FRED DPNPRG3A086NBEA, vintage 2026-09-30
dnpi <- c(`2021` = 110.587, `2022` = 115.045, `2023` = 121.533)   # BEA PCE dental services, FRED DDENRG3A086NBEA, vintage 2026-09-30
write.csv(data.frame(year = 2021:2023, pce_health_AHRQ = pce, cpi_medical_AHRQ = cpim, pce_pharmaceutical_FRED = rxpi, pce_dental_FRED = dnpi,
  source = "AHRQ MEPS price index page, Table 3; FRED series DPNPRG3A086NBEA and DDENRG3A086NBEA (last updated 2026-09-30), accessed 2026-12-16"),
  file.path(out, "price_indices.csv"), row.names = FALSE)
other_th <- "THYROID DESICCATED|LIOTHYRONINE|LIOTRIX"

# ------------------------------------------------------------------ data
frames <- list(); rxnames <- list()
for (yr in names(years)) {
  yy <- substr(yr, 3, 4); f <- years[[yr]]; v <- function(x) paste0(x, yy)
  fy <- read_dta(file.path(dd, paste0(f[1], ".dta")), col_select = any_of(c(
    "DUPERSID", "VARSTR", "VARPSU", "AGELAST", "SEX", "RACETHX", "EMPST31H", "EMPST42H", "EMPST53H",
    paste0("PERWT", yy, "F"), paste0("SAQWT", yy, "F"), v("POVCAT"), v("INSCOV"), v("TOTEXP"), v("RXEXP"), v("TOTSLF"),
    v("OBTOTV"), v("OPTOTV"), v("ERTOT"), v("IPDIS"), v("DDNWRK"), v("DVTEXP"),
    "VPCS42", "VMCS42", "PHQ242", "K6SUM42", "ADGENH42", "ADENGY42", "OFTSMK53", "PHYEXE53", "ADBMI42", comorb))) |> zap_labels()
  fy <- fy |> rename(W = !!paste0("PERWT", yy, "F"), WS = !!paste0("SAQWT", yy, "F"), POVCAT = !!v("POVCAT"),
    INSCOV = !!v("INSCOV"), totexp = !!v("TOTEXP"), rxexp = !!v("RXEXP"), oop = !!v("TOTSLF"), office = !!v("OBTOTV"),
    outpatient = !!v("OPTOTV"), er = !!v("ERTOT"), hosp = !!v("IPDIS"), days_missed = !!v("DDNWRK"), dental = !!v("DVTEXP"))
  if (!"ADBMI42" %in% names(fy)) fy$ADBMI42 <- NA_real_          # BMI is in the 2022 file only
  rx <- read_dta(file.path(dd, paste0(f[2], ".dta")),
                 col_select = c("DUPERSID", "RXDRGNAM", "TC1S1", "TC2S1", "TC3S1", paste0("RXXP", yy, "X"))) |> zap_labels()
  rx$name <- toupper(rx$RXDRGNAM); rx$cost <- rx[[paste0("RXXP", yy, "X")]]
  is_lt4 <- grepl("LEVOTHYROXINE", rx$name)
  rxnames[[yr]] <- data.frame(year = yr, as.data.frame(table(name = rx$name[grepl("THYRO|THYROID|LIOTH|LIOTRIX|SYNTHROID|LEVOXYL|UNITHROID|TIROSINT|EUTHYROX|ARMOUR|CYTOMEL|NP THYROID", rx$name)])))
  lt4c <- rx[is_lt4, ] |> group_by(DUPERSID) |> summarise(lt4_cost = sum(cost), .groups = "drop")
  adep <- unique(rx$DUPERSID[rx$TC1S1 == 249 | rx$TC2S1 == 249 | rx$TC3S1 == 249])   # Multum class 249
  cd <- read_dta(file.path(dd, paste0(f[3], ".dta")), col_select = c("DUPERSID", "ICD10CDX")) |> zap_labels()
  frames[[yr]] <- fy |> left_join(lt4c, by = "DUPERSID") |> mutate(
    year = as.integer(yr), LT4 = as.integer(DUPERSID %in% rx$DUPERSID[is_lt4]),
    other_TH = DUPERSID %in% rx$DUPERSID[grepl(other_th, rx$name)],
    undet_TH = DUPERSID %in% rx$DUPERSID[rx$name == "THYROID HORMONES"],
    antidep = as.integer(DUPERSID %in% adep), lt4_cost = coalesce(lt4_cost, 0),
    thyroid_dx = DUPERSID %in% cd$DUPERSID[grepl("^E0[0-7]", cd$ICD10CDX)],
    thyroid_ca = DUPERSID %in% cd$DUPERSID[cd$ICD10CDX == "C73"],
    pregnancy  = DUPERSID %in% cd$DUPERSID[grepl("^O|^Z3[34A]", cd$ICD10CDX)],
    defl = pce[yr] / pce["2023"], defl_oop = cpim[yr] / cpim["2023"],
    defl_rx = rxpi[yr] / rxpi["2023"], defl_dn = dnpi[yr] / dnpi["2023"])
}
X <- bind_rows(frames)
write.csv(bind_rows(rxnames), file.path(out, "check_thyroid_drug_names.csv"), row.names = FALSE)
chk <- list(); for (v in c("RACETHX", "POVCAT", "INSCOV", "EMPST31H", "EMPST42H", "EMPST53H", "SEX"))
  chk[[v]] <- data.frame(variable = v, as.data.frame(table(value = X[[v]], year = X$year)))
write.csv(bind_rows(chk), file.path(out, "check_codes.csv"), row.names = FALSE)
X$neg_excl_lt4 <- !is.na(X$totexp) & (X$totexp - X$lt4_cost) < 0

for (vv in c("totexp", "rxexp", "oop", "office", "outpatient", "er", "hosp", "days_missed", "dental",
             "VPCS42", "VMCS42", "PHQ242", "K6SUM42", "ADGENH42", "ADENGY42", "OFTSMK53", "PHYEXE53", "ADBMI42"))
  X[[vv]][X[[vv]] < 0] <- NA
for (vv in comorb) X[[vv]] <- ifelse(X[[vv]] %in% c(1, 2), as.integer(X[[vv]] == 1), NA)
X <- X |> mutate(
  W3 = W / 3, WS3 = WS / 3, female = as.integer(SEX == 2),
  employed = (EMPST31H %in% 1:2) | (EMPST42H %in% 1:2) | (EMPST53H %in% 1:2),   # employed or with a job to return to, in any round
  n_comorb = HIBPDX + CHDDX + STRKDX + CANCERDX + DIABDX_M18 + ARTHDX + ASTHDX,
  smoker = ifelse(is.na(OFTSMK53), NA, as.integer(OFTSMK53 %in% c(1, 2))),          # every day or some days
  inactive = ifelse(is.na(PHYEXE53), NA, as.integer(PHYEXE53 == 2)),               # no moderate/vigorous activity 5x/week
  bmicat = cut(ADBMI42, c(0, 18.5, 25, 30, 35, Inf), right = FALSE),
  bmicat_any = !is.na(bmicat),
  totexp_r = totexp / defl, rxexp_r = rxexp / defl_rx, oop_r = oop / defl_oop, dental_r = dental / defl_dn,
  lt4_r = lt4_cost / defl_rx, exp_excl_lt4 = pmax((totexp - lt4_cost) / defl, 0), nonrx_exp = pmax((totexp - rxexp) / defl, 0),
  any_exp = as.integer(totexp > 0),
  low_energy = as.numeric(ADENGY42 >= 5),       # "a little" or "none of the time"
  fair_poor = as.numeric(ADGENH42 >= 4), phq2_pos = as.numeric(PHQ242 >= 3),
  k6_serious = as.numeric(K6SUM42 >= 13), pcs_low = as.numeric(VPCS42 < 40),
  RACETHX = factor(RACETHX), POVCAT = factor(POVCAT), INSCOV = factor(INSCOV), yearf = factor(year),
  adult = AGELAST >= 18, domain = adult & W > 0 & !other_TH, domain_saq = adult & WS > 0 & !other_TH)
covs <- c("AGELAST", "female", "RACETHX", "POVCAT", "INSCOV", comorb, "smoker", "inactive")
X$cc <- complete.cases(X[, covs])

# --- data checks (person-year level)
grp <- function(z) ifelse(z$LT4 == 1, "levothyroxine", "comparator")
CHK <- bind_rows(
  data.frame(check = "undetermined 'thyroid hormones' purchase", sample = "eligible domain",
             as.data.frame(table(group = grp(X[X$domain & X$undet_TH, ])))),
  data.frame(check = "undetermined 'thyroid hormones' purchase", sample = "analysed (complete covariates)",
             as.data.frame(table(group = grp(X[X$domain & X$cc & X$undet_TH, ])))),
  data.frame(check = "total expenditure below own levothyroxine cost (truncated to 0)", sample = "all records", group = "all", Freq = sum(X$neg_excl_lt4)),
  data.frame(check = "total expenditure below own levothyroxine cost (truncated to 0)", sample = "analysed (complete covariates)",
             as.data.frame(table(group = grp(X[X$domain & X$cc & X$neg_excl_lt4, ])))))
write.csv(CHK, file.path(out, "check_selection.csv"), row.names = FALSE)
NEG <- X[X$neg_excl_lt4, c("DUPERSID", "year", "domain", "cc", "LT4", "W", "totexp", "rxexp", "lt4_cost")]
write.csv(NEG, file.path(out, "check_negative_expenditure_cases.csv"), row.names = FALSE)
# missing covariates: by covariate, and profile of excluded vs included
MC <- data.frame(covariate = covs, missing_users = sapply(covs, function(v) sum(is.na(X[[v]][X$domain & X$LT4 == 1]))),
                 missing_comparators = sapply(covs, function(v) sum(is.na(X[[v]][X$domain & X$LT4 == 0]))), row.names = NULL)
write.csv(MC, file.path(out, "missing_by_covariate.csv"), row.names = FALSE)
PR <- X[X$domain, ] |> group_by(group = ifelse(LT4 == 1, "levothyroxine", "comparator"), included = cc) |>
  summarise(n = n(), weighted_mean_age = weighted.mean(AGELAST, W), weighted_pct_women = 100 * weighted.mean(female, W),
            weighted_mean_totexp_2023usd = weighted.mean(totexp_r, W, na.rm = TRUE), .groups = "drop")
write.csv(PR, file.path(out, "missing_profile_excluded.csv"), row.names = FALSE)

flow <- data.frame(step = c("Persons in the files", "Aged 18+", "Positive person weight", "No other thyroid preparation",
                            "Expenditure sample (complete covariates)", "Unique persons, expenditure sample",
                            "Positive SAQ weight, no other thyroid preparation", "Quality-of-life sample (complete covariates)"),
  all = c(nrow(X), sum(X$adult), sum(X$adult & X$W > 0), sum(X$domain), sum(X$domain & X$cc),
          length(unique(X$DUPERSID[X$domain & X$cc])), sum(X$domain_saq), sum(X$domain_saq & X$cc)),
  levothyroxine = c(NA, NA, NA, sum(X$domain & X$LT4 == 1), sum(X$domain & X$cc & X$LT4 == 1),
          length(unique(X$DUPERSID[X$domain & X$cc & X$LT4 == 1])), sum(X$domain_saq & X$LT4 == 1),
          sum(X$domain_saq & X$cc & X$LT4 == 1)))
write.csv(flow, file.path(out, "tableS1_flow.csv"), row.names = FALSE)

des  <- subset(svydesign(ids = ~VARPSU, strata = ~VARSTR, weights = ~W3,  nest = TRUE, data = X[X$W > 0, ]),  domain)
dsaq <- subset(svydesign(ids = ~VARPSU, strata = ~VARSTR, weights = ~WS3, nest = TRUE, data = X[X$WS > 0, ]), domain_saq)
desc <- subset(des, cc); dsaqc <- subset(dsaq, cc)

# ------------------------------------------------------------------ models
m1 <- "LT4 + AGELAST + I(AGELAST^2) + female + RACETHX + POVCAT + INSCOV + yearf"
m2 <- paste(m1, "+", paste(comorb, collapse = " + "), "+ smoker + inactive")      # primary
m3 <- paste(m2, "+ antidep")                                                       # possible over-adjustment
mods <- list(`model 1` = m1, `model 2` = m2, `model 3` = m3)

fit_q <- function(d, y, rhs, kind) {
  d <- subset(d, !is.na(get(y)))
  f <- svyglm(as.formula(paste(y, "~", rhs)), design = d, family = if (kind == "linear") gaussian() else quasibinomial())
  b <- coef(f)["LT4"]; se <- sqrt(vcov(f)["LT4", "LT4"]); q <- qt(0.975, f$df.residual)
  e <- c(b, b - q * se, b + q * se); if (kind != "linear") e <- exp(e)
  data.frame(est = e[1], lo = e[2], hi = e[3], p = summary(f)$coefficients["LT4", 4], df = f$df.residual)
}
fit_c <- function(d, y, rhs) {   # ratio of means and excess among users (recycled predictions, delta method)
  d <- subset(d, !is.na(get(y)))
  f <- svyglm(as.formula(paste(y, "~", rhs)), design = d, family = quasipoisson())
  b <- coef(f); V <- vcov(f); q <- qt(0.975, f$df.residual)
  Xm <- model.matrix(f); w <- weights(f$survey.design, "sampling"); w <- w[w > 0]; tr <- Xm[, "LT4"] == 1
  X1 <- Xm[tr, , drop = FALSE]; X0 <- X1; X0[, "LT4"] <- 0
  mu1 <- exp(drop(X1 %*% b)); mu0 <- exp(drop(X0 %*% b)); wt <- w[tr] / sum(w[tr])
  att <- sum(wt * (mu1 - mu0)); g <- colSums(wt * (mu1 * X1 - mu0 * X0)); se <- sqrt(drop(t(g) %*% V %*% g))
  data.frame(est = exp(b["LT4"]), lo = exp(b["LT4"] - q * sqrt(V["LT4", "LT4"])), hi = exp(b["LT4"] + q * sqrt(V["LT4", "LT4"])),
             p = summary(f)$coefficients["LT4", 4], att = att, att_lo = att - q * se, att_hi = att + q * se, df = f$df.residual)
}
mn <- function(d, y, g) coef(svymean(as.formula(paste0("~", y)), subset(d, LT4 == g), na.rm = TRUE))
nn <- function(d, y, g) { v <- d$variables[d$prob < Inf, ]; sum(!is.na(v[[y]]) & v$LT4 == g) }

qo <- list(c("VPCS42", "PCS", "linear"), c("VMCS42", "MCS", "linear"), c("pcs_low", "PCS < 40", "binary"),
           c("low_energy", "Low energy", "binary"), c("fair_poor", "Fair or poor health", "binary"),
           c("phq2_pos", "PHQ-2 >= 3", "binary"), c("k6_serious", "K6 >= 13", "binary"))
co <- list(c("totexp_r", "Total expenditure"), c("exp_excl_lt4", "Expenditure excl. levothyroxine"),
           c("nonrx_exp", "Non-prescription expenditure"), c("rxexp_r", "Prescription expenditure"), c("oop_r", "Out-of-pocket"),
           c("office", "Office-based visits"), c("outpatient", "Outpatient visits"), c("er", "Emergency visits"),
           c("hosp", "Hospital discharges"), c("days_missed", "Work days missed"), c("dental_r", "Dental expenditure (negative control)"))

RQ <- bind_rows(lapply(qo, function(o) bind_rows(lapply(names(mods), function(m) cbind(outcome = o[2], model = m,
  n_lt4 = nn(dsaqc, o[1], 1), n_ctl = nn(dsaqc, o[1], 0), lt4_mean = mn(dsaqc, o[1], 1), ctl_mean = mn(dsaqc, o[1], 0),
  fit_q(dsaqc, o[1], mods[[m]], o[3]))))))
RC <- bind_rows(lapply(co, function(o) { d <- if (o[1] == "days_missed") subset(desc, employed & !is.na(days_missed)) else desc
  bind_rows(lapply(names(mods), function(m) cbind(outcome = o[2], model = m, n_lt4 = nn(d, o[1], 1), n_ctl = nn(d, o[1], 0),
    lt4_mean = mn(d, o[1], 1), ctl_mean = mn(d, o[1], 0), fit_c(d, o[1], mods[[m]])))) }))
write.csv(RQ, file.path(out, "table2_qol.csv"), row.names = FALSE)
write.csv(RC, file.path(out, "table3_costs.csv"), row.names = FALSE)

# Table 1
g <- function(d, v) unname(coef(svymean(as.formula(paste0("~as.numeric(", v, ")")), d, na.rm = TRUE)))
desc <- update(desc, age65 = as.numeric(AGELAST >= 65), white = as.numeric(RACETHX == 2), black = as.numeric(RACETHX == 3),
               hisp = as.numeric(RACETHX == 1), poor = as.numeric(POVCAT %in% c(1, 2)), public = as.numeric(INSCOV == 2),
               unins = as.numeric(INSCOV == 3), emp = as.numeric(employed))
dl <- subset(desc, LT4 == 1); dc <- subset(desc, LT4 == 0)
vv <- c("AGELAST", "age65", "female", "hisp", "white", "black", "poor", "public", "unins", "emp", "n_comorb", "HIBPDX",
        "DIABDX_M18", "ARTHDX", "smoker", "inactive", "antidep", "thyroid_dx", "totexp_r", "lt4_r")
T1 <- rbind(data.frame(var = c("person-years", "weighted N, millions/yr"), lt4 = c(nn(dl, "AGELAST", 1), sum(weights(dl)) / 1e6),
                       ctl = c(nn(dc, "AGELAST", 0), sum(weights(dc)) / 1e6)),
            data.frame(var = vv, lt4 = sapply(vv, function(v) g(dl, v)), ctl = sapply(vv, function(v) g(dc, v)), row.names = NULL))
write.csv(T1, file.path(out, "table1.csv"), row.names = FALSE)

# weighted number of users: full eligible domain (before covariate exclusion) and complete cases
WN <- data.frame(sample = c("eligible domain", "complete cases"),
  users_millions = c(sum(weights(subset(des, LT4 == 1))), sum(weights(subset(desc, LT4 == 1)))) / 1e6,
  se_millions = c(SE(svytotal(~LT4, des)), SE(svytotal(~LT4, desc))) / 1e6,
  prevalence = c(coef(svymean(~LT4, des)), coef(svymean(~LT4, desc))))
write.csv(WN, file.path(out, "weighted_users.csv"), row.names = FALSE)

# standardized prevalences among users (model 2): absolute differences, delta method
fit_pd <- function(d, y, rhs) {
  d <- subset(d, !is.na(get(y)))
  f <- svyglm(as.formula(paste(y, "~", rhs)), design = d, family = quasibinomial())
  b <- coef(f); V <- vcov(f); q <- qt(0.975, f$df.residual)
  Xm <- model.matrix(f); w <- weights(f$survey.design, "sampling"); w <- w[w > 0]; tr <- Xm[, "LT4"] == 1
  X1 <- Xm[tr, , drop = FALSE]; X0 <- X1; X0[, "LT4"] <- 0
  p1 <- plogis(drop(X1 %*% b)); p0 <- plogis(drop(X0 %*% b)); wt <- w[tr] / sum(w[tr])
  pd <- sum(wt * (p1 - p0)); g <- colSums(wt * (p1 * (1 - p1) * X1 - p0 * (1 - p0) * X0)); se <- sqrt(drop(t(g) %*% V %*% g))
  data.frame(p_exposure1_standardized = sum(wt * p1), p_exposure0_standardized = sum(wt * p0), diff = pd, lo = pd - q * se, hi = pd + q * se)
}
PD <- bind_rows(lapply(qo[sapply(qo, `[`, 3) == "binary"], function(o) cbind(outcome = o[2], fit_pd(dsaqc, o[1], m2))))
write.csv(PD, file.path(out, "absolute_prevalence_differences.csv"), row.names = FALSE)

# exposure x year interaction (model 2)
INT <- bind_rows(lapply(list(list(dsaqc, "VPCS42", gaussian()), list(desc, "totexp_r", quasipoisson())), function(a) {
  d <- subset(a[[1]], !is.na(get(a[[2]])))
  f <- svyglm(as.formula(paste(a[[2]], "~", m2, "+ LT4:yearf")), design = d, family = a[[3]])
  tt <- regTermTest(f, ~LT4:yearf); data.frame(outcome = a[[2]], F = unname(tt$Ftest), df = tt$df, p = unname(tt$p)) }))
write.csv(INT, file.path(out, "interaction_year.csv"), row.names = FALSE)

# missing data by outcome and group
MISS <- bind_rows(lapply(c("VPCS42", "VMCS42", "low_energy", "fair_poor", "phq2_pos", "k6_serious"), function(v) {
  s <- X[X$domain_saq & X$cc, ]; data.frame(outcome = v, group = c("levothyroxine", "comparators"),
    eligible = c(sum(s$LT4 == 1), sum(s$LT4 == 0)), missing = c(sum(is.na(s[[v]][s$LT4 == 1])), sum(is.na(s[[v]][s$LT4 == 0])))) }))
MISS <- bind_rows(MISS, data.frame(outcome = "any covariate (expenditure sample)", group = c("levothyroxine", "comparators"),
  eligible = c(sum(X$domain & X$LT4 == 1), sum(X$domain & X$LT4 == 0)),
  missing = c(sum(X$domain & !X$cc & X$LT4 == 1), sum(X$domain & !X$cc & X$LT4 == 0))))
write.csv(MISS, file.path(out, "missing_by_outcome.csv"), row.names = FALSE)
pc <- table(table(X$DUPERSID[X$domain & X$cc]))
write.csv(data.frame(years_contributed = names(pc), persons = as.integer(pc), records_total_below_own_levothyroxine_cost = sum(X$neg_excl_lt4)),
          file.path(out, "person_multiplicity.csv"), row.names = FALSE)

# ------------------------------------------------------------------ sensitivity analyses (model 2)
sq <- function(d, lab, rhs = m2) bind_rows(
  cbind(analysis = lab, outcome = "PCS", n_lt4 = nn(d, "VPCS42", 1), n_ctl = nn(d, "VPCS42", 0), fit_q(d, "VPCS42", rhs, "linear")),
  cbind(analysis = lab, outcome = "Low energy", n_lt4 = nn(d, "low_energy", 1), n_ctl = nn(d, "low_energy", 0), fit_q(d, "low_energy", rhs, "binary")))
sc <- function(d, lab, rhs = m2) bind_rows(lapply(list(c("totexp_r", "Total expenditure"), c("outpatient", "Outpatient visits")),
  function(o) cbind(analysis = lab, outcome = o[2], n_lt4 = nn(d, o[1], 1), n_ctl = nn(d, o[1], 0), fit_c(d, o[1], rhs))))
r_noyr <- sub(" \\+ yearf", "", m2)
S <- list(sq(subset(dsaqc, LT4 == 1 | !thyroid_dx), "Comparators without thyroid diagnosis"),
          sc(subset(desc, LT4 == 1 | !thyroid_dx), "Comparators without thyroid diagnosis"),
          sq(subset(dsaqc, !thyroid_ca & !pregnancy), "Excluding thyroid cancer and pregnancy"),
          sc(subset(desc, !thyroid_ca & !pregnancy), "Excluding thyroid cancer and pregnancy"),
          sc(subset(desc, any_exp == 1), "Comparators with any health care expenditure"),
          sq(subset(dsaqc, antidep == 0), "No antidepressant use"), sc(subset(desc, antidep == 0), "No antidepressant use"))
for (y in 2021:2023) S <- c(S, list(sq(subset(dsaqc, year == y), paste("Year", y), r_noyr), sc(subset(desc, year == y), paste("Year", y), r_noyr)))
# BMI comes from the SAQ: all four outcomes are analysed with SAQ weights in 2022 SAQ respondents with valid BMI
d22 <- subset(dsaqc, year == 2022 & bmicat_any)
S <- c(S, list(sq(d22, "2022 SAQ respondents with BMI, model 2", r_noyr), sc(d22, "2022 SAQ respondents with BMI, model 2", r_noyr),
               sq(d22, "2022 SAQ respondents with BMI, model 2 + BMI category", paste(r_noyr, "+ bmicat")),
               sc(d22, "2022 SAQ respondents with BMI, model 2 + BMI category", paste(r_noyr, "+ bmicat"))))
S <- c(S, list(sq(subset(dsaqc, !undet_TH), "Excluding person-years with an undetermined thyroid hormone purchase"),
               sc(subset(desc, !undet_TH), "Excluding person-years with an undetermined thyroid hormone purchase"),
               sc(subset(desc, !neg_excl_lt4), "Excluding person-years with total expenditure below own levothyroxine cost")))
m2_noact <- sub(" \\+ inactive", "", m2)
S <- c(S, list(sq(dsaqc, "Model 2 without physical inactivity", m2_noact), sc(desc, "Model 2 without physical inactivity", m2_noact)))
write.csv(bind_rows(S), file.path(out, "tableS2_sensitivity.csv"), row.names = FALSE)

# two-part model for total expenditure, survey bootstrap (NBOOT replicates, default 1,000)
set.seed(2026)
rd <- subset(svydesign(ids = ~VARPSU, strata = ~VARSTR, weights = ~W3, nest = TRUE, data = X[X$W > 0, ]), domain & cc & !is.na(totexp_r))
rep <- as.svrepdesign(rd, type = "subbootstrap", replicates = as.integer(Sys.getenv("NBOOT", "1000")))
tp_att <- function(w, dat) {
  w <- w / mean(w)   # rescaling the weights leaves the estimates unchanged and avoids numerical non-convergence
  g1 <- suppressWarnings(glm(as.formula(paste("any_exp ~", m2)), data = dat, weights = w, family = quasibinomial(), control = glm.control(maxit = 100)))
  qp <- suppressWarnings(glm(as.formula(paste("totexp_r ~", m2)), data = dat[dat$totexp_r > 0, ], weights = w[dat$totexp_r > 0], family = quasipoisson()))
  pos <- dat$totexp_r > 0
  g2 <- suppressWarnings(glm(as.formula(paste("totexp_r ~", m2)), data = dat[pos, ], weights = w[pos],
                             family = Gamma(link = "log"), start = coef(qp), control = glm.control(maxit = 200)))
  conv <- g1$converged && g2$converged
  tr <- dat$LT4 == 1; d1 <- dat[tr, ]; d0 <- d1; d0$LT4 <- 0L
  mu <- function(nd) predict(g1, nd, type = "response") * predict(g2, nd, type = "response")
  wt <- w[tr] / sum(w[tr]); a <- mu(d1); b0 <- mu(d0)
  res <- c(att = sum(wt * (a - b0)), ratio = sum(wt * a) / sum(wt * b0))
  c(res, converged = as.numeric(conv && all(is.finite(c(a, b0)))))
}
dat <- rep$variables; est <- tp_att(weights(rep, "sampling"), dat); R <- weights(rep, "analysis")
bsall <- t(sapply(seq_len(ncol(R)), function(j) tp_att(R[, j], dat)))
write.csv(bsall, file.path(out, "two_part_replicates.csv"), row.names = FALSE)
ok <- bsall[, "converged"] == 1
bs <- bsall[ok, c("att", "ratio"), drop = FALSE]
se <- sqrt(diag(as.matrix(survey::svrVar(bs, rep$scale, rep$rscales[ok], mse = rep$mse, coef = est[c("att", "ratio")]))))
write.csv(data.frame(nboot = ncol(R), seed = 2026, valid_replicates = sum(ok), full_sample_converged = est[["converged"]]),
          file.path(out, "two_part_diagnostics.csv"), row.names = FALSE)
est <- est[c("att", "ratio")]
write.csv(data.frame(stat = names(est), est = est, lo = est - 1.96 * se, hi = est + 1.96 * se), file.path(out, "two_part.csv"), row.names = FALSE)

# Holm correction (secondary outcomes, model 2) and E-values (VanderWeele & Ding 2017)
sec <- bind_rows(RQ |> filter(model == "model 2", outcome != "PCS") |> select(outcome, p),
                 RC |> filter(model == "model 2", !outcome %in% c("Total expenditure", "Dental expenditure (negative control)")) |> select(outcome, p))
sec$p_holm <- p.adjust(sec$p, "holm"); write.csv(sec, file.path(out, "tableS3_holm.csv"), row.names = FALSE)
ev <- function(rr) { rr <- ifelse(rr < 1, 1 / rr, rr); rr + sqrt(rr * (rr - 1)) }
sdp <- sqrt(coef(svyvar(~VPCS42, subset(dsaqc, LT4 == 0 & !is.na(VPCS42)))))
pcs <- RQ[RQ$outcome == "PCS" & RQ$model == "model 2", ]; le <- RQ[RQ$outcome == "Low energy" & RQ$model == "model 2", ]
te <- RC[RC$outcome == "Total expenditure" & RC$model == "model 2", ]
# low energy: standardized prevalence ratio among users (exposure indicator 1 vs 0), CI by delta method on the log scale
pr_le <- (function(d, y, rhs) {
  d <- subset(d, !is.na(get(y))); f <- svyglm(as.formula(paste(y, "~", rhs)), design = d, family = quasibinomial())
  b <- coef(f); V <- vcov(f); q <- qt(0.975, f$df.residual); Xm <- model.matrix(f); w <- weights(f$survey.design, "sampling"); w <- w[w > 0]
  tr <- Xm[, "LT4"] == 1; X1 <- Xm[tr, , drop = FALSE]; X0 <- X1; X0[, "LT4"] <- 0; wt <- w[tr] / sum(w[tr])
  p1 <- plogis(drop(X1 %*% b)); p0 <- plogis(drop(X0 %*% b)); P1 <- sum(wt * p1); P0 <- sum(wt * p0)
  g <- colSums(wt * p1 * (1 - p1) * X1) / P1 - colSums(wt * p0 * (1 - p0) * X0) / P0; se <- sqrt(drop(t(g) %*% V %*% g))
  c(pr = P1 / P0, lo = exp(log(P1 / P0) - q * se), hi = exp(log(P1 / P0) + q * se)) })(dsaqc, "low_energy", m2)
E <- data.frame(outcome = c("PCS (RR = exp(0.91 d))", "Low energy (standardized prevalence ratio)"),
                estimate = c(pcs$est, pr_le[["pr"]]), ci_limit = c(pcs$hi, pr_le[["lo"]]),
                evalue_point = c(ev(exp(0.91 * abs(pcs$est) / sdp)), ev(pr_le[["pr"]])),
                evalue_ci = c(ev(exp(0.91 * abs(pcs$hi) / sdp)), ifelse(pr_le[["lo"]] <= 1, 1, ev(pr_le[["lo"]]))))
write.csv(E, file.path(out, "tableS3_evalues.csv"), row.names = FALSE)
prim <- c(PCS = pcs$p, total_expenditure = te$p)
write.csv(data.frame(outcome = names(prim), p = prim, p_holm = p.adjust(prim, "holm")), file.path(out, "primary_holm.csv"), row.names = FALSE)

# calibration of the model-2 total expenditure model: observed vs predicted weighted means by decile of prediction and group
fcal <- svyglm(as.formula(paste("totexp_r ~", m2)), design = subset(desc, !is.na(totexp_r)), family = quasipoisson())
cd <- fcal$survey.design$variables[fcal$survey.design$prob < Inf, ]; cd$pred <- fitted(fcal); cd$w <- weights(fcal$survey.design, "sampling")[fcal$survey.design$prob < Inf]
cd$dec <- cut(cd$pred, quantile(cd$pred, 0:10 / 10), include.lowest = TRUE, labels = 1:10)
CAL <- cd |> group_by(group = ifelse(LT4 == 1, "levothyroxine", "comparator"), decile = dec) |>
  summarise(n = n(), observed = weighted.mean(totexp_r, w), predicted = weighted.mean(pred, w), .groups = "drop")
write.csv(CAL, file.path(out, "calibration_total_expenditure.csv"), row.names = FALSE)

# ------------------------------------------------------------------ figures
mlab <- c(`model 1` = "Model 1: demographics, income, insurance, year", `model 2` = "Model 2: + chronic conditions, smoking, inactivity",
          `model 3` = "Model 3: + antidepressant use")
cols <- c("#9ab6d1", "#1f4e79", "#6B6B6B"); shp <- c(21, 16, 17)
th <- theme_classic(base_size = 9) + theme(legend.position = "bottom", legend.direction = "vertical", legend.justification = "left",
  strip.background = element_blank(), strip.text = element_text(size = 9, hjust = 0), strip.clip = "off",
  plot.title = element_text(size = 9, hjust = 0), plot.title.position = "plot", axis.text = element_text(size = 8, colour = "black"),
  legend.text = element_text(size = 8), legend.key.height = unit(9, "pt"))
qlab <- c(PCS = "Physical component score", MCS = "Mental component score", `PCS < 40` = "Physical component score < 40",
          `Low energy` = "Low energy", `Fair or poor health` = "Fair or poor self-rated health",
          `PHQ-2 >= 3` = "Depression screen (PHQ-2 ≥ 3)", `K6 >= 13` = "Serious distress (K6 ≥ 13)")
fq <- RQ |> mutate(label = factor(qlab[outcome], levels = rev(qlab)), model = factor(mlab[model], levels = mlab),
  panel = factor(ifelse(outcome %in% c("PCS", "MCS"), "a  Difference in VR-12 score", "b  Odds ratio"),
                 levels = c("a  Difference in VR-12 score", "b  Odds ratio")), ref = ifelse(outcome %in% c("PCS", "MCS"), 0, 1))
p1 <- ggplot(fq, aes(est, label, colour = model, shape = model)) + geom_vline(aes(xintercept = ref), colour = "#6B6B6B", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.45, orientation = "y", position = position_dodge(width = -0.6)) +
  geom_point(size = 1.8, fill = "white", position = position_dodge(width = -0.6)) + facet_wrap(~panel, scales = "free", ncol = 2) +
  scale_colour_manual(values = cols, name = NULL) + scale_shape_manual(values = shp, name = NULL) +
  labs(x = "Points (panel a) or odds ratio (panel b)", y = NULL,
       title = "Health-related quality of life, levothyroxine users vs adults taking no thyroid hormone") + th
ggsave(file.path(out, "figure1_qol.png"), p1, width = 7.2, height = 3.7, dpi = 400)
clab <- c(`Total expenditure` = "Total expenditure", `Expenditure excl. levothyroxine` = "Total excluding levothyroxine",
  `Non-prescription expenditure` = "Expenditure excluding prescriptions", `Prescription expenditure` = "Prescription expenditure",
  `Out-of-pocket` = "Out-of-pocket expenditure", `Office-based visits` = "Office-based visits", `Outpatient visits` = "Hospital outpatient visits",
  `Emergency visits` = "Emergency department visits", `Hospital discharges` = "Hospital discharges",
  `Work days missed` = "Work days missed (employed)", `Dental expenditure (negative control)` = "Dental expenditure (negative control)")
fc <- RC |> mutate(label = factor(clab[outcome], levels = rev(clab)), model = factor(mlab[model], levels = mlab))
p2 <- ggplot(fc, aes(est, label, colour = model, shape = model)) + geom_vline(xintercept = 1, colour = "#6B6B6B", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.45, orientation = "y", position = position_dodge(width = -0.6)) +
  geom_point(size = 1.8, fill = "white", position = position_dodge(width = -0.6)) +
  scale_x_log10(breaks = c(0.9, 1, 1.1, 1.25, 1.5, 1.75), labels = c("0.9", "1", "1.1", "1.25", "1.5", "1.75")) +
  scale_colour_manual(values = cols, name = NULL) + scale_shape_manual(values = shp, name = NULL) +
  labs(x = "Ratio of means (log scale)", y = NULL,
       title = "Health care expenditures and use, levothyroxine users vs adults taking no thyroid hormone") + th
ggsave(file.path(out, "figure2_costs.png"), p2, width = 6, height = 4.6, dpi = 400)
cat("Done. Results written to", out, "\n")

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
