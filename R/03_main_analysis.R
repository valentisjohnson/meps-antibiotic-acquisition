analysis <- readRDS(file.path(data_dir, "analysis_file.rds"))
py <- analysis$py
antibiotic_events <- analysis$antibiotic_events

# Survey design ----
# Weights are annual: divide pooled totals by the number of years
design <- svydesign(ids = ~PSU9624, strata = ~STRA9624, weights = ~weight, nest = TRUE,
                    data = as.data.frame(py))

# Adults with a condition record linked to a clinical encounter
adult <- py$adult
cold   <- adult & py$cold_clinical
bronch <- adult & py$bronch_clinical

results <- list()
add_result <- function(table, row, group, x) {
  results[[length(results) + 1]] <<- cbind(data.table(table = table, row = row, group = group), x)
}

# Sample counts ----
in_sample <- (cold | bronch) & py$in_period
sample_counts <- data.table(
  measure = c("adults", "person_years", "person_years_in_both_groups", "group_observations",
              "adults_in_more_than_one_year", "cold_person_years_pre", "cold_person_years_post",
              "bronch_person_years_pre", "bronch_person_years_post"),
  value = c(uniqueN(py$person_id[in_sample]),
            sum(in_sample),
            sum(cold & bronch & py$in_period),
            sum(cold & py$in_period) + sum(bronch & py$in_period),
            sum(py[in_sample, .N, by = person_id]$N > 1),
            sum(cold & py$year %in% pre_years), sum(cold & py$year %in% post_years),
            sum(bronch & py$year %in% pre_years), sum(bronch & py$year %in% post_years)))

# Table 1 ----
add_result("Table 1", "Cold or URI (J00, J06)", "cold", compare_periods(cold, py$cold_ab))
# J00 and J06 rows overlap; the J20/J40 rows are exclusive
add_result("Table 1", "Common cold (J00)", "J00", compare_periods(adult & py$J00_clinical, py$J00_ab))
add_result("Table 1", "Acute URI, multiple or unspecified sites (J06)", "J06",
           compare_periods(adult & py$J06_clinical, py$J06_ab))
add_result("Table 1", "Bronchitis (J20, J40)", "bronch", compare_periods(bronch, py$bronch_ab))
add_result("Table 1", "Acute bronchitis, J20 only", "J20 only", compare_periods(adult & py$J20only_clinical, py$bronch_ab))
add_result("Table 1", "Bronchitis not specified, any J40 record", "J40 present",
           compare_periods(adult & py$J40any_clinical, py$bronch_ab))
add_result("Table 1", "Difference in change, cold or URI minus bronchitis", "cold minus bronch",
           difference_in_differences(cold, py$cold_ab, bronch, py$bronch_ab))

# Adjusted logistic model (Table S4) ----
# Cold and bronchitis person-years are stacked; those in both groups give two rows.
# Period OR: exp(period) for cold, exp(period + interaction) for bronchitis.
# Standardized differences: mean predicted probability with everyone in the later
# period minus everyone in the earlier period. The SE combines model uncertainty
# (influence functions) and the weighted covariate distribution.
stack_cols <- c("weight", "STRA9624", "PSU9624", "year", "adult", "age", "sex", "race",
                "region_f", "insurance_f", "education", "poverty_f", "respiratory_history")
stacked <- rbind(
  py[, c(.SD, list(diagnosis = "cold",   domain = cold_clinical,   y = as.numeric(cold_ab))),   .SDcols = stack_cols],
  py[, c(.SD, list(diagnosis = "bronch", domain = bronch_clinical, y = as.numeric(bronch_ab))), .SDcols = stack_cols])
stacked[, diagnosis := factor(diagnosis, levels = c("cold", "bronch"))]
stacked[, row_id := .I]
model_design <- svydesign(ids = ~PSU9624, strata = ~STRA9624, weights = ~weight, nest = TRUE,
                          data = as.data.frame(stacked))

fit_model <- function(extra = character(), post = post_years) {
  covariates <- c("age", "sex", "race", "region_f", "insurance_f", extra)
  d <- model_design
  d$variables$period <- factor(ifelse(d$variables$year %in% post, "post", "pre"), levels = c("pre", "post"))
  complete <- complete.cases(d$variables[, covariates])
  keep <- stacked$adult & stacked$domain & stacked$year %in% c(pre_years, post) & complete
  fit <- svyglm(reformulate(c("diagnosis * period", covariates), "y"), design = subset(d, keep),
                family = quasibinomial(), influence = TRUE)
  b <- coef(fit); V <- vcov(fit)

  terms <- data.table(term = names(b), estimate = b, se = sqrt(diag(V)))
  terms[, `:=`(odds_ratio = exp(estimate), lower = exp(estimate - z95 * se),
               upper = exp(estimate + z95 * se), p_value = 2 * pnorm(-abs(estimate / se)))]

  period_or <- function(keys) {
    a <- as.numeric(names(b) %in% keys)
    est <- sum(a * b); se <- sqrt(drop(t(a) %*% V %*% a))
    data.table(odds_ratio = exp(est), lower = exp(est - z95 * se), upper = exp(est + z95 * se),
               p_value = 2 * pnorm(-abs(est / se)))
  }
  ors <- rbind(cbind(group = "cold", period_or("periodpost")),
               cbind(group = "bronch", period_or(c("periodpost", "diagnosisbronch:periodpost"))),
               cbind(group = "interaction", period_or("diagnosisbronch:periodpost")))

  rows_in_model <- fit$survey.design$variables$row_id
  influence <- attr(fit, "influence")
  se_of <- function(impact) {
    z <- model_design
    z$variables$impact <- impact / stacked$weight
    unname(SE(svytotal(~impact, z)))
  }
  impacts <- list(); diffs <- list(); out <- list()
  for (g in c("cold", "bronch")) {
    k <- keep & stacked$diagnosis == g
    grp <- d$variables[k, ]
    w <- grp$weight
    x_as <- function(p) {
      grp$period <- factor(p, levels = c("pre", "post"))
      model.matrix(delete.response(terms(fit)), grp, contrasts.arg = fit$contrasts, xlev = fit$xlevels)
    }
    x1 <- x_as("post"); x0 <- x_as("pre")
    p1 <- drop(plogis(x1 %*% b)); p0 <- drop(plogis(x0 %*% b))
    delta <- weighted.mean(p1 - p0, w)
    gradient <- colSums((x1 * (p1 * (1 - p1)) - x0 * (p0 * (1 - p0))) * w / sum(w))
    impact <- numeric(nrow(stacked))
    impact[rows_in_model] <- drop(influence %*% gradient)
    impact[k] <- impact[k] + w * (p1 - p0 - delta) / sum(w)
    impacts[[g]] <- impact; diffs[[g]] <- delta
    out[[g]] <- cbind(group = g, result_row(delta, se_of(impact), sum(k), proportion = FALSE))
  }
  out$did <- cbind(group = "cold minus bronch",
                   result_row(diffs$cold - diffs$bronch, se_of(impacts$cold - impacts$bronch), sum(keep),
                              proportion = FALSE))
  list(terms = terms, odds_ratios = ors, standardized = rbindlist(out), n = sum(keep),
       n_excluded_missing = sum(stacked$adult & stacked$domain & stacked$year %in% c(pre_years, post) & !complete))
}

model_main <- fit_model()
sample_counts <- rbind(sample_counts, data.table(
  measure = c("model_observations", "observations_excluded_missing_covariates"),
  value = c(model_main$n, model_main$n_excluded_missing)))

term_labels <- c(
  "(Intercept)" = "Intercept (odds)",
  "diagnosisbronch" = "Bronchitis vs cold or URI (2018-2019)",
  "periodpost" = "2021-2024 vs 2018-2019 (cold or URI)",
  "age" = "Age, per year",
  "sexFemale" = "Female vs male",
  "raceHispanic" = "Hispanic vs non-Hispanic White",
  "raceBlack, non-Hispanic" = "Non-Hispanic Black vs non-Hispanic White",
  "raceAsian, non-Hispanic" = "Non-Hispanic Asian vs non-Hispanic White",
  "raceOther or multiple races, non-Hispanic" = "Non-Hispanic other or multiple vs non-Hispanic White",
  "region_fMidwest" = "Midwest vs Northeast",
  "region_fSouth" = "South vs Northeast",
  "region_fWest" = "West vs Northeast",
  "insurance_fPublic only" = "Public only vs any private",
  "insurance_fUninsured" = "Uninsured vs any private",
  "diagnosisbronch:periodpost" = "Bronchitis x 2021-2024 (interaction)")
table_S4 <- model_main$terms[, .(term = term_labels[term], model_term = term, odds_ratio, lower, upper, p_value)]

# Average annual number acquiring an antibiotic (millions) ----
for (g in c("cold", "bronch")) {
  domain <- get(g); outcome <- py[[paste0(g, "_ab")]]
  for (p in c("pre", "post")) {
    yrs <- if (p == "pre") pre_years else post_years
    tt <- survey_totals(list(n = domain * outcome * (py$year %in% yrs)))
    est <- coef(tt) / length(yrs) / 1e6; se <- SE(tt) / length(yrs) / 1e6
    add_result("Text", "Average annual adults acquiring a linked antibiotic (millions)", g,
               cbind(period = p, result_row(unname(est), unname(se), proportion = FALSE)))
  }
}

# Linear trends ----
trend <- function(domain, outcome, years) {
  d <- design
  d$variables$y <- as.numeric(outcome)
  d$variables$keep <- domain & py$year %in% years
  fit <- svyglm(y ~ year, design = subset(d, keep), family = gaussian())
  result_row(unname(coef(fit)["year"]), unname(SE(fit)["year"]), sum(d$variables$keep), proportion = FALSE)
}
add_result("Text", "Trend 2018-2024 (all years)", "cold",   cbind(period = "2018-2024", trend(cold, py$cold_ab, 2018:2024)))
add_result("Text", "Trend 2018-2024 excluding 2020", "cold", cbind(period = "2018-2024 excl 2020", trend(cold, py$cold_ab, c(pre_years, post_years))))
add_result("Text", "Trend within 2021-2024", "cold",        cbind(period = "2021-2024", trend(cold, py$cold_ab, post_years)))
add_result("Text", "Trend 2018-2024 (all years)", "bronch", cbind(period = "2018-2024", trend(bronch, py$bronch_ab, 2018:2024)))

# Code-level contrasts ----
add_result("Text", "Change J00 minus change J06", "J00 minus J06",
           difference_in_differences(adult & py$J00_clinical, py$J00_ab, adult & py$J06_clinical, py$J06_ab))
add_result("Text", "Change J20 only minus change J40 present", "J20 only minus J40 present",
           difference_in_differences(adult & py$J20only_clinical, py$bronch_ab, adult & py$J40any_clinical, py$bronch_ab))

add_result("Text", "Share of cold/URI person-years with J00", "cold", compare_periods(cold, py$J00_clinical)[period != "post-pre"])
add_result("Text", "Share of bronchitis person-years coded J20 only", "bronch", compare_periods(bronch, py$J20only_clinical)[period != "post-pre"])

# Annual estimates (Table S5) ----
for (yr in study_years) {
  this_year <- py$year == yr
  for (g in c("cold", "bronch")) {
    domain <- get(g) & this_year
    tt <- survey_totals(list(y = domain * py[[paste0(g, "_ab")]], d = domain))
    persons <- sum(domain)
    add_result("Table S5", "Weighted adults (millions)", g,
               cbind(period = as.character(yr), result_row(coef(tt)[["d"]] / 1e6, SE(tt)[["d"]] / 1e6, persons, proportion = FALSE)))
    e <- ratio(tt, "y/d")
    add_result("Table S5", "Acquired a linked antibiotic", g,
               cbind(period = as.character(yr), result_row(e[1], e[2], persons, persons)))
  }
  domain <- bronch & this_year
  tt <- survey_totals(list(y = domain * py$J20only_clinical, d = domain))
  e <- ratio(tt, "y/d")
  add_result("Table S5", "Bronchitis person-years coded J20 only", "bronch",
             cbind(period = as.character(yr), result_row(e[1], e[2], sum(domain), sum(domain))))
}
