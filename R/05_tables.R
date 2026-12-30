group_domains <- list(cold = cold, bronch = bronch)
period_years  <- list(pre = pre_years, post = post_years)

domain_share <- function(domain, characteristic) {
  tt <- survey_totals(list(y = domain * characteristic, d = domain))
  e <- ratio(tt, "y/d")
  result_row(e[1], e[2], sum(domain), uniqueN(py$person_id[domain]))
}

# Table S1 ----
py[, age_group := cut(AGELAST, c(18, 35, 50, 65, Inf), right = FALSE,
                      labels = c("18-34 years", "35-49 years", "50-64 years", "65 years or older"))]
characteristics <- list(
  "Age group" = "age_group", "Sex" = "sex", "Race and ethnicity" = "race", "Census region" = "region_f",
  "Insurance coverage" = "insurance_f", "Highest degree" = "education",
  "Family income relative to poverty line" = "poverty_f")

s1 <- list()
for (g in names(group_domains)) for (p in names(period_years)) {
  domain <- group_domains[[g]] & py$year %in% period_years[[p]]
  tt <- survey_totals(list(y = domain * py$AGELAST, d = domain))
  e <- ratio(tt, "y/d")
  s1[[length(s1) + 1]] <- cbind(data.table(characteristic = "Age, mean, years", level = "", group = g, period = p),
                                result_row(e[1], e[2], sum(domain), proportion = FALSE))
  for (ch in names(characteristics)) {
    values <- py[[characteristics[[ch]]]]
    for (lv in levels(values)) {
      if (ch == "Sex" && lv == "Male") next
      s1[[length(s1) + 1]] <- cbind(data.table(characteristic = ch, level = lv, group = g, period = p),
                                    domain_share(domain, values %in% lv))
    }
  }
}
table_S1 <- rbindlist(s1)

# Table S3 ----
# Classes are not exclusive; lower limits are truncated at 0
s3 <- list()
for (g in names(group_domains)) for (p in names(period_years)) {
  domain <- group_domains[[g]] & py$year %in% period_years[[p]] & py[[paste0(g, "_ab")]]
  for (k in names(antibiotic_classes)) {
    r <- domain_share(domain, py[[paste0(g, "_class_", k)]])
    r[, lower := pmax(lower, 0)]
    s3[[length(s3) + 1]] <- cbind(data.table(class = k, group = g, period = p), r)
  }
}
table_S3 <- rbindlist(s3)

# Output files ----
all_results <- rbindlist(results, use.names = TRUE)

display <- function(est, lo, hi, imprecise = FALSE, scale = 100, digits = 1) {
  paste0(show_ci(est, lo, hi, scale, digits), ifelse(imprecise %in% TRUE, " (imprecise)", ""))
}
keep_cols <- c("estimate", "lower", "upper", "se", "p_value", "n", "imprecise")

table_1 <- all_results[table == "Table 1", c("row", "group", "period", keep_cols), with = FALSE]
table_1[, display := display(estimate, lower, upper, imprecise)]
or_rows <- model_main$odds_ratios[, .(row = c("Cold or URI (J00, J06)", "Bronchitis (J20, J40)",
                                              "Ratio of odds ratios, bronchitis to cold or URI"),
                                      group, period = "adjusted odds ratio", estimate = odds_ratio, lower, upper,
                                      se = NA_real_, p_value, n = model_main$n, imprecise = FALSE)]
or_rows[, display := display(estimate, lower, upper, scale = 1, digits = 2)]
table_1 <- rbind(table_1, or_rows)

table_S1[, display := ifelse(characteristic == "Age, mean, years",
                             display(estimate, lower, upper, scale = 1),
                             display(estimate, lower, upper, imprecise))]
table_S1 <- table_S1[, c("characteristic", "level", "group", "period", keep_cols, "display"), with = FALSE]

table_S2 <- all_results[table == "Table S2", c("row", "group", "period", keep_cols), with = FALSE]
table_S2[, display := display(estimate, lower, upper)]

table_S3[, display := display(estimate, lower, upper, imprecise)]
table_S3 <- table_S3[, c("class", "group", "period", keep_cols, "display"), with = FALSE]

table_S4[, display := display(odds_ratio, lower, upper, scale = 1, digits = 2)]
setnames(table_S4, "odds_ratio", "estimate")

table_S5 <- all_results[table == "Table S5", .(row, group, year = period, estimate, lower, upper, se, n, imprecise)]
table_S5[, display := ifelse(grepl("millions", row), display(estimate, lower, upper, scale = 1, digits = 2),
                             display(estimate, lower, upper, imprecise))]

text_results <- all_results[table == "Text", c("row", "group", "period", keep_cols), with = FALSE]
text_results[, display := ifelse(grepl("millions", row), display(estimate, lower, upper, scale = 1, digits = 2),
                                 display(estimate, lower, upper))]

counts <- rbind(sample_counts, event_counts)

fwrite(table_1,  file.path(output_dir, "table_1.csv"))
fwrite(table_S1, file.path(output_dir, "table_S1_characteristics.csv"))
fwrite(table_S2, file.path(output_dir, "table_S2_sensitivity.csv"))
fwrite(table_S3, file.path(output_dir, "table_S3_antibiotic_classes.csv"))
fwrite(table_S4, file.path(output_dir, "table_S4_model_terms.csv"))
fwrite(table_S5, file.path(output_dir, "table_S5_annual.csv"))
fwrite(text_results, file.path(output_dir, "text_estimates.csv"))
fwrite(counts,   file.path(output_dir, "sample_and_event_counts.csv"))
message("Results written to the output/ folder.")
