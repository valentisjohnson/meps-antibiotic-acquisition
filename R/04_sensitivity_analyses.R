sensitivity_row <- function(label, cold_domain = cold, bronch_domain = bronch,
                            cold_outcome = py$cold_ab, bronch_outcome = py$bronch_ab,
                            pre = pre_years, post = post_years) {
  c1 <- compare_periods(cold_domain, cold_outcome, pre, post)
  b1 <- compare_periods(bronch_domain, bronch_outcome, pre, post)
  dd <- difference_in_differences(cold_domain, cold_outcome, bronch_domain, bronch_outcome, pre, post)
  add_result("Table S2", label, "cold", c1)
  add_result("Table S2", label, "bronch", b1)
  add_result("Table S2", label, "cold minus bronch", dd)
}

# Primary ----
sensitivity_row("Primary analysis")

# Comparison years ----
sensitivity_row("2018-2019 vs 2021-2022", post = 2021:2022)
sensitivity_row("2018-2019 vs 2023-2024", post = 2023:2024)
sensitivity_row("2020 added to the earlier period", pre = 2018:2020)
sensitivity_row("2020 added to the later period", post = 2020:2024)
sensitivity_row("2021 excluded from the later period", post = 2022:2024)

# Encounter definition ----
sensitivity_row("Office-based or outpatient encounters only",
                cold_domain = adult & py$cold_ambulatory, bronch_domain = adult & py$bronch_ambulatory,
                cold_outcome = py$cold_ab_amb, bronch_outcome = py$bronch_ab_amb)

# The telehealth flag is incomplete in 2020, so this applies from 2021
not_tele_only <- function(group) !(py$year >= 2021) | py[[paste0(group, "_in_person")]]
sensitivity_row("Excluding person-years with telehealth encounters only (2021-2024)",
                cold_domain = cold & not_tele_only("cold"), bronch_domain = bronch & not_tele_only("bronch"))

# Antibiotic linked to any record of the condition
sensitivity_row("Condition linked to any event, including a prescription only",
                cold_domain = adult & py$cold_any_link, bronch_domain = adult & py$bronch_any_link,
                cold_outcome = py$cold_ab_any, bronch_outcome = py$bronch_ab_any)

sensitivity_row("Any condition record, no event link required",
                cold_domain = adult & py$cold_reported, bronch_domain = adult & py$bronch_reported,
                cold_outcome = py$cold_ab_any, bronch_outcome = py$bronch_ab_any)

# Other diagnoses ----
sensitivity_row("Excluding person-years that also reported a specified diagnosis",
                cold_domain = cold & !py$specified_reported, bronch_domain = bronch & !py$specified_reported)
sensitivity_row("Excluding person-years with an encounter for a specified diagnosis",
                cold_domain = cold & !py$specified_clinical, bronch_domain = bronch & !py$specified_clinical)
sensitivity_row("Not counting antibiotic events also linked to a specified diagnosis",
                cold_outcome = py$cold_ab_not_specified, bronch_outcome = py$bronch_ab_not_specified)
sensitivity_row("Not counting antibiotic events also linked to any other condition record",
                cold_outcome = py$cold_ab_not_other, bronch_outcome = py$bronch_ab_not_other)

add_result("Table S2", "Bronchitis: excluding person-years with treated J42-J45", "bronch",
           compare_periods(bronch & !py$J42_J45_clinical, py$bronch_ab))

# Code-mix standardization ----
std_bronch <- standardized_change(adult & py$J20only_clinical, adult & py$J40any_clinical, py$bronch_ab)
std_cold   <- standardized_change(adult & py$J00only_clinical, adult & py$J06any_clinical, py$cold_ab)
add_result("Table S2", "Bronchitis: later period standardized to the 2018-2019 code mix", "bronch",
           cbind(period = "post-pre", std_bronch$change))
add_result("Table S2", "Cold or URI: later period standardized to the 2018-2019 code mix", "cold",
           cbind(period = "post-pre", std_cold$change))
add_result("Text", "Bronchitis 2021-2024 standardized to the 2018-2019 code mix", "bronch",
           cbind(period = "post", std_bronch$level))

# Antibiotic definition ----
sensitivity_row("First Multum subclass field only (omits doxycycline)",
                cold_outcome = py$cold_ab_first, bronch_outcome = py$bronch_ab_first)

# Adjusted model ----
model_edu  <- fit_model(extra = c("education", "poverty_f"))
model_resp <- fit_model(extra = c("education", "poverty_f", "respiratory_history"))
for (m in list(list("Adjusted: age, sex, race and ethnicity, region, insurance", model_main),
               list("Adjusted: additionally education and poverty category", model_edu),
               list("Adjusted: additionally a history of asthma, emphysema or chronic bronchitis", model_resp))) {
  s <- m[[2]]$standardized
  for (i in seq_len(nrow(s)))
    add_result("Table S2", m[[1]], s$group[i], cbind(period = "post-pre", s[i, -1]))
}

# Antibiotic events ----
# An event is a unique LINKIDX within a year
eligible <- py[adult & in_period, .(DUPERSID, PANEL, year)]
ev <- antibiotic_events[eligible, on = .(DUPERSID, PANEL, year), nomatch = NULL]
event_counts <- data.table(
  measure = c("antibiotic_events", "events_also_linked_to_specified_diagnosis",
              "percent_events_also_linked_to_specified_diagnosis", "antibiotic_fills"),
  value = c(nrow(ev), sum(ev$n_specified > 0), 100 * mean(ev$n_specified > 0), sum(ev$antibiotic_fills)))
