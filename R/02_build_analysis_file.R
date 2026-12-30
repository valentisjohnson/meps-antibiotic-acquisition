# One row per person-year with a positive weight, 2018-2024.
#
# MEPS links within a year:
#   condition (CONDIDX) -> CLNK file -> event (EVNTIDX)
#   event types: 1 office-based, 2 outpatient, 3 emergency, 4 inpatient, 8 medicine
#   LINKIDX in the medicines file equals EVNTIDX

all_study_codes <- unique(c(unlist(condition_codes), specified_codes))
tc_columns <- paste0(rep(paste0("TC", 1:3), each = 4), rep(c("", "S1", "S2", "S3"), 3))

in_subclass <- function(rx, codes) {
  Reduce(`|`, lapply(1:3, function(j) {
    category <- paste0("TC", j)
    subclass_cols <- intersect(paste0(category, "S", 1:3), names(rx))
    rx[[category]] %in% 1 & Reduce(`|`, lapply(subclass_cols, function(k) rx[[k]] %in% codes))
  }))
}

# Pooled strata and PSUs (HC-036) ----
variance_ids <- read_meps("h36u24", c("DUPERSID", "PANEL", "STRA9624", "PSU9624"))
stopifnot(!anyDuplicated(variance_ids, by = c("DUPERSID", "PANEL")))

# Build one year ----
build_year <- function(yr) {
  message("Building analysis file for ", yr, " ...")
  yy <- sprintf("%02d", yr %% 100)

  # Persons ----
  # AGELAST: age at the last round in which age was recorded
  annual <- paste0(c("PERWT", "REGION", "INSCOV", "POVCAT"), yy, c("F", "", "", ""))
  persons <- read_meps(file_id(yr, "FYC"), c("DUPERSID", "PANEL", "AGELAST", "SEX", "RACETHX",
                                             "HIDEG", "ASTHDX", "EMPHDX", "CHBRON31", annual))
  setnames(persons, annual, c("weight", "region", "insurance", "poverty"))
  persons <- persons[weight > 0]
  persons <- variance_ids[persons, on = .(DUPERSID, PANEL)]
  stopifnot(!anyNA(persons$STRA9624), !anyNA(persons$PSU9624))

  # Conditions ----
  conditions <- read_meps(file_id(yr, "COND"), c("DUPERSID", "PANEL", "CONDIDX", "ICD10CDX"))
  conditions <- conditions[ICD10CDX %in% all_study_codes]

  # Condition-event links ----
  links_all <- read_meps(file_id(yr, "CLNK"), c("DUPERSID", "PANEL", "CONDIDX", "EVNTIDX", "EVENTYPE"))
  links_all <- unique(links_all)
  links <- links_all[conditions, on = .(DUPERSID, PANEL, CONDIDX), nomatch = NULL]

  # Telehealth (flag is incomplete in 2020) ----
  links[, telehealth := FALSE]
  if (yr >= 2021) {
    for (type in c("OB", "OP")) {
      visits <- read_meps(file_id(yr, type), c("DUPERSID", "PANEL", "EVNTIDX", "TELEHEALTHFLAG"))
      event_type <- if (type == "OB") 1 else 2
      links[visits[TELEHEALTHFLAG == 1], on = .(DUPERSID, PANEL, EVNTIDX),
            telehealth := telehealth | EVENTYPE == event_type]
    }
  }

  # Antibiotic fills ----
  rx <- read_meps(file_id(yr, "RX"), c("DUPERSID", "PANEL", "LINKIDX", "RXRECIDX", "RXFORM", "TC1", "TC1S1"),
                  optional = tc_columns)
  local_form <- grepl(local_form_pattern, toupper(rx$RXFORM))
  rx[, antibiotic := in_subclass(rx, antibiotic_subclasses) & !local_form]
  # First class field only; misses doxycycline, which is classed in a later field
  rx[, antibiotic_first := TC1 %in% 1 & TC1S1 %in% antibiotic_subclasses & !local_form]
  for (k in names(antibiotic_classes)) {
    set(rx, j = paste0("class_", k), value = in_subclass(rx, antibiotic_classes[[k]]) & !local_form)
  }

  class_cols <- paste0("class_", names(antibiotic_classes))
  rx_events <- rx[, c(list(antibiotic = any(antibiotic), antibiotic_first = any(antibiotic_first),
                           antibiotic_fills = sum(antibiotic)),
                      lapply(.SD, any)), by = .(DUPERSID, PANEL, LINKIDX), .SDcols = class_cols]

  all_codes <- read_meps(file_id(yr, "COND"), c("DUPERSID", "PANEL", "CONDIDX", "ICD10CDX"))
  event_context <- all_codes[links_all[EVENTYPE == 8], on = .(DUPERSID, PANEL, CONDIDX)]
  event_context <- event_context[, .(n_conditions = uniqueN(CONDIDX),
                                     n_specified = uniqueN(CONDIDX[ICD10CDX %in% specified_codes])),
                                 by = .(DUPERSID, PANEL, EVNTIDX)]
  rx_events <- event_context[rx_events, on = .(DUPERSID, PANEL, EVNTIDX = LINKIDX)]

  links <- rx_events[links, on = .(DUPERSID, PANEL, EVNTIDX)]
  flag_cols <- c("antibiotic", "antibiotic_first", class_cols)
  for (v in flag_cols) set(links, which(is.na(links[[v]]) | links$EVENTYPE != 8), v, FALSE)
  links[, antibiotic_not_specified := antibiotic & n_specified %in% 0]
  links[, antibiotic_not_other     := antibiotic & n_conditions %in% 1]

  # Condition records ----
  # clinical: linked to event types 1-4 (main sample)
  per_condition <- links[, c(list(
      any_link   = TRUE,
      clinical   = any(EVENTYPE %in% 1:4),
      ambulatory = any(EVENTYPE %in% 1:2),
      in_person  = any(EVENTYPE %in% 1:4 & !telehealth)),
    lapply(.SD, any)),
    by = .(DUPERSID, PANEL, CONDIDX), .SDcols = c(flag_cols, "antibiotic_not_specified", "antibiotic_not_other")]
  per_condition <- per_condition[conditions, on = .(DUPERSID, PANEL, CONDIDX)]
  for (v in setdiff(names(per_condition), c("DUPERSID", "PANEL", "CONDIDX", "ICD10CDX")))
    set(per_condition, which(is.na(per_condition[[v]])), v, FALSE)

  # Person-years by condition group ----
  # ab: antibiotic linked to a condition record with a clinical encounter
  for (g in names(condition_codes)) {
    z <- per_condition[ICD10CDX %in% condition_codes[[g]], c(list(
        reported   = TRUE,
        any_link   = any(any_link),
        clinical   = any(clinical),
        ambulatory = any(ambulatory),
        in_person  = any(in_person),
        ab         = any(clinical & antibiotic),
        ab_any     = any(antibiotic),
        ab_amb     = any(ambulatory & antibiotic),
        ab_first   = any(clinical & antibiotic_first),
        ab_not_specified = any(clinical & antibiotic_not_specified),
        ab_not_other     = any(clinical & antibiotic_not_other)),
      lapply(.SD, function(x) any(clinical & x))),
      by = .(DUPERSID, PANEL), .SDcols = class_cols]
    setnames(z, -(1:2), paste(g, names(z)[-(1:2)], sep = "_"))
    persons <- z[persons, on = .(DUPERSID, PANEL)]
  }
  z <- per_condition[ICD10CDX %in% specified_codes,
                     .(specified_reported = TRUE, specified_clinical = any(clinical)), by = .(DUPERSID, PANEL)]
  persons <- z[persons, on = .(DUPERSID, PANEL)]
  flag_names <- setdiff(names(persons), c("DUPERSID", "PANEL", "STRA9624", "PSU9624", "AGELAST", "SEX",
                                          "RACETHX", "HIDEG", "ASTHDX", "EMPHDX", "CHBRON31",
                                          "weight", "region", "insurance", "poverty"))
  for (v in flag_names) set(persons, which(is.na(persons[[v]])), v, FALSE)
  persons[, year := yr]

  # Antibiotic events ----
  study4 <- unlist(condition_codes[c("cold", "bronch")])
  clinical_conditions <- per_condition[clinical & ICD10CDX %in% study4, .(DUPERSID, PANEL, CONDIDX)]
  events <- unique(links[clinical_conditions, on = .(DUPERSID, PANEL, CONDIDX), nomatch = NULL][
    antibiotic == TRUE, .(DUPERSID, PANEL, EVNTIDX, antibiotic_fills, n_specified)])
  events[, year := yr]

  list(persons = persons, events = events)
}

# Combine years ----
built <- lapply(study_years, build_year)
py <- rbindlist(lapply(built, `[[`, "persons"), use.names = TRUE)
antibiotic_events <- rbindlist(lapply(built, `[[`, "events"), use.names = TRUE)
rm(built)

# Analysis variables ----
py[, `:=`(
  person_id = DUPERSID,
  adult     = AGELAST >= 18,
  age       = AGELAST,
  in_period = year %in% c(pre_years, post_years)
)]
py[, `:=`(
  sex       = factor(SEX, levels = 1:2, labels = c("Male", "Female")),
  race      = factor(RACETHX, levels = c(2, 1, 3, 4, 5),
                     labels = c("White, non-Hispanic", "Hispanic", "Black, non-Hispanic",
                                "Asian, non-Hispanic", "Other or multiple races, non-Hispanic")),
  region_f  = factor(region, levels = 1:4, labels = c("Northeast", "Midwest", "South", "West")),
  insurance_f = factor(insurance, levels = 1:3, labels = c("Any private", "Public only", "Uninsured")),
  education = factor(fcase(HIDEG == 1, "No degree",
                           HIDEG %in% 2:3, "GED or high school diploma",
                           HIDEG == 7, "Other degree",
                           HIDEG %in% 4:6, "Bachelor's degree or higher"),
                     levels = c("GED or high school diploma", "No degree", "Other degree",
                                "Bachelor's degree or higher")),
  poverty_f = factor(poverty, levels = c(5, 1:4),
                     labels = c("High income", "Poor or negative", "Near poor", "Low income", "Middle income")),
  respiratory_history = factor(fcase(ASTHDX == 1 | EMPHDX == 1 | CHBRON31 == 1, "Yes",
                                     ASTHDX == 2 & EMPHDX == 2 & CHBRON31 == 2, "No"),
                               levels = c("No", "Yes"))
)]
# Person-years with both codes count as J40 (or J06)
py[, `:=`(J20only_clinical = bronch_clinical & !J40_clinical,
          J40any_clinical  = bronch_clinical & J40_clinical,
          J00only_clinical = cold_clinical & !J06_clinical,
          J06any_clinical  = cold_clinical & J06_clinical)]

saveRDS(list(py = py, antibiotic_events = antibiotic_events), file.path(data_dir, "analysis_file.rds"))
message("Analysis file: ", nrow(py), " person-years with a positive weight.")
