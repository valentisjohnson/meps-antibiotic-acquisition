# Packages ----

suppressPackageStartupMessages({
  library(data.table)
  library(haven)
  library(survey)
})

options(survey.lonely.psu = "fail")

# Study periods ----
study_years  <- 2018:2024
pre_years    <- 2018:2019
post_years   <- 2021:2024

# Condition groups (ICD-10-CM) ----
condition_codes <- list(
  cold   = c("J00", "J06"),
  bronch = c("J20", "J40"),
  J00 = "J00", J06 = "J06", J20 = "J20", J40 = "J40",
  # chronic lower respiratory
  J42_J45 = c("J42", "J43", "J44", "J45")
)

# Diagnoses for which an antibiotic can be appropriate
specified_codes <- c("J01", "J32",                                # sinusitis
                     "J12", "J13", "J14", "J15", "J16", "J17", "J18",  # pneumonia
                     "J09", "J10", "J11",                         # influenza
                     "J02", "J03",                                # pharyngitis, tonsillitis
                     "H65", "H66", "H67",                         # otitis media
                     "J44")                                       # COPD

# Antibiotic definition (Multum Lexicon) ----
# Category 1 (anti-infectives) with one of these subclasses in any class path:
# 8 carbapenems, 9 cephalosporins, 11 macrolides, 12 miscellaneous, 13 penicillins,
# 14 quinolones, 15 sulfonamides, 16 tetracyclines, 17 urinary anti-infectives,
# 18 aminoglycosides, 240 lincomycins, 406 glycopeptides, 486 oxazolidinones,
# 499 carbapenem combinations, 523 monobactams, 524 monobactam combinations.
# Fills with masked classes (TC1S1 = -15) have no subclass and are not counted.
antibiotic_subclasses <- c(8, 9, 11:18, 240, 406, 486, 499, 523, 524)

# Local dosage forms are excluded; fills with no recorded form are kept
local_form_pattern <- "OPHTH|(^| )OTIC|OINT|CREAM|TOPIC|VAGIN|NEBUL|INHAL|(^| )GEL|(^| )LOTION|(^| )DROPS|(^| )NASAL"

antibiotic_classes <- c(macrolides = 11, penicillins = 13, tetracyclines = 16,
                        cephalosporins = 9, quinolones = 14)

# MEPS precision rule ----
min_persons <- 60
max_rse     <- 0.30

z95 <- qnorm(0.975)

# Folders ----
data_dir   <- "data"
output_dir <- "output"
dir.create(data_dir, showWarnings = FALSE)
dir.create(output_dir, showWarnings = FALSE)

# Read MEPS files ----
read_meps <- function(file_id, columns, optional = character()) {
  zip_path <- file.path(data_dir, paste0(file_id, "dta.zip"))
  if (!file.exists(zip_path)) stop("File not found: ", zip_path, ". Run R/01_download_data.R first.")
  inside <- unzip(zip_path, list = TRUE)$Name
  dta <- inside[grepl("\\.dta$", inside, ignore.case = TRUE) & !grepl("__MACOSX", inside)]
  if (length(dta) != 1) stop("Expected one .dta file inside ", zip_path)
  tmp <- tempfile("meps_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  unzip(zip_path, files = dta, exdir = tmp)
  x <- read_dta(file.path(tmp, dta), col_select = tidyselect::any_of(c(columns, optional)))
  x <- as.data.table(zap_labels(zap_formats(x)))
  missing_cols <- setdiff(columns, names(x))
  if (length(missing_cols) > 0) stop("Columns not found in ", file_id, ": ", paste(missing_cols, collapse = ", "))
  x
}

meps_files <- fread("meps_files.csv", colClasses = "character")
file_id <- function(file_year, type) {
  id <- meps_files[year == as.character(file_year) & file_type == type, file_id]
  if (length(id) != 1) stop("No file listed for ", type, " ", file_year)
  id
}

# Survey estimates ----
# Subgroups are domains (0/1) of the full 2018-2024 design, as MEPS recommends.
# Totals are estimated jointly, so their covariances are available.
survey_totals <- function(columns) {
  d <- design
  for (nm in names(columns)) d$variables[[nm]] <- as.numeric(columns[[nm]])
  svytotal(reformulate(names(columns)), d)
}

ratio <- function(totals, expression) {
  z <- svycontrast(totals, parse(text = expression)[[1]])
  c(estimate = unname(coef(z)), se = unname(SE(z)))
}

result_row <- function(estimate, se, n = NA, persons = NA, proportion = TRUE) {
  estimate <- as.numeric(estimate); se <- as.numeric(se)
  rse <- if (proportion && estimate > 0) se / estimate else NA
  flag <- proportion && ((!is.na(persons) && persons < min_persons) || (!is.na(rse) && rse >= max_rse))
  data.table(estimate = estimate, lower = estimate - z95 * se, upper = estimate + z95 * se,
             se = se, p_value = if (proportion) NA_real_ else 2 * pnorm(-abs(estimate / se)), n = n,
             rse = rse, imprecise = flag)
}

compare_periods <- function(domain, outcome, pre = pre_years, post = post_years) {
  in_pre  <- domain & py$year %in% pre
  in_post <- domain & py$year %in% post
  tt <- survey_totals(list(y_pre = in_pre * outcome, d_pre = in_pre,
                           y_post = in_post * outcome, d_post = in_post))
  e_pre  <- ratio(tt, "y_pre/d_pre")
  e_post <- ratio(tt, "y_post/d_post")
  e_diff <- ratio(tt, "y_post/d_post - y_pre/d_pre")
  rbind(
    cbind(period = "pre",       result_row(e_pre[1],  e_pre[2],  sum(in_pre),  uniqueN(py$person_id[in_pre]))),
    cbind(period = "post",      result_row(e_post[1], e_post[2], sum(in_post), uniqueN(py$person_id[in_post]))),
    cbind(period = "post-pre",  result_row(e_diff[1], e_diff[2], sum(in_pre) + sum(in_post), proportion = FALSE))
  )
}

# Difference in change; both changes are estimated jointly
difference_in_differences <- function(domain1, outcome1, domain2, outcome2,
                                      pre = pre_years, post = post_years) {
  p1 <- domain1 & py$year %in% pre;  q1 <- domain1 & py$year %in% post
  p2 <- domain2 & py$year %in% pre;  q2 <- domain2 & py$year %in% post
  tt <- survey_totals(list(a1 = p1 * outcome1, b1 = p1, c1 = q1 * outcome1, d1 = q1,
                           a2 = p2 * outcome2, b2 = p2, c2 = q2 * outcome2, d2 = q2))
  e <- ratio(tt, "(c1/d1 - a1/b1) - (c2/d2 - a2/b2)")
  cbind(period = "post-pre", result_row(e[1], e[2], sum(p1 | q1 | p2 | q2), proportion = FALSE))
}

# Later period reweighted to the 2018-2019 code mix. The mix is estimated in the
# same step, so its uncertainty is included.
standardized_change <- function(stratum1, stratum2, outcome) {
  a <- stratum1 & py$year %in% pre_years;  b <- stratum2 & py$year %in% pre_years
  c <- stratum1 & py$year %in% post_years; d <- stratum2 & py$year %in% post_years
  tt <- survey_totals(list(n11 = a * outcome, d11 = a, n12 = b * outcome, d12 = b,
                           n21 = c * outcome, d21 = c, n22 = d * outcome, d22 = d))
  mix_post <- "(d11/(d11+d12))*(n21/d21) + (d12/(d11+d12))*(n22/d22)"
  pre_prop <- "(n11+n12)/(d11+d12)"
  level  <- ratio(tt, mix_post)
  change <- ratio(tt, paste0(mix_post, " - ", pre_prop))
  list(level = result_row(level[1], level[2]),
       change = result_row(change[1], change[2], proportion = FALSE))
}

show_ci <- function(est, lo, hi, scale = 100, digits = 1) {
  f <- function(x) {
    x <- scale * x
    d <- ifelse(!is.na(x) & x != 0 & abs(x) < 0.5 * 10^-digits, digits + 1, digits)
    sprintf("%.*f", as.integer(d), x)
  }
  paste0(f(est), " (", f(lo), " to ", f(hi), ")")
}
