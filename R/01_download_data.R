options(timeout = max(1800, getOption("timeout")))

for (i in seq_len(nrow(meps_files))) {
  f <- meps_files[i]
  destination <- file.path(data_dir, paste0(f$file_id, "dta.zip"))

  if (file.exists(destination)) {
    ok <- !inherits(try(unzip(destination, list = TRUE), silent = TRUE), "try-error")
    if (ok) next
    message("Existing file is incomplete and will be downloaded again: ", destination)
    file.remove(destination)
  }

  message(sprintf("Downloading %s %s (%s) ...", f$year, f$file_type, f$hc_number))
  partial <- paste0(destination, ".part")
  status <- tryCatch(
    download.file(f$url, partial, mode = "wb", quiet = TRUE),
    error = function(e) e, warning = function(w) w
  )
  failed <- inherits(status, "condition") || !identical(status, 0L) || !file.exists(partial) ||
    inherits(try(unzip(partial, list = TRUE), silent = TRUE), "try-error")
  if (failed) {
    if (file.exists(partial)) file.remove(partial)
    stop("\nThe download of ", f$url, " failed.\n",
         "Check the internet connection and run run_all.R again (files already downloaded are kept).\n",
         "If the problem persists, download the Stata (.dta) zip for ", f$hc_number,
         " by hand from https://meps.ahrq.gov and save it as ", destination, ".",
         call. = FALSE)
  }
  file.rename(partial, destination)
}

message("All ", nrow(meps_files), " MEPS files are in the data/ folder.")
