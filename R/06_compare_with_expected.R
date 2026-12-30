tolerance <- 1e-6   # relative; absolute for values below 1

expected_files <- list.files("expected_output", pattern = "\\.csv$")
differences <- character()

for (f in expected_files) {
  new_file <- file.path(output_dir, f)
  if (!file.exists(new_file)) { differences <- c(differences, paste0(f, ": file was not written")); next }
  old <- fread(file.path("expected_output", f))
  new <- fread(new_file)
  if (!identical(dim(old), dim(new)) || !identical(names(old), names(new))) {
    differences <- c(differences, paste0(f, ": different rows or columns")); next
  }
  for (col in setdiff(names(old), "display")) {
    a <- old[[col]]; b <- new[[col]]
    if (is.numeric(a) && is.numeric(b)) {
      bad <- (is.na(a) != is.na(b)) | (!is.na(a) & !is.na(b) & abs(a - b) > tolerance * pmax(1, abs(a)))
    } else {
      bad <- as.character(a) != as.character(b) | (is.na(a) != is.na(b))
      bad[is.na(bad)] <- FALSE
    }
    for (i in which(bad)) {
      differences <- c(differences, sprintf("%s, row %d, column %s: expected %s, got %s",
                                            f, i, col, format(a[i], digits = 8), format(b[i], digits = 8)))
    }
  }
}

cat("\n")
if (length(expected_files) == 0) {
  cat("No files found in expected_output/, so no comparison was made.\n")
} else if (length(differences) == 0) {
  cat("All results match the published values.\n")
} else {
  cat("Differences from the published values:\n")
  cat(paste0("  ", head(differences, 50)), sep = "\n")
  if (length(differences) > 50) cat("  ... and", length(differences) - 50, "more\n")
}
