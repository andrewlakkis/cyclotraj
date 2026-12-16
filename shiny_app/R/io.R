# =============================================================================
# Data input helpers. Definitions only.
# =============================================================================

# Read an uploaded data file, dispatching on the ORIGINAL filename's extension.
# Supports CSV, TSV/TXT (delimiter auto-detected) and Excel (.xlsx/.xls). .rds is
# deliberately not accepted: readRDS() deserializes arbitrary R objects, which is
# unsafe for files uploaded to a public server. Returns a base data.frame with
# original names.
read_upload <- function(path, filename = path) {
  ext <- tolower(tools::file_ext(filename))
  df <- switch(ext,
    csv = , tsv = , txt =
      as.data.frame(data.table::fread(path, data.table = FALSE, check.names = FALSE)),
    xlsx = , xls =
      as.data.frame(readxl::read_excel(path)),
    stop(sprintf(
      "Unsupported file type '.%s'. Use csv, tsv, txt, xlsx, or xls.", ext))
  )
  if (!ncol(df)) stop("No columns were read from the file.")
  df
}

# Synonyms (lower case) for each field, in priority order.
COLUMN_SYNONYMS <- list(
  clone      = c("clone_id", "clone", "clonotype", "unit"),
  patient    = c("patient_alias", "patient", "patient_id", "subject", "donor"),
  treatment  = c("treatment", "arm", "group"),
  timepoint  = c("timepoint", "week", "time", "visit", "day"),
  count      = c("n", "count", "cells"),
  total      = c("n_tcells_tp", "total", "denominator", "n_total"),
  trajectory = c("k", "trajectory", "traj", "cluster", "group"),
  outcome    = c("y", "outcome", "value", "volume", "measurement")
)

# Guess the mapping from file column names to fields. Case-insensitive, by
# synonym priority. Returns a named list with NA where nothing matches (never
# falls back to the first column). A column is used for at most one field.
guess_columns <- function(names) {
  names <- as.character(names)
  low <- tolower(trimws(names))
  used <- character(0)
  out <- list()
  for (f in names(COLUMN_SYNONYMS)) {
    hit <- NA_character_
    for (s in COLUMN_SYNONYMS[[f]]) {
      i <- which(low == s & !names %in% used)
      if (length(i)) { hit <- names[i[1]]; break }
    }
    if (!is.na(hit)) used <- c(used, hit)
    out[[f]] <- hit
  }
  out
}

# Guess the time unit (a TIME_UNIT_CHOICES value) from the timepoint column's
# name: day or d -> days, week or wk -> weeks, month or mo -> months, otherwise
# weeks. Matched on the words of the name ("day", "days_post", "d", "study_wk").
guess_time_unit <- function(name) {
  n <- tolower(as.character(name %|0|% "")[1])
  if (is.na(n) || !nzchar(n)) return(DEFAULT_TIME_UNIT)
  words <- strsplit(gsub("([a-z])([0-9])|([0-9])([a-z])", "\\1\\3 \\2\\4", n), "[^a-z]+")[[1]]
  words <- words[nzchar(words)]
  has <- function(stems, exact) any(grepl(paste0("^(", paste(stems, collapse = "|"), ")"), words)) ||
    any(words %in% exact)
  if (has(c("week", "wk"), c("w", "wks"))) return("weeks")
  if (has(c("day"), c("d", "dpi", "days"))) return("days")
  if (has(c("month"), c("mo", "mos", "mon", "mth", "mths"))) return("months")
  DEFAULT_TIME_UNIT
}
