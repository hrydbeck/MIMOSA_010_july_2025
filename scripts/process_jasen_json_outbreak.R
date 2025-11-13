#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(rjson)
  # load only the specific tidy packages we need to avoid requiring the full 'tidyverse' meta-package
  library(readr)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(lubridate)
})

# Ensure a timezone is defined (prevents attempting to call systemd timedatectl on
# environments without systemd such as WSL or some containers)
if (is.na(Sys.getenv('TZ')) || Sys.getenv('TZ') == "") {
  Sys.setenv(TZ = 'UTC')
  cat('ℹ️ TZ not set - defaulting to UTC\n')
} else {
  cat(sprintf('ℹ️ TZ is %s\n', Sys.getenv('TZ')))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript process_jasen_json_outbreak.R <results_base> <update_label> <file1> [file2 ...]")
}

results_base <- args[1]
update_label <- args[2]
files <- args[-c(1,2)]

if (length(files) == 0) {
  cat("⚠️ No JSON files passed. Exiting.\n")
  quit(status = 0)
}

date_str <- format(Sys.Date(), "%Y-%m-%d")

# Extract organism name from update_label (e.g., "saureus_20251112_143022" -> "saureus")
# The update_label format is: organism_YYYYMMDD_HHMMSS
organism_name <- sub("_\\d{8}_\\d{6}$", "", update_label)

# Use organism name for sub_name (for backward compatibility)
sub_name <- organism_name

# Create output folder using organism name
output_folder <- file.path(results_base, organism_name)
if (!dir.exists(output_folder)) dir.create(output_folder, recursive = TRUE)

# Determine next sequence number for today for this sub
existing <- list.files(output_folder, pattern = paste0("^cgmlst\\.profile\\.", sub_name, "_", date_str, "_\\d+$"))
# Fallback counting if pattern matching failed
if (is.null(existing)) existing <- character(0)
seq_num <- length(existing) + 1

# New naming: cgmlst.profile.<sub>_<YYYY-MM-DD>_<n>
output_path_profile <- file.path(output_folder, paste0("cgmlst.profile.", sub_name, "_", date_str, "_", seq_num))
output_path_meta <- file.path(output_folder, paste0("metadata.tsv.", sub_name, "_", date_str, "_", seq_num))

cat("📤 Output folder:", output_folder, "\n")
cat("📝 profile:", output_path_profile, "\n")
cat("📝 metadata:", output_path_meta, "\n")

# Read and parse JSONs
list_of_dfs <- vector("list", length(files))
list_of_row_names <- vector("list", length(files))

for (i in seq_along(files)) {
  f <- files[i]
  my.JSON <- fromJSON(file = f)

  # Extract allele data and identifiers (best-effort, following provided structure)
  # typing_result may be a list of entries; find any element that contains result$alleles
  alleles <- tibble()
  if (!is.null(my.JSON$typing_result) && length(my.JSON$typing_result) > 0) {
    # Prefer cgmlst typing results (many allele columns). Fall back to any alleles (e.g., mlst).
    # First pass: find explicit cgmlst entry
    for (entry in my.JSON$typing_result) {
      try({
        etype <- entry[["type"]]
      }, silent = TRUE)
      if (!is.null(entry[["type"]]) && tolower(entry[["type"]]) == "cgmlst") {
        a <- tryCatch(entry[["result"]][["alleles"]], error = function(e) NULL)
        if (!is.null(a) && length(a) > 0) {
          alleles <- as_tibble_row(unlist(a))
          break
        }
      }
      if (!is.null(entry[["software"]]) && grepl("chewbbaca|cgmlst|chew", tolower(as.character(entry[["software"]])))) {
        a <- tryCatch(entry[["result"]][["alleles"]], error = function(e) NULL)
        if (!is.null(a) && length(a) > 0) {
          alleles <- as_tibble_row(unlist(a))
          break
        }
      }
    }
    # Second pass: if not found, take any alleles present (e.g., MLST)
    if (ncol(alleles) == 0) {
      for (entry in my.JSON$typing_result) {
        a <- tryCatch(entry[["result"]][["alleles"]], error = function(e) NULL)
        if (!is.null(a) && length(a) > 0) {
          alleles <- as_tibble_row(unlist(a))
          break
        }
      }
    }
  }
  list_of_dfs[[i]] <- alleles

  # Extract sample identifier (try several common places, fallback to filename)
  jasenid <- tryCatch({
    if (!is.null(my.JSON$jasenid)) return(as.character(my.JSON$jasenid))
    if (!is.null(my.JSON$sample)) return(as.character(my.JSON$sample))
    if (!is.null(my.JSON[[1]]$jasenid)) return(as.character(my.JSON[[1]]$jasenid))
    NULL
  }, error = function(e) NULL)
  if (is.null(jasenid) || jasenid == "") jasenid <- tools::file_path_sans_ext(basename(f))
  rn <- tibble(jasenid = jasenid)
  list_of_row_names[[i]] <- rn

  cat(sprintf("🔎 Processed file: %s -> jasenid=%s\n", f, jasenid))
  if (ncol(alleles) == 0) {
    cat("   ⚠️ No alleles found in this file. Available top-level keys:", paste(names(my.JSON), collapse=", "), "\n")
    if (!is.null(my.JSON$typing_result)) {
      cat(sprintf("   typing_result has %d entries.\n", length(my.JSON$typing_result)))
    }
  } else {
    cat(sprintf("   ✅ Extracted %d allele calls (showing up to 10): %s\n", ncol(alleles), paste(names(alleles)[1:min(10, ncol(alleles))], collapse=", ")))
  }
}

df <- bind_rows(list_of_dfs)
rownames <- bind_rows(list_of_row_names)
if (ncol(rownames) >= 1) names(rownames) <- "jasenid"

if (nrow(df) == 0) {
  cat("⚠️ No allele data extracted. Writing empty profile and exiting.\n")
  write_tsv(tibble(), output_path_profile)
  write_tsv(tibble(), output_path_meta)
  quit(status = 0)
}

df2 <- cbind(rownames, df) %>% as_tibble()

replace_codes <- c("ASM","EXC","INF","LNF","PLNF","PLOT3","PLOT5","LOTC",
                   "NIPH","NIPHEM","PAMA","ALM")

# Ensure jasenid is first, all allele columns follow in sorted order for stable output
allele_cols <- setdiff(names(df2), "jasenid")
allele_cols_sorted <- sort(allele_cols)

# Convert allele columns to character, replace known missing codes and NA with "0"
df2_clean <- df2 %>%
  mutate(across(all_of(allele_cols_sorted), ~ as.character(.))) %>%
  mutate(across(all_of(allele_cols_sorted), ~replace(., . %in% replace_codes, "0"))) %>%
  mutate(across(all_of(allele_cols_sorted), ~replace_na(., "0")))

df3 <- df2_clean %>% select(jasenid, all_of(allele_cols_sorted))

write_tsv(df3, output_path_profile)
cat("✅ cgMLST profile written:\n -", output_path_profile, "\n")

# Create enhanced metadata with more realistic data distribution for MIMOSA
mimosa_regions <- c("Region Blekinge", "Region Dalarna", "Region Gotland", "Region Gävleborg", 
                   "Region Halland", "Region Jämtland Härjedalen", "Region Jönköping", 
                   "Region Kalmar", "Region Kronoberg", "Region Norrbotten", "Region Skåne", 
                   "Region Stockholm", "Region Sörmland", "Region Uppsala", "Region Värmland", 
                   "Region Västerbotten", "Region Västernorrland", "Region Västmanland", 
                   "Region Västra Götaland", "Region Örebro", "Region Östergötland")

# Generate date range from 3 months ago to today
mimosa_dates <- seq(Sys.Date() - months(3), Sys.Date(), by = "1 day")

set.seed(42) # Use consistent seed for reproducible results
enhanced_metadata <- data.frame(
  sample = dplyr::pull(rownames, jasenid),
  Country = rep("Sweden", nrow(rownames)),
  Region = sample(mimosa_regions, size = nrow(rownames), replace = TRUE),
  Source = sample(c("clinical", "screening", "surveillance"), size = nrow(rownames), 
                 replace = TRUE, prob = c(0.7, 0.2, 0.1)),
  Date = sample(mimosa_dates, size = nrow(rownames), replace = TRUE),
  Hospital = sample(paste0("Hospital_", 1:20), size = nrow(rownames), replace = TRUE),
  Department = sample(c("ICU", "Medicine", "Surgery", "Emergency", "Pediatrics", "Oncology"), 
                     size = nrow(rownames), replace = TRUE),
  Age_group = sample(c("0-18", "19-65", "65+"), size = nrow(rownames), 
                    replace = TRUE, prob = c(0.2, 0.5, 0.3)),
  Note = paste0("MIMOSA_outbreak_detection_", seq_len(nrow(rownames))),
  stringsAsFactors = FALSE
)

write_tsv(enhanced_metadata, output_path_meta)
cat("✅ Enhanced metadata written:\n -", output_path_meta, "\n")

cat("🎉 Done processing update:", update_label, "\n")