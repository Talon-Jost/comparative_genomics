rm(list=ls())

library(readr)
library(dplyr)
library(purrr)
library(stringr)
library(tidyverse)


parent_dir <- "qc_output/"
out_file   <- "group_1_results.tsv"

samples <- list.dirs(parent_dir, recursive = FALSE, full.names = TRUE)

if (length(samples) == 0) {
  stop("No sample directories found in ", parent_dir)
}


#quast
quast_df <- map_dfr(samples, function(s) {
  sample <- basename(s)
  f <- file.path(s, "quast", "report.tsv")
  
  if (!file.exists(f)) return(NULL)
  
  read_tsv(f, show_col_types = FALSE) %>%
    mutate(sample = sample, .before = 1)
})

fixed_quast_df <- quast_df %>%
  select(sample, Assembly, contigs) %>%
  filter(!is.na(contigs)) %>%
  pivot_wider(
    names_from  = Assembly,
    values_from = contigs
  )

#
#Busco
#

samples <- list.dirs(parent_dir, recursive = FALSE, full.names = TRUE)
if (length(samples) == 0) {
  stop("No sample directories found in ", parent_dir)
}

# BUSCO
busco_df <- map_dfr(samples, function(s) {
  sample <- basename(s)
  busco_dir <- file.path(s, "busco")
  if (!dir.exists(busco_dir)) return(NULL)
  
  busco_file <- file.path(busco_dir, paste0("busco_", sample), 
                          paste0("short_summary.specific.bacteria_odb10.busco_", sample, ".txt"))
  
  if (!file.exists(busco_file)) {
    message("BUSCO file missing: ", busco_file)
    return(NULL)
  }
  
  lines <- read_lines(busco_file)
  
  # Try multiple possible BUSCO summary line formats
  c_line <- lines[str_detect(lines, "^C:|^#\\s*C:|^\\s*C:")]
  if (length(c_line) == 0) {
    # Fallback: look for any line with complete/single/duplicated numbers
    c_line <- lines[str_detect(lines, "complete|single|duplicated")]
    if (length(c_line) == 0) return(NULL)
  }
  
  c_line <- c_line[1]
  nums <- str_extract_all(c_line, "\\d+\\.?\\d*")[[1]]
  if (length(nums) < 6) return(NULL)
  
  tibble(sample = sample,
         busco_Completeness = as.numeric(nums[1]),
         busco_S = as.numeric(nums[2]),
         busco_D = as.numeric(nums[3]),
         busco_F = as.numeric(nums[4]),
         busco_M = as.numeric(nums[5]),
         busco_n = as.numeric(nums[6]))
})
cat("BUSCO rows:", nrow(busco_df), "\n")

# =========================
# CHECKM
# =========================
checkm_df <- map_dfr(samples, function(s) {
  sample <- basename(s)
  checkm_file <- file.path(s, "checkm", "checkm_results.txt")
  
  if (!file.exists(checkm_file)) {
    message("No CheckM file for ", sample)
    return(NULL)
  }
  
  lines <- read_lines(checkm_file)
  
  # Find dashed lines that bound the table
  dash_lines <- which(str_detect(lines, "^-{10,}"))
  if (length(dash_lines) < 3) {
    message("Unexpected CheckM format for ", sample)
    return(NULL)
  }
  
  # Grab header + data between first and third dashed line
  table_lines <- lines[(dash_lines[1] + 1):(dash_lines[3] - 1)]
  table_lines <- str_trim(table_lines)
  table_lines <- table_lines[table_lines != ""]
  
  if (length(table_lines) <= 1) {
    message("No data lines for ", sample)
    return(NULL)
  }
  
  header <- table_lines[1]
  data_lines <- table_lines[-1]
  
  map_dfr(data_lines, function(row) {
    fields <- str_split(row, "\\s{2,}", simplify = TRUE) %>% str_trim()
    n <- length(fields)
    if (n < 14) {
      message("Skipping short row (", n, " fields) for ", sample, ": ", row)
      return(NULL)
    }
    
    tibble(
      sample = sample,
      bin_id = fields[1],
      marker_lineage = fields[2],
      n_genomes = as.numeric(fields[3]),
      n_markers = as.numeric(fields[4]),
      n_marker_sets = as.numeric(fields[5]),
      count_0 = as.numeric(fields[6]),
      count_1 = as.numeric(fields[7]),
      count_2 = as.numeric(fields[8]),
      count_3 = as.numeric(fields[9]),
      count_4 = as.numeric(fields[10]),
      count_5plus = as.numeric(fields[11]),
      completeness = as.numeric(fields[12]),
      contamination = as.numeric(fields[13]),
      strain_heterogeneity = as.numeric(fields[14])
    )
  })
})

# =========================
# MERGE EVERYTHING
# =========================


final_df <- fixed_quast_df %>%
  dplyr::left_join(busco_df,  by = "sample") %>%
  dplyr::left_join(checkm_df, by = "sample") %>% 
  dplyr::mutate(Isolate.ID = str_replace(sample, "^TJ_", "Mada."))

final.df.1 <- final_df %>% 
  dplyr::mutate(Isolate.ID = stringr::str_replace(sample, "^TJ_", "Mada."))

#final merging
meta <- read_tsv("D:/SynCom/comparative.genomics/metadata/metadata.txt")

meta <- meta[1:14,]


new_final_meta <- meta %>% 
  dplyr::left_join(final.df.1, by = "Isolate.ID") 

write.csv(new_final_meta, file = "qc_integrated_metadata.csv")




############################
test <- read_tsv('qc_output/TJ_1154/busco/busco_TJ_1154/run_bacteria_odb10/full_table.tsv',
                 skip = 2)
