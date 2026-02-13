rm(list=ls())

library(readr)
library(dplyr)
library(purrr)
library(stringr)



parent_dir <- "quast_output/"

subdirs <- list.dirs(parent_dir, recursive = FALSE)


read_tsvs_from_folder <- function(folder) {
  
  tsv_files <- list.files(
    folder,
    pattern = "\\.tsv$",
    full.names = TRUE
  )
  
  if (length(tsv_files) == 0) {
    return(NULL)
  }
  
  map_dfr(tsv_files, ~ {
    read_tsv(.x, show_col_types = FALSE) %>%
      mutate(
        source_folder = basename(folder),
        source_file   = basename(.x)
      )
  })
}

final_df <- map_dfr(subdirs, read_tsvs_from_folder)

fixed_df <- final_df %>%
  select(source_folder, Assembly, contigs) %>%
  filter(!is.na(contigs)) %>%
  pivot_wider(
    names_from  = Assembly,
    values_from = contigs
  )


glimpse(fixed_df)

write.csv(fixed_df, file = "quast_output/quast_results.csv")
