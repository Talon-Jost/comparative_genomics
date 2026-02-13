#----------------------------
# Bringing in the old data
#----------------------------


rm(list = ls())
library(tidyverse)
library(purrr)
library(tidyr)
library(dplyr)

## merging Madagascar database metadata (culture info, etc) with Vsearch 100% clusterIDs

## sorted by seq plate, toxonomy string then isolate ID in excel before creation

MadaDBdata.orig = read_tsv("/Documents and Settings/tpj5244/Desktop/Genomes/Genomes/Vences_Genomes/SynCom/Culture_data_isolate_selection/metadata/MadaCultureDB_Metadata.txt")

## This deals with the duplicate entries for the isolates; its not perfect, it just selects the first entry from the sorted file 

MadaDBdata_filt.orig = MadaDBdata.orig %>%
  group_by(Isolate.ID) %>% slice_head() %>% # filters to 1 sequence per group
  ungroup() %>%
  select(Isolate.ID,Frog.ID,`proportion growth 1`,`anti-Bd Class (80%)`,Taxnonomy,DirTax_Phylum,DirTax_Class,DirTax_Order,DirTax_Family,DirTax_Genus,DirTax_Species) # selecting only a subset of columns for now for easier viewing


## Vsearch data

#vsearch --cluster_fast MadaCultureDB_seqs_dupsfilt.fasta --uc MadaCultureDB_seqs_clustered_per100_103125_maxacmaxrej0.txt --id 1 --strand both --maxaccept 0 --maxreject 0
# vsearch v2.27.0_linux_x86_64, 15.5GB RAM, 6 cores
# https://github.com/torognes/vsearch
# 
# Reading file MadaCultureDB_seqs_dupsfilt.fasta 100%
# 2133346 nt in 3154 seqs, min 161, max 844, avg 676
# Masking 100%
# Sorting by length 100%
# Counting k-mers 100%
# Clustering 100%
# Sorting clusters 100%
# Writing clusters 100%
# Clusters: 1374 Size min 1, max 150, avg 2.3
# Singletons: 922, 29.2% of seqs, 67.1% of clusters

##*** MODIFIED HEADERS AND COLUMNS MANUALLY IN EXCEL

## Vsearch done with fasta from MadaDB file filtered for duplicates; this has more isolates than AmphiBac; This is the vsearch output (code above); Dup filtering completed with MadaDB_VsearchClusterMergeCode.R file.

MadaDB_VsearchClusters.original = read_tsv("/Documents and Settings/tpj5244/Desktop/Genomes/Genomes/Vences_Genomes/SynCom/Culture_data_isolate_selection/metadata/vsearch/MadaCultureDB_seqs_clustered_per100_103125.txt") %>%
  select(Record,Cluster,Isolate.ID,Id.Match) # selecting relevant columns

#4528 observations


## merging clustering with Mada DB metadata that has had the dubs filtered
## NOTE Vsearch was not done with the duplicate filtered fasta...I think that's OK for now.but it does mean that there could be isolates with same ID that are "different" clusters because there are some that didn't ID to the same taxonomy.
MadaDB_VsearchClusters_wdata.orig = left_join(MadaDB_VsearchClusters.original,
                                          MadaDBdata_filt.orig,
                                          by = "Isolate.ID") 
#write_tsv(MadaDB_VsearchClusters_wdata,"./MadaCultureDB_Metadata_wVsearchClusters.txt")


#there are 1374 clusters on this run when including singletons. 922 singletons. 795 clusters when applying the extreme functions


MadaDB_VsearchClusters_wdata_nest.orig = MadaDB_VsearchClusters_wdata.orig %>%
  filter(!Record=="C") %>% # removing these records that are not important for the clustering its a duplicate of the S ids; only "S" and "H" retained
  filter(`anti-Bd Class (80%)` == "Inhibitory" | `anti-Bd Class (80%)` == "NonInhibitory") %>%
  filter(`proportion growth 1` > 0.75 | `proportion growth 1` < 0.25) %>% #added this to filter to extreme function
  group_by(Cluster) %>%
  nest()




##function OG

summary_fxn = function(x){
  x %>% ## called x because thats what the position in the map function is called
    group_by(`anti-Bd Class (80%)`) %>%
    summarize(Count = n()) %>%
    pivot_wider(.,names_from = `anti-Bd Class (80%)`,values_from = Count)
  
} # this is a function that does the summarizing by function category and then organizes it for better viewing.

MadaDB_VsearchClusters_wdata_nest.orig = MadaDB_VsearchClusters_wdata_nest.orig %>%
  mutate(TotalIso = map(data,~ nrow(.x)))

MadaDB_VsearchClusters_wdata_nest.orig = MadaDB_VsearchClusters_wdata_nest.orig %>%
  mutate(TotalIso = map(data,~ nrow(.x)))%>%
  mutate(FunctionCount = map(data,summary_fxn)) %>% # this creates the function categories
  unnest(FunctionCount) # this allows the function categories to be viewed in the nested frame and "operated" on


MadaDB_VsearchClusters_wdata_nest_nosingles.old = MadaDB_VsearchClusters_wdata_nest.orig %>%
  filter(TotalIso > 1) %>% # filter clusters with 1 isolate
  drop_na(Inhibitory,NonInhibitory) %>%
  mutate(InhibitoryRatio = paste(Inhibitory,".",NonInhibitory))





unnested_no_singles.original <- MadaDB_VsearchClusters_wdata_nest.orig %>% 
  tidyr::unnest(data) %>% 
  dplyr::filter(Cluster %in% c(21, 186, 83, 44, 177,
                               519, 668, 18, 65, 15,
                               254, 287, 353)) %>% 
  dplyr::left_join(MadaDBdata.orig, by = "Isolate.ID")

unnested_no_singles.original <- as.data.frame(unnested_no_singles.original)


##########################################################
#new data





## merging Madagascar database metadata (culture info, etc) with Vsearch 100% clusterIDs

## sorted by seq plate, toxonomy string then isolate ID in excel before creation

MadaDBdata = read_tsv("/Documents and Settings/tpj5244/Desktop/Genomes/Genomes/Vences_Genomes/SynCom/Culture_data_isolate_selection/metadata/MadaCultureDB_Metadata.txt")

## This deals with the duplicate entries for the isolates; its not perfect, it just selects the first entry from the sorted file 

MadaDBdata_filt = MadaDBdata %>%
  group_by(Isolate.ID) %>% slice_head() %>% # filters to 1 sequence per group
  ungroup() %>%
  select(Isolate.ID,Frog.ID,`proportion growth 1`,`anti-Bd Class (80%)`,Taxnonomy,DirTax_Phylum,DirTax_Class,DirTax_Order,DirTax_Family,DirTax_Genus,DirTax_Species) # selecting only a subset of columns for now for easier viewing



## Vsearch data


#vsearch --cluster_fast MadaCultureDB_seqs_dupsfilt.fasta --uc MadaCultureDB_seqs_clustered_per100_103125_maxacmaxrej0.txt --id 1 --strand both --maxaccept 0 --maxreject 0
# vsearch v2.27.0_linux_x86_64, 15.5GB RAM, 6 cores
# https://github.com/torognes/vsearch
# 
# Reading file MadaCultureDB_seqs_dupsfilt.fasta 100%
# 2133346 nt in 3154 seqs, min 161, max 844, avg 676
# Masking 100%
# Sorting by length 100%
# Counting k-mers 100%
# Clustering 100%
# Sorting clusters 100%
# Writing clusters 100%
# Clusters: 1374 Size min 1, max 150, avg 2.3
# Singletons: 922, 29.2% of seqs, 67.1% of clusters

##*** MODIFIED HEADERS AND COLUMNS MANUALLY IN EXCEL

## Vsearch done with fasta from MadaDB file filtered for duplicates; this has more isolates than AmphiBac; This is the vsearch output (code above); Dup filtering completed with MadaDB_VsearchClusterMergeCode.R file.

MadaDB_VsearchClusters2 = read_tsv("/Documents and Settings/tpj5244/Desktop/Genomes/Genomes/Vences_Genomes/SynCom/Culture_data_isolate_selection/metadata/vsearch/MadaCultureDB_seqs_clustered_per100_103125_maxacmaxrej0.txt") %>%
  select(Record,Cluster,Isolate.ID,Id.Match) # selecting relevant columns

#4528 observations

## merging clustering with Mada DB metadata that has had the dubs filtered
## NOTE Vsearch was not done with the duplicate filtered fasta...I think that's OK for now.but it does mean that there could be isolates with same ID that are "different" clusters because there are some that didn't ID to the same taxonomy.
MadaDB_VsearchClusters_wdata = left_join(MadaDB_VsearchClusters2,
                                         MadaDBdata_filt,
                                         by = "Isolate.ID") 
#write_tsv(MadaDB_VsearchClusters_wdata,"./MadaCultureDB_Metadata_wVsearchClusters.txt")



#there are 1374 clusters on this run when including singletons. 922 singletons. 795 clusters when applying the extreme functions



MadaDB_VsearchClusters_wdata_nest = MadaDB_VsearchClusters_wdata %>%
  filter(!Record=="C") %>% # removing these records that are not important for the clustering its a duplicate of the S ids; only "S" and "H" retained
  filter(`anti-Bd Class (80%)` == "Inhibitory" | `anti-Bd Class (80%)` == "NonInhibitory") %>%
  filter(`proportion growth 1` > 0.75 | `proportion growth 1` < 0.25) %>% #added this to filter to extreme function
  group_by(Cluster) %>%
  nest()




##function


summary_fxn = function(x){
  x %>% ## called x because thats what the position in the map function is called
    group_by(`anti-Bd Class (80%)`) %>%
    summarize(Count = n()) %>%
    pivot_wider(.,names_from = `anti-Bd Class (80%)`,values_from = Count)
  
} # this is a function that does the summarizing by function category and then organizes it for better viewing.

# MadaDB_VsearchClusters_wdata_nest = MadaDB_VsearchClusters_wdata_nest %>%
# mutate(TotalIso = map(data,~ nrow(.x)))

MadaDB_VsearchClusters_wdata_nest = MadaDB_VsearchClusters_wdata_nest %>%
  mutate(TotalIso = map(data,~ nrow(.x)))%>%
  mutate(FunctionCount = map(data,summary_fxn)) %>% # this creates the function categories
  unnest(FunctionCount) # this allows the function categories to be viewed in the nested frame and "operated" on


MadaDB_VsearchClusters_wdata_nest_nosingles.new = MadaDB_VsearchClusters_wdata_nest %>%
  filter(TotalIso > 1) %>% # filter clusters with 1 isolate
  drop_na(Inhibitory,NonInhibitory) %>%
  mutate(InhibitoryRatio = paste(Inhibitory,".",NonInhibitory))


#expanding this to get the dataframe to use in msa_script
unnested_no_singles.maxmin <- MadaDB_VsearchClusters_wdata_nest_nosingles.new %>% 
  tidyr::unnest(data) %>% 
  dplyr::filter(Cluster %in% c(21, 186, 83, 44, 177,
                               519, 668, 18, 65, 15,
                               254, 287, 353)) %>% 
  dplyr::left_join(MadaDBdata, by = "Isolate.ID")

unnested_no_singles.maxmin <- as.data.frame(unnested_no_singles.maxmin)

# write_tsv(unnested_no_singles, file = "unnested_selected_isolates.csv")


#----------------------------------
# Class validation
#----------------------------------


class.by.cluster <- MadaDB_VsearchClusters_wdata_nest_nosingles.new %>%
  dplyr::mutate(class.table = purrr::map(data, ~ count(.x, DirTax_Class))) %>%
  dplyr::select(Cluster, class.table) %>%
  tidyr::unnest(class.table)

class.counts <- class.by.cluster %>%
  dplyr::group_by(DirTax_Class) %>% 
  count(DirTax_Class)

#old vsearch
class.by.cluster2 <- MadaDB_VsearchClusters_wdata_nest_nosingles.old %>%
  dplyr::mutate(class.table = purrr::map(data, ~ count(.x, DirTax_Class))) %>%
  dplyr::select(Cluster, class.table) %>%
  tidyr::unnest(class.table)

class.counts2 <- class.by.cluster2 %>%
  dplyr::group_by(DirTax_Class) %>% 
  count(DirTax_Class)

print(class.counts2)
print(class.counts)


# A tibble: 5 × 2
# Groups:   DirTax_Class [5]
#   DirTax_Class            n
#   <chr>               <int>
# 1 Actinobacteria         70
# 2 Alphaproteobacteria    16
# 3 Bacilli                 7
# 4 Flavobacteriia          2
# 5 Gammaproteobacteria    13
# > print(class.counts)
#so in total 108

# # A tibble: 5 × 2
# # Groups:   DirTax_Class [5]
#   DirTax_Class            n
#   <chr>               <int>
# 1 Actinobacteria         64
# 2 Alphaproteobacteria    14
# 3 Bacilli                 7
# 4 Flavobacteriia          2
# 5 Gammaproteobacteria    12
#in total 99


#----------------------------------
# Working to find what's different
#----------------------------------
df1 <- unnested_no_singles.original %>%
  dplyr::select(Cluster, Isolate.ID)

df2 <- unnested_no_singles.maxmin %>%
  dplyr::select(Cluster, Isolate.ID)
#there is more observations in the new dataframe than the old, makes sense since stuff has shifted around with more thorough algorithms

dif.df3 <- dplyr::setdiff(df1, df2)
dif.df3.2 <- dplyr::setdiff(df2, df1)

#for dif3 and 3.2 the dataframe that comes first is the one that is being compared against so this should show what is unique to these dfs


#--------------------------------
# Matching Dataframes
#--------------------------------

mdf <- MadaDBdata_filt
MadaDB_VsearchClusters.original <- MadaDB_VsearchClusters.original
MadaDB_VsearchClusters2 <- MadaDB_VsearchClusters2


matched.df <- MadaDB_VsearchClusters.original %>% 
  dplyr::left_join(MadaDB_VsearchClusters2, by = "Isolate.ID") %>% 
  dplyr::select(Isolate.ID, Cluster.x, Cluster.y)

matched.df.sel <- MadaDB_VsearchClusters.original %>% 
  dplyr::left_join(MadaDB_VsearchClusters2, by = "Isolate.ID") %>% 
  dplyr::select(Isolate.ID, Cluster.x, Cluster.y) %>% 
  dplyr::filter(Cluster.x %in% c(21, 186, 83, 44, 177,
                               519, 668, 18, 65, 15,
                               254, 287, 353)) %>% 
  dplyr::arrange(by = Cluster.x)

#looks like the only difference is in cluster 186
  
  