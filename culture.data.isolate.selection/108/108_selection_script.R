

rm(list = ls())
library(tidyverse)
library(tidyr)
library(dplyr)

## merging Madagascar database metadata (culture info, etc) with Vsearch 100% clusterIDs

## sorted by seq plate, toxonomy string then isolate ID in excel before creation

#MadaDBdata = read_tsv("/Documents and Settings/tpj5244/Desktop/Genomes/Genomes/Vences_Genomes/SynCom/Culture_data_isolate_selection/metadata/MadaCultureDB_Metadata.txt")
MadaDBdata = read_tsv("/Documents and Settings/tpj5244/OneDrive - The Pennsylvania State University/Bletz, Molly C's files - CultureData/SynCom/Culture_data_isolate_selection/metadata/MadaCultureDB_Metadata.txt")

## This deals with the duplicate entries for the isolates; its not perfect, it just selects the first entry from the sorted file 

MadaDBdata_filt = MadaDBdata %>%
  group_by(Isolate.ID) %>% slice_head() %>% # filters to 1 sequence per group
  ungroup() %>%
  select(Isolate.ID,Frog.ID,`proportion growth 1`,`anti-Bd Class (80%)`,Taxnonomy,DirTax_Phylum,DirTax_Class,DirTax_Order,DirTax_Family,DirTax_Genus,DirTax_Species) # selecting only a subset of columns for now for easier viewing

#(vsearch) mcbletz@Mollys-MacBook-Pro-2 ~ % vsearch --cluster_fast /Users/mcbletz/Library/CloudStorage/OneDrive-ThePennsylvaniaStateUniversity/Bletz_Lab/Computational_Resources/Datasets/CultureData/MadaCultureDB_seqs_dupsfilt.fasta --uc /Users/mcbletz/Library/CloudStorage/OneDrive-ThePennsylvaniaStateUniversity/Bletz_Lab/Computational_Resources/Datasets/CultureData/MadaCultureDB_seqs_clustered_per100_050725.txt --id 1 --strand both

##*** MODIFIED HEADERS AND COLUMNS MANUALLY IN EXCEL

## Vsearch done with fasta from MadaDB file filtered for duplicates; this has more isolates than AmphiBac; This is the vsearch output (code above); Dup filtering completed with MadaDB_VsearchClusterMergeCode.R file.

MadaDB_VsearchClusters2 = read_tsv("/Documents and Settings/tpj5244/OneDrive - The Pennsylvania State University/Bletz, Molly C's files - CultureData/SynCom/Culture_data_isolate_selection/metadata/MadaCultureDB_seqs_clustered_per100_050725.txt") %>%
  select(Record,Cluster,Isolate.ID,Id.Match) # selecting relevant columns



## merging clustering with Mada DB metadata that has had the dubs filtered
## NOTE Vsearch was not done with the duplicate filtered fasta...I think that's OK for now.but it does mean that there could be isolates with same ID that are "different" clusters because there are some that didn't ID to the same taxonomy.
MadaDB_VsearchClusters_wdata = left_join(MadaDB_VsearchClusters2,
                                         MadaDBdata_filt,
                                         by = "Isolate.ID") 


#write_tsv(MadaDB_VsearchClusters_wdata,"./MadaCultureDB_Metadata_wVsearchClusters.txt")

MadaDB_VsearchClusters_wdata_nest = MadaDB_VsearchClusters_wdata %>%
  filter(!Record=="C") %>% # removing these records that are not important for the clustering its a duplicate of the S ids; only "S" and "H" retained
  filter(`anti-Bd Class (80%)` == "Inhibitory" | `anti-Bd Class (80%)` == "NonInhibitory") %>%
  filter(`proportion growth 1` > 0.75 | `proportion growth 1` < 0.25) %>% #added this to filter to extreme function
  group_by(Cluster) %>%
  nest()



#need this to have the full list of ids to make the tree
MadaDB_VsearchClusters_wdata_nest.singleton = MadaDB_VsearchClusters_wdata %>%
  filter(!Record=="C") %>% # removing these records that are not important for the clustering its a duplicate of the S ids; only "S" and "H" retained
  filter(`anti-Bd Class (80%)` == "Inhibitory" | `anti-Bd Class (80%)` == "NonInhibitory") %>%
  filter(`proportion growth 1` > 0.75 | `proportion growth 1` < 0.25) %>% #added this to filter to extreme function
  group_by(Cluster) %>%
  nest()


##matching this to where I can actually get the isolate IDs to match the cluster.
singelton.ids <- MadaDB_VsearchClusters_wdata_nest.singleton$Cluster
singleton.df <- MadaDB_VsearchClusters2 %>% 
  dplyr::filter(Cluster %in% singelton.ids) %>% 
  dplyr::group_by(Cluster) %>% 
  dplyr::slice_head(n = 1)


singleton.df2 <- MadaDB_VsearchClusters_wdata_nest.singleton %>% 
  dplyr::mutate(IsSingleton = purrr::map_int(data, nrow) == 1)

singleton.df2 <- singleton.df2 %>% 
  dplyr::left_join(MadaDB_VsearchClusters2, by = "Cluster") %>% 
  dplyr::filter(!Record=="C") %>% 
  dplyr::group_by(Cluster) %>% 
  dplyr::slice_head(n = 1)

singleton.df3 <- singleton.df2 %>% 
  dplyr::left_join(MadaDBdata_filt, by = "Isolate.ID") %>% 
  dplyr::rename(Inhibition = `anti-Bd Class (80%)`)

singleton.df3b <- singleton.df3 %>% 
  dplyr::rename(tip.label = Isolate.ID) %>% 
  dplyr::select(Cluster, IsSingleton, tip.label) 



MadaDBdata_filt <- MadaDBdata_filt %>% 
  dplyr::left_join(singleton.df3, by = "Isolate.ID")


summary_fxn = function(x){
  x %>% ## called x because thats what the position in the map function is called
    group_by(`anti-Bd Class (80%)`) %>%
    summarize(Count = n()) %>%
    pivot_wider(.,names_from = `anti-Bd Class (80%)`,values_from = Count)
  
} # this is a function that does the summarizing by function category and then organizes it for better viewing.

#MadaDB_VsearchClusters_wdata_nest = MadaDB_VsearchClusters_wdata_nest %>%
# mutate(TotalIso = map(data,~ nrow(.x)))

MadaDB_VsearchClusters_wdata_nest = MadaDB_VsearchClusters_wdata_nest %>%
  mutate(TotalIso = map(data,~ nrow(.x)))%>%
  mutate(FunctionCount = map(data,summary_fxn)) %>% # this creates the function categories
  unnest(FunctionCount) # this allows the function categories to be viewed in the nested frame and "operated" on


MadaDB_VsearchClusters_wdata_nest_nosingles = MadaDB_VsearchClusters_wdata_nest %>%
  filter(TotalIso > 1) %>% # filter clusters with 1 isolate
  drop_na(Inhibitory,NonInhibitory) %>%
  mutate(InhibitoryRatio = paste(Inhibitory,".",NonInhibitory))




unnested_no_singles.original <- MadaDB_VsearchClusters_wdata_nest_nosingles %>% 
  tidyr::unnest(data) %>% 
  dplyr::filter(Cluster %in% c(21, 186, 83, 44, 177,
                               519, 668, 18, 65, 15,
                               405, 254, 287, 353))

#write_tsv(unnested_no_singles.original, file = "108_selected_reselect_112125.tsv")

