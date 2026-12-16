# tidy IBA data -------------------------------------------------------------------------------
library(tidyverse)
library(data.table)


# Paths ---------------------------------------------------------------------------------------

# IBA data directory
iba_dir <- "/Volumes/data_drive/IBA_data/"

# import data ---------------------------------------------------------------------------------

# --------------- Spike in IDs 
spike_ins_se  <- fread(paste0(iba_dir , "biological_spikes_taxonomy_se.tsv")) 
                 
#--------------- Cluster taxonomies
clusters_se <- fread(paste0(iba_dir , "cleaned_noise_filtered_cluster_taxonomy_se.tsv")) |> 
                _[representative == 1 ,] |> 
                _[Phylum == "Arthropoda" ,] |> 
                _[!str_detect(Family , "unclassified*"),] |> 
                _[!str_detect(Species , paste(spike_ins_se$Species,collapse="|")),] 


# ---------------- CLuster counts
counts_se <- fread(paste0(iba_dir , "cleaned_noise_filtered_cluster_counts_se.tsv"))

# --------------- meta_data
se_seq_meta    <- fread(paste0(iba_dir  , "co1_sequencing_metadata_se.tsv")) # Sequencing
se_sample_meta <- fread(paste0(iba_dir  , "samples_metadata_malaise_se.tsv"))
se_site_meta   <- read_delim(paste0(iba_dir , "sites_metadata_se.tsv") , locale=locale(encoding="UTF-16LE"),delim = "\t")


# join metadata - sweden
all_meta_se <- full_join(se_seq_meta , se_sample_meta) |>
               full_join(se_site_meta) |> 
               filter(lab_sample_type == "sample" , str_detect(dataset,"lysate")) |> 
                dplyr::select(sampleID_NGI , trapID, placing_date, siteID, collecting_date, matches("lat|lon"),malaise_trap_type,siteID, trap_habitat) |> 
                mutate(collecting_date = as.Date(collecting_date,format="%d/%m/%Y"),
                       placing_date    = as.Date(placing_date,format="%d/%m/%Y"))



# tidy swedish data ---------------------------------------------------------------------------
counts_long_se <- counts_se |> 
                  _[cluster %in% clusters_se$cluster,] |> 
                  melt(id.vars = 1 , variable.name = "sampleID_NGI" , value.name = "read_count") |> 
                  _[read_count>0,] 


# Merge taxonomy with cluster IDS
tax_counts_se <- counts_long_se[clusters_se, on = "cluster"] |> 
                _[!str_detect(Order , "unclassified"),] |> 
                right_join(all_meta_se) |> 
                drop_na(cluster) |> 
                  _[collecting_date < '2020-01-01']
 

# save data -----------------------------------------------------------------------------------

# site metadata + OTU observations
saveRDS(tax_counts_se , "data/tidydata/tax_counts_se.rds")

#meta data - useful for joins later
saveRDS(all_meta_se , "data/tidydata/all_meta_se.rds")
