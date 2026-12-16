# turnover analysis -------------------------------------------------------

library(tidyverse)
library(data.table)
library(vegan)
library(janitor)
library(vegan)
library(betapart)
library(lubridate)
library(patchwork)
library(iNEXT)
library(cowplot)
library(tidybayes)
library(hillR)
library(tidytext)

# import data ---------------------------------------------------------------------------------

# Read in OTU and metadata
tax_counts_se <- readRDS("data/tidydata/tax_counts_se.rds") |> clean_names()
all_meta_se   <- readRDS("data/tidydata/all_meta_se.rds") |> clean_names() |> 
                 mutate(trap_id = str_remove(trap_id , "_1$"),  
                        trap_habitat = str_to_title(trap_habitat))

trap_meta <- all_meta_se |>
             select(trap_id , trap_habitat , matches("lati|lon")) |>
             distinct() 

# format data for matrixification 
OTU_DT_se <- tax_counts_se |> 
              _[ , .(cluster , sample_id_ngi, site_id, read_count, trap_id, placing_date)] |> 
              _[ placing_date >= "2019-04-01" & placing_date <= "2019-09-30"] |> # Take the summer sampling period where traps were emptied weekly
              _[ , pres := (read_count > 0)*1] |> # Convert to absence presence
              _[ , -c("read_count")] |> 
              _[, trap_id := sub("_1$", "", trap_id)]


# two meta data lookups for the pair wise table calculated below
# required as each observation is a pair of samples, and we need to get the required information for each pair

tl1 <- all_meta_se |> select(sample_1 = sample_id_ngi , placing_date)
tl2 <- all_meta_se |> select(sample_2 = sample_id_ngi , placing_date)

# functions ---------------------------------------------------------------

# Function to make a matrix out of a single traps worth of samples
build_sample_M <- function(sDat , fT = 0 , within_site = FALSE){
  # sDat = table of species presence absence values with sample ids
  # fT = filtering threshold for species occurrences - used to filter singletons if necessary
  # within_site = boolean indicating whether the function should calculate it across temporal samples (FALSE)
  # Or across spatially replicated traps across a single site (TRUE)
  
  # For the temporal sample exercise
  if(within_site == FALSE){
  sDat  <- as.data.table(sDat)[order(placing_date)]   
  ord   <- unique(sDat$sample_id_ngi) 
  
  sTab  <- dcast(sDat , sample_id_ngi ~ cluster, value.var = "pres", fill = 0)
  sTab  <- sTab[match(ord,sample_id_ngi)] 
  
  sMat  <- as.matrix(sTab , rownames = "sample_id_ngi")
  out   <- sMat[,colSums(sMat) > fT , drop = FALSE]
  } else{ # For the within site
    sTab  <- dcast(sDat , trap_id ~ cluster, value.var = "pres", fill = 0)

    sMat  <- as.matrix(sTab , rownames = "trap_id")
    out   <- sMat[,colSums(sMat) > fT , drop = FALSE]
    
  }
    
  return(out)
  
}

# Function to partition betadiversity - within site and between week samples
beta_part_fun <- function(cl_matrix_sp , all_meta_se , within_site = FALSE){
  
  bpart_core <- betapart.core(cl_matrix_sp)  # Core calculation of beta diversity 
  beta_dist  <- beta.pair(bpart_core , index.family = "sorensen")  # Pairwise beta diversity using Jaccard index
  
  # Convert Jaccard turnover component to matrix and extract lower triangle
  IBA_sor <- beta_dist$beta.sor |> as.matrix()  
  IBA_sne <- beta_dist$beta.sne |> as.matrix()  
  IBA_stu <- beta_dist$beta.sim |> as.matrix()  
  ind_scc <- which( lower.tri(IBA_stu,diag=TRUE ), arr.ind = TRUE )
  
  # Create a data frame with Jaccard turnover values for each sample pair
  IBA_turnover <- data.frame( 
    sample_1        = rownames(cl_matrix_sp)[ind_scc[,1]],
    sample_2        = rownames(cl_matrix_sp)[ind_scc[,2]],
    sorensen      = IBA_sor[ind_scc],
    turnover      = IBA_stu[ind_scc],
    nestedness    = IBA_sne[ind_scc]) |>
    droplevels()
  
  if(within_site == FALSE){
  out <- IBA_turnover |> 
    left_join(tl1 , by ="sample_1") |> 
    left_join(tl2 , by ="sample_2") |> 
    mutate(tdiff_weeks = as.numeric(placing_date.x - placing_date.y)/7)
  } else{
    out <- IBA_turnover
  }
  
}

# Simpler function to provide matrices for temporal / spatial 
build_sample_M_part <- function(sDat , fT = 0){
  sDat  <- as.data.table(sDat)
  sTab  <- dcast(sDat , sample_id_ngi ~ cluster, value.var = "pres", fill = 0)
  sMat  <- as.matrix(sTab , rownames = "sample_id_ngi")
  out   <- sMat[,colSums(sMat) > fT , drop = FALSE]
}

# Function to get median curve from iNEXT fits
get_med_curve <- function(specc_curve){
  
  sb_curve <- specc_curve$iNextEst$size_based
  obsT     <- specc_curve$DataInfo |> select(Assemblage, Tobs = T)
  
  md <- sb_curve |>
    left_join(obsT , by = "Assemblage") |> 
    filter(t <= Tobs *2) |> 
    group_by(t) |>
    summarise(n_sites = n(),
              sc_med = median(SC), sc_lo = quantile(SC, .25), sc_hi = quantile(SC, .75),
              qd_med = median(qD), qd_lo = quantile(qD, .25), qd_hi = quantile(qD, .75),
              prop_extrap = mean(Method == "Extrapolation"),
              method = names(which.max(table(Method))))  
  
  
  return(md)
  
}


# build plot for composition
make_barplot <- function(data,
                         habitats     = c("Forest", "Cropland", "Grassland"),
                         ntax_insects = 10,
                         ntax_other   = 4,
                         min_n        = 10,
                         char_w       = 1/46) {   # tweak if labels switch inside/outside wrongly
  
  BLUE  <- "#076fa2"
  BLACK <- "#202020"
  hexapods <- c("Insecta", "Collembola", "Diplura", "Protura")
  
  df <- data |>
    filter(!is.na(order), n >= min_n, trap_habitat %in% habitats) |>
    mutate(group = if_else(class %in% hexapods, "Hexapods", "Other arthropods")) |>
    arrange(trap_habitat, group, desc(n)) |>
    filter(row_number() <= if_else(group == "Hexapods", ntax_insects, ntax_other),
           .by = c(trap_habitat, group)) |>
    mutate(key = (group == "Hexapods") * 1e9 + n,          # hexapods above, others below
           y   = reorder_within(order, key, trap_habitat)) |>
    mutate(max_n = max(n), .by = trap_habitat) |>
    mutate(inside = n > max_n * nchar(order) * char_w)
  
  # Divider and group labels for each panel
  divs <- df |>
    filter(group == "Other arthropods") |>
    count(trap_habitat, name = "n_oth") |>
    mutate(yint = n_oth + 0.5) |>
    left_join(distinct(df, trap_habitat, max_n), by = "trap_habitat")
  
  grp_labs <- divs |>
    reframe(label = c("Hexapods", "Arthropods"),
            y     = c(yint + 1, yint - 1),
            x     = 0.85 * max_n,
            .by   = trap_habitat)
  
  ggplot(df, aes(n, y)) +
    geom_col(fill = BLUE, width = 0.7) +
    geom_text(data = filter(df, inside),  aes(x = n / 2, label = order),
              colour = "white", size = 3) +
    geom_text(data = filter(df, !inside), aes(x = n, label = order),
              colour = BLACK, size = 3, hjust = -0.1) +
    geom_hline(data = divs, aes(yintercept = yint),
               linewidth = 0.3, linetype = "dashed", colour = BLACK) +
    geom_text(data = grp_labs, aes(x, y, label = label), size = 3.5, colour = BLACK) +
    scale_y_reordered() +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    facet_wrap(~ trap_habitat, scales = "free") +
    labs(x = NULL, y = NULL) +
    theme_linedraw()+
    theme(
      axis.line.y.left   = element_line(colour = "black"),
      axis.text.y        = element_blank(),
      axis.text.x        = element_text(size = 8),
    )+
    labs(x = "No. OTU's" , y = "Order")
}
# temporal turnover within sites --------------------------------------------------------------
tlist <- OTU_DT_se |> drop_na(trap_id) |> split(by = "trap_id") # List of all samples within a trapping location
sample_m_list <- map(tlist , build_sample_M , fT = 0) # Leave in singletons for temporal analysis

# temporal dissimilarity for all traps 
temp_D <-  map(sample_m_list , beta_part_fun) |> 
           bind_rows(.id = "trap_id") |> 
          left_join(trap_meta, by = "trap_id")
 
# plot temporal trend compared to the first sample
dist_sum_fs <- temp_D |>
            filter(trap_habitat %in% c("Forest" , "Cropland" , "Grassland")) |> 
            filter(sample_2 == first(sample_2) , .by = "trap_id") # take first sample in summer sampling period

# Plot 
p_fs<- ggplot(dist_sum_fs , aes(tdiff_weeks, turnover))+
          geom_point(colour = "steelblue4" , size = 1.5 , alpha = 0.8)+
          theme_linedraw()+ 
          facet_wrap(~trap_habitat)+
          theme(legend.position = "none")+
          geom_smooth(colour = "black", lwd = 1.2, lty = 5 , formula = y~s(x,k=10))+
          labs(x = "Week difference" , y = "Turnover from first sample (Sorensen)")

# get consecutive sample pairs
consec <- all_meta_se |>
  select(trap_id , placing_date , sample_id_ngi) |> 
  arrange(trap_id, placing_date) |>
  mutate(next_sample = lead(sample_id_ngi), .by = trap_id) |>
  filter(!is.na(next_sample)) |>
  select(a = sample_id_ngi, b = next_sample)


# Consecutive samples 
dist_sum_cs <- temp_D |> 
            filter(paste(sample_1, sample_2) %in% paste(consec$a, consec$b) |
             paste(sample_2, sample_1) %in% paste(consec$a, consec$b),
             trap_habitat %in% c("Cropland" , "Forest", "Grassland"))

# Plot - not used in final report
p_cs <- dist_sum_cs |> 
          ggplot( aes(placing_date.y , turnover))+
            geom_point(colour = "steelblue4" , size = 1.5 , alpha = 0.8)+
            facet_wrap(~trap_habitat)+
            theme(legend.position = "none")+
            theme_linedraw()+
            geom_smooth(colour = "black", lwd = 1.2, lty = 5 , formula = y~s(x,k=3))+
            labs(x = "Trap sampling date" , y = "Weekly turnover (Sorensen)")


# Species accumulation curves ---------------------------------------------

# Get  OTUS in list of habitat by trap 
hab_list_t <- OTU_DT_se |>
            left_join(trap_meta , by = "trap_id" , relationship = "many-to-many") |> 
            filter(trap_habitat %in% c("Forest" , "Grassland" , "Cropland")) |> 
            as.data.table() |> 
            split(by = c("trap_habitat" , "trap_id")) 


# remove single sample sites
hab_list_t  <- Filter(\(x) uniqueN(x$sample_id_ngi) >= 2, hab_list)

# Matrices of clusters by sample
sTab_full_t <- lapply(hab_list_t , function(x)
              { dcast(x , cluster ~ sample_id_ngi, value.var = "pres", fill = 0) |> 
                as.matrix(rownames = "cluster") })

# Incidence frequencies
hab_incfr_t <- map(sTab_full_t, as.incfreq)

# Divide by habitat
forest_list_t <- hab_incfr_t[grep("Forest",names(hab_incfr_t))]
grass_list_t  <- hab_incfr_t[grep("Grassland",names(hab_incfr_t))]
crop_list_t   <- hab_incfr_t[grep("Cropland",names(hab_incfr_t))]

# speccaccum curves
specc_curve_fr_t <- iNEXT(forest_list_t, datatype = "incidence_freq")
specc_curve_gr_t <- iNEXT(grass_list_t, datatype = "incidence_freq")
specc_curve_cr_t <- iNEXT(crop_list_t, datatype = "incidence_freq")

# check individual habitats
# plot(specc_curve_cr)
# plot(specc_curve_gr)
# plot(specc_curve_fr)

# all curves in list 
curve_list_t <- list(Forest = specc_curve_fr_t , 
                   Grassland = specc_curve_gr_t, 
                   Cropland = specc_curve_cr_t)

# Create site-level curves for each habitat & calculate median
median_curves_t     <- map(curve_list_t , get_med_curve) |> bind_rows(.id = "trap_habitat")
raw_curves_t        <- lapply(1:3 ,\(x)curve_list_t[[x]]$iNextEst$size_based)
names(raw_curves_t) <- names(curve_list_t)
raw_curves_t        <- bind_rows(raw_curves_t , .id = "trap_habitat")

coverage_t<- filter(median_curves_t , t==12)

# Temporal SA curve
p_sa <- ggplot(median_curves_t, aes(t, sc_med)) +
  geom_ribbon(aes(ymin = sc_lo, ymax = sc_hi), alpha = 0.3) +
  geom_line(data = raw_curves_t , 
          aes(t , SC , group = Assemblage) , 
          colour = "steelblue4",  alpha = 0.1 , lty=2, lwd=0.8)+
  geom_line(aes(lty = method)) +
  geom_hline(data = coverage_t, aes(yintercept = sc_med), linetype = 2) +
  geom_hline(yintercept = 0.8, linetype = 3) +
  geom_text(data = coverage_t,
            aes(x = -Inf, y = sc_med, label = sprintf("%.2f", sc_med)),
            hjust = -0.2, vjust = -0.5, size = 3,
            inherit.aes = FALSE) +
  theme_linedraw()+
  facet_wrap(~trap_habitat)+
  labs(x = "Number of samples", y = "Sample coverage")+
  scale_y_continuous(limits = c(0.2,1))+
  theme(legend.position = "none")


# -------------------------------------------------------------------------
# Plot
p_temporal <-  p_sa / p_fs  & patchwork::plot_annotation(tag_levels = 'A')

# within site turnover ----------------------------------------------------

# Multi-trap site  ids
multi_trap_ids <- all_meta_se |> 
                   filter(malaise_trap_type == "Multitrap",
                          trap_habitat %in% c("Forest" , "Grassland" , "Cropland")) 

# meta for join
multi_trap_meta <- multi_trap_ids |> 
                  select(malaise_trap_type , trap_habitat , trap_id) |> 
                  distinct()

# List of aggregated species catches by site
slist <- OTU_DT_se |> 
        _[sample_id_ngi %in% multi_trap_ids$sample_id_ngi] |> 
        _[,.(pres      = max(pres, na.rm = TRUE) , 
             total_obs = sum(pres , na.rm = TRUE)), by = c("trap_id" , "cluster" , "site_id")] |> 
        left_join(multi_trap_meta , by = c("trap_id")) |> 
        split(by = c("site_id" , "trap_habitat"))

# get site-level list of matrices
site_m_list <- map(slist , build_sample_M , within_site = TRUE, fT =0) # Leave in singletons for temporal analysis

# temporal dissimilarity for all traps 
spat_D <-  map(site_m_list , beta_part_fun , within_site = TRUE) |>
           bind_rows(.id = "site_id_hab") |> 
           mutate(site_id      = as.numeric(str_split_i(site_id_hab , "\\." , 1)),
                  trap_habitat = as.factor(str_split_i(site_id_hab , "\\." , 2))) |> 
           filter(sorensen >0)

# Mean turnover per habitat
spat_D_sum <-   spat_D |> 
                summarise(
                  across(c(sorensen, turnover, nestedness), median , 
                         .names = "{.col}_mean"), .by = trap_habitat) |> 
                arrange(-turnover_mean)

# Plot
p_st <- ggplot(spat_D , aes(reorder(site_id, -turnover) , turnover))+
  stat_pointinterval(.width = c(.5, .75))+
  geom_jitter(colour = "steelblue4" , alpha = 0.2 , width = 0.1)+
  facet_wrap(~trap_habitat)+
  geom_hline(data = spat_D_sum, lty = 2,  aes(yintercept = turnover_mean))+
  theme_linedraw()+
  theme(axis.text.y = element_blank())+
  coord_flip()+
  labs(x = "Site ID" , y = "Turnover (Sorensen)")
  



# Accumulation curves for within-site samples -----------------------------

# Get  OTUS in list of habitat by trap 
site_list <-  OTU_DT_se |> 
  _[sample_id_ngi %in% multi_trap_ids$sample_id_ngi] |> 
  _[,.(pres      = max(pres, na.rm = TRUE) , 
       total_obs = sum(pres , na.rm = TRUE)), by = c("trap_id" , "cluster" , "site_id")] |> 
  left_join(multi_trap_meta , by = c("trap_id")) |> 
  as.data.table() |> 
  split(by = c("site_id" , "trap_habitat"))

# remove single sample sites
site_list  <- Filter(\(x) uniqueN(x$trap_id) >= 2, site_list)

# Matrices of clusters by sample
sTab_full_s <- lapply(site_list , function(x){ 
                  dcast(x , cluster ~ trap_id, value.var = "pres", fill = 0) |> 
              as.matrix(rownames = "cluster") })

# Incidence frequencies
hab_incfr_s <- map(sTab_full_s, as.incfreq)

# Divide by habitat
forest_list_s <- hab_incfr_s[grep("Forest",names(hab_incfr_s))]
grass_list_s  <- hab_incfr_s[grep("Grassland",names(hab_incfr_s))]
crop_list_s   <- hab_incfr_s[grep("Cropland",names(hab_incfr_s))]

# speccaccum curves
specc_curve_fr_s <- iNEXT(forest_list_s, datatype = "incidence_freq")
specc_curve_gr_s <- iNEXT(grass_list_s, datatype = "incidence_freq")
specc_curve_cr_s <- iNEXT(crop_list_s, datatype = "incidence_freq")

# check individual habitats
# plot(specc_curve_cr)
# plot(specc_curve_gr)
# plot(specc_curve_fr)

# all curves in list 
curve_list_s <- list(Forest = specc_curve_fr_s , 
                   Grassland = specc_curve_gr_s, 
                   Cropland = specc_curve_cr_s)

# Create site-level curves for each habitat & calculate median
median_curves_s     <- map(curve_list_s , get_med_curve) |> bind_rows(.id = "trap_habitat")
raw_curves_s        <- lapply(1:3 ,\(x)curve_list_s[[x]]$iNextEst$size_based)
names(raw_curves_s) <- names(curve_list_s)
raw_curves_s        <- bind_rows(raw_curves_s , .id = "trap_habitat")

coverage_s<- filter(median_curves_s ,t %in% c(2,3))


p_ssa <- ggplot(median_curves_s, aes(t, sc_med)) +
  geom_ribbon(aes(ymin = sc_lo, ymax = sc_hi), alpha = 0.3) +
  geom_line(data = raw_curves_s , 
            aes(t , SC , group = Assemblage) , 
            colour = "steelblue4",  alpha = 0.1 , lty=2, lwd=0.8)+
  geom_line() +
  geom_hline(data = coverage_s, aes(yintercept = sc_med), linetype = 2) +
  geom_hline(yintercept = 0.8, linetype = 3) +
  geom_text(data = coverage_s,
            aes(x = -Inf, y = sc_med, label = sprintf("%.2f", sc_med)),
            hjust = -0.2, vjust = -0.5, size = 3,
            inherit.aes = FALSE) +
  theme_linedraw()+
  facet_wrap(~trap_habitat , scales = "free_x")+
  labs(x = "Number of traps", y = "Sample coverage")+
  scale_y_continuous(limits = c(0.2,1))+
  theme(legend.position = "none")


# spatial vs temporal turnover component ----------------------------------

# meta for join
multi_trap_meta <- multi_trap_ids |> 
  mutate(week = week(placing_date)) |> 
  select(trap_habitat,sample_id_ngi,site_id , trap_id , week) |> 
  distinct()

multi_traps <-  OTU_DT_se |> 
                _[sample_id_ngi %in% multi_trap_ids$sample_id_ngi] |> 
                left_join(multi_trap_meta , by = c("sample_id_ngi")) |> 
                as.data.table() |> 
                split(by = c("site_id.x" , "trap_habitat"))


site_m_list_p <- map(multi_traps , build_sample_M_part , fT =0) # Leave in singletons for temporal analysis

partition_smat <- function(sMat, meta, nrep = 199, seed = 1) {
  grpS <- as.character(meta$trap_id[match(rownames(sMat), meta$sample_id_ngi)])
  grpT <- meta$week[match(rownames(sMat), meta$sample_id_ngi)]
  stopifnot(!anyNA(grpS), !anyNA(grpT))
  
  # partition a given set of sample rows
  part <- function(rows) {
    m  <- sMat[rows, , drop = FALSE]
    m  <- m[, colSums(m) > 0, drop = FALSE]
    bt <- (rowsum(m, grpS[rows]) > 0) * 1   # pool over time
    bw <- (rowsum(m, grpT[rows]) > 0) * 1   # pool over space
    bind_rows(Spatial  = bind_rows(lapply(0:3, \(q) hill_taxa_parti(bt, q = q))),
              Temporal = bind_rows(lapply(0:3, \(q) hill_taxa_parti(bw, q = q))),
              .id = "type")
  }
  
  full <- part(seq_len(nrow(sMat)))
  
  # Balanced: pick k weeks (k = number of traps) from weeks sampled by every trap,
  # so trap units and week units both pool k samples and N = k for both
  tab   <- table(grpS, grpT)
  ok_wk <- colnames(tab)[colSums(tab > 0) == nrow(tab)]
  k     <- nrow(tab)
  
  bal <- NULL
  if (length(ok_wk) >= k) {
        set.seed(seed)
      bal <- lapply(seq_len(nrep), \(r) {
                wk <- sample(ok_wk, k)
                part(which(as.character(grpT) %in% wk))
    }) |> bind_rows(.id = "rep")
  }
  
  bind_rows(full = full, balanced = bal, .id = "analysis")
}

st_part <- map(site_m_list_p , partition_smat , meta = multi_trap_meta) |> 
                bind_rows(.id = "site_id_hab") |> 
                mutate(site_id      = as.numeric(str_split_i(site_id_hab , "\\." , 1)),
                       trap_habitat = as.factor(str_split_i(site_id_hab , "\\." , 2))) 

p_hp <- st_part |> 
  filter(analysis == "balanced" , q==0) |> 
  ggplot(aes(type, 1-local_similarity))+
  geom_jitter(width = 0.15 , size = 1,  colour = "steelblue4" , alpha = 0.1)+
  stat_pointinterval(aes(fill = factor(type)),
                     .width = c(.5, .95),
                     shape = 21, point_colour = "black", point_size = 3.2,
                     stroke = 1)+
  facet_wrap(~trap_habitat)+
  theme_linedraw()+
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 90))+
  labs(x = "Partition" , y="Turnover" , fill = NULL)

# plot -------------------------------------------------------------------

p_spatial <- p_ssa / p_st /p_hp + patchwork::plot_annotation(tag_levels ='A')


# community composition ---------------------------------------------------

OTU_tax_DT_se <- tax_counts_se |> 
  _[ , .(class,class, order, family , cluster , sample_id_ngi, site_id, read_count, trap_id, placing_date)] |> 
  _[read_count > 10,] |> 
  _[ placing_date >= "2019-04-01" & placing_date <= "2019-09-30"] |> # Take the summer sampling period where traps were emptied weekly
  _[ , pres := (read_count > 0)*1] |> # Convert to absence presence
  _[ , -c("read_count")] |> 
  _[, trap_id := sub("_1$", "", trap_id)]

order_sum <- OTU_tax_DT_se |> 
  _[all_meta_se, on = "sample_id_ngi"] |> 
  _[,.(n = n_distinct(cluster)), by = c("trap_habitat","class", "order")]




# plot composition --------------------------------------------------------

p_composition <- make_barplot(order_sum, ntax_insects = 10, ntax_other = 4)


# render all plots --------------------------------------------------------

# Temporal
tiff("figure1.tif",
     width = 180, height = 120, units = "mm",   
     res = 600,                                  
     compression = "lzw")     

print(p_temporal)      

dev.off()

# Spatial
tiff("figure2.tif",
     width = 180, height = 220, units = "mm",   
     res = 600,                                  
     compression = "lzw")     

print(p_spatial)     

dev.off()

# Composition
tiff("figure3.tif",
     width = 180, height = 120, units = "mm",   
     res = 600,                                  
     compression = "lzw")     

print(p_composition)   

dev.off()

browseURL("figure1.tif")
browseURL("figure2.tif")
browseURL("figure3.tif")
