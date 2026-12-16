
# Temporal and spatial turnover of Malaise-trap arthropod communities (IBA)

Analyses of COI metabarcoding data from the Insect Biome Atlas (IBA)
Malaise trap samples produced for the FinBio ‘Best practices for
DNA-based biodiversity monitoring’ guide for the private sector. These
scripts quantify how arthropod communities turn over through time and
space, and provide some evidence to support some rules of thumb for
molecular survey design. All analyses are run on samples from the
growing season (April - September), and focus on the three majority
habitat types in the data (Forests, Grasslands, and Croplands).

## Workflow

Run the scripts in this order:

| Script | Purpose | Inputs | Outputs |
|----|----|----|----|
| `01_tidy_iba_data.R` | Cleans and joins the raw IBA cluster counts, cluster taxonomy and metadata for Sweden (SE). | Raw IBA `.tsv` files (set `iba_dir`) | `data/tidydata/tax_counts_se.rds`, `data/tidydata/all_meta_se.rds` |
| `02_turnover_analysis.R` | Temporal and spatial beta-diversity analyses, sampling completeness, and composition plots (Swedish data). | The `.rds` files above | `figure1.tif`, `figure2.tif`, `figure3.tif` |

## Data processing (`01_tidy_iba_data.R`)

- Keeps only representative ASV’s assigned to Arthropoda.
- Removes biological spike-in taxa, and clusters unclassified at order/
  family level.
- Usess lysate samples only (`lab_sample_type == "sample"`).
- Converts the count tables to long format and joins taxonomy and
  sample/site metadata.

## Analyses (`02_turnover_analysis.R`)

All analyses use presence/absence data and only use data from the
growing season / the summer sampling period (1 April – 30 September
2019) when traps were emptied weekly. This script also contains a list
of functions used to generate these results. It should be noted that
although these analyses do provide data driven evidence on how to design
a DNA-based survey in terms of sampling effort, they are not an
exhaustive set of analyses and should be considered as general
guidelines and not universal advice.

1.  **Temporal turnover within traps.**
    - Calculates pairwise Sørensen dissimilarity between samples from
      the same trap, partitioned into turnover (β<sub>sim</sub>) and
      nestedness (β<sub>sne</sub>) with `betapart` (Baselga 2010).
    - Turnover is summarised (i) relative to each trap’s first sample,
      against the time difference in weeks, with a GAM smooth (Figure
      1B), and (ii) between consecutive weekly samples.
2.  **Sampling completeness (temporal).**
    - Sample-based rarefaction/extrapolation of sample coverage per
      trap, using incidence-frequency data in `iNEXT` (Chao & Jost 2012;
      Hsieh et al. 2016).
    - Curves are limited to twice the observed number of samples, and
      summarised per habitat as the median and IQR across traps (Figure
      1A).
3.  **Spatial turnover within multi-trap sites.**
    - Pairwise Sørensen partitioning among traps at the same site, with
      samples pooled over time (Figure 2B).
    - Trap-based coverage curves (`iNEXT`) show how many traps are
      needed to characterise a site (Figure 2A).
4.  **Spatial vs temporal partitioning.**
    - We used Multiplicative Hill-number partitioning (γ = α × β; Jost
      2007; Chao et al. 2014) with `hillR` to partition spatial and
      temporal components of turnover. Samples are pooled by trap
      (spatial) and by week (temporal), for q = 0–3.
    - Trap units and week units pool different numbers of samples, so a
      **balanced subsampling** step is applied: *k* weeks are drawn at
      random ( where *k* = number of traps at a site), with 200
      replicates. Every unit then pools *k* samples, and both dimensions
      therefore have *k* units, this allows a fairer comparison between
      spatial and temporal turnover components.
    - Dissimilarity is reported as 1 − local similarity (Sørensen-type
      overlap) at q = 0 (Figure 2C).
    - This gives us a very rough estimate of whether temporal or spatial
      replication should be favoured when designing a survey (temporal
      replication detects slightly more species on average across all
      sites in all habitats)
5.  **Community composition.** Number of OTUs per order and habitat,
    showing the top 10 hexapod orders and top 4 other arthropod orders
    (Figure 3).

## Dependencies

R (≥ 4.3), & the following packages:

- **Data handling:** `tidyverse`, `data.table`, `janitor`, `lubridate`
- **Diversity:** `vegan`, `betapart`, `iNEXT`, `hillR`
- **Plotting:** `patchwork`, `tidybayes`, `tidytext`

## Key references

- Baselga A (2010) *Global Ecology and Biogeography* 19:134–143.
- Chao A, Jost L (2012) *Ecology* 93:2533–2547.
- Chao A, Chiu C-H, Jost L (2014) *Annual Review of Ecology, Evolution,
  and Systematics* 45:297–324.
- Hsieh TC, Ma KH, Chao A (2016) *Methods in Ecology and Evolution*
  7:1451–1456.
- Jost L (2007) *Ecology* 88:2427–2439.
- Li D (2018) *Journal of Open Source Software* 3:1041.
