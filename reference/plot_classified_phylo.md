# Dated phylogeny with branches and nodes colored by in-situ vs. colonization classification

Dated phylogeny with branches and nodes colored by in-situ vs.
colonization classification

## Usage

``` r
plot_classified_phylo(phy, events, PAM)
```

## Arguments

- phy:

  The phylogenetic tree associated with your data

- events:

  The dataframe returned by `map_insitu_events`. If the user would like
  to input a custom dataframe, ensure that it has the following columns:
  node (internal node numbers associated with the given phylogenetic
  tree), island (the name of the island associated with the ancestral
  state for that node), and in_situ (logical - whether in situ
  speciation occurred at the given node).

- PAM:

  The presence-absence matrix associated with your data as returned by
  the `match_island_phylo` function.

## Examples

``` r
# Read tree trimmed from Patton et al. 2021
tree <- ape::read.tree(system.file("extdata",
                                   "Patton_etal_trimmed.tree",
                                    package = "insitu"))
# Read species location dataframe
dat <- read.csv(system.file("extdata",
                            "anolis_dat.csv",
                             package = "insitu"))
# Match island data and phylogeny
matched <- match_island_phylo(phy = tree, locs = dat)
#> ℹ Species dropped from the tree because they were not in the data: transversalis and heterodermus
#> ℹ Species dropped from the data because they were not in the tree: loysiana
#> ℹ Matching complete! Here are the first 5 locales in your data:
#> # A tibble: 5 × 3
#>   locale           species_list                                         richness
#>   <chr>            <chr>                                                   <int>
#> 1 Cat Island       distichus                                                   1
#> 2 Cuba             luteogularis, equestris, alutaceus, vanidicus, porc…       10
#> 3 Hispaniola       coelestinus, aliniger, bahorucoensis, olssoni, inso…       10
#> 4 Ile de la Tortue distichus                                                   1
#> 5 Jamaica          valencienni, lineatopus, garmani, grahami, sagrei           5

# Run ASR
asr_insitu <- run_geo_asr(phy = matched$phy, PAM = matched$PAM)

# Create event object
map_events <- map_insitu_events(recons = asr_insitu,
                                phy = matched$phy,
                                PAM = matched$PAM,
                                threshold = 0.5)

# Plot phylogeny including in situ vs colonization classification
plot_classified_phylo(phy = matched$phy,
                      events = map_events,
                      PAM = matched$PAM)


```
