# In-situ speciation index per island

Computes a standardized index of in-situ contribution to diversity for
each island. The index (isci) is the number of in-situ speciation events
on an island divided by the total branch length of the island's subtree.
This is, the sum of all branch lengths of all descendant tips that are
exclusively assigned to that island.

## Usage

``` r
insitu_speciation_index(phy, events)
```

## Arguments

- phy:

  Matched phylogenetic tree

- events:

  The data frame returned by `map_insitu_events`

## Value

A data frame with one row per island and columns:

- `island`:

  Island name.

- `n_insitu`:

  Number of in-situ speciation events.

- `island_bl`:

  Total branch length of the island subtree.

- `isci`:

  In-situ contribution index: `n_insitu / island_bl`.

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

# Find insitu speciation index for each island
ind <- insitu_speciation_index(phy = matched$phy, events = map_events)
```
