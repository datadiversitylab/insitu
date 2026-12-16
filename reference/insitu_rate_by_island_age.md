# Computes island-age-corrected in-situ speciation rates

Gives the rate of in-situ speciation per unit time that the island has
existed. This approach allows for comparing diversification dynamics
across islands of different geological ages. Events that predate island
formation are excluded from the count before computing rates.

## Usage

``` r
insitu_rate_by_island_age(phy, events, island_ages)
```

## Arguments

- phy:

  The matched phylogenetic tree.

- events:

  The data frame returned by
  [`age_correct_events`](https://datadiversitylab.github.io/insitu/reference/age_correct_events.md),
  which must include `node_age`, `island_age`, and `predates_island`
  columns.

- island_ages:

  A named numeric vector of island formation ages, in the same units as
  branch lengths.

## Value

A data frame with one row per island and columns:

- `island`:

  Island name.

- `n_insitu`:

  Number of valid in-situ events (excluding those predating the island).

- `island_age`:

  Island formation age.

- `insitu_rate_corrected`:

  In-situ events per unit time since island formation.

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

# Create named numeric vector of island ages
# (Simply as an example and not accurate ages)
ages <- c(42, 50, 25, 46, 10, 15)
island_names <- c("Cuba", "Hispaniola", "Jamaica", "Puerto Rico",
"Cat Island", "Ile de la Tortue")

# Assign the names to the numeric vector
names(ages) <- island_names

# Remove likely errors based on island age
correct_events <- age_correct_events(events = map_events,
                                     phy = matched$phy,
                                     island_ages = ages,
                                     remove_predating = TRUE)
#> 2 node(s) predate their island's formation age and have been removed.

# Get rate of in situ speciation per unit time that the island has existed
rate_age <- insitu_rate_by_island_age(phy = matched$phy,
                                      events = correct_events,
                                      island_ages = ages)

```
