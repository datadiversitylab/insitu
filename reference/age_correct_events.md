# Flags and filters in-situ events relative to island formation age

Compares the age of each classified node to the formation age of the
island it is assigned to. Nodes that predate island formation are
biologically impossible and represent either errors in the ancestral
state reconstruction or lineages whose common ancestor actually predates
the island. These nodes are flagged and optionally removed. This
function also computes island-age-corrected rates by replacing the full
path length denominator with the time elapsed since island formation.

## Usage

``` r
age_correct_events(events, phy, island_ages, remove_predating = FALSE)
```

## Arguments

- events:

  The data frame returned by `map_insitu_events`.

- phy:

  The matched phylogenetic tree.

- island_ages:

  A named numeric vector of island formation ages, in the same units as
  the branch lengths of `phy`. Names must match the island names in
  `events`.

- remove_predating:

  Logical. If `TRUE`, nodes that predate island formation are removed
  from the returned events table. If `FALSE` (default), they are
  retained but flagged in the `predates_island` column.

## Value

The events data frame with three additional columns:

- `node_age`:

  Age of the node in the same units as branch lengths (time before
  present).

- `island_age`:

  Formation age of the island assigned to that node.

- `predates_island`:

  Logical. `TRUE` if the node age exceeds the island formation age,
  meaning the event predates the island's existence.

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

# Flag likely errors based on island age
correct_events <- age_correct_events(events = map_events,
                                     phy = matched$phy,
                                     island_ages = ages,
                                     remove_predating = FALSE)
#> 2 node(s) predate their island's formation age and are flagged.

```
