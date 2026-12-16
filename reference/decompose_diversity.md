# Partition island species richness into in-situ, import, and export components

For each island, counts in-situ speciation, import, and export events.
In-situ speciation events are identified as cases in which an ancestral
node is assigned to the same region as its descendant. Import events are
cases where a descendant node is assigned to a different region than its
ancestor. Export events are instances where the ancestral node is
assigned to the focal island while its descendant is assigned to a
different region. Both ancestor and descendant must be assigned to a
region for any event to be detected.

## Usage

``` r
decompose_diversity(phy, events, PAM)
```

## Arguments

- phy:

  The matched phylogenetic tree.

- events:

  The data frame returned by `map_insitu_events`, with columns `node`,
  `island`, `in_situ`, `export`, and `import`.

- PAM:

  The presence-absence matrix with islands as rows and species as
  columns, with a `locale` column for island names.

## Value

A data frame with one row per island and columns:

- `island`:

  Island name.

- `n_species`:

  Total extant species on the island.

- `n_insitu`:

  Species derived from in-situ speciation.

- `n_import`:

  Import events into this island.

- `n_export`:

  Export events out of this island.

- `prop_insitu`:

  Proportion of species from in-situ speciation.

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

# Decompose diversity
div <- decompose_diversity(phy = matched$phy, events = map_events, PAM = matched$PAM)
```
