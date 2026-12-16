# Applies decision rules to reconstructed nodes to classify each speciation event as in-situ, colonization, or ambiguous

For each relevant node, looks at descendants and determines whether they
are on the same island. If so, refers to the ancestral state
reconstruction to infer whether an in situ speciation event occurred on
this island.

## Usage

``` r
map_insitu_events(recons, phy, PAM, threshold = 0.5)
```

## Arguments

- recons:

  A list of ancestral state reconstructions returned by `run_geo_asr`.
  We do not recommend inputting a custom list for this function, but if
  you need to, make sure that the list is composed of
  [`ape::ace`](https://rdrr.io/pkg/ape/man/ace.html) objects, each named
  after a locality. Refer to `run_geo_asr` for more information about
  how the original function estimates ancestral states.

- phy:

  The phylogenetic tree associated with your data

- PAM:

  A presence-absence matrix reflecting where each species of interest is
  located. The `match_island_phylo` function will create this PAM, but
  if the user would prefer to input a custom PAM, make sure that it has
  a column titled "locale" with the name of an island in each row, and
  each subsequent column is titled with a species name. Each species
  column should include either a 0 (absence) or a 1 (presence),
  signifying whether that species occurs on the island in a given row.

- threshold:

  The threshold of probability at which it is reasonable to infer that a
  given ancestral node occurred on the same island as a given set of
  tips. Default: 0.5

## Value

A dataframe including node numbers, islands associated with those nodes,
and whether an in situ speciation event was likely at that node/island
combination. The columns are as follows:

- `node`:

  Node number.

- `island`:

  Island name.

- `ancestor_presence_prob`:

  Probability that the node's ancestor was on the same island.

- `in_situ`:

  Whether there was an in situ speciation event at this node
  (conditioned on the provided threshold).

- `export`:

  If there was a transition from one island to another identified, this
  column containss the island from which the lineage originated.

- `import`:

  If there was a transition from one island to another identified, this
  column contains the island that the lineage colonized.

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
```
