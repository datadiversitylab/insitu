# Computes per-node probabilities of island presence for all internal nodes

Computes per-node probabilities of island presence for all internal
nodes

## Usage

``` r
insitu_confidence(recons)
```

## Arguments

- recons:

  A list of ancestral state reconstructions returned by `run_geo_asr`.

## Value

A data frame with one row per node per island and columns:

- `node`:

  Internal node number.

- `island`:

  Island name.

- `prob`:

  Probability of the ancestor being present on the island.

- `support`:

  Qualitative support level: `"high"` (prob \>= 0.75), `"moderate"`
  (prob \>= 0.5), or `"low"` (prob \< 0.5).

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

# Per-node probabilities of island presence
conf <- insitu_confidence(asr_insitu)
```
