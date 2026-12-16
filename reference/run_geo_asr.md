# Run geographic state ASR

Runs island-specific ancestral state reconstructions that estimate the
geographic location of ancestral nodes.

## Usage

``` r
run_geo_asr(phy, PAM, model = "ER", ...)
```

## Arguments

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

- model:

  The transition model to use in
  [`phytools::make.simmap`](https://rdrr.io/pkg/phytools/man/make.simmap.html).
  See documentation for
  [`ape::ace`](https://rdrr.io/pkg/ape/man/ace.html) for more
  information. Default: ER

- ...:

  Further arguments that may be passed to
  [`ape::ace`](https://rdrr.io/pkg/ape/man/ace.html)

## Value

A list of island-specific ancestral state reconstructions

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
```
