# Uses stochastic character mapping to propagate ASR uncertainty through speciation classifications. Posterior distribution of in-situ event counts

When multiple trees are provided, the function propagates ASR
uncertainty from the stochastic mapping itself, and phylogenetic
uncertainty from the distribution of trees.

## Usage

``` r
simmap_insitu(phy, PAM, model = "ER", nsim = 10)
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

- nsim:

  The number of simulations to use in
  [`phytools::make.simmap`](https://rdrr.io/pkg/phytools/man/make.simmap.html)
  Default: 10

## Value

A list of island-specific ancestral state reconstructions

## Examples

``` r
# Read in example tree
tree <- ape::read.tree(system.file("extdata/Patton_etal_trimmed.tree",
                                   package = "insitu"))

# Read in example dataset
dat <- read.csv(system.file("extdata/anolis_dat.csv",
                            package = "insitu"))

# Ensure that species represented in both the tree and data are the same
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

# User stochastic character mapping to propagate ASR uncertainty
# \donttest{
simmap_results <- simmap_insitu(phy = matched$phy,
                                PAM = matched$PAM,
                                model = "ER",
                                nsim = 2)
#> Running MCMC burn-in. Please wait....
#> Running 200 generations of MCMC, sampling every 100 generations.
#> Please wait....
#> 
#> Running MCMC burn-in. Please wait....
#> Running 200 generations of MCMC, sampling every 100 generations.
#> Please wait....
#> 
#> Running MCMC burn-in. Please wait....
#> Running 200 generations of MCMC, sampling every 100 generations.
#> Please wait....
#> 
#> Running MCMC burn-in. Please wait....
#> Running 200 generations of MCMC, sampling every 100 generations.
#> Please wait....
#> 
#> Running MCMC burn-in. Please wait....
#> Running 200 generations of MCMC, sampling every 100 generations.
#> Please wait....
#> 
#> Running MCMC burn-in. Please wait....
#> Running 200 generations of MCMC, sampling every 100 generations.
#> Please wait....
#> 
# }
```
