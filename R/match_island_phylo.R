#' Matches phylogeny and location data
#'
#' Given a phylogenetic tree and location information for each species of
#' interest, ensures that all species are included both in the phylogeny
#' and the location information. Any unmatched species are dropped.
#' \code{insitu} will print out messages clarifying which species were dropped
#' from both the tree and data (if any). It will also print out the first five
#' rows from the returned \code{sp_df} tibble to allow users a quick glance at
#' their summarized data to identify anything missing.
#'
#' @param phy The phylogenetic tree associated with your data
#' @param locs A dataframe with two columns: "species" and "locale". Each row
#' should represent a single locality where that species is located (e.g., if
#' a species is found in multiple localities, there should be multiple rows for
#' that species). This package focuses on island occurrences, so if a species is
#' found on the mainland, write its locality as "Mainland".
#' @param exclude (Logical) Set to TRUE if you want to exclude mainland species
#' from the output. Default: TRUE
#' @return A list with 3 items:
#' * `PAM`: A presence-absence matrix describing where species occur
#' * `sp_df`: A dataframe summarizing what species, and how many, are on each island
#' * `phy`: A pruned version of the user-provided phylogeny that includes only species that are in the user-provided locality data
#' @examples
#' # Read tree trimmed from Patton et al. 2021
#' tree <- ape::read.tree(system.file("extdata",
#'                                    "Patton_etal_trimmed.tree",
#'                                     package = "insitu"))
#' # Read species location dataframe
#' dat <- read.csv(system.file("extdata",
#'                             "anolis_dat.csv",
#'                              package = "insitu"))
#' # Match island data and phylogeny
#' matched <- match_island_phylo(phy = tree, locs = dat)
#'
#' @export

match_island_phylo <- function(phy, locs, exclude = TRUE){
  # If the user wants to exclude mainland species, do so
  if(exclude == TRUE){
    locs <- locs[which(locs$locale != "Mainland"),]
  }

  temp_df <- as.data.frame(unique(locs$species))
  rownames(temp_df) <- temp_df[,1]

  td <- geiger::treedata(phy, temp_df, warnings = FALSE)

  # Write a message about which species were dropped in each case
  drop_sp <- phy$tip.label[!(phy$tip.label %in% td$phy$tip.label)]
  if (!getOption("insitu.silent", FALSE)) {
    cli::cli_alert_info("Species dropped from the tree because they were not in the data: {drop_sp}")
  }

  # Difference between phy and data
  temp_dat <- as.data.frame(td$data)
  colnames(temp_dat) <- "species"

  drop_sp <- temp_df[,1][!(temp_df[,1] %in% temp_dat$species)]

  if (!getOption("insitu.silent", FALSE)) {
    cli::cli_alert_info("Species dropped from the data because they were not in the tree: {drop_sp}")
  }

  phy <- td$phy

  final_locs <- dplyr::inner_join(x = locs, y = temp_dat, by = "species")

  # Next, create the PAM and sp_df objects to return
  PAM <- reshape2::dcast(
    final_locs,
    locale ~ species,
    fun.aggregate = length,
    value.var = "species"
  )

  # Create sp_df, with a list of all species on each island and a count
  sp_df <- final_locs |>
    dplyr::group_by(.data$locale) |>
    dplyr::summarize(
      species_list = paste(.data$species, collapse = ", "),
      richness = dplyr::n_distinct(.data$species)
    )

  results <- list(
    PAM = PAM,
    sp_df = sp_df,
    phy = phy
  )

  if (!getOption("insitu.silent", FALSE)) {
    cli::cli_alert_info("Matching complete! Here are the first 5 locales in your data:")
    print(utils::head(sp_df, n = 5))
  }

  return(results)
}
