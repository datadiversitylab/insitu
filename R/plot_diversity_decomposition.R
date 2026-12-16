#' Stacked bar chart of in-situ, import, and export diversity per island
#'
#' For each island, plots a stacked bar showing the number of in-situ
#' speciation, import, and export events as returned by
#' \code{decompose_diversity}.
#'
#' @param div A data frame returned by \code{decompose_diversity}.
#'
#' @return Invisibly returns the matrix used for plotting.
#'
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
#' # Run ASR
#' asr_insitu <- run_geo_asr(phy = matched$phy, PAM = matched$PAM)
#'
#' # Create event object
#' map_events <- map_insitu_events(recons = asr_insitu,
#'                                 phy = matched$phy,
#'                                 PAM = matched$PAM,
#'                                 threshold = 0.5)
#'
#' # Decompose diversity
#' div <- decompose_diversity(phy = matched$phy,
#'                            events = map_events,
#'                            PAM = matched$PAM)
#'
#' # Plot diversity decomposition
#' plot_diversity_decomposition(div)
#'
#' @export
plot_diversity_decomposition <- function(div) {
  mat <- rbind(
    in_situ = div$n_insitu,
    import  = div$n_import,
    export  = div$n_export
  )
  colnames(mat) <- div$island

  colors <- c(in_situ = "#E69F00", import = "#56B4E9", export = "#009E73")

  graphics::barplot(mat,
          col = colors,
          border  = NA,
          legend = rownames(mat),
          args.legend = list(bty = "n", cex = 0.8),
          ylab = "Number of events",
          las = 2,
          main = "Diversity decomposition per island")

  invisible(mat)
}
