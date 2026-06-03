# R/pkg-deps.R

#' Package imports
#'
#' Centralized namespace imports for this package.
#'
#' @keywords internal
#'
#' @importFrom mgcv gam anova.gam
#' @importFrom lme4 lmer
#' @importFrom MASS ginv mvrnorm
#' @importFrom stats lm median model.matrix predict update var qnorm manova anova rt
#'    fligner.test bartlett.test kruskal.test aov as.formula coef p.adjust resid residuals
#'    rnorm rbinom runif prcomp sd cov cov2cor mad
#' @importFrom dplyr bind_rows mutate select arrange filter group_by group_split pull
#'    distinct left_join across everything
#' @importFrom magrittr %>%
#' @importFrom utils globalVariables modifyList
#' @importFrom purrr map_dfr map
#' @importFrom tidyr pivot_wider extract pivot_longer
#' @importFrom broom tidy
#' @importFrom car leveneTest
#' @importFrom ggplot2 ggplot aes geom_tile geom_text scale_fill_gradientn geom_density facet_wrap
#'    labs theme_minimal theme element_text element_blank geom_histogram scale_fill_manual after_stat
#'    coord_equal scale_color_brewer element_rect geom_point element_line stat_ellipse unit scale_y_discrete
#'
#' @importFrom MCMCpack rinvgamma riwish
#'
#'
#' @noRd
NULL
