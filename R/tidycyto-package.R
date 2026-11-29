#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom rlang .data %||%
#' @importFrom tidyplots tidyplot
#' @importFrom isoband isolines
## usethis namespace: end
NULL

# Computed variable of the density raster, used in after_stat().
utils::globalVariables("density")
