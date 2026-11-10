# LIKELY UNUSED CANDIDATE — not currently reached from macroNowcast/outputNowcast;
# not called by any other R/ code. Retained for review.
#' Custom Scale Function for Corporate Colors
#'
#' This function creates a manual scale for color or fill aesthetics in ggplot2 based on a specified corporate color palette.
#' Users can choose the palette type, the number of colors, whether to reverse the order of colors, and specific color names.
#' @keywords internal
#'
#' @param palette A character string indicating the desired color palette. Default is "full".
#' @param n An optional integer specifying the number of colors to return from the selected palette. Default is NULL, which returns all colors.
#' @param reverse A logical value indicating whether to reverse the order of the returned colors. Default is FALSE.
#' @param names An optional character vector of color names to specify which colors to retrieve. Default is NULL.
#' @param color A logical value indicating whether to create a color scale (TRUE) or a fill scale (FALSE). Default is TRUE.
#' @param ... Additional arguments passed to `ggplot2::scale_colour_manual` or `ggplot2::scale_fill_manual`.
#' @return A ggplot2 scale object (either color or fill) with the specified corporate colors.
#' @details The function relies on the `corp_pal` function to retrieve the appropriate colors. It checks whether the user wants
#' to create a color scale or a fill scale, and calls the relevant ggplot2 function accordingly.
#'
#' @examples
#' \dontrun{
#' # Create a ggplot with a custom color scale
#' library(ggplot2)
#' ggplot(mtcars, aes(x = mpg, y = wt, color = factor(cyl))) +
#'   geom_point() +
#'   scale_corp(palette = "primary")
#'
#' # Create a ggplot with a custom fill scale
#' ggplot(mtcars, aes(x = factor(cyl), fill = factor(cyl))) +
#'   geom_bar() +
#'   scale_corp(color = FALSE, palette = "full")
#' }
#'
#' @export
#'
scale_corp <- function(palette = "full", n = NULL, reverse = FALSE,
                              names = NULL, color = TRUE,...) {
  cols <- corp_pal(palette, n, reverse, names)
  if(isTRUE(color)){
      ggplot2::scale_colour_manual(values = cols, ...)
  } else {
      ggplot2::scale_fill_manual(values = cols, ...)
  }
}
