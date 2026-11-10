# LIKELY UNUSED CANDIDATE — not currently reached from macroNowcast/outputNowcast;
# only called by scale_corp (also unused from production paths). Retained for review.
#' Corporate Color Palette Function
#'
#' This function retrieves a specified color palette for corporate visualizations. Users can select the palette type,
#' the number of colors to return, whether to reverse the order of the colors, and specify color names.
#' @keywords internal
#'
#' @param palette A character string indicating the desired color palette. Default is "full".
#' @param n An optional integer that specifies the number of colors to return from the selected palette. If NULL, all colors are returned.
#' @param reverse A logical value indicating whether to reverse the order of the returned colors. Default is FALSE.
#' @param names An optional character vector of color names to retrieve specific colors from the corporate color set. Default is NULL.
#' @return A character vector of color codes corresponding to the requested colors.
#' @details If specific color names are provided, the function checks for their existence within the corporate color definitions.
#' If the palette name is not recognized, the function raises an error. The function allows for the retrieval of a limited number of colors
#' and supports reversing the order of colors.
#'
#' @examples
#' \dontrun{
#' # Retrieve the full color palette
#' colors_full <- corp_pal()
#'
#' # Retrieve a limited number of colors from a specific palette
#' colors_limited <- corp_pal(palette = "primary", n = 2)
#'
#' # Retrieve colors using specific names
#' specific_colors <- corp_pal(names = c("primary_blue", "bright_blue"))
#'
#' # Retrieve colors in reverse order
#' reversed_colors <- corp_pal(reverse = TRUE)
#' }
#'
#' @export
#'
corp_pal <- function(palette = "full", n = NULL, reverse = FALSE, names = NULL) {

  if (!is.null(names)) {
    cols <- .corp_cols[names]
    if (anyNA(cols))
      stop("One or more colour names not found in corp_cols.")
  } else {
    if (!palette %in% names(.corp_palettes))
      stop("'palette' must be one of: ", paste(names(.corp_palettes), collapse = ", "))
    cols <- .corp_palettes[[palette]]
    if (!is.null(n)) cols <- cols[seq_len(n)]
  }
  if (reverse) cols <- rev(cols)
  cols
}
