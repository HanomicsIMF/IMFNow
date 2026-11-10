#' Custom Theme for IMF Plots
#'
#' This function creates a custom ggplot2 theme tailored for IMF visualizations.
#' It modifies the minimal theme by adjusting various aesthetic elements such as
#' font, grid lines, legend position, and text properties.
#'
#' @return A ggplot2 theme object with custom settings.
#' @details The theme includes:
#' - Arial Narrow as the primary font
#' - Major and minor grid lines hidden
#' - Legend positioned at the top with no title
#' - Custom styles for plot title, subtitle, caption, axis titles, and axis text
#'
#' @examples
#' # Use the theme in a ggplot
#' library(ggplot2)
#' ggplot(mtcars, aes(mpg, wt)) +
#'   geom_point() +
#'   theme_IMF()
#'
#' @export
#'
theme_IMF <- function(){
  # Preferred fonts; fall back to sans if unavailable (common on Unix/macOS)
  sys_fonts <- if (exists("pdfFonts", where = "package:grDevices"))
    names(grDevices::pdfFonts()) else character(0)

  font      <- if ("Arial Narrow" %in% sys_fonts) "Arial Narrow" else ""
  font_bold <- if ("Arial Black"  %in% sys_fonts) "Arial Black"  else ""

  theme_minimal() %+replace%
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "top",
      legend.title = element_blank(),
      axis.line = element_line(color = .corp_cols["subgray"], linewidth = 1, linetype = "solid"),
      plot.title = element_text(
        family = font_bold,
        size = 14,
        face = 'bold',
        color = .corp_cols["maingray"],
        hjust = 0,
        vjust = 2),

      plot.subtitle = element_text(
        family = font,
        size = 11,
        face = "italic",
        color = .corp_cols["subgray"],
        hjust = 0),

      plot.caption = element_text(
        family = font,
        size = 8,
        color = .corp_cols["subgray"],
        hjust = 0,
        vjust = -2),

      axis.title = element_text(
        family = font,
        size = 10,
        color = .corp_cols["maingray"]),

      axis.text = element_text(
        family = font,
        size = 10,
        color = .corp_cols["maingray"]),

      legend.text = element_text(
        family = font,
        size = 10,
        color = .corp_cols["maingray"]),

    )
}
