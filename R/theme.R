# theme.R - shared colours and ggplot theme
SERIES_1 <- "#257de0"   # blue
SERIES_2 <- "#f47230"   # orange
SEQ_DARK <- "#1b64be"
GRID_GREY <- "#e6e6e6"
TEXT_1 <- "#191919"
TEXT_2 <- "#666666"

theme_report <- function(base = 11) {
  ggplot2::theme_minimal(base_size = base) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", colour = TEXT_1),
      plot.subtitle = ggplot2::element_text(colour = TEXT_2, size = base - 1.5),
      plot.caption = ggplot2::element_text(colour = TEXT_2, size = base - 3, hjust = 0),
      axis.text = ggplot2::element_text(colour = TEXT_2),
      axis.title = ggplot2::element_text(colour = TEXT_2),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#eeeeee", linewidth = 0.4),
      plot.title.position = "plot", plot.caption.position = "plot"
    )
}
