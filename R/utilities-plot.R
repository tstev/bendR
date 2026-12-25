# The colours come from the brand, `_brand.yml` in the package source, which
# isn't part of the built package. Plum and amber are the diverging pair that
# passed the colour checks; `mid` is a light tint of the brand grey, so that
# tiles near 0 stay visible on a white panel.
#
# `fill` is the diverging palette of the matrix plots, from -1 to 1 in steps
# of 0.2. Each arm keeps the hue of plum or amber, in OKLCH, and its OKLab
# lightness falls in a straight line from that of `mid` (0.95) at 0 to 0.40
# at -1 and 1, so that -r and r are equally light. The chroma rises to that
# of the brand colour where the arm reaches the brand colour's lightness and
# stays there. Amber sits at 0.6 and plum near -1, and all steps are in sRGB
# gamut.
plot_colours <- list(
  plum = "#5B3A8E",
  amber = "#B7791F",
  mid = "#F0EFF1",
  grey = "#6B6575",
  ink = "#2B2633",
  paper = "#FFFFFF",
  fill = c(
    "#533185",
    "#6F569E",
    "#8D7BB3",
    "#ADA1C8",
    "#CDC8DC",
    "#F0EFF1",
    "#DEC7AE",
    "#CB9F6D",
    "#B5781D",
    "#925700",
    "#703700"
  )
)

# the theme of the plots with axes
plot_theme <- function() {
  ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "top",
      text = ggplot2::element_text(colour = plot_colours$ink),
      axis.text = ggplot2::element_text(colour = plot_colours$ink)
    )
}
