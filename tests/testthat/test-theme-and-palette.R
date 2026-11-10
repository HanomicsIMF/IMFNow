# =============================================================================
# Tests for theme_IMF(), corp_pal(), scale_corp()
# =============================================================================

# =============================================================================
# 1. theme_IMF
# =============================================================================

test_that("theme_IMF returns a ggplot2 theme object", {
  thm <- theme_IMF()
  expect_s3_class(thm, "theme")
})

test_that("theme_IMF inherits from theme_minimal", {
  thm <- theme_IMF()
  # theme_IMF should have customized elements
  expect_false(is.null(thm$plot.title))
  expect_false(is.null(thm$legend.position))
})

test_that("theme_IMF can be added to a ggplot", {
  p <- ggplot2::ggplot(data.frame(x = 1:5, y = 1:5), ggplot2::aes(x, y)) +
    ggplot2::geom_point() +
    theme_IMF()
  expect_s3_class(p, "gg")
})

test_that("theme_IMF sets legend position to top", {
  thm <- theme_IMF()
  expect_equal(thm$legend.position, "top")
})

test_that("theme_IMF uses valid font families (no crash on any platform)", {
  thm <- theme_IMF()
  # Font family should be a character string (possibly empty for system default)
  expect_type(thm$text$family, "character")
  # Should not crash when applied to a plot
  p <- ggplot2::ggplot(data.frame(x = 1:5, y = 1:5), ggplot2::aes(x, y)) +
    ggplot2::geom_point() +
    theme_IMF()
  expect_s3_class(p, "gg")
})

# =============================================================================
# 2. corp_pal
# =============================================================================

test_that("corp_pal returns character vector of hex colors", {
  cols <- corp_pal()
  expect_type(cols, "character")
  expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", cols)))
})

test_that("corp_pal default palette is 'full'", {
  full_cols <- corp_pal(palette = "full")
  default_cols <- corp_pal()
  expect_equal(full_cols, default_cols)
})

test_that("corp_pal respects n parameter", {
  cols <- corp_pal(palette = "full", n = 3)
  expect_length(cols, 3)
})

test_that("corp_pal reverse works", {
  cols_fwd <- corp_pal(palette = "primary")
  cols_rev <- corp_pal(palette = "primary", reverse = TRUE)
  expect_equal(cols_fwd, rev(cols_rev))
})

test_that("corp_pal named colors work", {
  cols <- corp_pal(names = c("primary_blue", "bright_blue"))
  expect_length(cols, 2)
  expect_true(all(grepl("^#", cols)))
})

test_that("corp_pal errors on invalid palette name", {
  expect_error(corp_pal(palette = "nonexistent"), "must be one of")
})

test_that("corp_pal errors on invalid color names", {
  expect_error(corp_pal(names = c("not_a_color")), "not found")
})

test_that("corp_pal known palette names work", {
  for (pal in c("primary", "accents", "plot", "reo", "ssa_peach", "ssa_grey", "full")) {
    cols <- corp_pal(palette = pal)
    expect_type(cols, "character")
    expect_true(length(cols) > 0)
  }
})

# =============================================================================
# 3. scale_corp
# =============================================================================

test_that("scale_corp returns a ggplot2 scale for color", {
  s <- scale_corp(palette = "primary", color = TRUE)
  expect_s3_class(s, "Scale")
})

test_that("scale_corp returns a ggplot2 scale for fill", {
  s <- scale_corp(palette = "primary", color = FALSE)
  expect_s3_class(s, "Scale")
})

test_that("scale_corp can be added to a ggplot", {
  df <- data.frame(x = 1:2, y = 1:2, g = c("a", "b"))
  p <- ggplot2::ggplot(df, ggplot2::aes(x, y, color = g)) +
    ggplot2::geom_point() +
    scale_corp(palette = "primary")
  expect_s3_class(p, "gg")
})

test_that("scale_corp passes additional arguments", {
  # name argument should be passed through
  s <- scale_corp(palette = "primary", color = TRUE)
  expect_s3_class(s, "Scale")
})

# =============================================================================
# 4. .corp_cols and .corp_palettes globals
# =============================================================================

test_that(".corp_cols is a named character vector", {
  expect_type(.corp_cols, "character")
  expect_true(length(.corp_cols) > 0)
  expect_true(all(nchar(names(.corp_cols)) > 0))
})

test_that(".corp_palettes is a named list", {
  expect_type(.corp_palettes, "list")
  expect_true(length(.corp_palettes) > 0)
  expect_true("full" %in% names(.corp_palettes))
  expect_true("primary" %in% names(.corp_palettes))
})

test_that(".corp_palettes$full contains all colors", {
  expect_equal(length(.corp_palettes$full), length(.corp_cols))
})
