#' Example Nowcasting Datasets
#'
#' A named list of two quarterly data frames, Uganda (\code{UGA}) and Brazil
#' (\code{BRA}), used in the vignettes, the examples and the tests to
#' demonstrate the nowcasting pipeline. Every series comes from a publicly
#' available source (listed below); the data are a frozen snapshot taken in
#' October 2026 and are not updated.
#'
#' Each data frame has a \code{date} column (first day of the quarter), the
#' target \code{gdp} (year-on-year growth of real GDP, per cent) and the
#' predictors. The last row has \code{gdp = NA}: it is the quarter to nowcast,
#' with every predictor observed. Monthly series were aggregated to calendar
#' quarters (mean of the months, end of quarter for the credit stock, median
#' of the months for the satellite aggregates) before the transformation
#' given below.
#'
#' @format A named list of two data frames, keyed by ISO3 country code:
#' \describe{
#'   \item{UGA}{Uganda, 54 rows (2013Q1 to 2026Q2), 12 columns.
#'     \code{gdp}: real GDP at constant 2016/17 prices, original (not
#'     seasonally adjusted) estimates, year-on-year growth; Uganda Bureau of
#'     Statistics, Quarterly GDP release for Q3 2025/26. Bank of Uganda,
#'     "Disseminated indicators" workbook (monthly sheet): \code{ciea}
#'     (composite index of economic activity, y/y \%), \code{business_indicator}
#'     (business tendency indicator, level), \code{domestic_credit}
#'     (Shs billion, end of quarter, y/y \%), \code{exports} (goods, f.o.b.,
#'     US$ million, y/y \%), \code{trade_terms} (terms of trade index, y/y \%),
#'     \code{reer} (real effective exchange rate, y/y \%). \code{wui}: World
#'     Uncertainty Index, three-quarter weighted moving average (Ahir, Bloom
#'     and Furceri, worlduncertaintyindex.com). Satellite aggregates computed
#'     by the authors from public remote-sensing products: \code{ndvi_anomaly}
#'     (vegetation-index anomaly, FAO/NOAA, level), \code{no2} (tropospheric
#'     NO\eqn{_2} column density, ESA Sentinel-5P TROPOMI / NASA Aura OMI,
#'     y/y log difference x 100), \code{ntl} (night-time lights, NASA VIIRS
#'     Black Marble, y/y log difference x 100).}
#'   \item{BRA}{Brazil, 55 rows (2013Q1 to 2026Q3), 16 columns, every
#'     predictor retrieved from FRED (Federal Reserve Bank of St. Louis) with
#'     the original publisher in brackets. \code{gdp}: real GDP, seasonally
#'     adjusted, year-on-year growth (IMF International Financial Statistics,
#'     FRED series NGDPRSAXDCBRQ). Levels: \code{ip_yoy} (industrial production
#'     excluding construction, y/y \%, OECD), \code{retail_volume_yoy} (retail
#'     trade volume, y/y \%, OECD), \code{bts_mfg_confidence} and
#'     \code{bts_services_confidence} (business confidence balances, OECD),
#'     \code{consumer_confidence} (OECD), \code{capacity_utilisation}
#'     (manufacturing, \%, OECD), \code{interbank_rate} (\%, OECD). Year-on-year
#'     per cent changes: \code{exports_usd} and \code{imports_usd} (goods, IMF
#'     IFS), \code{share_prices} (OECD), \code{fx_lcu_per_usd} (reals per US
#'     dollar, Federal Reserve H.10), \code{pironore} and \code{psoybean}
#'     (global iron ore and soybean prices, IMF). \code{wui}: as for Uganda.}
#' }
#'
#' @source Uganda Bureau of Statistics (ubos.org); Bank of Uganda
#'   (bou.or.ug); FRED, Federal Reserve Bank of St. Louis
#'   (fred.stlouisfed.org), redistributing OECD, IMF and Federal Reserve
#'   series; Ahir, Bloom and Furceri, World Uncertainty Index
#'   (worlduncertaintyindex.com); authors' calculations from NASA, ESA and
#'   FAO/NOAA remote-sensing products. Retrieved 23 October 2026.
#'
#' @examples
#' data("data_example", package = "IMFNow")
#' names(data_example)
#' str(data_example[["UGA"]][, 1:5])
#' tail(data_example[["BRA"]][, c("date", "ip_yoy", "gdp")], 3)
"data_example"
