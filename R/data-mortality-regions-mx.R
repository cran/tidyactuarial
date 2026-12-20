#' Central death rates for world regions, 2019 and 2021
#'
#' Official single-age central death rates \eqn{m_x} from the United Nations
#' World Population Prospects 2024 for the same 95 countries and aggregates
#' as \code{\link{mortality_regions}}, for the years 2019 and 2021.
#' Together with the 2023 rates in \code{mortality_regions}, they allow
#' comparing period life tables before, during and after COVID-19.
#'
#' @format A tibble with 57,570 rows and 11 columns:
#' \describe{
#'   \item{location_code, location, iso3, level, region, subregion}{Area
#'     identifiers and geographic labels, identical to those of
#'     \code{mortality_regions}.}
#'   \item{year}{Calendar year of the period estimate.}
#'   \item{sex}{\code{"male"}, \code{"female"} or \code{"both"}.}
#'   \item{x}{Exact age at the start of the interval, 0 to 100.}
#'   \item{open_interval}{\code{TRUE} for the open interval 100+.}
#'   \item{mx}{Published central death rate per person-year.}
#' }
#'
#' @details
#' Only published rates are distributed: no \eqn{q_x}, \eqn{l_x} or
#' \eqn{e_x} is reconstructed. Converting \eqn{m_x} into \eqn{q_x} requires
#' an assumption about \eqn{a_x}; \code{\link{lifetable}} uses
#' \code{ax = 0.5} by default, so its \eqn{e_x} can differ slightly from the
#' official values in \code{mortality_regions}. The same source reproduces
#' \code{mortality_regions$mx} exactly for 2023. Drop the open interval
#' (\code{x < 100}) or close it explicitly before whole-life valuation.
#'
#' @source United Nations, Department of Economic and Social Affairs,
#'   Population Division (2024). World Population Prospects 2024, object
#'   \code{mx1dt} of the official R package \code{wpp2024} version 1.1-3,
#'   \url{https://github.com/PPgp/wpp2024}. Data attribution: United Nations,
#'   CC BY 3.0 IGO \url{https://creativecommons.org/licenses/by/3.0/igo/}.
#'   No endorsement by the United Nations is implied.
#'
#' @examples
#' colombia <- subset(mortality_regions_mx,
#'                    location == "Colombia" & sex == "both" & x < 100)
#' e0 <- sapply(c(2019, 2021), function(y) {
#'   d <- colombia[colombia$year == y, ]
#'   e_x(lifetable(x = d$x, mx = d$mx, radix = 1e5), x = 0)
#' })
#' setNames(round(e0, 2), c(2019, 2021))
#'
#' @docType data
#' @keywords datasets
"mortality_regions_mx"
