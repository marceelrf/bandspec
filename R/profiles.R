# Line-shape profiles ---------------------------------------------------------
#
# All profiles are area-normalised: with `amp = 1` the curve integrates to 1,
# so `amp` is the band area. `sigma` is the Gaussian standard deviation and
# `gamma` the Lorentzian half width at half maximum (HWHM), the same
# convention as `RcppFaddeeva::Voigt()`.

#' Band profiles
#'
#' Area-normalised line shapes used by bandspec. With `amp = 1` each curve
#' integrates to 1, so `amp` is the band **area**.
#'
#' * `profile_gauss()`: Gaussian with standard deviation `sigma`.
#' * `profile_lorentz()`: Lorentzian (Cauchy) with half width at half maximum
#'   `gamma`.
#' * `profile_voigt()`: Voigt profile, the convolution of the two above,
#'   computed from the real part of the Faddeeva function
#'   \eqn{V(x) = \mathrm{Re}[w(z)] / (\sigma\sqrt{2\pi})}, with
#'   \eqn{z = (x - x_0 + i\gamma) / (\sigma\sqrt{2})}. The Faddeeva function is
#'   evaluated with the rational approximation of Weideman (1994), accurate to
#'   about 1e-12 relative to the peak height. `gamma = 0` gives the Gaussian
#'   and `sigma = 0` the Lorentzian exactly.
#'
#' @param x Numeric vector of positions (e.g. wavenumbers).
#' @param x0 Band centre.
#' @param sigma Gaussian standard deviation (> 0).
#' @param gamma Lorentzian half width at half maximum (> 0).
#' @param amp Band area (scale factor). Default 1.
#'
#' @return Numeric vector with the same length as `x`.
#'
#' @references Weideman, J. A. C. (1994). Computation of the complex error
#'   function. *SIAM Journal on Numerical Analysis*, 31(5), 1497-1518.
#'   \doi{10.1137/0731077}
#'
#' @examples
#' x <- seq(1000, 1200, by = 1)
#' g <- profile_gauss(x, x0 = 1100, sigma = 10)
#' l <- profile_lorentz(x, x0 = 1100, gamma = 10)
#' v <- profile_voigt(x, x0 = 1100, sigma = 10, gamma = 5, amp = 2)
#' sum(v) # close to 2 (the area), since the step is 1
#' @name profiles
NULL

#' @rdname profiles
#' @export
profile_gauss <- function(x, x0, sigma, amp = 1) {
  amp * stats::dnorm(x, mean = x0, sd = sigma)
}

#' @rdname profiles
#' @export
profile_lorentz <- function(x, x0, gamma, amp = 1) {
  amp * gamma / (pi * ((x - x0)^2 + gamma^2))
}

#' @rdname profiles
#' @export
profile_voigt <- function(x, x0, sigma, gamma, amp = 1) {
  if (length(sigma) == 1L && sigma == 0) return(profile_lorentz(x, x0, gamma, amp))
  if (length(gamma) == 1L && gamma == 0) return(profile_gauss(x, x0, sigma, amp))
  z <- complex(real = x - x0, imaginary = gamma) / (sigma * sqrt(2))
  amp * Re(faddeeva(z)) / (sigma * sqrt(2 * pi))
}

# Coefficients of Weideman's rational approximation, computed once.
.weideman_coef <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    N <- 32L
    M <- 2L * N
    M2 <- 2L * M
    k <- seq(-M + 1L, M - 1L)
    L <- sqrt(N / sqrt(2))
    theta <- k * pi / M
    t <- L * tan(theta / 2)
    f <- c(0, exp(-t^2) * (L^2 + t^2))
    # fftshift for an even-length vector
    f <- c(f[(M + 1L):M2], f[1L:M])
    a <- Re(stats::fft(f)) / M2
    a <- rev(a[2L:(N + 1L)])
    cache <<- list(a = a, L = L)
    cache
  }
})

# Faddeeva function w(z) = exp(-z^2) erfc(-iz) for Im(z) >= 0.
faddeeva <- function(z) {
  cf <- .weideman_coef()
  L <- cf$L
  iz <- complex(real = -Im(z), imaginary = Re(z)) # i * z
  den <- L - iz
  Z <- (L + iz) / den
  # Horner evaluation of the polynomial with coefficients `a`
  p <- complex(length.out = length(z))
  for (coef in cf$a) p <- p * Z + coef
  2 * p / den^2 + (1 / sqrt(pi)) / den
}

# Height (value at the centre) and FWHM of each profile ------------------------

band_height <- function(type, sigma, gamma, amp) {
  vapply(seq_along(type), function(i) {
    switch(type[i],
      gaussian   = profile_gauss(0, 0, sigma[i], amp[i]),
      lorentzian = profile_lorentz(0, 0, gamma[i], amp[i]),
      voigtian   = profile_voigt(0, 0, sigma[i], gamma[i], amp[i])
    )
  }, numeric(1))
}

# Olivero & Longbothum (1977) approximation for the Voigt FWHM (~0.02 %).
band_fwhm <- function(type, sigma, gamma) {
  fG <- 2 * sqrt(2 * log(2)) * sigma
  fL <- 2 * gamma
  out <- rep(NA_real_, length(type))
  out[type == "gaussian"] <- fG[type == "gaussian"]
  out[type == "lorentzian"] <- fL[type == "lorentzian"]
  v <- type == "voigtian"
  out[v] <- 0.5346 * fL[v] + sqrt(0.2166 * fL[v]^2 + fG[v]^2)
  out
}
