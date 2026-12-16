# Reading spectra in the tidyspec layout ----------------------------------------
#
# bandspec does no pre-processing: it expects the wide layout produced by
# tidyspec, one wavenumber column plus one column per spectrum.

# Wavenumber column: explicit `wn_col` (name or position) or the default set
# with tidyspec::set_spec_wn().
resolve_wn_col <- function(.data, wn_col = NULL, call = rlang::caller_env()) {
  if (!is.data.frame(.data)) {
    rlang::abort("`.data` must be a data.frame or tibble in the tidyspec layout.", call = call)
  }
  if (is.null(wn_col)) {
    wn_col <- tidyspec_default_wn()
    if (is.null(wn_col)) {
      rlang::abort(c(
        "No wavenumber column given.",
        i = "Pass `wn_col`, or set a default with `tidyspec::set_spec_wn()`."
      ), call = call)
    }
  }
  if (is.numeric(wn_col)) {
    if (length(wn_col) != 1L || wn_col < 1 || wn_col > ncol(.data) || wn_col %% 1 != 0) {
      rlang::abort(sprintf("`wn_col` = %s is not a valid column position.",
                           paste(wn_col, collapse = ", ")), call = call)
    }
    wn_col <- names(.data)[wn_col]
  }
  if (!is.character(wn_col) || length(wn_col) != 1L) {
    rlang::abort("`wn_col` must be a single column name or position.", call = call)
  }
  if (!wn_col %in% names(.data)) {
    rlang::abort(sprintf("Wavenumber column '%s' not found in `.data`.", wn_col), call = call)
  }
  if (!is.numeric(.data[[wn_col]])) {
    rlang::abort(sprintf("Wavenumber column '%s' must be numeric.", wn_col), call = call)
  }
  wn_col
}

tidyspec_default_wn <- function() {
  if (!requireNamespace("tidyspec", quietly = TRUE)) return(NULL)
  wn <- tryCatch(
    suppressMessages(suppressWarnings(tidyspec::check_wn_col(show_val = TRUE))),
    error = function(e) NULL
  )
  if (is.character(wn) && length(wn) == 1L && nzchar(wn)) wn else NULL
}

# Spectrum columns: everything numeric except the wavenumber column.
spectrum_cols <- function(.data, wn_col) {
  nm <- setdiff(names(.data), wn_col)
  nm[vapply(.data[nm], is.numeric, logical(1))]
}

resolve_spectrum <- function(.data, spectrum, wn_col, call = rlang::caller_env()) {
  cols <- spectrum_cols(.data, wn_col)
  if (is.null(spectrum)) {
    if (length(cols) == 1L) return(cols)
    rlang::abort(c(
      "`spectrum` is needed when `.data` holds more than one spectrum.",
      i = sprintf("Available: %s.", paste(utils::head(cols, 10), collapse = ", "))
    ), call = call)
  }
  if (is.numeric(spectrum)) spectrum <- names(.data)[spectrum]
  if (!is.character(spectrum) || length(spectrum) != 1L || !spectrum %in% cols) {
    rlang::abort(sprintf("`spectrum` must name one numeric column of `.data` (got '%s').",
                         paste(spectrum, collapse = ", ")), call = call)
  }
  spectrum
}

# x/y vectors of one spectrum, sorted by x, without missing values.
spectrum_xy <- function(.data, spectrum, wn_col) {
  x <- .data[[wn_col]]
  y <- .data[[spectrum]]
  ok <- is.finite(x) & is.finite(y)
  o <- order(x[ok])
  list(x = x[ok][o], y = y[ok][o])
}
