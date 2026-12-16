#' Interactive app to build starting bands
#'
#' Opens a Shiny app to place bands over a spectrum by hand, with the second
#' derivative as a guide, and returns the bands as a [band_params()] object
#' when you press **Done**. The app needs the shiny package.
#'
#' In the app you can:
#' * add, update and remove bands (type, centre, widths, area);
#' * fill the table with the suggestions of [band_guess()];
#' * see the bands and their sum over the spectrum, with the RMSE;
#' * see the second derivative with the suggested centres;
#' * run a quick [band_fit()] and keep its result as the new start values.
#'
#' @inheritParams band_fit
#' @param params Optional starting bands to load in the app.
#' @param launch.browser Passed to [shiny::runApp()].
#' @return A [band_params()] object (invisibly `NULL` if the app is closed
#'   without pressing Done).
#' @examples
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   truth <- band_params(
#'     band_voigtian("a", x0 = 1070, sigma = 8, gamma = 4, amp = 20),
#'     band_voigtian("b", x0 = 1130, sigma = 8, gamma = 4, amp = 15)
#'   )
#'   spec <- band_simulate(truth, x = seq(1000, 1200, by = 1), noise = 0.01)
#'   params <- band_app(spec, wn_col = "Wavenumber")
#' }
#' @export
band_app <- function(.data, spectrum = NULL, wn_col = NULL, params = NULL,
                     launch.browser = TRUE) {
  rlang::check_installed("shiny", reason = "to use band_app().")
  app <- band_app_object(.data, spectrum = spectrum, wn_col = wn_col, params = params)
  res <- shiny::runApp(app, launch.browser = launch.browser)
  if (is.null(res)) return(invisible(NULL))
  res
}

band_app_object <- function(.data, spectrum = NULL, wn_col = NULL, params = NULL) {
  wn_col <- resolve_wn_col(.data, wn_col)
  spectrum <- resolve_spectrum(.data, spectrum, wn_col)
  xy <- spectrum_xy(.data, spectrum, wn_col)
  x <- xy$x
  y <- xy$y
  start_tbl <- if (is.null(params)) empty_band_table() else
    tibble::as_tibble(as_band_params(params))[c("band_id", "type", .all_params)]
  ui <- band_app_ui(x, y, spectrum)
  server <- band_app_server(.data, spectrum, wn_col, x, y, start_tbl)
  shiny::shinyApp(ui, server)
}

empty_band_table <- function() {
  tibble::tibble(band_id = character(), type = character(), x0 = numeric(),
                 sigma = numeric(), gamma = numeric(), amp = numeric())
}

band_app_ui <- function(x, y, spectrum) {
  rng <- range(x)
  step <- signif(diff(rng) / 1000, 2)
  shiny::fluidPage(
    shiny::titlePanel(sprintf("bandspec: starting bands for %s", spectrum)),
    shiny::sidebarLayout(
      shiny::sidebarPanel(
        width = 3,
        shiny::textInput("band_id", "Band id", value = "band_1"),
        shiny::selectInput("type", "Type", choices = .band_types, selected = "voigtian"),
        shiny::numericInput("x0", "Centre (x0)", value = round(mean(rng), 1),
                            min = rng[1], max = rng[2], step = step),
        shiny::numericInput("sigma", "Sigma (Gaussian SD)", value = diff(rng) / 50,
                            min = 0, step = step),
        shiny::numericInput("gamma", "Gamma (Lorentzian HWHM)", value = diff(rng) / 50,
                            min = 0, step = step),
        shiny::numericInput("amp", "Area (amp)", value = max(y) * diff(rng) / 20,
                            min = 0),
        shiny::actionButton("add", "Add / update band"),
        shiny::actionButton("remove", "Remove band"),
        shiny::hr(),
        shiny::actionButton("guess", "Suggest from 2nd derivative"),
        shiny::actionButton("fit", "Quick fit"),
        shiny::hr(),
        shiny::actionButton("done", "Done", class = "btn-primary")
      ),
      shiny::mainPanel(
        width = 9,
        shiny::tabsetPanel(
          id = "tabs",
          shiny::tabPanel("Bands", shiny::plotOutput("plot", height = "450px",
                                                     click = "plot_click")),
          shiny::tabPanel("Second derivative", shiny::plotOutput("deriv", height = "450px")),
          shiny::tabPanel("Fit", shiny::plotOutput("fitplot", height = "450px"),
                          shiny::verbatimTextOutput("fitinfo"))
        ),
        shiny::helpText("Click the plot to set the centre. Select a row to edit a band."),
        shiny::tableOutput("table"),
        shiny::selectInput("edit", "Edit band", choices = character())
      )
    )
  )
}

band_app_server <- function(.data, spectrum, wn_col, x, y, start_tbl) {
  function(input, output, session) {
    rv <- shiny::reactiveValues(bands = start_tbl, fit = NULL)

    current_params <- shiny::reactive({
      b <- rv$bands
      if (!nrow(b)) return(NULL)
      tryCatch(as_band_params(b), error = function(e) NULL)
    })

    shiny::observe({
      shiny::updateSelectInput(session, "edit", choices = rv$bands$band_id)
    })

    shiny::observeEvent(input$edit, {
      b <- rv$bands[rv$bands$band_id == input$edit, ]
      if (!nrow(b)) return()
      shiny::updateTextInput(session, "band_id", value = b$band_id)
      shiny::updateSelectInput(session, "type", selected = b$type)
      shiny::updateNumericInput(session, "x0", value = b$x0)
      if (is.finite(b$sigma)) shiny::updateNumericInput(session, "sigma", value = b$sigma)
      if (is.finite(b$gamma)) shiny::updateNumericInput(session, "gamma", value = b$gamma)
      shiny::updateNumericInput(session, "amp", value = b$amp)
    })

    shiny::observeEvent(input$plot_click, {
      shiny::updateNumericInput(session, "x0", value = round(input$plot_click$x, 2))
    })

    shiny::observeEvent(input$add, {
      new <- tibble::tibble(
        band_id = input$band_id, type = input$type, x0 = input$x0,
        sigma = if (input$type == "lorentzian") NA_real_ else input$sigma,
        gamma = if (input$type == "gaussian") NA_real_ else input$gamma,
        amp = input$amp
      )
      ok <- tryCatch({ as_band_params(new); TRUE }, error = function(e) {
        shiny::showNotification(conditionMessage(e), type = "error"); FALSE
      })
      if (!ok) return()
      b <- rv$bands[rv$bands$band_id != input$band_id, ]
      b <- dplyr::bind_rows(b, new)
      rv$bands <- b[order(b$x0), ]
      n <- nrow(rv$bands) + 1L
      while (paste0("band_", n) %in% rv$bands$band_id) n <- n + 1L
      shiny::updateTextInput(session, "band_id", value = paste0("band_", n))
    })

    shiny::observeEvent(input$remove, {
      rv$bands <- rv$bands[rv$bands$band_id != input$band_id, ]
    })

    shiny::observeEvent(input$guess, {
      g <- tryCatch(band_guess(.data, spectrum = spectrum, wn_col = wn_col, type = input$type),
                    error = function(e) NULL)
      if (is.null(g)) {
        shiny::showNotification("No bands suggested.", type = "warning")
        return()
      }
      rv$bands <- tibble::as_tibble(g)[c("band_id", "type", .all_params)]
    })

    shiny::observeEvent(input$fit, {
      p <- current_params()
      if (is.null(p)) return()
      f <- tryCatch(band_fit(.data, p, spectrum = spectrum, wn_col = wn_col),
                    error = function(e) {
                      shiny::showNotification(conditionMessage(e), type = "error"); NULL
                    })
      if (is.null(f)) return()
      rv$fit <- f
      rv$bands <- tibble::as_tibble(f$params_fit)[c("band_id", "type", .all_params)]
      shiny::updateTabsetPanel(session, "tabs", selected = "Fit")
    })

    shiny::observeEvent(input$done, {
      shiny::stopApp(current_params())
    })

    output$plot <- shiny::renderPlot({
      p <- current_params()
      if (is.null(p)) {
        ggplot2::ggplot(tibble::tibble(x = x, y = y), ggplot2::aes(.data$x, .data$y)) +
          ggplot2::geom_point(colour = "grey35", size = 0.8) +
          ggplot2::scale_x_reverse() + ggplot2::labs(x = wn_col, y = "Intensity") +
          ggplot2::theme_minimal()
      } else {
        band_preview(.data, p, spectrum = spectrum, wn_col = wn_col)
      }
    })

    output$deriv <- shiny::renderPlot({
      band_guess(.data, spectrum = spectrum, wn_col = wn_col, plot = TRUE)
    })

    output$fitplot <- shiny::renderPlot({
      shiny::req(rv$fit)
      autoplot.band_fit(rv$fit)
    })

    output$fitinfo <- shiny::renderPrint({
      shiny::req(rv$fit)
      print(glance.band_fit(rv$fit))
    })

    output$table <- shiny::renderTable({
      p <- current_params()
      if (is.null(p)) return(rv$bands)
      band_summary(p)
    }, digits = 3)
  }
}
