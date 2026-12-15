# =============================================================================
# Export and reproducibility: 'Download all' (sidebar) and the Export tab.
# EXPORT_READY_JS is defined in mod_fit.R.
# Definitions only.
# =============================================================================

# Sidebar 'Download all': shown only while a fit exists and the mapping is
# valid (hidden with no file, an invalid mapping, a failed fit or a fit under
# way); disabled while stale.
mod_export_button <- function(id) {
  shiny::conditionalPanel(EXPORT_READY_JS,
    shiny::downloadButton(shiny::NS(id, "dl_all"), "Download all (ZIP)",
                          class = "btn-outline-primary btn-sm w-100", icon = shiny::icon("file-zipper")))
}

mod_export_ui <- function(id) {
  ns <- shiny::NS(id)
  dl <- function(nm, label, icon) shiny::downloadButton(ns(nm), label, class = "btn-sm",
                                                        icon = shiny::icon(icon))
  bslib::nav_panel("Export", icon = fontawesome::fa("file-export"), value = "export",
    fit_gated(ns, bslib::layout_columns(col_widths = c(5, 7),
      bslib::card(
        bslib::card_header(fontawesome::fa("box-archive", a11y = "deco"), " Bundles"),
        bslib::card_body(
          shiny::p(class = "small",
            "Every table, figure, settings.txt, reproduce.R and a methods paragraph."),
          shiny::div(class = "d-flex flex-wrap gap-2",
            dl("dl_zip", "All (ZIP)", "file-zipper"),
            dl("dl_xlsx", "All tables (XLSX)", "file-excel"),
            dl("dl_repro", "reproduce.R", "code"),
            dl("dl_methods", "Methods (TXT)", "file-lines"),
            dl("dl_methods_tex", "Methods (LaTeX)", "file-code")),
          bslib::accordion(open = FALSE, class = "mt-2",
            bslib::accordion_panel("Settings",
              shiny::verbatimTextOutput(ns("settings")))))),
      bslib::card(
        bslib::card_header(fontawesome::fa("file-lines", a11y = "deco"), " Methods paragraph (paste-ready)"),
        bslib::card_body(
          shiny::uiOutput(ns("methods")),
          bslib::accordion(open = FALSE,
            bslib::accordion_panel("reproduce.R preview",
              shiny::verbatimTextOutput(ns("repro")))))))))
}

mod_export_server <- function(id, fit, rule, settings) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    # The Export tab explains stale downloads itself, so no separate stale line.
    fit_gate_server(output, session, fit, stale_line = FALSE)
    res <- fit$analysis
    # Settings describe what was fitted only when the fit is current.
    stem <- function(what, ext) paste0(export_stem(settings(), what), "_", rule(), ".", ext)

    output$settings <- shiny::renderText(paste(settings_lines(settings(), res(), rule()), collapse = "\n"))
    output$methods <- shiny::renderUI({
      shiny::tagList(
        if (isTRUE(fit$stale())) shiny::div(class = "small text-warning mb-1", role = "status",
          fontawesome::fa("triangle-exclamation", a11y = "deco"),
          " Settings changed since the last fit, so this paragraph describes the last fit and every download is disabled. Press Refit to update and re-enable them."),
        # First lines only until "Show all" is pressed (app.css .methods-clamp).
        shiny::p(id = ns("methods_p"), class = "methods-clamp", methods_text(res(), settings(), rule())),
        shiny::tags$button(type = "button", class = "btn btn-link btn-sm p-0",
          `aria-controls` = ns("methods_p"), `aria-expanded` = "false",
          onclick = paste0("var p=document.getElementById('", ns("methods_p"), "');",
            "var o=p.classList.toggle('methods-clamp');",
            "this.setAttribute('aria-expanded', o ? 'false' : 'true');",
            "this.textContent = o ? 'Show all' : 'Show less';"),
          "Show all"))
    })

    # Disable every download (Export tab and sidebar) while the fit is stale,
    # or while the column mapping is invalid (the settings would not match).
    dl_ids <- c("dl_all", "dl_zip", "dl_xlsx", "dl_repro", "dl_methods", "dl_methods_tex")
    mapping_bad <- shiny::reactive(!is.null(fit$mapping_ok) && !isTRUE(fit$mapping_ok()))
    downloads_disabled <- shiny::reactive(isTRUE(fit$stale()) || mapping_bad())
    shiny::observe({
      session$sendCustomMessage("cyclotraj-dl-toggle",
        list(ids = session$ns(dl_ids), disabled = downloads_disabled(),
             title = if (mapping_bad()) "Fix the column mapping to enable downloads." else NULL))
    })
    # Server-side guard as well, in case a disabled link is followed anyway.
    not_stale <- function() shiny::validate(shiny::need(!downloads_disabled(),
      if (mapping_bad()) "Fix the column mapping before exporting."
      else "Settings changed since the last fit: press Refit before exporting."))
    output$repro <- shiny::renderText(reproduce_script(settings(), rule()))

    zip_handler <- function() shiny::downloadHandler(
      filename = function() stem("cyclotraj_export", "zip"),
      content = function(f) {
        not_stale()
        shiny::withProgress(message = "Building export", value = 0.3,
                            write_export_zip(res(), settings(), f, rule()))
      },
      contentType = "application/zip")
    output$dl_all <- zip_handler()
    output$dl_zip <- zip_handler()
    output$dl_xlsx <- shiny::downloadHandler(
      filename = function() stem("cyclotraj_tables", "xlsx"),
      content = function(f) { not_stale(); write_export_xlsx(res(), settings(), f, rule()) })
    output$dl_repro <- shiny::downloadHandler(filename = function() "reproduce.R",
      content = function(f) { not_stale(); writeLines(reproduce_script(settings(), rule()), f) })
    output$dl_methods <- shiny::downloadHandler(
      filename = function() stem("methods_text", "txt"),
      content = function(f) { not_stale(); writeLines(methods_text(res(), settings(), rule()), f) })
    output$dl_methods_tex <- shiny::downloadHandler(
      filename = function() stem("methods_text", "tex"),
      content = function(f) {
        not_stale(); writeLines(methods_text(res(), settings(), rule(), latex = TRUE), f)
      })
    list(downloads_disabled = downloads_disabled)
  })
}
