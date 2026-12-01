# "Open file": PriorR runs on the user's own computer, so big files are opened directly from
# the disk (local or shared folder) instead of being uploaded: no size limit and no copy.

# `sidebar`: shown in the dark sidebar (lighter text) or in a dialog
open_file_ui <- function(id, label, title = label, sidebar = TRUE) {
  margin <- if (sidebar) "15px" else "0"
  tagList(
    shinyFiles::shinyFilesButton(id, label, title, multiple = FALSE, icon = icon("folder-open"),
                                 style = if (sidebar) "margin: 6px 15px 0 15px;" else ""),
    # ...or the path pasted (Windows Explorer: right click on the file > "Copy as path"): files of
    # network folders that aren't a drive (\\server\folder) or hard to find in the dialog
    div(class = "pr-paste-path", style = sprintf("margin: 4px %s 0 %s;", margin, margin),
        tags$input(id = paste0(id, "_paste"), type = "text", class = "form-control input-sm shiny-input-text",
                   placeholder = "...or paste the path of the file",
                   title = "Windows: right click on the file in the Explorer > Copy as path, then paste it here",
                   style = "height: 26px; font-size: 12px;")),
    div(style = sprintf("margin: 4px %s 6px %s; font-size: 13px; color: %s; word-break: break-all;",
                        margin, margin, if (sidebar) "#b8c7ce" else "#333"),
        textOutput(paste0(id, "_path"), inline = TRUE)))
}

# Inside a module server: returns a reactive with the chosen path (NULL until a file is chosen).
# Every file of the folder is shown (annotation pipelines name their files in many ways); a file
# PriorR can't read gives an error when it is loaded. `filetypes` only limits the list when given.
open_file_server <- function(id, input, output, filetypes = NULL) {
  roots <- file_roots()
  if (is.null(filetypes)) shinyFiles::shinyFileChoose(input, id, roots = roots)
  else shinyFiles::shinyFileChoose(input, id, roots = roots, filetypes = filetypes)
  path <- reactiveVal(NULL)
  observeEvent(input[[id]], {
    value <- input[[id]]
    if (is.null(value) || is.numeric(value)) return()
    chosen <- shinyFiles::parseFilePaths(roots, value)
    if (nrow(chosen)) path(as.character(chosen$datapath[1]))
  })
  # typed by hand: the path is checked when the user stops typing
  pasted_text <- debounce(reactive(input[[paste0(id, "_paste")]]), 700)
  observeEvent(pasted_text(), {
    pasted <- clean_pasted_path(pasted_text())
    if (is.null(pasted)) return()
    if (!file.exists(pasted) || dir.exists(pasted))
      showNotification(sprintf("PriorR can't find the file %s (is the folder accessible from this computer?)", pasted),
                       type = "error", id = paste0(id, "_paste_error"))
    else path(normalizePath(pasted, winslash = "/"))
  })
  output[[paste0(id, "_path")]] <- renderText(if (is.null(path())) "" else basename(path()))
  path
}
