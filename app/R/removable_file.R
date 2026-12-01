# Gene panels and files that can be removed with a button under them (always visible): the panels
# chosen in a list are emptied, and an uploaded file (a fileInput can't be emptied) stops being used.

remove_button <- function(inputId, label, sidebar = TRUE) {
  m <- if (sidebar) "15px" else "0"
  actionButton(paste0(inputId, "_remove"), label, icon = icon("trash-alt"), class = "btn-sm",
               style = sprintf("margin: -6px %s 12px %s;", m, m))
}

removable_file_input <- function(inputId, label, accept = c(".txt", ".csv", ".tsv"), remove_label = "Remove file", sidebar = TRUE) {
  tagList(div(style = "margin-bottom: -10px;", fileInput(inputId, label, accept = accept)),
          remove_button(inputId, remove_label, sidebar))
}

# Inside a module server: the path of the uploaded file (NULL when there is none or it was removed)
removable_file <- function(input, id) {
  path <- reactiveVal(NULL)
  observeEvent(input[[id]], path(input[[id]]$datapath))
  observeEvent(input[[paste0(id, "_remove")]], {
    path(NULL)
    shinyjs::reset(id)
  }, ignoreInit = TRUE)
  path
}

# Inside a module server: the button under a list of panels empties it
removable_panels <- function(input, session, ids) {
  for (id in ids) local({
    id <- id
    observeEvent(input[[paste0(id, "_remove")]], updateSelectizeInput(session, id, selected = character(0)), ignoreInit = TRUE)
  })
}
