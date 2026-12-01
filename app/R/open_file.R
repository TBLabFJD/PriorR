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

# File dialog (shinyFiles): the titles of the columns (name, size, modified, created) sort the files
# like the sort menu of the dialog; a second click reverses the order. Dates and sizes start with the
# newest / biggest. An arrow shows the order.
file_dialog_sort <- tagList(
  tags$style(HTML("
    .sF-file-header .sF-file-name, .sF-file-header .sF-file-size, .sF-file-header .sF-file-mTime,
    .sF-file-header .sF-file-cTime { cursor: pointer; user-select: none; }
    .sF-file-header div:hover { text-decoration: underline; }
    .sF-file-header .pr-sorted-asc:after { content: ' \\25B2'; font-size: 10px; }
    .sF-file-header .pr-sorted-desc:after { content: ' \\25BC'; font-size: 10px; }")),
  tags$script(HTML("
    (function() {
      var columns = {'sF-file-name': 'Name', 'sF-file-size': 'Size', 'sF-file-mTime': 'Modified', 'sF-file-cTime': 'Created'};
      function state(modal) {
        return {attr: $.trim(modal.find('.sortAttr.selected').text()),
                asc: modal.find('.sortDir a').hasClass('ascending')};
      }
      function arrows(modal) {
        var s = state(modal);
        modal.find('.sF-file-header div').removeClass('pr-sorted-asc pr-sorted-desc');
        $.each(columns, function(cls, attr) {
          if (attr === s.attr) modal.find('.sF-file-header .' + cls).addClass(s.asc ? 'pr-sorted-asc' : 'pr-sorted-desc');
        });
      }
      $(document).on('click', '.sF-file-header .sF-file-name, .sF-file-header .sF-file-size, ' +
                              '.sF-file-header .sF-file-mTime, .sF-file-header .sF-file-cTime', function(e) {
        e.preventDefault(); e.stopPropagation();
        var modal = $(this).closest('.sF-modal');
        var attr = columns[$.grep(this.className.split(/\\s+/), function(c) { return columns[c]; })[0]];
        var s = state(modal);
        if (attr === s.attr) {
          modal.find('.sortDir a').trigger('click');   // same column: reverse
        } else {
          modal.find('.sortAttr a').filter(function() { return $.trim($(this).text()) === attr; }).trigger('click');
          var wantAsc = attr === 'Name';                // names A-Z, dates and sizes newest / biggest first
          if (state(modal).asc !== wantAsc) modal.find('.sortDir a').trigger('click');
        }
        modal.find('.sF-sort').removeClass('open');
        setTimeout(function() { arrows(modal); resort(modal); }, 50);
      });
      // the order of the files, without telling capitals from lower case in the names ('Abc' next to
      // 'ABC'); applied again whenever the dialog shows a folder (only when the list is out of order)
      function key(elem, attr) {
        var f = $(elem).data('sF-file');
        if (!f) return null;
        if (attr === 'Size') return f.isDir ? -1 : (f.size || 0);
        if (attr === 'Modified') return +new Date(f.mTime);
        if (attr === 'Created') return +new Date(f.cTime);
        if (attr === 'Type') return f.isDir ? '000' : (f.extension || '001').toLowerCase();
        return (f.name || '').toLowerCase();
      }
      function compare(a, b) {
        if (typeof a === 'string') return a.localeCompare(b, undefined, {numeric: true, sensitivity: 'base'});
        return a === b ? 0 : (a > b ? 1 : -1);
      }
      function resort(modal) {
        var s = state(modal), list = modal.find('.sF-fileList');
        var items = list.children().filter(function() { return $(this).data('sF-file'); });
        if (items.length < 2) return;
        var sign = s.asc ? 1 : -1;
        var name = function(e) { return key(e, 'Name'); };
        var order = function(a, b) {
          return sign * compare(key(a, s.attr), key(b, s.attr)) || compare(name(a), name(b));
        };
        var arr = items.get(), sorted = true;
        for (var i = 1; i < arr.length && sorted; i++) if (order(arr[i - 1], arr[i]) > 0) sorted = false;
        if (sorted) return;
        arr.sort(order);
        list.append(arr);
      }
      var busy = false;
      new MutationObserver(function() {
        if (busy) return;
        busy = true;
        $('.sF-modal').each(function() {
          var m = $(this);
          if (!m.find('.pr-sorted-asc, .pr-sorted-desc').length) arrows(m);
          resort(m);
        });
        busy = false;
      }).observe(document.body, {childList: true, subtree: true});
      $(document).on('click', '.sF-modal .sortAttr a, .sF-modal .sortDir a', function() {
        var m = $(this).closest('.sF-modal'); setTimeout(function() { arrows(m); resort(m); }, 50);
      });
    })();"))
)
