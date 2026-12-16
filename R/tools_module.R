# SangeRly - "External programs" page (menu More)
#
# The external programs (IQ-TREE, minimap2) are set up HERE, once. The MSA and Phylogeny tabs only use them.
#   * Detection: the program saved by this page (tools folder), then the app folder (bin/, IQTREE/, ...), the PATH, the usual
#     places (MSYS2, WSL for minimap2) and, on the desktop, the folders where a download is unzipped (Downloads, Desktop, ...).
#   * Check: the program is started with --version, so "found" means "it really runs". Missing DLLs (Windows) are copied next to it.
#   * Desktop version: Browse / drop the program (and its .dll files) once; it is copied to the tools folder and remembered.
#   * Web version (shinyapps.io, Linux): nobody can add programs. The programs must be deployed with the app, as Linux binaries in
#     the folder  bin/  (iqtree3, minimap2). This page then only shows what the server has.

.sg_tool_specs <- list(
  iqtree   = list(label = "IQ-TREE", pat = "^iqtree[0-9]*(\\.exe)?$", used = "Phylogeny tab: maximum-likelihood tree, ModelFinder",
                  win = "iqtree3.exe (or iqtree2.exe)", url = "https://iqtree.github.io", needed = "needed for the IQ-TREE tree and the 'Auto' NJ model"),
  minimap2 = list(label = "minimap2", pat = "^minimap2(\\.exe)?$", used = "MSA tab: reference-guided alignment (like ViralMSA)",
                  win = "minimap2.exe", url = "https://github.com/win-ngs/minimap2-windows-build/releases", needed = "optional: without it a slower built-in aligner is used"))

# the program saved by this page
.sg_tool_saved <- function(tool) {
  d <- file.path(.sg_tools_home(), tool)
  if (!dir.exists(d)) return("")
  f <- list.files(d, pattern = .sg_tool_specs[[tool]]$pat, full.names = TRUE, ignore.case = TRUE); f <- f[!dir.exists(f)]
  if (length(f)) normalizePath(sort(f, decreasing = TRUE)[1], winslash = "/") else ""
}

.sg_tool_find <- function(tool) {
  p <- .sg_tool_saved(tool)
  if (nzchar(p)) return(p)
  .sg_tool_exec(switch(tool, iqtree = .iq_find(""), minimap2 = .msa_find_minimap2(""), ""))
}

# Linux / macOS (also the web server): a program copied with the app may have lost its "executable" permission (it is lost when the files
# are made on Windows). Try chmod; if that fails (read-only folder), run a copy from a temporary folder instead.
.sg_tool_exec <- function(p) {
  if (!nzchar(p) || .Platform$OS.type == "windows" || startsWith(p, "WSL:") || !file.exists(p)) return(p)
  if (file.access(p, 1L) == 0L) return(p)
  try(Sys.chmod(p, "755"), silent = TRUE)
  if (file.access(p, 1L) == 0L) return(p)
  d <- file.path(tempdir(), "sangerly_bin"); dir.create(d, showWarnings = FALSE, recursive = TRUE)
  q <- file.path(d, basename(p))
  if (file.copy(p, q, overwrite = TRUE)) { try(Sys.chmod(q, "755"), silent = TRUE); if (file.access(q, 1L) == 0L) return(q) }
  p
}

# Desktop only: look for the program where a download is usually unzipped; copy it (and the .dll files beside it) to the tools folder.
.sg_tool_scan <- function(tool) {
  if (!.sg_is_desktop()) return("")
  up <- Sys.getenv("USERPROFILE"); if (!nzchar(up)) up <- path.expand("~")
  roots <- c(file.path(up, c("Downloads", "Desktop", "Documents")), file.path(dirname(up), "Public"),
             if (.Platform$OS.type == "windows") file.path(c("C:", "D:", "E:"), "Program Files"))
  roots <- roots[dir.exists(roots)]
  pat <- .sg_tool_specs[[tool]]$pat
  for (r in roots) {
    h <- tryCatch(list.files(r, pattern = pat, recursive = TRUE, full.names = TRUE, ignore.case = TRUE), error = function(e) character())
    h <- h[!dir.exists(h) & !grepl("\\.(R|txt|md|html?)$", h, ignore.case = TRUE)]
    if (!length(h)) next
    src <- h[order(nchar(h))][1]
    dest <- file.path(.sg_tools_home(), tool); dir.create(dest, recursive = TRUE, showWarnings = FALSE)
    sib <- list.files(dirname(src), pattern = "\\.dll$", full.names = TRUE, ignore.case = TRUE)
    for (f in c(src, sib)) file.copy(f, file.path(dest, basename(f)), overwrite = TRUE)
    try(Sys.chmod(list.files(dest, full.names = TRUE), "755"), silent = TRUE)
    return(.sg_tool_saved(tool))
  }
  ""
}

# Does the program really start? list(ok, version, message)
.sg_tool_check <- function(tool, bin) {
  if (!nzchar(bin)) return(list(ok = FALSE, version = "", message = "Not found."))
  if (identical(tool, "minimap2")) return(.mm2_check(bin))
  try(Sys.chmod(bin, "755"), silent = TRUE)
  run <- function() {
    out <- tryCatch(suppressWarnings(system2(bin, "--version", stdout = TRUE, stderr = TRUE)),
                    error = function(e) structure(character(), status = -1L, err = conditionMessage(e)))
    st <- attr(out, "status"); list(out = out, st = if (is.null(st)) 0L else as.integer(st), err = attr(out, "err"))
  }
  r <- run()
  if (.mm2_dll_missing(r$st) && length(.sg_fix_dlls(bin)$copied)) r <- run()
  txt <- paste(r$out, collapse = " ")
  v <- regmatches(txt, regexpr("[vV]ersion [0-9][0-9A-Za-z._-]*|v[0-9][0-9]*\\.[0-9][0-9A-Za-z._]*", txt))
  if (length(v)) return(list(ok = TRUE, version = sub("^[vV](ersion )?", "", v), message = ""))
  if (.mm2_dll_missing(r$st)) {
    m <- .sg_dll_report(bin, .sg_tool_specs[[tool]]$label)
    return(list(ok = FALSE, version = "", message = if (nzchar(m)) m else "A DLL is missing; the program cannot start."))
  }
  list(ok = FALSE, version = "", message = paste0("The file did not start (exit code ", r$st, ")",
                                                 if (length(r$err) && nzchar(r$err[1])) paste0(": ", r$err[1]) else "."))
}

# link used in the other tabs
.sg_tools_link <- function(text = "More > External programs")
  shiny::tags$a(href = "#", class = "sg-gotab", `data-go` = "tools", text)

toolsUI <- function(id) {
  ns <- shiny::NS(id)
  desk <- .sg_is_desktop()
  card <- function(tool) {
    s <- .sg_tool_specs[[tool]]
    dl <- if (identical(tool, "minimap2"))
      shiny::helpText("Download: Windows build (community) ", shiny::tags$a(href = s$url, target = "_blank", s$url),
                      " | Linux / macOS ", shiny::tags$a(href = "https://github.com/lh3/minimap2/releases", target = "_blank", "github.com/lh3/minimap2/releases"))
    else shiny::helpText("Download: ", shiny::tags$a(href = s$url, target = "_blank", s$url))
    .card(s$label,
      shiny::helpText(s$used, " - ", s$needed, "."),
      shiny::uiOutput(ns(paste0("st_", tool))),
      dl,                                                       # the download link is always shown
      if (desk)
        .sg_tool_file_input(ns(paste0("f_", tool)), paste0("Choose ", s$win, " (with its .dll files: in the file window press Ctrl+A), or drag them here")))
  }
  shiny::div(class = "container-fluid",
    shiny::fluidRow(shiny::column(8,
      shiny::h4("External programs"),
      if (desk) shiny::p("SangeRly looks for these programs by itself. If one is not found, choose it once here; it is remembered and used by the MSA and Phylogeny tabs.")
      else shiny::p("The programs found on the server are used directly by the MSA and Phylogeny tabs. A program marked 'Not ready' is not installed on the server; the desktop version lets you choose it yourself."),
      if (desk) shiny::actionButton(ns("detect"), "Detect again", icon = shiny::icon("magnifying-glass"), class = "btn-primary"),
      shiny::br(), shiny::br(),
      card("iqtree"), card("minimap2"),
      if (!desk) shiny::helpText("For the administrator of the web version: deploy Linux builds of iqtree3 and minimap2 in the folder 'bin' of the app (chmod +x), ",
                                 "then redeploy. A Windows .exe cannot run on the server."))))
}

toolsServer <- function(id) {
  shiny::moduleServer(id, function(input, output, session) {
    rv <- shiny::reactiveValues(iqtree = "", minimap2 = "", s_iqtree = NULL, s_minimap2 = NULL, ver = 0L)
    refresh <- function(tools = names(.sg_tool_specs), scan = FALSE) {
      for (t in tools) {
        bin <- .sg_tool_find(t)
        if (!nzchar(bin) && scan) bin <- .sg_tool_scan(t)
        chk <- tryCatch(.sg_tool_check(t, bin), error = function(e) list(ok = FALSE, version = "", message = conditionMessage(e)))
        rv[[t]] <- if (isTRUE(chk$ok)) bin else ""
        rv[[paste0("s_", t)]] <- c(chk, list(bin = bin))
      }
      rv$ver <- rv$ver + 1L
    }
    shiny::observeEvent(TRUE, refresh(), once = TRUE)             # at start: look for what is already there (quick)
    shiny::observeEvent(input$detect, {
      shiny::withProgress(message = "Looking for the programs", value = 0.3, refresh(scan = TRUE))
      n <- sum(nzchar(c(rv$iqtree, rv$minimap2)))
      shiny::showNotification(sprintf("%d of 2 programs are ready.", n), type = if (n == 2) "message" else "warning")
    })
    for (t in names(.sg_tool_specs)) local({
      tool <- t
      output[[paste0("st_", tool)]] <- shiny::renderUI({
        s <- rv[[paste0("s_", tool)]]
        if (is.null(s)) return(shiny::helpText("Checking..."))
        if (isTRUE(s$ok)) shiny::div(class = "alert alert-success", style = "padding:8px 12px",
                                     shiny::tags$b("✔ Ready"), if (nzchar(s$version)) paste0(" - version ", s$version),
                                     shiny::tags$br(), shiny::tags$code(s$bin))
        else shiny::div(class = "alert alert-warning", style = "padding:8px 12px",
                        shiny::tags$b("✘ Not ready. "), if (nzchar(s$bin)) shiny::tags$code(s$bin), shiny::tags$br(), s$message,
                        if (!.sg_is_desktop()) " This program is not installed on the server.")
      })
      shiny::observeEvent(input[[paste0("f_", tool)]], {
        if (!.sg_is_desktop()) return()                                # the web version never accepts programs from visitors
        ok <- tryCatch({ .sg_tool_install(tool, input[[paste0("f_", tool)]], .sg_tool_specs[[tool]]$pat); TRUE },
                       error = function(e) { shiny::showNotification(conditionMessage(e), type = "error", duration = 12); FALSE })
        if (ok) refresh(tool)
      })
    })
    list(iqtree = shiny::reactive(rv$iqtree), minimap2 = shiny::reactive(rv$minimap2), refresh = refresh)
  })
}
