# =====================================================================
#  multiplex_panel_module.R  -  tab "Multiplex panel" of the Primer page
#
#  For a kit with several targets (e.g. 5 bacteria) in ONE tube and ONE annealing temperature (Ta), conventional PCR (gel) or probe qPCR / RT-qPCR
#  (one channel per target). Two ways in:
#    1. a table of the candidate primers you already have (name, sequence, target, role, set, product size): the tool checks every candidate,
#       says which can be pooled, picks one set per target and gives the Ta;
#    2. one FASTA record per target (e.g. five files): candidate pairs (and probes) are designed with the Tm that fits the Ta you choose and sizes
#       spread over the allowed range, then the same selection is run.
#  The logic is in multiplex_core.R (no Shiny). Sent on: Multiplex / Pooler tab, In silico PCR.
# =====================================================================

.mxp_card <- function(title, ...) div(class = "card mb-3", div(class = "card-header fw-semibold", title), div(class = "card-body", ...))
.mxp_nz <- function(x, d) if (is.null(x) || !length(x) || is.na(x[1])) d else x[1]

multiplexPanelUI <- function(id) {
  ns <- NS(id)
  fluidRow(class = "sg-siderow",
    column(4,
      .mxp_card("1. Oligos or templates",
        radioButtons(ns("src"), NULL, c("I have candidate primers (table: name, sequence, target, role, set, product size)" = "table",
                                        "I have the sequence of each target (FASTA): design the candidates for me" = "design")),
        conditionalPanel(sprintf("input['%s'] == 'table'", ns("src")),
          textAreaInput(ns("txt"), NULL, rows = 8, width = "100%",
                        placeholder = "name,sequence,target,role,set,product,channel\nompC_F1,CGTATCGGCTTCAAAGGCGAAAC,Salmonella ompC,F,1,299\nompC_R1,GAAGTCGGTGTTACGGTAGGTAG,Salmonella ompC,R,1,299\n(role F / R / P; set = candidate number; the role and the target are also guessed from names such as ompC_F1, ompC_R1, ompC_P1)"),
          fileInput(ns("file"), NULL, buttonLabel = "Table (Excel / CSV) ...", placeholder = "xlsx, csv, tsv, txt", accept = c(".xlsx", ".xls", ".csv", ".tsv", ".txt")),
          div(class = "d-flex flex-wrap gap-1 mb-2",
              actionButton(ns("load"), "Load", class = "btn-sm btn-primary"),
              actionButton(ns("ex_conv"), "Example: conventional", class = "btn-sm"),
              actionButton(ns("ex_qpcr"), "Example: RT-qPCR", class = "btn-sm"),
              actionButton(ns("from_q"), "From the Quality tab", class = "btn-sm"),
              downloadButton(ns("dl_tmpl"), "Table template (CSV)", class = "btn-sm")),
          helpText("One row per oligo. Column names are recognised in English or Indonesian (sequence / sekuens, target / gen, product / panjang produk ...). ",
                   "Several candidates of one target: give them the same target and different sets (1, 2, 3 ...), or number the names (F1, R1, F2, R2). ",
                   "A probe (role P) of a target is used with all its sets.")),
        conditionalPanel(sprintf("input['%s'] == 'design'", ns("src")),
          helpText("One FASTA record per target; the record name is the target name. You can also choose several files at once (one file = one target; the file name is the target name when it has no > line)."),
          fileInput(ns("tpl_file"), NULL, buttonLabel = "FASTA files ...", placeholder = "one file per target", multiple = TRUE),
          div(class = "d-flex flex-wrap gap-1 mb-2",
              actionButton(ns("ex_fa"), "Example: 5 templates", class = "btn-sm"),
              actionButton(ns("ex_fa_q"), "Example: 5 templates (qPCR)", class = "btn-sm"),
              actionButton(ns("ex_org"), "Example: 5 organisms (examples folder)", class = "btn-sm"))),
        textAreaInput(ns("tpl"), NULL, rows = 5, width = "100%", placeholder = ">target1\nACGT...  (FASTA: the templates of the targets)"),
        conditionalPanel(sprintf("input['%s'] == 'table'", ns("src")),
          helpText("Optional: the sequence of each target (FASTA). Then the product size of every set is read from it, and the primers are checked for binding to the other targets."))),
      .mxp_card("2. PCR type and annealing temperature",
        radioButtons(ns("mode"), NULL, c("Conventional multiplex PCR (gel: the products must differ in size)" = "conv",
                                          "Probe qPCR / RT-qPCR multiplex (one channel per target)" = "qpcr")),
        checkboxInput(ns("ta_on"), "I choose the annealing temperature", TRUE),
        conditionalPanel(sprintf("input['%s']", ns("ta_on")), numericInput(ns("ta"), "Ta wanted (C)", 58, 40, 72, step = 0.5)),
        helpText("Choose one Ta for the whole kit (for example 58-60 C). The primers with the Tm that fits it are chosen (Tm = Ta + the value below). Without a chosen Ta the tool takes the Ta that suits the primers best."),
        fluidRow(column(6, numericInput(ns("tm_off"), "Primer Tm minus Ta (C)", 5, 0, 15, step = 0.5)),
                 column(6, numericInput(ns("tm_win"), "Tm window +/- (C)", 2.5, 0.5, 8, step = 0.5))),
        numericInput(ns("tm_spread"), "Largest Tm spread among all primers (C)", 3, 0.5, 10, step = 0.5),
        conditionalPanel(sprintf("input['%s'] == 'conv'", ns("mode")), numericInput(ns("min_gap"), "Smallest size difference between products (bp)", 100, 0, 1000, step = 10)),
        conditionalPanel(sprintf("input['%s'] == 'qpcr'", ns("mode")),
          fluidRow(column(4, numericInput(ns("nch"), "Channels", 5, 1, 8)), column(8, textInput(ns("dyes"), "Reporters (in order of use)", "FAM, HEX, ROX, Cy5, Cy5.5"))),
          helpText("A reporter typed in the column 'channel' of your table is kept. Two probes of one tube never share a channel (HEX and VIC are both yellow).")),
        fluidRow(column(6, numericInput(ns("thr_any"), "Cross dimer limit dG (kcal/mol)", -7, step = 0.5)), column(6, numericInput(ns("thr_3"), "3' end limit dG", -5, step = 0.5))),
        numericInput(ns("kmax"), "Candidate sets compared per target", 12, 2, 60)),
      conditionalPanel(sprintf("input['%s'] == 'design'", ns("src")),
        .mxp_card("3. Design",
          fluidRow(column(6, numericInput(ns("prod_min"), "Product min (bp)", 100, 30)), column(6, numericInput(ns("prod_max"), "Product max (bp)", 700, 60))),
          numericInput(ns("per_target"), "Candidate pairs per target", 12, 2, 40),
          conditionalPanel(sprintf("input['%s'] == 'qpcr'", ns("mode")), numericInput(ns("probe_delta"), "Probe Tm above the primers (C)", 8, 3, 15)),
          helpText("Primer length, GC % and the reaction (salt, primer concentration) are those of the Design tab. The Tm window comes from the Ta chosen above. ",
                   "For a conventional multiplex the range of product sizes must be wide enough to separate all targets (targets x minimum difference)."))),
      div(class = "d-grid", actionButton(ns("run"), "Analyse the panel", icon = icon("flask"), class = "btn-primary"))),
    column(8,
      uiOutput(ns("banner")),
      tabsetPanel(id = ns("rt"),
        tabPanel("Panel", value = "panel", br(), uiOutput(ns("ta_box")), DT::DTOutput(ns("tbl_panel")), br(),
                 div(class = "d-flex flex-wrap gap-1",
                     downloadButton(ns("dl_panel"), "Panel (CSV)", class = "btn-sm"), downloadButton(ns("dl_order"), "Oligo list (CSV)", class = "btn-sm"),
                     actionButton(ns("to_pool"), "Send to Multiplex / Pooler", icon = icon("arrow-right"), class = "btn-sm btn-success"),
                     actionButton(ns("to_ipcr_btn"), "Send to in silico PCR", icon = icon("vial"), class = "btn-sm btn-success")),
                 uiOutput(ns("prog"))),
        tabPanel("Which can be pooled", value = "cand", br(),
                 helpText("Every candidate set of every target. 'chosen' = used in the panel; 'yes' = could replace the chosen set of its target without breaking a rule; 'no (conflict)' = it makes a cross dimer, or its product is too close in size to a chosen set; 'no (own quality)' = Tm out of the window, self-dimer, hairpin ... Worst cross dG = the strongest dimer with the chosen sets of the other targets."),
                 DT::DTOutput(ns("tbl_cand")), downloadButton(ns("dl_cand"), "CSV", class = "btn-sm")),
        tabPanel("Ta and Tm", value = "tm", br(), uiOutput(ns("ta_msg")), plotOutput(ns("plot_tm"), height = "340px"),
                 h5(class = "mt-3", "Every oligo against Ta"), DT::DTOutput(ns("tbl_oligo")), h5(class = "mt-3", "Suggested cycling program"), uiOutput(ns("program"))),
        tabPanel("Product sizes", value = "gel", br(), uiOutput(ns("gel_msg")), plotOutput(ns("plot_gel"), height = "460px")),
        tabPanel("Dimers", value = "dim", br(), radioButtons(ns("hm"), NULL, c("All (any position)" = "any", "3' end" = "end3"), inline = TRUE),
                 plotOutput(ns("heat"), height = "620px"), helpText("dG of the strongest duplex between every two oligos of the panel (37 C, estimate; more negative = stronger). A box marks a value at or below the limit.")),
        tabPanel("In silico check", value = "chk", br(),
                 helpText("The oligos of the panel on the templates (up to 2 mismatches, the last 4 bases at the 3' end must match). 'Expected' = the product of the target itself; anything else is cross-priming."),
                 DT::DTOutput(ns("tbl_chk"))),
        tabPanel("Input as understood", value = "inp", br(), helpText("How the table was read (role, set, size). Check it before you trust the result."), DT::DTOutput(ns("tbl_in")))))
  )
}

multiplexPanelServer <- function(id, prm = reactive(pr_params()), external_oligos = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    oligos <- reactiveVal(NULL)
    to_pooler <- reactiveVal(NULL); to_ipcr <- reactiveVal(NULL)
    notify <- function(msg, type = "error", dur = 10) showNotification(msg, type = type, duration = dur)
    dts <- list(scrollX = TRUE, pageLength = 25)

    # ----------------------------------------------------------------- input
    as_text <- function(o) {
      d <- data.frame(name = o$name, sequence = o$seq, target = o$target, role = o$role, set = o$set, product = ifelse(is.na(o$size), "", o$size), channel = o$channel, stringsAsFactors = FALSE)
      paste(c(paste(names(d), collapse = ","), apply(d, 1, paste, collapse = ",")), collapse = "\n")
    }
    set_oligos <- function(o) {
      oligos(o); inc <- attr(o, "incomplete"); dr <- attr(o, "dropped")
      if (length(inc)) notify(paste0("Not complete (forward and reverse needed), left out: ", paste(inc, collapse = "; ")), "warning")
      if (!is.null(dr) && dr > 0) notify(sprintf("%d row(s) skipped (not DNA / shorter than 10 nt).", dr), "warning")
      notify(sprintf("%d oligo(s): %d target(s), %d set(s).", nrow(o), length(unique(o$target)), nrow(unique(o[, c("target", "set")]))), "message", 5)
    }
    observeEvent(input$load, { tryCatch(set_oligos(mx_parse_text(input$txt)), error = function(e) notify(conditionMessage(e))) })
    observeEvent(input$file, {
      f <- input$file
      tryCatch({ o <- mx_read_file(f$datapath[1], f$name[1]); updateTextAreaInput(session, "txt", value = as_text(o)); set_oligos(o) }, error = function(e) notify(conditionMessage(e)))
    })
    observeEvent(input$from_q, {
      if (is.null(external_oligos)) return(notify("The Quality tab is not connected.", "warning"))
      x <- external_oligos(); if (is.null(x) || !nrow(x)) return(notify("The Quality tab has no primers yet.", "warning"))
      tryCatch({ o <- mx_normalize(x); updateTextAreaInput(session, "txt", value = as_text(o)); set_oligos(o) }, error = function(e) notify(conditionMessage(e)))
    })
    observeEvent(input$ex_conv, {
      updateRadioButtons(session, "src", selected = "table"); updateRadioButtons(session, "mode", selected = "conv")
      tp <- mx_example_conv_templates(); o <- mx_normalize(mx_example_conv_table())
      updateTextAreaInput(session, "tpl", value = paste0(">", names(tp), "\n", tp, collapse = "\n")); updateTextAreaInput(session, "txt", value = as_text(o)); set_oligos(o)
      notify("Example: five published primer pairs of enteric bacteria (one candidate each). Press Analyse: the Tm values of these pairs are far apart, so the tool will say that they do not fit one Ta. Then try 'Example: 5 templates'.", "message", 12)
    })
    observeEvent(input$ex_qpcr, {
      updateRadioButtons(session, "src", selected = "table"); updateRadioButtons(session, "mode", selected = "qpcr")
      o <- mx_normalize(mx_example_qpcr_table()); updateTextAreaInput(session, "txt", value = as_text(o)); updateTextAreaInput(session, "tpl", value = ""); set_oligos(o)
      notify("Example: five published TaqMan assays (primers + probe, one reporter each). Press Analyse.", "message", 10)
    })
    observeEvent(input$ex_fa, {
      updateRadioButtons(session, "src", selected = "design"); updateRadioButtons(session, "mode", selected = "conv")
      tp <- mx_example_conv_templates(); updateTextAreaInput(session, "tpl", value = paste0(">", names(tp), "\n", tp, collapse = "\n"))
      notify("Example: five synthetic target sequences (450-1060 nt). Ta 58 C, products 100-900 bp, at least 100 bp apart. Press Analyse (about 10 s).", "message", 10)
      updateNumericInput(session, "prod_max", value = 900)
    })
    observeEvent(input$ex_fa_q, {
      updateRadioButtons(session, "src", selected = "design"); updateRadioButtons(session, "mode", selected = "qpcr")
      tp <- .ipcr_fasta(.ipcr_tpl_taq()); updateTextAreaInput(session, "tpl", value = paste0(">", names(tp), "\n", tp, collapse = "\n"))
      notify("Example: five synthetic target sequences. Ta 60 C, primers + probe, five channels. Press Analyse (about 15 s).", "message", 10)
    })
    observeEvent(input$ex_org, {
      f <- Filter(file.exists, c("examples/multiplex_5_targets.fasta", file.path(getwd(), "examples", "multiplex_5_targets.fasta")))
      if (!length(f)) return(notify("examples/multiplex_5_targets.fasta was not found in the app folder.", "error", 8))
      updateRadioButtons(session, "src", selected = "design"); updateRadioButtons(session, "mode", selected = "conv")
      updateTextAreaInput(session, "tpl", value = paste(readLines(f[1], warn = FALSE), collapse = "\n"))
      updateNumericInput(session, "prod_max", value = 900)
      notify("Example: Angiostrongylus cox1, Orientia tsa56, Babesia 18S-ITS, Bartonella 23S, Leptospira 23S (one reference each). Ta 58 C. Press Analyse (about 20 s).", "message", 12)
    })
    observeEvent(input$tpl_file, {
      f <- input$tpl_file
      txt <- vapply(seq_len(nrow(f)), function(i) {
        raw <- paste(readLines(f$datapath[i], warn = FALSE), collapse = "\n")
        if (!grepl("^\\s*>", raw)) paste0(">", tools::file_path_sans_ext(f$name[i]), "\n", raw) else raw
      }, "")
      updateTextAreaInput(session, "tpl", value = paste(txt, collapse = "\n"))
    })
    observeEvent(input$mode, {          # sensible defaults for the other PCR type
      if (identical(input$mode, "qpcr")) { updateNumericInput(session, "ta", value = 60); updateNumericInput(session, "tm_off", value = 1); updateNumericInput(session, "prod_min", value = 70); updateNumericInput(session, "prod_max", value = 200) }
      else { updateNumericInput(session, "ta", value = 58); updateNumericInput(session, "tm_off", value = 5); updateNumericInput(session, "prod_min", value = 100); updateNumericInput(session, "prod_max", value = 700) }
    }, ignoreInit = TRUE)
    output$dl_tmpl <- downloadHandler("multiplex_panel_template.csv", function(f) {
      d <- mx_example_conv_table(); d$channel <- ""; utils::write.csv(d, f, row.names = FALSE)
    })

    # ----------------------------------------------------------------- analysis
    out <- eventReactive(input$run, {
      mode <- if (identical(input$mode, "qpcr")) "qpcr" else "conv"
      dyes <- trimws(strsplit(.mxp_nz(input$dyes, "FAM, HEX, ROX, Cy5, Cy5.5"), "[,;]")[[1]]); dyes <- dyes[nzchar(dyes)]
      nch <- as.integer(.mxp_nz(input$nch, 5)); if (length(dyes) < nch) dyes <- c(dyes, rep("", nch - length(dyes)))
      mxp <- mx_params(mode = mode, ta = if (isTRUE(input$ta_on)) .mxp_nz(input$ta, NA_real_) else NA_real_, tm_off = .mxp_nz(input$tm_off, NA_real_),
                       tm_win = .mxp_nz(input$tm_win, 2.5), tm_spread = .mxp_nz(input$tm_spread, 3), min_gap = if (mode == "conv") .mxp_nz(input$min_gap, 100) else 0,
                       thr_any = .mxp_nz(input$thr_any, -7), thr_3 = .mxp_nz(input$thr_3, -5), nch = nch, dyes = dyes[seq_len(nch)],
                       k = as.integer(.mxp_nz(input$kmax, 12)))
      tp <- mx_fasta(.mxp_nz(input$tpl, ""))
      p <- prm(); msgs <- character()
      ol <- NULL
      withProgress(message = "Multiplex panel", value = 0, {
        pg <- function(x, m = NULL) setProgress(value = x, detail = m)
        if (identical(input$src, "design")) {
          validate(need(length(tp) >= 1, "Give the sequence of every target (FASTA) first."))
          pr <- c(.mxp_nz(input$prod_min, 100), .mxp_nz(input$prod_max, 700))
          if (mode == "conv" && length(tp) > 1 && (pr[2] - pr[1]) < (length(tp) - 1) * mxp$min_gap)
            msgs <- c(msgs, sprintf("The product range (%d-%d bp) is narrow for %d targets that must differ by %g bp: widen it.", pr[1], pr[2], length(tp), mxp$min_gap))
          ol <- mx_design(tp, p, mxp, per_target = as.integer(.mxp_nz(input$per_target, 12)), prod = pr, probe = (mode == "qpcr"), probe_delta = .mxp_nz(input$probe_delta, 8),
                          progress = function(x, m) pg(0.6 * x, m))
          msgs <- c(msgs, attr(ol, "messages"))
          validate(need(!is.null(ol) && nrow(ol) > 0, paste(c("No candidate was designed.", msgs), collapse = " ")))
          oligos(ol)
        } else {
          ol <- oligos(); validate(need(!is.null(ol), "Load the table of primers first (button Load, or choose a file)."))
          if (mode == "qpcr") {
            np <- unique(ol[ol$role == "P", c("target", "set")]); ns0 <- unique(ol[, c("target", "set")])
            if (nrow(np) < nrow(ns0)) msgs <- c(msgs, "Probe qPCR was chosen but some sets have no probe (role P): they are marked and cannot be used.")
          }
        }
        res <- mx_analyse(ol, p, mxp, tpls = if (length(tp)) tp else NULL, progress = function(x, m) pg(0.6 + 0.4 * x, m))
        cc <- if (length(tp)) tryCatch(mx_crosscheck(res, tp), error = function(e) NULL) else NULL
        list(res = res, ol = ol, cc = cc, msgs = msgs, tp = tp, mxp = mxp)
      })
    })
    res <- reactive(out()$res)

    output$banner <- renderUI({
      o <- tryCatch(out(), error = function(e) NULL)
      if (is.null(o)) return(div(class = "alert alert-light", "Load the oligos or the templates on the left, set the PCR type and the Ta, then press 'Analyse the panel'."))
      r <- o$res; nt <- length(unique(r$ev$sets$target))
      miss <- setdiff(unique(o$ol$target), r$panel$Target)
      tagList(
        if (length(o$msgs)) div(class = "alert alert-warning", lapply(o$msgs, p)),
        if (r$feasible && !length(miss)) div(class = "alert alert-success", tags$b(sprintf("All %d targets fit in %s.", nt, if (r$tubes == 1L) "one tube" else sprintf("%d tubes", r$tubes))),
          sprintf(" Ta %.1f C; primer Tm %.1f to %.1f C (spread %.1f C).", r$ta, r$tm_lo, r$tm_hi, r$spread),
          if (identical(r$mxp$mode, "conv")) sprintf(" Smallest size difference %d bp.", round(min(diff(sort(r$panel$Size))))) else "")
        else div(class = "alert alert-warning", tags$b("No combination meets every rule; this is the best compromise."), tags$ul(lapply(utils::head(r$issues, 12), tags$li)),
                 if (length(r$issues) > 12) p(sprintf("... and %d more.", length(r$issues) - 12)),
                 p(class = "small mb-0", "What to do: raise the Tm window or the Tm spread, lower the dG limit, add more candidate sets per target, or split the targets into two tubes (the Tube column).")))
    })
    output$ta_box <- renderUI({
      r <- res(); q <- identical(r$mxp$mode, "qpcr")
      div(class = "p-2 mb-2", style = "background:#eef6ff;border-radius:8px",
        tags$h5(sprintf("Annealing temperature: %.1f C", r$ta), tags$small(class = "text-muted", if (is.finite(r$mxp$ta)) " (the one you chose)" else " (suggested)")),
        tags$p(class = "mb-1", sprintf("Primer Tm of the panel: %.1f to %.1f C (spread %.1f C). Suggested Ta for these primers: %.1f C. Ta that suits every primer: %.1f to %.1f C.", r$tm_lo, r$tm_hi, r$spread, r$ta_auto, r$ta_lo, r$ta_hi)),
        if (is.finite(r$mxp$ta) && (r$ta > r$ta_hi + 0.01 || r$ta < r$ta_lo - 0.01)) tags$p(class = "text-danger mb-0", sprintf("The Ta you chose (%.1f C) is outside the range that suits all primers: some primers will bind poorly or too unspecifically.", r$ta)),
        tags$small(class = "text-muted", if (q) "qPCR: annealing and extension in one step, so the primer Tm is close to Ta and the probe Tm at least 5 C higher."
                                       else "Conventional: Ta is 3-5 C below the lowest primer Tm. With all Tm values inside the window no temperature gradient is needed; confirm once on the real template."))
    })
    output$tbl_panel <- DT::renderDT({
      r <- res(); d <- r$panel; q <- identical(r$mxp$mode, "qpcr")
      keep <- c("Tube", "Target", "Set", "Forward", "Forward_seq", "Reverse", "Reverse_seq", if (q) c("Probe", "Probe_seq"), "Tm_F", "Tm_R", if (q) "Tm_P", "Ta_pair", "Size", if (q) "Channel", "Own_check")
      DT::datatable(d[, keep, drop = FALSE], rownames = FALSE, options = dts) |> DT::formatStyle("Own_check", color = DT::styleEqual("OK", "darkgreen"))
    })
    output$prog <- renderUI(NULL)
    output$dl_panel <- downloadHandler("multiplex_panel.csv", function(f) utils::write.csv(res()$panel, f, row.names = FALSE))
    output$dl_order <- downloadHandler("multiplex_oligos.csv", function(f) {
      o <- res()$oligos; utils::write.csv(data.frame(Name = o$Name, Sequence = o$Seq, Role = o$Role, Target = o$Target, Tube = o$Tube, Channel = o$Channel, Tm = o$Tm, GC = o$GC, Length = o$Len), f, row.names = FALSE)
    })
    output$tbl_cand <- DT::renderDT({
      d <- res()$cand
      DT::datatable(d, rownames = FALSE, filter = "top", options = dts) |>
        DT::formatStyle("Usable", color = DT::styleEqual(c("chosen", "yes", "no (conflict)", "no (own quality)"), c("#1b7837", "#1b7837", "#b2182b", "#b2182b")),
                        fontWeight = DT::styleEqual("chosen", "bold"))
    })
    output$dl_cand <- downloadHandler("multiplex_candidates.csv", function(f) utils::write.csv(res()$cand, f, row.names = FALSE))
    output$ta_msg <- renderUI({
      r <- res()
      bad <- r$oligos[nzchar(r$oligos$Ta_flag), , drop = FALSE]
      tagList(p(tags$b(sprintf("Ta used: %.1f C.", r$ta)), sprintf(" Window of the primers: Tm %.1f to %.1f C (target Tm %.1f C).", r$tm_lo, r$tm_hi, r$center)),
              if (nrow(bad)) p(style = "color:#b2182b", sprintf("%d oligo(s) do not fit this Ta (see the table).", nrow(bad))) else p(style = "color:#1b7837", "Every oligo fits this Ta."))
    })
    output$plot_tm <- renderPlot({
      r <- res(); o <- r$oligos; tg <- unique(o$Target); par(mar = c(9, 4, 2, 1))
      yl <- range(c(o$Tm, r$ta - 2, r$center + r$mxp$tm_win + 1), na.rm = TRUE)
      plot(NA, xlim = c(0.5, length(tg) + 0.5), ylim = yl, xaxt = "n", xlab = "", ylab = "Tm (C)", main = "Tm of every oligo, the window and Ta")
      if (is.finite(r$center)) rect(0, r$center - r$mxp$tm_win, length(tg) + 1, r$center + r$mxp$tm_win, col = "#e3f2e6", border = NA)
      abline(h = r$ta, col = "#b2182b", lwd = 2, lty = 2); text(length(tg) + 0.45, r$ta, sprintf("Ta %.1f", r$ta), adj = c(1, -0.5), col = "#b2182b", cex = 0.8)
      for (i in seq_along(tg)) { z <- o[o$Target == tg[i], ]
        points(rep(i, nrow(z)) + c(F = -0.12, R = 0.12, P = 0)[z$Role], z$Tm, pch = c(F = 17, R = 15, P = 16)[z$Role], col = c(F = "#1f77b4", R = "#d97706", P = "#2e7d32")[z$Role], cex = 1.5) }
      axis(1, seq_along(tg), tg, las = 2, cex.axis = 0.8)
      legend("topright", c("forward", "reverse", "probe", "target Tm window"), pch = c(17, 15, 16, 15), col = c("#1f77b4", "#d97706", "#2e7d32", "#e3f2e6"), bty = "n", cex = 0.8)
    })
    output$tbl_oligo <- DT::renderDT({
      d <- res()$oligos[, c("Name", "Role", "Target", "Tube", "Channel", "Len", "GC", "Tm", "Tm_minus_Ta", "Ta_flag")]; d$Ta_flag[!nzchar(d$Ta_flag)] <- "OK"
      DT::datatable(d, rownames = FALSE, options = dts) |> DT::formatStyle("Ta_flag", color = DT::styleEqual("OK", "darkgreen"))
    })
    output$program <- renderUI({ r <- res(); x <- pp_program(r$ta, identical(r$mxp$mode, "qpcr")); if (is.null(x)) NULL else tagList(lapply(x, p)) })
    output$gel_msg <- renderUI({
      r <- res()
      if (identical(r$mxp$mode, "qpcr")) return(p("Probe qPCR: the products do not have to differ in size; every target has its own channel (table 'Panel').",
                                                  tags$small(class = "text-muted", " The plot shows the product sizes anyway.")))
      s <- sort(r$panel$Size); if (length(s) < 2) return(NULL)
      g <- min(diff(s)); ok <- g >= r$mxp$min_gap
      p(style = paste0("color:", if (ok) "#1b7837" else "#b2182b"), sprintf("Smallest difference between two products: %d bp (needed: %g bp).", round(g), r$mxp$min_gap))
    })
    output$plot_gel <- renderPlot({
      r <- res(); d <- r$panel[is.finite(r$panel$Size), , drop = FALSE]; validate(need(nrow(d) > 0, "No product size known: give the sizes in the table or a template."))
      mx_plot_gel(d, r$mxp$min_gap)
    })
    output$heat <- renderPlot({
      r <- res(); M <- mx_chosen_matrix(r); thr <- if (input$hm == "any") r$mxp$thr_any else r$mxp$thr_3
      validate(need(nrow(M$any) >= 2, "At least two oligos."))
      pp_heatmap(M[[input$hm]], thr, paste("dG between the oligos of the panel -", input$hm))
    })
    output$tbl_chk <- DT::renderDT({
      o <- out(); validate(need(!is.null(o$cc), "Give the sequences of the targets (FASTA) to check where the oligos bind."))
      d <- o$cc
      t <- DT::datatable(d, rownames = FALSE, options = dts)
      if ("Expected" %in% names(d)) t <- DT::formatStyle(t, "Expected", color = DT::styleEqual(c(TRUE, FALSE), c("#1b7837", "#b2182b")))
      t
    })
    output$tbl_in <- DT::renderDT({ o <- oligos(); validate(need(!is.null(o), "Nothing loaded.")); DT::datatable(o, rownames = FALSE, options = dts) })

    # ----------------------------------------------------------------- send on
    observeEvent(input$to_pool, { r <- res(); to_pooler(mx_to_pooler(r)) })
    observeEvent(input$to_ipcr_btn, {
      r <- res(); o <- r$oligos; tg <- unique(o$Target)
      assays <- lapply(tg, function(g) { z <- o[o$Target == g, ]; pk <- function(x) { k <- which(z$Role == x); if (length(k)) z$Seq[k[1]] else "" }
        dy <- z$Channel[nzchar(z$Channel)][1]; list(nm = g, f = pk("F"), r = pk("R"), p = pk("P"), d = if (is.na(dy)) NULL else dy) })
      tp <- out()$tp
      to_ipcr(list(assays = assays, tpl = if (length(tp)) paste0(">", names(tp), "\n", tp, collapse = "\n") else "", t = Sys.time()))
      notify("Sent to In silico PCR (menu More).", "message", 5)
    })
    list(to_pooler = to_pooler, to_ipcr = to_ipcr, panel = res)
  })
}

# virtual gel of the products of the panel: a lane for the ladder and a lane for the mix, with the size difference between neighbours
mx_plot_gel <- function(d, min_gap = 100) {
  d <- d[order(d$Size), , drop = FALSE]; s <- d$Size
  lad <- c(50, 100, 200, 300, 400, 500, 600, 800, 1000, 1500, 2000); lad <- lad[lad <= max(max(s) * 1.6, 300)]
  hi <- log10(max(c(lad, s)) * 1.15); lo <- log10(min(c(lad, s)) * 0.8)
  ymig <- function(bp) 0.90 - (hi - log10(bp)) / (hi - lo) * 0.82
  op <- par(mar = c(3, 3, 2, 16), bg = "white"); on.exit(par(op))
  plot(NA, xlim = c(0.4, 2.6), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", main = "Products of the panel (virtual gel)")
  rect(0.45, 0.02, 2.55, 0.97, col = "#14181d", border = "#2b313a", lwd = 2)
  for (x in 1:2) rect(x - 0.31, 0.915, x + 0.31, 0.945, col = "#000000", border = "#3a414b")
  for (b in lad) { y <- ymig(b); rect(0.72, y - 0.006, 1.28, y + 0.006, col = "#d9ffe0", border = NA); text(0.43, y, b, adj = 1, cex = 0.7, xpd = TRUE, col = "#334155") }
  gap <- c(Inf, diff(s)); bad <- gap < min_gap
  for (i in seq_along(s)) { y <- ymig(s[i]); rect(1.72, y - 0.008, 2.28, y + 0.008, col = if (bad[i] || (i < length(s) && gap[i + 1] < min_gap)) "#ff9aa2" else "#d9ffe0", border = NA) }
  yy <- ymig(s); o <- order(yy, decreasing = TRUE); lab <- sprintf("%s (%d bp)", d$Target, round(s)); y2 <- yy
  for (k in seq_along(o)[-1]) y2[o[k]] <- min(y2[o[k]], y2[o[k - 1]] - 0.035)
  text(2.62, y2, lab, adj = 0, xpd = TRUE, cex = 0.8, col = "#1e293b"); segments(2.3, yy, 2.58, y2, col = "#64748b", xpd = TRUE)
  text(1, 0.99, "ladder", col = "#475569", cex = 0.8, xpd = TRUE); text(2, 0.99, "mix", col = "#475569", cex = 0.8, xpd = TRUE)
  if (any(bad)) mtext(sprintf("Red bands: less than %g bp from the next product", min_gap), side = 1, line = 1.5, col = "#b2182b", cex = 0.8)
}
