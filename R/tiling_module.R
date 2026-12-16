# SangeRly - tab "Tiling panel" > "Tiling design": tiled amplicon scheme for a genome or a long region (tiling_core.R).
# tilingUI(id) / tilingServer(id, prm, notify, add_primers): returns list(to_pooler = reactive of the oligos sent to "Check / mix oligos").

.tl_css <- ".tl-map{background:#fff;border:1px solid #dde3ea;border-radius:8px;padding:6px 4px;overflow-x:auto}.tl-map svg{display:block;width:100%;height:auto;min-width:700px}"

tilingUI <- function(id) {
  ns <- NS(id)
  tagList(tags$style(HTML(.tl_css)),
    helpText("Tiled amplicons for a genome or a long region (PrimalScheme / varVAMP style): overlapping amplicons of about the same size, ",
             "neighbours in different pools so that the whole sequence is read by sequencing. For a few separate targets use the Multiplex panel."),
    fluidRow(class = "sg-siderow",
      column(4,
        .pr_card("Genome",
          textAreaInput(ns("txt"), NULL, rows = 6, placeholder = "FASTA, GenBank text or plain sequence. The first sequence is the reference; the others (other strains / variants) are used to see which primers bind them."),
          fileInput(ns("file"), NULL, buttonLabel = "File ...", placeholder = "FASTA (one or many), GenBank, SnapGene", multiple = FALSE),
          fluidRow(column(6, numericInput(ns("from"), "Region from", NA, 1, step = 1)), column(6, numericInput(ns("to"), "to", NA, 1, step = 1))),
          textInput(ns("avoid"), "No primers in (optional)", "", placeholder = "e.g. 1200-1300, 2500-2550"),
          actionButton(ns("ex"), "Example", class = "btn-sm")),
        .pr_card("Scheme",
          fluidRow(column(6, numericInput(ns("amp_len"), "Amplicon length (bp)", 400, 100, 3000, 50)), column(6, numericInput(ns("tol"), "Size tolerance (%)", 10, 0, 30, 1))),
          fluidRow(column(6, numericInput(ns("overlap"), "Overlap (bp)", 40, 10, 500, 5)), column(6, numericInput(ns("n_pools"), "Pools", 2, 2, 6, 1))),
          helpText("The usual scheme: 400 bp amplicons (or 1200 bp for long reads), overlap 10 % of the amplicon, 2 pools. Neighbouring amplicons overlap, so they are put in different pools."),
          fluidRow(column(6, numericInput(ns("tm"), "Primer Tm (C)", 65, 50, 72, 0.5)), column(6, numericInput(ns("tmw"), "Tm window +-", 2.5, 0.5, 6, 0.5))),
          fluidRow(column(6, numericInput(ns("lmin"), "Primer length from", 22, 15, 40, 1)), column(6, numericInput(ns("lmax"), "to", 30, 18, 45, 1))),
          fluidRow(column(6, numericInput(ns("gcmin"), "GC % from", 35, 20, 70, 1)), column(6, numericInput(ns("gcmax"), "to", 65, 40, 85, 1))),
          checkboxInput(ns("hgc"), "High-GC genome (GC 45-75 %)", FALSE),
          fluidRow(column(6, numericInput(ns("thr_any"), "Pool dimer dG (kcal)", -9, step = 0.5)), column(6, numericInput(ns("thr_3"), "3' end dG", -6, step = 0.5))),
          fluidRow(column(6, textInput(ns("name"), "Scheme name", "scheme")), column(6, numericInput(ns("mincov"), "Wanted coverage (%)", 80, 0, 100, 5))),
          actionButton(ns("run"), "Design the scheme", class = "btn-primary", icon = icon("grip-lines"))
        )),
      column(8, uiOutput(ns("msg")), uiOutput(ns("body"))))
  )
}

.tl_map_svg <- function(res) {
  A <- res$amplicons; P <- res$primers; np <- res$tp$n_pools; from <- res$from; to <- res$to
  W <- 1000; ml <- 50; mr <- 20; xf <- function(p) ml + (p - from) / max(1, to - from) * (W - ml - mr)
  rowh <- 26; H <- 50 + rowh * np + 40
  cols <- c("#2c7be5", "#e5622c", "#2ca02c", "#9467bd", "#8c564b", "#17becf")
  e <- sprintf('<rect width="%d" height="%d" fill="#fff"/>', W, H)
  e <- c(e, sprintf('<line x1="%.1f" y1="26" x2="%.1f" y2="26" stroke="#8a97a6" stroke-width="2"/>', xf(from), xf(to)))
  tk <- pretty(c(from, to), 8); tk <- tk[tk >= from & tk <= to]
  e <- c(e, vapply(tk, function(t) sprintf('<line x1="%.1f" y1="22" x2="%.1f" y2="30" stroke="#8a97a6"/><text x="%.1f" y="17" font-size="10" text-anchor="middle" fill="#6b7785">%s</text>', xf(t), xf(t), xf(t), format(t, big.mark = ",")), ""))
  for (pl in seq_len(np)) {
    y <- 40 + (pl - 1L) * rowh
    e <- c(e, sprintf('<text x="4" y="%d" font-size="11" fill="%s" font-weight="bold">pool %d</text>', y + 12, cols[pl], pl))
    for (i in which(A$Pool == pl)) {
      e <- c(e, sprintf('<rect x="%.1f" y="%d" width="%.1f" height="10" rx="2" fill="%s" opacity="0.55"><title>amplicon %d: %d-%d (%d bp)</title></rect>', xf(A$Start[i]), y, max(2, xf(A$End[i]) - xf(A$Start[i])), cols[pl], A$Amplicon[i], A$Start[i], A$End[i], A$Length[i]),
             sprintf('<text x="%.1f" y="%.1f" font-size="8" fill="#33475b" text-anchor="middle">%d</text>', (xf(A$Start[i]) + xf(A$End[i])) / 2, y + 8.5, A$Amplicon[i]))
    }
    q <- P[P$Pool == pl, ]
    e <- c(e, vapply(seq_len(nrow(q)), function(i) sprintf('<rect x="%.1f" y="%d" width="%.1f" height="5" fill="%s"/>', xf(q$Start[i]), y + 11, max(1.5, xf(q$End[i] + 1) - xf(q$Start[i])), if (q$Coverage[i] < res$tp$min_cov * 100) "#d62728" else cols[pl]), ""))
  }
  if (nrow(res$gaps)) e <- c(e, vapply(seq_len(nrow(res$gaps)), function(i) sprintf('<rect x="%.1f" y="32" width="%.1f" height="4" fill="#d62728"><title>not covered %d-%d</title></rect>', xf(res$gaps$Start[i]), max(2, xf(res$gaps$End[i]) - xf(res$gaps$Start[i])), res$gaps$Start[i], res$gaps$End[i]), ""))
  e <- c(e, sprintf('<text x="%d" y="%d" font-size="10" fill="#6b7785">Bars: amplicons (number). Small bars: primers; red = binds less than %d %% of the other genomes. Red line on top: not covered.</text>', ml, H - 8, round(res$tp$min_cov * 100)))
  HTML(sprintf('<div class="tl-map"><svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" font-family="Arial,Helvetica,sans-serif">%s</svg></div>', W, H, paste(e, collapse = "")))
}

tilingServer <- function(id, prm, notify, add_primers) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns; res0 <- reactiveVal(NULL); sent <- reactiveVal(NULL)
    res <- function(strict = FALSE) { r <- res0(); if (strict) req(!is.null(r), is.null(r$error)); r }
    observeEvent(input$ex, {
      g <- tl_example(); updateTextAreaInput(session, "txt", value = paste0(">", names(g), "\n", g, collapse = "\n"))
      updateNumericInput(session, "tm", value = 62)
      notify("Example: a synthetic 3 kb reference (not a real genome) and 3 variants. Press Design the scheme (a few seconds).", "message", 8)
    })
    observeEvent(input$file, {
      f <- input$file; if (is.null(f) || !nrow(f)) return()
      ln <- tryCatch(pr_read_seqfile(f$datapath[1], f$name[1]), error = function(e) { notify(conditionMessage(e), "error", 8); NULL }); if (is.null(ln)) return()
      updateTextAreaInput(session, "txt", value = paste(ln, collapse = "\n"))
    })
    seqs <- function() {
      txt <- .pr_nz(input$txt, ""); if (!nzchar(trimws(txt))) stop("Paste or load the genome sequence first.")
      ln <- unlist(strsplit(txt, "\r?\n"))
      if (any(grepl("^LOCUS\\s", ln[seq_len(min(5L, length(ln)))])) && any(grepl("^ORIGIN", ln))) { g <- pr_gb_parse(ln); return(c(reference = g$seq)) }
      z <- mx_fasta(txt); z <- z[nchar(z) > 0]
      if (!length(z)) stop("No sequence found."); z
    }
    observeEvent(input$run, {
      res0(NULL)
      r <- tryCatch(withProgress(message = "Designing the tiled scheme ...", value = 0.05, {
        g <- seqs()
        av <- integer(); a <- gsub("\\s", "", .pr_nz(input$avoid, ""))
        if (nzchar(a)) for (p in strsplit(a, ",")[[1]]) { v <- suppressWarnings(as.integer(strsplit(p, "[-:]")[[1]])); if (length(v) == 2L && !anyNA(v)) av <- c(av, v[1]:v[2]) else if (length(v) == 1L && !is.na(v)) av <- c(av, v) }
        gcr <- if (isTRUE(input$hgc)) c(45, 75) else c(input$gcmin, input$gcmax)
        tp <- tl_params(amp_len = as.integer(input$amp_len), tol = input$tol / 100, overlap = as.integer(input$overlap), n_pools = as.integer(input$n_pools),
                        tm_opt = input$tm, tm_win = input$tmw, len = as.integer(c(input$lmin, input$lmax)), gc = gcr,
                        from = if (is.na(input$from)) 1L else as.integer(input$from), to = if (is.na(input$to)) NA_integer_ else as.integer(input$to), avoid = av,
                        thr_any = input$thr_any, thr_3 = input$thr_3, min_cov = input$mincov / 100, name = gsub("[^A-Za-z0-9_.-]", "_", .pr_nz(input$name, "scheme")), prm = prm())
        out <- tl_design(g, tp, progress = function(f, m) setProgress(f, detail = m))
        out$names <- names(g); out
      }), error = function(e) list(error = conditionMessage(e)))
      res0(r)
    })
    output$msg <- renderUI({ r <- res(); if (is.null(r)) div(class = "text-muted", "Load the genome (the first sequence is the reference) and press Design the scheme.") else if (!is.null(r$error)) div(class = "alert alert-warning", r$error) })
    output$body <- renderUI({
      r <- res(); if (is.null(r) || !is.null(r$error)) return(NULL)
      tabsetPanel(
        tabPanel("Scheme", br(), uiOutput(ns("sum")), uiOutput(ns("map")), br(), DT::DTOutput(ns("amp"))),
        tabPanel("Primers", br(), DT::DTOutput(ns("prim"))),
        tabPanel("Pools check", br(), uiOutput(ns("pools"))),
        tabPanel("Export", br(),
          div(class = "d-flex flex-wrap gap-2", downloadButton(ns("dl_bed"), "primer.bed (PrimalScheme)"), downloadButton(ns("dl_abed"), "amplicon.bed"),
              downloadButton(ns("dl_order"), "Order sheet (CSV, by pool)"), downloadButton(ns("dl_prim"), "Primers (CSV)"), downloadButton(ns("dl_q"), "Quality (CSV)")),
          br(), div(class = "d-flex flex-wrap gap-2", actionButton(ns("to_check"), "Send all pools to 'Check / mix oligos'"), actionButton(ns("to_q"), "Send the primers to the Quality list")),
          helpText("primer.bed columns: reference, start (0-based), end, name, pool, strand, sequence. The order sheet lists the primers pool by pool: one tube (or plate) per pool.")))
    })
    output$sum <- renderUI({
      r <- res(TRUE); A <- r$amplicons; P <- r$primers; nc <- if (is.null(r$conflicts)) 0L else nrow(r$conflicts)
      lowc <- sum(P$Coverage < r$tp$min_cov * 100)
      endgap <- r$gaps[r$gaps$Start <= r$from + r$tp$first_slack | r$gaps$End >= r$to - r$tp$first_slack, , drop = FALSE]; ing <- nrow(r$gaps) - nrow(endgap)
      tags$div(HTML(sprintf('<table class="sn-tab"><tr><td>Region</td><td>%d-%d (%d bp), %d genome(s) in the input</td></tr><tr><td>Amplicons</td><td><b>%d</b>, %d-%d bp (median %d), overlap %d-%d bp, in %d pools (%s primers per pool)</td></tr><tr><td>Primer Tm</td><td>%.1f-%.1f C; Ta of a 2-step PCR is usually the Tm of the lowest primer minus 0-5 C, <b>suggested %.1f C</b></td></tr><tr><td>Pools</td><td>%s</td></tr><tr><td>Coverage of the other genomes</td><td>%s</td></tr><tr><td>Gaps</td><td>%s</td></tr></table>',
        r$from, r$to, r$to - r$from + 1L, r$n_genomes, nrow(A), min(A$Length), max(A$Length), as.integer(median(A$Length)), min(A$Overlap_prev, na.rm = TRUE), max(A$Overlap_prev, na.rm = TRUE), r$tp$n_pools,
        paste(table(P$Pool), collapse = " / "), min(P$Tm), max(P$Tm), r$ta,
        .sn_flag(nc == 0L, "no primer pair of a pool conflicts", sprintf("%d conflicting pair(s) left (see Pools check)", nc)),
        if (r$n_genomes < 2L) "only the reference was given" else .sn_flag(lowc == 0L, "every primer binds the wanted share of the genomes", sprintf("%d primer(s) bind less than %d %% of the genomes (red): consider a second scheme or degenerate primers (varVAMP)", lowc, round(r$tp$min_cov * 100))),
        if (!nrow(r$gaps)) .sn_flag(TRUE, "none", "") else sprintf("%d stretch(es) not covered: %d at the ends (primers need room), %d inside%s", nrow(r$gaps), nrow(endgap), ing, if (ing > 0L) " - try a wider search, a lower overlap or a wider Tm window" else ""))))
    })
    output$map <- renderUI(.tl_map_svg(res(TRUE)))
    output$amp <- DT::renderDT(DT::datatable(res(TRUE)$amplicons, rownames = FALSE, selection = "none", options = list(pageLength = 15, scrollX = TRUE, dom = "ltip")))
    output$prim <- DT::renderDT(DT::datatable(res(TRUE)$primers, rownames = FALSE, selection = "none", options = list(pageLength = 20, scrollX = TRUE, dom = "ltip")))
    output$pools <- renderUI({
      r <- res(TRUE); cf <- r$conflicts; P <- r$primers
      tm <- do.call(rbind, lapply(seq_len(r$tp$n_pools), function(pl) { q <- P[P$Pool == pl, ]; data.frame(Pool = pl, Primers = nrow(q), `Tm min` = min(q$Tm), `Tm max` = max(q$Tm), `Tm spread` = round(max(q$Tm) - min(q$Tm), 1), `GC mean` = round(mean(q$GC)), check.names = FALSE) }))
      tagList(h6("Pools"), renderTable(tm, digits = 1), h6("Primer pairs of the same pool that pair with each other"),
              if (is.null(cf) || !nrow(cf)) tags$p(class = "sn-ok", "None below the thresholds.") else renderTable(cf[, c("Pool", "A", "B", "dG_any", "dG_3")]),
              helpText("Thresholds: dG of any duplex and of a duplex at a 3' end, at 37 C (internal estimate). A conflict left after the automatic swap of primers can be solved by putting that amplicon in another pool (more pools) or by changing the Tm window."))
    })
    dl <- function(fn, f) downloadHandler(filename = function() fn, content = function(file) f(file))
    output$dl_bed <- dl("primer.bed", function(file) tl_write_bed(tl_bed_primers(res(), .pr_nz(res()$names[1], "reference")), file))
    output$dl_abed <- dl("amplicon.bed", function(file) tl_write_bed(tl_bed_amplicons(res(), .pr_nz(res()$names[1], "reference")), file))
    output$dl_order <- dl("tiling_order_sheet.csv", function(file) utils::write.csv(tl_order_sheet(res()), file, row.names = FALSE))
    output$dl_prim <- dl("tiling_primers.csv", function(file) utils::write.csv(res()$primers, file, row.names = FALSE))
    qual <- reactive({ P <- res(TRUE)$primers; .sn_quality(P$Name, P$Seq, prm()) })
    output$dl_q <- dl("tiling_primer_quality.csv", function(file) { q <- qual(); utils::write.csv(if (is.null(q)) data.frame() else q, file, row.names = FALSE) })
    observeEvent(input$to_check, { sent(list(x = tl_to_pooler(res()), t = as.numeric(Sys.time()))); notify("The primers were sent to 'Check / mix oligos'.", "message", 5) })
    observeEvent(input$to_q, { P <- res()$primers; add_primers(paste0(P$Name, "\t", P$Seq)); notify(sprintf("%d primers added to the Quality list.", nrow(P)), "message", 5) })
    list(to_pooler = reactive({ s <- sent(); if (is.null(s)) NULL else s$x }), res = res0)
  })
}
