# SangeRly - tab "SNP / genotyping" of the primer tool: RFLP / CAPS / dCAPS (dcaps_module.R), ARMS-PCR and KASP (snp_core.R).
# snpTab(ns) gives the tab; snpServer(...) is called once inside primerServer() (like dcapsServer).

.sn_css <- ".sn-map{background:#fff;border:1px solid #dde3ea;border-radius:8px;padding:6px 4px;overflow-x:auto}
.sn-map svg{display:block;width:100%;height:auto;min-width:640px}
.sn-note{font-size:13px;color:#44505c}
.sn-tab td,.sn-tab th{padding:3px 12px 3px 0;font-size:13px;vertical-align:top}
.sn-ok{color:#1b7f3b;font-weight:bold}.sn-bad{color:#b00020;font-weight:bold}.sn-mid{color:#9a6700;font-weight:bold}"

# text of a pasted / loaded sequence -> one sequence: GenBank text (LOCUS ... ORIGIN) is read as GenBank, FASTA gives its first record
.sn_seq_text <- function(txt) {
  ln <- unlist(strsplit(paste(txt, collapse = "\n"), "\r?\n"))
  if (any(grepl("^LOCUS\\s", ln[seq_len(min(5L, length(ln)))])) && any(grepl("^ORIGIN", ln))) {
    g <- tryCatch(pr_gb_parse(ln), error = function(e) NULL); if (!is.null(g) && nzchar(g$seq)) return(g$seq)
  }
  h <- grep("^\\s*>", ln)
  if (length(h) > 1L) ln <- ln[(h[1] + 1L):(h[2] - 1L)]
  paste(ln, collapse = "\n")
}
# quality of the primers (the same analysis as the Quality tab)
.sn_quality <- function(names, seqs, prm) {
  ok <- nzchar(seqs) & !is.na(seqs)
  if (!any(ok)) return(NULL)
  tryCatch(pr_analyse(data.frame(Name = names[ok], Sequence = seqs[ok], stringsAsFactors = FALSE), prm), error = function(e) NULL)
}

# the sequence viewer of the RFLP tab (SeqView, see dcaps_module.R): the sequence at once, right-click a base > Mark as SNP position
.sn_viewer_ui <- function(ns, p) {
  id <- ns(paste0(p, "_sv"))
  .pr_card("Sequence",
    uiOutput(ns(paste0(p, "_hint"))),
    div(class = "mb-2", actionButton(ns(paste0(p, "_go")), "Go to the SNP", icon = icon("crosshairs")),
        tags$span(class = "text-muted pr-small", " Right-click a base > Mark as SNP position. Find and Feature are in the toolbar of the viewer. The primers appear here after Design.")),
    tags$style(HTML(sprintf("#%s{height:560px} #%s .sgv{height:560px}", id, id))),
    div(id = id, class = "sgv-host"))
}

.sn_input_ui <- function(ns, p) {
  .pr_card("Sequence and SNP",
    radioButtons(ns(paste0(p, "_src")), NULL, c("Paste or upload" = "paste", "A sequence of step 1" = "pool")),
    conditionalPanel(sprintf("input['%s'] == 'paste'", ns(paste0(p, "_src"))),
      textAreaInput(ns(paste0(p, "_txt")), NULL, rows = 6, placeholder = "Plain sequence, FASTA or GenBank text: 300-1000 bases around the SNP. Mark the SNP like [C/T] (wild type / mutant)."),
      fileInput(ns(paste0(p, "_file")), NULL, buttonLabel = "File ...", placeholder = "FASTA, GenBank or SnapGene file")),
    conditionalPanel(sprintf("input['%s'] == 'pool'", ns(paste0(p, "_src"))), selectInput(ns(paste0(p, "_pick")), "Sequence", choices = NULL)),
    fluidRow(column(4, numericInput(ns(paste0(p, "_pos")), "SNP position", NA, 1, step = 1)),
             column(4, textInput(ns(paste0(p, "_wt")), "Wild type", "")), column(4, textInput(ns(paste0(p, "_mut")), "Mutant", ""))),
    helpText("Files: FASTA, GenBank (.gb, .gbk) or SnapGene (.dna). A SNP feature in the file gives the position. The SNP can also be marked in the sequence as [C/T], or by an IUPAC letter (R, Y, S, W, K, M), or given here by its position and the two alleles (SNPs only: A, C, G, T)."),
    actionButton(ns(paste0(p, "_ex")), "Example", class = "btn-sm"))
}

snpTab <- function(ns) {
  tabPanel("SNP / genotyping", value = "snp", br(),
    tags$style(HTML(.sn_css)),
    tabsetPanel(id = ns("snp_t"),
      dcapsTab(ns),
      # ------------------------------------------------------------------------------------------------------ ARMS-PCR
      tabPanel("ARMS-PCR", value = "arms", br(),
        helpText("Allele-specific PCR: a primer whose 3' base sits on the SNP only extends when that allele is present. ",
                 "Tetra-primer ARMS finds both alleles in one tube (four primers, a control band and one band per allele); the two-tube version uses one allele-specific primer per allele with a common primer."),
        fluidRow(class = "sg-siderow",
          column(4, .sn_input_ui(ns, "ar"),
            .pr_card("Design",
              radioButtons(ns("ar_mode"), NULL, c("Tetra-primer ARMS, one tube (4 primers)" = "tetra", "Two tubes: allele-specific primers + common primer" = "two")),
              conditionalPanel(sprintf("input['%s'] == 'two'", ns("ar_mode")),
                radioButtons(ns("ar_strand"), "Allele-specific primers", c("forward (common primer reverse)" = "F", "reverse (common primer forward)" = "R"), inline = TRUE)),
              selectInput(ns("ar_mm"), "Extra mismatch in the allele-specific primer", c("automatic, 3rd base from the 3' end" = "auto", "2nd base from the 3' end" = "2", "none" = "none")),
              fluidRow(column(6, numericInput(ns("ar_inner_min"), "Allele product (bp) from", 100, 50, step = 10)), column(6, numericInput(ns("ar_inner_max"), "to", 500, 50, step = 10))),
              conditionalPanel(sprintf("input['%s'] == 'tetra'", ns("ar_mode")),
                fluidRow(column(6, numericInput(ns("ar_outer_min"), "Control product (bp) from", 300, 100, step = 10)), column(6, numericInput(ns("ar_outer_max"), "to", 900, 100, step = 10))),
                numericInput(ns("ar_diff"), "Smallest size difference between two bands (bp)", 100, 10, step = 10),
                helpText("100 bp or more is easy to see on an agarose gel. If no design exists, smaller differences (70, 50, 30 bp) are tried and you are told.")),
              fluidRow(column(6, numericInput(ns("ar_tm"), "Primer Tm (C)", 60, 50, 72, step = 0.5)), column(6, numericInput(ns("ar_tmd"), "Largest Tm difference", 3, 0.5, 10, step = 0.5))),
              actionButton(ns("ar_run"), "Design", class = "btn-primary"))),
          column(8, .sn_viewer_ui(ns, "ar"), uiOutput(ns("ar_msg")), uiOutput(ns("ar_body"))))),
      # ------------------------------------------------------------------------------------------------------ KASP
      tabPanel("KASP", value = "kasp", br(),
        helpText("KASP (competitive allele-specific PCR): two allele-specific primers, each with its own tail (FAM / HEX), and one common primer; a short product (50-120 bp). ",
                 "The fluorescent signal comes from a universal reporter mix, so only the three primers are ordered per SNP."),
        fluidRow(class = "sg-siderow",
          column(4, .sn_input_ui(ns, "kp"),
            .pr_card("Design",
              radioButtons(ns("kp_strand"), "Allele-specific primers on", c("either strand" = "both", "forward only" = "F", "reverse only" = "R"), inline = TRUE),
              selectInput(ns("kp_mm"), "Extra mismatch in the allele-specific primer", c("none (standard)" = "none", "2nd base from the 3' end" = "2", "3rd base from the 3' end" = "auto")),
              fluidRow(column(6, numericInput(ns("kp_amp_min"), "Product (bp) from", 50, 40, step = 5)), column(6, numericInput(ns("kp_amp_max"), "to", 120, 60, step = 5))),
              fluidRow(column(6, numericInput(ns("kp_tm"), "Primer Tm (C)", 60, 50, 70, step = 0.5)), column(6, numericInput(ns("kp_tmd"), "Largest Tm difference", 3, 0.5, 10, step = 0.5))),
              textInput(ns("kp_fam"), "FAM tail", SN_TAIL_FAM), textInput(ns("kp_hex"), "HEX tail", SN_TAIL_HEX),
              helpText("The wild-type allele gets the FAM tail and the mutant allele the HEX tail. Use your own tails when the reporter mix is not the standard one."),
              actionButton(ns("kp_run"), "Design", class = "btn-primary"))),
          column(8, .sn_viewer_ui(ns, "kp"), uiOutput(ns("kp_msg")), uiOutput(ns("kp_body"))))))
  )
}

# ---- drawing: the primers on the sequence ---------------------------------------------------------------------------------------
# items: list(name, start, end, strand "+"/"-", col); prods: data.frame(label, from, to, col)
.sn_map_svg <- function(pos, items, prods, wt, mut) {
  lo <- min(c(vapply(items, function(x) x$start, 0), vapply(prods, function(x) x$from, 0))) - 10
  hi <- max(c(vapply(items, function(x) x$end, 0), vapply(prods, function(x) x$to, 0))) + 10
  W <- 900; ml <- 20; mr <- 20; xf <- function(p) ml + (p - lo) / (hi - lo) * (W - ml - mr)
  rows <- length(prods) + 2L + length(items); H <- 70 + 20 * length(prods) + 24 * length(items)
  e <- sprintf('<rect x="0" y="0" width="%d" height="%d" fill="#fff"/>', W, H)
  y0 <- 40
  e <- c(e, sprintf('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#8a97a6" stroke-width="3"/>', xf(lo), y0, xf(hi), y0),
         sprintf('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#d62728" stroke-width="2"/>', xf(pos + 0.5), y0 - 16, xf(pos + 0.5), y0 + 12),
         sprintf('<text x="%.1f" y="%d" font-size="12" text-anchor="middle" fill="#d62728" font-weight="bold">SNP %s/%s (%d)</text>', xf(pos + 0.5), y0 - 20, wt, mut, pos),
         sprintf('<text x="%d" y="%d" font-size="10" fill="#6b7785">%d</text><text x="%d" y="%d" font-size="10" fill="#6b7785" text-anchor="end">%d</text>', ml, y0 + 22, lo, W - mr, y0 + 22, hi))
  y <- y0 + 38
  for (pdct in prods) {
    e <- c(e, sprintf('<rect x="%.1f" y="%d" width="%.1f" height="8" rx="3" fill="%s" opacity="0.8"/><text x="%.1f" y="%d" font-size="11" fill="#33475b">%s</text>',
                      xf(pdct$from), y, max(2, xf(pdct$to) - xf(pdct$from)), pdct$col, xf(pdct$from), y - 3, pdct$label))
    y <- y + 20
  }
  y <- y + 4
  for (it in items) {
    x1 <- xf(it$start); x2 <- xf(it$end + 1); w <- max(3, x2 - x1)
    pts <- if (it$strand == "+") sprintf("%.1f,%d %.1f,%d %.1f,%d %.1f,%d %.1f,%d", x1, y, x1 + w - 6, y, x1 + w, y + 6, x1 + w - 6, y + 12, x1, y + 12)
           else sprintf("%.1f,%d %.1f,%d %.1f,%d %.1f,%d %.1f,%d", x1 + w, y, x1 + 6, y, x1, y + 6, x1 + 6, y + 12, x1 + w, y + 12)
    e <- c(e, sprintf('<polygon points="%s" fill="%s"/><text x="%.1f" y="%d" font-size="11" fill="#33475b" text-anchor="%s">%s</text>',
                      pts, it$col, if (it$strand == "+") x1 else x1 + w, y + 26, if (it$strand == "+") "start" else "end", .dc_esc(it$name)))
    y <- y + 32
  }
  HTML(sprintf('<div class="sn-map"><svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" font-family="Arial,Helvetica,sans-serif">%s</svg></div>', W, y + 6, paste(e, collapse = "")))
}

.sn_flag <- function(ok, txt_ok, txt_bad) if (ok) sprintf('<span class="sn-ok">%s</span>', txt_ok) else sprintf('<span class="sn-bad">%s</span>', txt_bad)

# the sequence (and the SNP, and the primers once designed) as a GenBank record for the viewer
.sn_gb <- function(seq, pos, wt, mut, t = NULL, what = "SNP genotyping sequence") {
  L <- nchar(seq); loc <- function(a, b, st) { a <- max(1L, as.integer(a)); b <- min(L, as.integer(b)); if (identical(st, "-")) sprintf("complement(%d..%d)", a, b) else sprintf("%d..%d", a, b) }
  ft <- function(type, lc, ...) { q <- list(...); c(sprintf("     %-16s%s", type, lc), vapply(names(q), function(k) sprintf("                     /%s=\"%s\"", k, gsub("\"", "'", q[[k]])), "")) }
  f <- character()
  if (!is.na(pos) && pos >= 1L && pos <= L) f <- c(f, ft("variation", sprintf("%d", pos), label = if (nzchar(wt) && nzchar(mut)) sprintf("SNP %s>%s", wt, mut) else "SNP"))
  if (!is.null(t) && nrow(t)) for (i in seq_len(nrow(t))) f <- c(f, ft("primer_bind", loc(t$Start[i], t$End[i], t$Strand[i]), label = t$Name[i], note = paste("sequence:", tolower(if (!is.null(t$Seq_specific)) t$Seq_specific[i] else t$Seq[i]))))
  body <- tolower(seq); st <- seq(1L, L, by = 60L)
  ori <- vapply(st, function(i) { e <- min(L, i + 59L); k <- seq(i, e, 10L); sprintf("%9d %s", i, paste(substring(body, k, pmin(k + 9L, e)), collapse = " ")) }, "")
  paste(c(sprintf("LOCUS       snp_seq %11d bp    DNA     linear   UNK %s", L, toupper(format(Sys.Date(), "%d-%b-%Y"))), paste("DEFINITION ", what, "."),
          "FEATURES             Location/Qualifiers", sprintf("     source          1..%d", L), f, "ORIGIN", ori, "//"), collapse = "\n")
}

snpServer <- function(input, output, session, rv, prm, notify, add_primers) {
  ns <- session$ns
  pre <- c("ar", "kp")

  # sequences of step 1
  observe({
    p <- rv$pool
    ch <- if (is.null(p)) character() else setNames(seq_len(nrow(p)), paste0(p$ID, " ", p$Species, " (", p$Length, " nt)"))
    for (x in pre) updateSelectInput(session, paste0(x, "_pick"), choices = ch)
  })
  for (x in pre) local({
    x <- x
    observeEvent(input[[paste0(x, "_file")]], {
      f <- input[[paste0(x, "_file")]]; if (is.null(f) || !nrow(f)) return()
      ln <- tryCatch(pr_read_seqfile(f$datapath[1], f$name[1]), error = function(e) { notify(conditionMessage(e), "error", 8); NULL }); if (is.null(ln)) return()
      txt <- .sn_seq_text(ln); nrec <- sum(grepl("^\\s*>", ln))
      updateRadioButtons(session, paste0(x, "_src"), selected = "paste"); updateTextAreaInput(session, paste0(x, "_txt"), value = txt)
      if (nrec > 1L) notify(sprintf("The file has %d sequences: the first one is used.", nrec), "warning", 8)
      a <- tryCatch(pr_read_annot(f$datapath[1], f$name[1]), error = function(e) NULL)                      # a SNP feature of a GenBank / SnapGene file
      if (!is.null(a) && nrow(a$features)) {
        v <- a$features[a$features$Start == a$features$End & grepl("variation|snp|mutation|misc_difference|variant|polymorphism", a$features$Type, ignore.case = TRUE), , drop = FALSE]
        if (nrow(v) == 1L) { updateNumericInput(session, paste0(x, "_pos"), value = v$Start); notify(sprintf("SNP position %d taken from the feature '%s'.", v$Start, v$Name), "message", 6) }
      }
    })
    observeEvent(input[[paste0(x, "_ex")]], {
      s <- snp_example_seq(); b <- strsplit(s, "")[[1]]; txt <- paste0(paste(b[1:299], collapse = ""), "[C/T]", paste(b[301:length(b)], collapse = ""))
      updateRadioButtons(session, paste0(x, "_src"), selected = "paste"); updateTextAreaInput(session, paste0(x, "_txt"), value = txt)
      notify("Example: a synthetic 600 bp sequence (not a real gene) with a C/T SNP at 300. Press Design.", "message", 8)
    })
  })
  get_cx <- function(x) {
    src <- .pr_nz(input[[paste0(x, "_src")]], "paste")
    txt <- if (src == "pool") {
      p <- rv$pool; i <- suppressWarnings(as.integer(input[[paste0(x, "_pick")]]))
      if (is.null(p) || length(i) != 1L || is.na(i) || i > nrow(p)) stop("Choose a sequence of step 1.")
      p$Sequence[i]
    } else .pr_nz(input[[paste0(x, "_txt")]], "")
    if (!nzchar(trimws(txt))) stop("Paste or load a sequence with the SNP marked like [C/T].")
    s <- dc_parse_snp(.sn_seq_text(txt), input[[paste0(x, "_pos")]], .pr_nz(input[[paste0(x, "_wt")]], ""), .pr_nz(input[[paste0(x, "_mut")]], ""))
    cx <- snp_context(s$seq, s$pos, s$wt, s$mut)
    if (cx$n < 150L) stop("The sequence is short (", cx$n, " bases): give at least 150 bases (300-1000 is better) so that the primers have room on both sides.")
    cx
  }

  # ======================================================================================================== ARMS-PCR
  ar <- reactiveVal(NULL)
  observeEvent(input$ar_run, {
    ar(NULL)
    r <- tryCatch({
      cx <- get_cx("ar")
      sp <- snp_params(mm = input$ar_mm, inner_min = input$ar_inner_min, inner_max = input$ar_inner_max,
                       outer_min = .pr_nz(input$ar_outer_min, 300), outer_max = .pr_nz(input$ar_outer_max, 900), min_diff = .pr_nz(input$ar_diff, 100),
                       asp_opt = input$ar_tm + 1, asp_tm = c(input$ar_tm - 2, input$ar_tm + 4), out_opt = input$ar_tm, out_tm = c(input$ar_tm - 2, input$ar_tm + 3),
                       tm_diff = input$ar_tmd, prm = prm())
      mode <- input$ar_mode
      want <- sp$min_diff; used <- want
      withProgress(message = "Designing ARMS primers ...", value = 0.3, {
        if (mode == "tetra") {
          des <- NULL
          for (md in unique(c(want, 70, 50, 30)[c(want, 70, 50, 30) <= want])) {           # 100 bp first; smaller differences only when there is no design
            sp$min_diff <- md; used <- md; des <- snp_arms_tetra(cx, sp); if (length(des)) break
          }
        } else des <- snp_arms_two(cx, sp, strand = input$ar_strand)
      })
      if (is.null(des)) list(error = "No primer set found. Widen the allowed product sizes, the Tm range, or use a longer sequence; for the tetra-primer method the SNP should lie well off the middle of the control product.")
      else list(cx = cx, des = des, mode = mode, sp = sp, want = want, used = used)
    }, error = function(e) list(error = conditionMessage(e)))
    ar(r)
  })
  output$ar_msg <- renderUI({
    r <- ar()
    if (is.null(r)) div(class = "text-muted", "Mark the SNP, choose the method and press Design.")
    else if (!is.null(r$error)) div(class = "alert alert-warning", r$error)
    else if (identical(r$mode, "tetra") && r$used < r$want) div(class = "alert alert-warning", sprintf("No design with %d bp between the bands: the size difference was lowered to %d bp. A longer sequence (more bases on both sides of the SNP) may give a larger difference.", r$want, r$used))
  })
  output$ar_pick_ui <- renderUI({
    r <- ar(); if (is.null(r) || !is.null(r$error)) return(NULL)
    selectInput(ns("ar_which"), "Design", setNames(seq_along(r$des), sprintf("#%d  score %.1f  Tm spread %.1f C", seq_along(r$des), vapply(r$des, function(d) d$score, 0), vapply(r$des, function(d) d$tm_spread, 0))), width = "420px")
  })
  ar_cur <- reactive({
    r <- ar(); if (is.null(r) || !is.null(r$error)) return(NULL)
    i <- suppressWarnings(as.integer(input$ar_which)); if (length(i) != 1L || is.na(i) || i < 1L || i > length(r$des)) i <- 1L
    list(cx = r$cx, d = r$des[[i]], mode = r$mode, i = i)
  })
  ar_tab <- reactive({
    z <- ar_cur(); if (is.null(z)) return(NULL)
    if (z$mode == "tetra") snp_arms_table(z$d, "ARMS1") else snp_two_table(z$d, "ARMS1", z$cx)
  })
  output$ar_body <- renderUI({
    z <- ar_cur(); if (is.null(z)) return(NULL)
    tagList(uiOutput(ns("ar_pick_ui")), uiOutput(ns("ar_sum")), DT::DTOutput(ns("ar_tbl")), br(), uiOutput(ns("ar_map")), br(), uiOutput(ns("ar_gel")),
            h6("Quality of the primers"), DT::DTOutput(ns("ar_q")),
            div(class = "d-flex gap-2 mt-2", actionButton(ns("ar_send"), "Send the primers to the Quality list", class = "btn-sm"),
                downloadButton(ns("ar_dl"), "Primers (CSV)", class = "btn-sm"), downloadButton(ns("ar_dlq"), "Quality (CSV)", class = "btn-sm")))
  })
  output$ar_tbl <- DT::renderDT({ t <- ar_tab(); if (is.null(t)) return(NULL); DT::datatable(t, rownames = FALSE, selection = "none", options = list(dom = "t", pageLength = 10, scrollX = TRUE)) })
  .sn_summary <- function(tm, spread, dany, dend, extra = "") {
    ta <- floor((min(tm) - 3) * 2) / 2
    HTML(sprintf('<table class="sn-tab"><tr><td>Tm of the primers</td><td>%s C (spread %.1f C) %s</td></tr><tr><td>Annealing temperature (Ta)</td><td><b>%.1f C</b> (lowest Tm - 3 C; a higher Ta keeps the allele specificity)</td></tr><tr><td>Dimers</td><td>%s</td></tr>%s</table>',
                 paste(sprintf("%.1f", tm), collapse = " / "), spread, .sn_flag(spread <= 3, "OK", "large: change the Tm settings or take another design"), ta,
                 .sn_flag(dany >= -7 && dend >= -5, sprintf("none worrying (worst %.1f / %.1f kcal/mol)", dany, dend), sprintf("check: worst %.1f kcal/mol, 3' end %.1f", dany, dend)), extra))
  }
  output$ar_sum <- renderUI({
    z <- ar_cur(); if (is.null(z)) return(NULL); d <- z$d; t <- ar_tab()
    if (z$mode == "tetra") {
      ex <- sprintf('<tr><td>Bands</td><td>control %d bp (outer pair); allele %s %d bp (FI + OR); allele %s %d bp (OF + RI)</td></tr><tr><td>Size gaps</td><td>%d / %d / %d bp</td></tr>',
                    d$sizeC, d$aF, d$sizeA, d$aR, d$sizeB, abs(d$sizeA - d$sizeB), abs(d$sizeC - d$sizeA), abs(d$sizeC - d$sizeB))
    } else {
      ex <- sprintf('<tr><td>Product</td><td>%d bp in two tubes: tube 1 = %s + common primer (allele %s), tube 2 = %s + common primer (allele %s). Add a control pair in each tube (a different locus) to show that the DNA amplified.</td></tr>',
                    d$size, "wild-type primer", z$cx$wt, "mutant primer", z$cx$mut)
    }
    tagList(.sn_summary(t$Tm, d$tm_spread, d$dimer_any, d$dimer_end, ex),
            div(class = "sn-note", "The extra mismatch (when used) is a starting point: test it with known genotypes (wild type, heterozygote, mutant) and a no-template control. Tm and dimers are internal estimates."))
  })
  output$ar_map <- renderUI({
    z <- ar_cur(); if (is.null(z)) return(NULL); d <- z$d; cx <- z$cx; t <- ar_tab()
    items <- lapply(seq_len(nrow(t)), function(i) list(name = sprintf("%s  %s", t$Name[i], t$Role[i]), start = t$Start[i], end = t$End[i], strand = t$Strand[i], col = c("#2c7be5", "#e5622c", "#7a8794", "#7a8794")[i]))
    if (z$mode == "tetra") {
      prods <- list(list(label = sprintf("control %d bp", d$sizeC), from = d$OF$start, to = d$OR$end, col = "#9aa5b1"),
                    list(label = sprintf("allele %s %d bp", d$aF, d$sizeA), from = d$FI$start, to = d$OR$end, col = "#2c7be5"),
                    list(label = sprintf("allele %s %d bp", d$aR, d$sizeB), from = d$OF$start, to = d$RI$end, col = "#e5622c"))
      items <- items[c(3, 1, 2, 4)]; items[[2]]$col <- "#2c7be5"; items[[3]]$col <- "#e5622c"; items[[1]]$col <- "#7a8794"; items[[4]]$col <- "#7a8794"
    } else {
      prods <- list(list(label = sprintf("%d bp (allele-specific primer + common)", d$size), from = min(d$W$start, d$C$start), to = max(d$W$end, d$C$end), col = "#2c7be5"))
      items[[1]]$col <- "#2c7be5"; items[[2]]$col <- "#e5622c"; items[[3]]$col <- "#7a8794"
    }
    .sn_map_svg(cx$pos, items, prods, cx$wt, cx$mut)
  })
  output$ar_gel <- renderUI({
    z <- ar_cur(); if (is.null(z)) return(NULL); d <- z$d; cx <- z$cx
    if (z$mode == "tetra") {
      lanes <- snp_arms_lanes(d, cx)
    } else {
      b <- function(s) data.frame(size = as.numeric(s), share = rep(1, length(s)))
      lanes <- list(list(title = paste0(cx$wt, cx$wt), sub = paste0("tube ", cx$wt), bands = b(d$size)), list(title = paste0(cx$wt, cx$wt), sub = paste0("tube ", cx$mut), bands = b(numeric())),
                    list(title = paste0(cx$wt, cx$mut), sub = paste0("tube ", cx$wt), bands = b(d$size)), list(title = paste0(cx$wt, cx$mut), sub = paste0("tube ", cx$mut), bands = b(d$size)),
                    list(title = paste0(cx$mut, cx$mut), sub = paste0("tube ", cx$wt), bands = b(numeric())), list(title = paste0(cx$mut, cx$mut), sub = paste0("tube ", cx$mut), bands = b(d$size)))
    }
    allsz <- sort(unique(unlist(lapply(lanes, function(l) l$bands$size))))
    if (!length(allsz)) return(NULL)
    tagList(h6("Expected bands on the gel"), div(class = "dc-geno", div(class = "dc-one", .dc_gel_svg(lanes, allsz, "sna", axis = TRUE, labels = FALSE, lane_w = 84, fn = "arms_gel"), .dc_save_btns("sna"))))
  })
  observeEvent(input$ar_send, { t <- ar_tab(); if (is.null(t)) return(); add_primers(paste0(t$Name, "\t", t$Seq)); notify("Primers added to the Quality list.", "message", 5) })
  ar_q <- reactive({ t <- ar_tab(); if (is.null(t)) NULL else .sn_quality(t$Name, t$Seq, prm()) })
  output$ar_q <- DT::renderDT({ q <- ar_q(); if (is.null(q)) return(NULL); DT::datatable(q, rownames = FALSE, selection = "none", options = list(dom = "t", pageLength = 10, scrollX = TRUE)) })
  output$ar_dlq <- downloadHandler(filename = function() "arms_primer_quality.csv", content = function(file) { q <- ar_q(); utils::write.csv(if (is.null(q)) data.frame() else q, file, row.names = FALSE) })
  output$ar_dl <- downloadHandler(filename = function() "arms_primers.csv", content = function(file) { t <- ar_tab(); utils::write.csv(if (is.null(t)) data.frame() else t, file, row.names = FALSE) })

  # ======================================================================================================== KASP
  kp <- reactiveVal(NULL)
  observeEvent(input$kp_run, {
    kp(NULL)
    r <- tryCatch({
      cx <- get_cx("kp")
      tails <- c(FAM = .pr_clean(input$kp_fam), HEX = .pr_clean(input$kp_hex))
      sp <- snp_params(amp_min = input$kp_amp_min, amp_max = input$kp_amp_max, asp_opt = input$kp_tm, asp_tm = c(input$kp_tm - 3, input$kp_tm + 3),
                       out_opt = input$kp_tm, out_tm = c(input$kp_tm - 3, input$kp_tm + 3), tm_diff = input$kp_tmd, prm = prm())
      withProgress(message = "Designing KASP primers ...", value = 0.3, des <- snp_kasp(cx, sp, tails, strand = input$kp_strand, mm = input$kp_mm))
      if (is.null(des)) list(error = "No KASP primer set found. Widen the product size or the Tm range, or give more sequence on the side of the common primer.")
      else list(cx = cx, des = des)
    }, error = function(e) list(error = conditionMessage(e)))
    kp(r)
  })
  output$kp_msg <- renderUI({ r <- kp(); if (is.null(r)) div(class = "text-muted", "Mark the SNP and press Design.") else if (!is.null(r$error)) div(class = "alert alert-warning", r$error) })
  kp_cur <- reactive({
    r <- kp(); if (is.null(r) || !is.null(r$error)) return(NULL)
    i <- suppressWarnings(as.integer(input$kp_which)); if (length(i) != 1L || is.na(i) || i < 1L || i > length(r$des)) i <- 1L
    list(cx = r$cx, d = r$des[[i]], i = i)
  })
  kp_tab <- reactive({ z <- kp_cur(); if (is.null(z)) NULL else snp_kasp_table(z$d, "KASP1", z$cx) })
  output$kp_body <- renderUI({
    r <- kp(); z <- kp_cur(); if (is.null(z)) return(NULL)
    tagList(uiOutput(ns("kp_pick_ui")), uiOutput(ns("kp_sum")), DT::DTOutput(ns("kp_tbl")), br(), uiOutput(ns("kp_map")), br(), uiOutput(ns("kp_proto")),
            h6("Quality of the primers (without the tails)"), DT::DTOutput(ns("kp_q")),
            div(class = "d-flex gap-2 mt-2", actionButton(ns("kp_send"), "Send the primers to the Quality list", class = "btn-sm"), downloadButton(ns("kp_dl"), "Primers (CSV)", class = "btn-sm"),
                downloadButton(ns("kp_dlq"), "Quality (CSV)", class = "btn-sm")))
  })
  output$kp_pick_ui <- renderUI({
    r <- kp(); if (is.null(r) || !is.null(r$error)) return(NULL)
    selectInput(ns("kp_which"), "Design", setNames(seq_along(r$des), sprintf("#%d  product %d bp  score %.1f  (%s strand)", seq_along(r$des), vapply(r$des, function(d) d$size, 0L), vapply(r$des, function(d) d$score, 0),
                                                                           ifelse(vapply(r$des, function(d) d$strand, "") == "F", "forward", "reverse"))), width = "480px")
  })
  output$kp_tbl <- DT::renderDT({ t <- kp_tab(); if (is.null(t)) return(NULL); DT::datatable(t, rownames = FALSE, selection = "none", options = list(dom = "t", scrollX = TRUE)) })
  output$kp_sum <- renderUI({
    z <- kp_cur(); if (is.null(z)) return(NULL); d <- z$d; t <- kp_tab()
    ex <- sprintf('<tr><td>Product</td><td>%d bp %s</td></tr><tr><td>3\' end occurs elsewhere</td><td>%s</td></tr>', d$size, .sn_flag(d$size >= 50 && d$size <= 120, "(in the usual range)", "(outside the usual 50-120 bp)"),
                  .sn_flag(d$hits <= 1L, "no (the last 10 bases bind only at their own site in this sequence)", sprintf("yes (%d sites in this sequence): check with BLAST", d$hits)))
    tagList(.sn_summary(t$Tm, d$tm_spread, d$dimer_any, d$dimer_end, ex), div(class = "sn-note", "Tm is calculated without the tail. Check the genome (BLAST) for other sites of the common primer and of the 3' end of the allele-specific primers."))
  })
  output$kp_map <- renderUI({
    z <- kp_cur(); if (is.null(z)) return(NULL); d <- z$d; cx <- z$cx; t <- kp_tab()
    items <- lapply(seq_len(nrow(t)), function(i) list(name = sprintf("%s  %s", t$Name[i], t$Role[i]), start = t$Start[i], end = t$End[i], strand = t$Strand[i], col = c("#2c7be5", "#e5622c", "#7a8794")[i]))
    .sn_map_svg(cx$pos, items, list(list(label = sprintf("product %d bp", d$size), from = min(t$Start), to = max(t$End), col = "#9aa5b1")), cx$wt, cx$mut)
  })
  output$kp_proto <- renderUI({
    z <- kp_cur(); if (is.null(z)) return(NULL)
    HTML('<div class="sn-note"><b>Primer mix (usual protocol)</b>: allele-specific primers 12 &micro;M each and common primer 30 &micro;M (ratio 12 : 12 : 30) (volumes: follow the KASP master-mix supplier). <b>Cycling</b>: 94 C 15 min; 10 cycles of 94 C 20 s, 61 C &rarr; 55 C (0.6 C less per cycle) 60 s; then 26 cycles of 94 C 20 s, 55 C 60 s; read the plate; add 3 cycles if the clusters are not separated. Include NTC and known genotypes on every plate.</div>')
  })
  observeEvent(input$kp_send, { t <- kp_tab(); if (is.null(t)) return(); add_primers(paste0(t$Name, "\t", t$Seq_specific)); notify("Primers (without tails) added to the Quality list.", "message", 5) })
  kp_q <- reactive({ t <- kp_tab(); if (is.null(t)) NULL else .sn_quality(t$Name, t$Seq_specific, prm()) })
  output$kp_q <- DT::renderDT({ q <- kp_q(); if (is.null(q)) return(NULL); DT::datatable(q, rownames = FALSE, selection = "none", options = list(dom = "t", scrollX = TRUE)) })
  output$kp_dlq <- downloadHandler(filename = function() "kasp_primer_quality.csv", content = function(file) { q <- kp_q(); utils::write.csv(if (is.null(q)) data.frame() else q, file, row.names = FALSE) })
  output$kp_dl <- downloadHandler(filename = function() "kasp_primers.csv", content = function(file) { t <- kp_tab(); utils::write.csv(if (is.null(t)) data.frame() else t, file, row.names = FALSE) })

  # ======================================================================================================== sequence viewer (ARMS-PCR and KASP)
  for (x in pre) local({
    x <- x
    pre_x <- reactive({
      src <- .pr_nz(input[[paste0(x, "_src")]], "paste")
      txt <- if (src == "pool") { p <- rv$pool; i <- suppressWarnings(as.integer(input[[paste0(x, "_pick")]])); if (is.null(p) || length(i) != 1L || is.na(i) || i > nrow(p)) NULL else p$Sequence[i] }
             else .pr_nz(input[[paste0(x, "_txt")]], "")
      if (is.null(txt) || !nzchar(trimws(txt))) return(NULL)
      txt <- .sn_seq_text(txt)
      sn <- tryCatch(dc_parse_snp(txt, input[[paste0(x, "_pos")]], .pr_nz(input[[paste0(x, "_wt")]], ""), .pr_nz(input[[paste0(x, "_mut")]], "")), error = function(e) NULL)
      if (!is.null(sn)) return(list(seq = sn$seq, pos = sn$pos, wt = sn$wt, mut = sn$mut))
      sq <- .pr_clean(gsub("[^A-Z]", "", dc_clean_input(txt))); if (!nzchar(sq)) return(NULL)
      pos <- suppressWarnings(as.integer(input[[paste0(x, "_pos")]])[1]); if (is.na(pos) || pos < 1L || pos > nchar(sq)) pos <- NA_integer_
      wt <- toupper(trimws(.pr_nz(input[[paste0(x, "_wt")]], ""))); mut <- toupper(trimws(.pr_nz(input[[paste0(x, "_mut")]], "")))
      if (!is.na(pos) && !nzchar(wt) && substr(sq, pos, pos) %in% c("A", "C", "G", "T")) wt <- substr(sq, pos, pos)
      list(seq = sq, pos = pos, wt = wt, mut = mut)
    })
    tab_x <- reactive(if (x == "ar") ar_tab() else kp_tab())
    active <- reactive(identical(input$snp_t, if (x == "ar") "arms" else "kasp"))
    nkey <- 0L
    observe({
      input$snp_t; pr <- pre_x(); if (is.null(pr)) return(); if (!active()) return()
      t <- tab_x(); gb <- .sn_gb(pr$seq, pr$pos, pr$wt, pr$mut, t)
      nkey <<- nkey + 1L
      session$sendCustomMessage("dc_sv_load", list(id = ns(paste0(x, "_sv")), mark = ns(paste0(x, "_mark")), key = paste0(x, nkey), name = "snp_seq.gb",
        b64 = jsonlite::base64_enc(charToRaw(gb)), a = if (is.na(pr$pos)) 0L else pr$pos, b = if (is.na(pr$pos)) 0L else pr$pos))
    })
    output[[paste0(x, "_hint")]] <- renderUI({
      pr <- pre_x()
      if (is.null(pr)) return(helpText("Paste or load a sequence (FASTA, GenBank, SnapGene): it is drawn here at once. Right-click the SNP base and choose Mark as SNP position."))
      snp <- if (is.na(pr$pos)) tags$span(class = "text-warning", "No SNP marked yet: right-click the SNP base and choose Mark as SNP position.")
             else tags$span(class = "text-success", sprintf("SNP at position %d%s.", pr$pos, if (nzchar(pr$wt) && nzchar(pr$mut)) sprintf(" (%s > %s)", pr$wt, pr$mut) else ": type the other base as Mutant"))
      tags$p(class = "pr-small", sprintf("%s bases. ", format(nchar(pr$seq), big.mark = ",")), snp)
    })
    observeEvent(input[[paste0(x, "_go")]], { pr <- pre_x(); if (is.null(pr) || is.na(pr$pos)) notify("No SNP marked yet: right-click a base and choose Mark as SNP position.", "warning")
      else session$sendCustomMessage("dc_sv_sel", list(id = ns(paste0(x, "_sv")), a = pr$pos, b = pr$pos)) })
    observeEvent(input[[paste0(x, "_mark")]], {
      m <- input[[paste0(x, "_mark")]]; p <- suppressWarnings(as.integer(m$pos)); b <- toupper(.pr_nz(m$base, ""))
      if (is.na(p) || p < 1L) { for (k in c("pos")) updateNumericInput(session, paste0(x, "_", k), value = NA); updateTextInput(session, paste0(x, "_wt"), value = ""); updateTextInput(session, paste0(x, "_mut"), value = ""); return() }
      pr <- pre_x(); if (!is.null(pr) && .pr_nz(input[[paste0(x, "_src")]], "paste") == "paste") updateTextAreaInput(session, paste0(x, "_txt"), value = pr$seq)   # a [C/T] written in the text must not override the mark
      updateNumericInput(session, paste0(x, "_pos"), value = p)
      if (b %in% c("A", "C", "G", "T")) updateTextInput(session, paste0(x, "_wt"), value = b)
      if (toupper(trimws(.pr_nz(input[[paste0(x, "_mut")]], ""))) == b) updateTextInput(session, paste0(x, "_mut"), value = "")
      notify(sprintf("SNP position set to %d (base %s). Type the other base as Mutant, then press Design.", p, b), "message", 8)
    })
  })
  invisible(list(arms = ar, kasp = kp))
}
