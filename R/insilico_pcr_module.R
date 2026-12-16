# In silico PCR (menu More): conventional PCR -> agarose gel; RT-qPCR (SYBR) and TaqMan -> amplification curve;
# multiplex qPCR -> one amplification panel per detection channel, coloured by the fluorophore of each probe.
# Primers / probes may contain IUPAC codes. Curves are a model (Ct from copies and efficiency, +1.5 cycles per
# primer mismatch, lower plateau per probe mismatch), not a thermodynamic simulation.

.ipcr_iupac <- list(A = "A", C = "C", G = "G", T = "T", U = "T", R = c("A","G"), Y = c("C","T"), S = c("C","G"),
  W = c("A","T"), K = c("G","T"), M = c("A","C"), B = c("C","G","T"), D = c("A","G","T"), H = c("A","C","T"),
  V = c("A","C","G"), N = c("A","C","G","T"))
# reporter dyes: excitation / emission max (nm), colour of the emission, detection channel of a typical qPCR cycler
.ipcr_dye_tab <- data.frame(
  dye = c("FAM", "SYBR Green", "TET", "JOE", "VIC", "HEX", "Cy3", "TAMRA", "ROX", "Texas Red", "LC Red640", "Cy5", "Cy5.5"),
  ex  = c(495, 497, 521, 522, 538, 535, 546, 564, 576, 586, 625, 646, 683),
  em  = c(520, 520, 536, 548, 554, 556, 563, 579, 601, 610, 640, 662, 705),
  ch  = c("Green", "Green", "Yellow", "Yellow", "Yellow", "Yellow", "Orange", "Orange", "Red", "Red", "Crimson", "Crimson", "Far red"),
  col = c("#1FA83A", "#1FA83A", "#8DBA1E", "#C9B800", "#D4B000", "#D4A800", "#F08A00", "#F07000", "#E8441E", "#D9302B", "#C41E3A", "#B0103A", "#7A2AA8"),
  stringsAsFactors = FALSE)
.ipcr_dyes <- stats::setNames(.ipcr_dye_tab$col, .ipcr_dye_tab$dye)
# 3' quenchers and their quenching range (nm); a probe works when the reporter's emission max falls inside the range
.ipcr_quench <- list("BHQ-1" = c(480, 580), "BHQ-2" = c(550, 650), "BHQ-3" = c(620, 730), "BBQ-650" = c(550, 750),
  "MGB-NFQ" = c(500, 600), "ECLIPSE" = c(390, 625), "DABCYL" = c(380, 550), "TAMRA" = c(470, 560))
.ipcr_qok <- function(dye, q) { em <- .ipcr_dye_tab$em[match(dye, .ipcr_dye_tab$dye)]; r <- .ipcr_quench[[q]]
  if (is.null(r) || is.na(em)) NA else em >= r[1] && em <= r[2] }
.ipcr_ch <- function(dye) .ipcr_dye_tab$ch[match(dye, .ipcr_dye_tab$dye)]
# example: five published TaqMan assays; templates are synthetic amplicons built from each primer / probe set
.ipcr_example <- list(
  list(nm = "E. coli uidA", f = "TGGTAATTACCGACGAAAACGGC", r = "ACGCGTGGTTACAGTCTTGCG", p = "ACACCACGCCGAACACCTGG", d = "FAM", q = "BHQ-1", len = 140),
  list(nm = "P. aeruginosa gyrB", f = "GGCGTGGGTGTGGAAGTC", r = "TGGTGGCGATCTTGAACTTCTT", p = "TGCAGTGGAACGACA", d = "VIC", q = "MGB-NFQ", len = 190),
  list(nm = "L. monocytogenes hly", f = "CATGGCACCACCAGCATCT", r = "ATCCGCGTGTTTCTTTTCGA", p = "CGCCTGCAAGTCCTAAGACGCCA", d = "ROX", q = "BHQ-2", len = 120),
  list(nm = "Salmonella invA", f = "GCGTTCTGAACCTTTGGTAATAA", r = "CGTTCGGGCAATTCGTTA", p = "TGGCGGTGGGTTTTGTTGTCTTCT", d = "Cy5", q = "BHQ-3", len = 102),
  list(nm = "S. epidermidis Sep", f = "GGCAAATTTGTGGGTCAAGA", r = "TGGCTAATGGTTTGTCACCA", p = "CCGTATCCTGGTAATAGTGATTTAGCA", d = "Cy5.5", q = "BHQ-3", len = 150))
# example: conventional multiplex PCR for enteric bacteria with an internal control (product sizes as published)
.ipcr_example_conv <- list(
  list(nm = "Internal control hemA", f = "GAGCAGCGTCCATTGTGAGATC", r = "ATTCTCAGATATGTGTGGTGGACTA", len = 759),
  list(nm = "Shigella virA", f = "AAGTACATACTATTACAGCTCCGG", r = "GCAGTGTCGTTTTTAGGGACAACT", len = 600),
  list(nm = "Campylobacter 16S rRNA", f = "AGTTGGAAACGACTGCTAATACTC", r = "TTAATGGTTAAGCCATTAGATTTCAC", len = 450),
  list(nm = "Salmonella ompC", f = "CGTATCGGCTTCAAAGGCGAAAC", r = "GAAGTCGGTGTTACGGTAGGTAG", len = 299),
  list(nm = "EHEC eaeA", f = "CGGCTGGCATGAGTCATACAATAA", r = "AAACAAAGCAACATTATCACCATAATA", len = 150))
.ipcr_rand <- function(n) paste(sample(c("A","C","G","T"), n, TRUE), collapse = "")
.ipcr_amplicon <- function(e) { p <- if (is.null(e$p)) "" else e$p; gap <- e$len - nchar(e$f) - nchar(p) - nchar(e$r); g1 <- gap %/% 2
  paste0(e$f, .ipcr_rand(g1), p, .ipcr_rand(gap - g1), .ipcr_rc(e$r)) }
.ipcr_fa <- function(x) paste0(">", names(x), "\n", x, collapse = "\n")
# TaqMan example: one synthetic template per species
.ipcr_tpl_taq <- function() { set.seed(7)
  x <- vapply(.ipcr_example, function(e) paste0(.ipcr_rand(150), .ipcr_amplicon(e), .ipcr_rand(150)), "")
  names(x) <- gsub("[ .]+", "_", vapply(.ipcr_example, `[[`, "", "nm")); .ipcr_fa(x) }
# conventional multiplex example (for the gel): one species = one band, "Mixed" = the four bands, "Negative" = no pathogen (only the
# internal control, hemA, shows that the PCR worked). With ic_all = TRUE every sample also carries the internal control (the published
# design: every lane has the hemA band).
.ipcr_tpl_conv <- function(ic_all = FALSE) { set.seed(11); a <- lapply(.ipcr_example_conv, .ipcr_amplicon)
  mk <- function(k) paste0(.ipcr_rand(120), paste(vapply(k, function(i) paste0(a[[i]], .ipcr_rand(120)), ""), collapse = ""))
  ic <- if (isTRUE(ic_all)) 1 else NULL
  x <- c(Shigella_sample = mk(c(ic, 2)), Campylobacter_sample = mk(c(ic, 3)), Salmonella_sample = mk(c(ic, 4)),
         EHEC_sample = mk(c(ic, 5)), Mixed_sample = mk(c(ic, 2:5)), Negative_sample = mk(1)); .ipcr_fa(x) }

.ipcr_clean <- function(x) gsub("U", "T", toupper(gsub("[^A-Za-z]", "", x)))
.ipcr_rc <- function(x) { m <- c(A="T",C="G",G="C",T="A",R="Y",Y="R",S="S",W="W",K="M",M="K",B="V",V="B",D="H",H="D",N="N")
  paste(rev(m[strsplit(x, "")[[1]]]), collapse = "") }
.ipcr_fasta <- function(txt) {
  txt <- trimws(txt); if (!nzchar(txt)) return(character())
  if (!grepl("^>", txt)) return(c(template = .ipcr_clean(txt)))
  b <- strsplit(txt, "\n(?=>)", perl = TRUE)[[1]]
  s <- vapply(b, function(z) .ipcr_clean(paste(strsplit(z, "\n")[[1]][-1], collapse = "")), "")
  names(s) <- trimws(sub("^>", "", vapply(strsplit(b, "\n"), `[`, "", 1))); s[nzchar(s)]
}
# mismatch count of primer p at every start position of template t (both plain strings)
.ipcr_mm <- function(t, p) {
  tv <- strsplit(t, "")[[1]]; pv <- strsplit(p, "")[[1]]; L <- length(pv); N <- length(tv) - L + 1
  if (N < 1) return(list(mm = integer(), end3 = integer()))
  mm <- integer(N); e3 <- integer(N)
  for (j in seq_len(L)) { bad <- !(tv[j:(j + N - 1)] %in% .ipcr_iupac[[pv[j]]]); mm <- mm + bad }
  list(mm = mm, bad = function(j) !(tv[j:(j + N - 1)] %in% .ipcr_iupac[[pv[j]]]))
}
.ipcr_sites <- function(t, p, maxmm, end3, strand3 = "right") {
  r <- .ipcr_mm(t, p); if (!length(r$mm)) return(data.frame(pos = integer(), mm = integer()))
  ok <- r$mm <= maxmm; L <- nchar(p)
  if (end3) { js <- if (strand3 == "right") (L - 2):L else 1:3; for (j in js) ok <- ok & !r$bad(j) }
  w <- which(ok); data.frame(pos = w, mm = r$mm[w])
}
.ipcr_run <- function(seqs, assays, maxmm, end3, maxlen) {
  out <- list()
  for (a in assays) for (nm in names(seqs)) {
    t <- seqs[[nm]]; f <- .ipcr_sites(t, a$f, maxmm, end3, "right")
    rr <- .ipcr_rc(a$r); r <- .ipcr_sites(t, rr, maxmm, end3, "left")
    hit <- FALSE
    for (i in seq_len(nrow(f))) for (k in seq_len(nrow(r))) {
      len <- r$pos[k] + nchar(rr) - f$pos[i]
      if (r$pos[k] < f$pos[i] + 1 || len > maxlen) next
      amp <- substr(t, f$pos[i], f$pos[i] + len - 1); pmm <- NA_integer_
      if (nzchar(a$p)) { s1 <- .ipcr_sites(amp, a$p, maxmm, FALSE); s2 <- .ipcr_sites(amp, .ipcr_rc(a$p), maxmm, FALSE)
        pmm <- suppressWarnings(min(c(s1$mm, s2$mm))); if (!is.finite(pmm)) pmm <- NA_integer_ }
      gc <- 100 * nchar(gsub("[^GC]", "", amp)) / len
      out[[length(out) + 1]] <- data.frame(template = nm, assay = a$name, dye = a$dye, start = f$pos[i], end = f$pos[i] + len - 1,
        size_bp = len, mm_primers = f$mm[i] + r$mm[k], mm_probe = pmm, GC = round(gc, 1),
        Tm = round(81.5 + 16.6 * log10(0.05) + 0.41 * gc - 675 / len, 1), stringsAsFactors = FALSE); hit <- TRUE
    }
    if (!hit) out[[length(out) + 1]] <- data.frame(template = nm, assay = a$name, dye = a$dye, start = NA, end = NA, size_bp = NA,
      mm_primers = NA, mm_probe = NA, GC = NA, Tm = NA, stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}
# amplification model: returns fluorescence over cycles and the Ct at the threshold
.ipcr_curve <- function(row, cycles, logN0, eff, probe, shift = 0) {
  x <- 0:cycles; base <- 0.02 + 0.002 * sin(x * 1.7 + nchar(row$template))
  if (is.na(row$size_bp) || (probe && is.na(row$mm_probe))) return(list(y = base, ct = NA))
  e <- eff * max(0.6, 1 - max(0, row$size_bp - 200) / 2000)
  ct0 <- log(1e10 / 10^logN0) / log(1 + e) + 1.5 * row$mm_primers + shift
  fmax <- if (probe) 0.45^row$mm_probe else 1; thr <- 0.1; k <- 1.6
  mid <- ct0 + k * log(1 / thr - 1); y <- base + fmax / (1 + exp(-(x - mid) / k))
  ct <- if (fmax > thr) mid - k * log(fmax / thr - 1) else NA
  list(y = y, ct = if (!is.na(ct) && ct <= cycles) round(ct, 2) else NA)
}
.ipcr_ladders <- list("100 bp" = c(100, 200, 300, 400, 500, 600, 700, 800, 900, 1000, 1200, 1500),
                      "1 kb" = c(250, 500, 750, 1000, 1500, 2000, 2500, 3000, 4000, 5000, 6000, 8000, 10000))
# agarose gel: wells at the top, large fragments stay near the wells, small fragments run to the bottom
.ipcr_gel <- function(res, ladder, seqs) {
  lad <- .ipcr_ladders[[ladder]]; lanes <- c("M", names(seqs), "NTC"); n <- length(lanes)
  hi <- log10(max(lad) * 1.12); lo <- log10(min(lad) * 0.8)
  ymig <- function(bp) 0.90 - (hi - log10(bp)) / (hi - lo) * 0.82
  band <- function(x, y, a, w = 0.30) { for (g in c(3, 2, 1)) rect(x - w, y - 0.004 * g, x + w, y + 0.004 * g, col = adjustcolor("#d9ffe0", a / (g * 1.6)), border = NA) }
  op <- par(bg = "white", mar = c(7.5, 4.5, 2.5, 11)); on.exit(par(op))
  plot(NA, xlim = c(0.4, n + 0.6), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", main = sprintf("Agarose gel (%s ladder)", ladder))
  rect(0.45, 0.02, n + 0.55, 0.97, col = "#14181d", border = "#2b313a", lwd = 2)
  for (i in seq_len(n)) rect(i - 0.31, 0.915, i + 0.31, 0.945, col = "#000000", border = "#3a414b")
  text(seq_len(n), 0.985, seq_len(n), cex = 0.75, col = "#475569", xpd = TRUE)
  bright <- if (ladder == "100 bp") c(500, 1000) else c(1000, 3000)
  for (b in lad) { y <- ymig(b); band(1, y, if (b %in% bright) 1 else 0.6, 0.28)
    text(0.43, y, b, cex = 0.7, adj = 1, col = "#334155", xpd = TRUE) }
  mtext("bp", side = 2, line = 2.6, at = 0.9, las = 1, cex = 0.8, col = "#334155")
  for (i in seq_along(seqs)) { r <- res[res$template == names(seqs)[i] & !is.na(res$size_bp), ]
    for (j in seq_len(nrow(r))) band(i + 1, ymig(r$size_bp[j]), max(0.4, 1 - 0.2 * r$mm_primers[j])) }
  text(seq_len(n), -0.02, lanes, srt = 35, adj = c(1, 1), xpd = TRUE, cex = 0.8, col = "#1e293b")
  # name every product at the right of the gel (assay and size), so a band can be read without the table
  pr <- res[!is.na(res$size_bp), c("assay", "size_bp")]
  if (nrow(pr)) {
    sz <- tapply(pr$size_bp, pr$assay, stats::median); y <- ymig(as.numeric(sz)); o <- order(y, decreasing = TRUE)
    nm <- names(sz)[o]; y <- y[o]; sz <- as.numeric(sz)[o]
    for (k in seq_along(y)[-1]) y[k] <- min(y[k], y[k - 1] - 0.032)                   # keep the labels apart
    text(n + 0.66, y, sprintf("%s (%d bp)", nm, round(sz)), adj = 0, cex = 0.72, xpd = TRUE, col = "#1e293b")
  }
}
# qPCR. taq / multi: one panel per channel (only samples with a product, labelled by probe) + one panel with every channel;
# rt (SYBR, one target per tube): one panel per target + one melt-curve panel
.ipcr_qpcr <- function(res, seqs, assays, cycles, logN0, eff, mode, spacing = 2) {
  probe <- mode != "rt"; sidx <- stats::setNames(seq_along(seqs) - 1, names(seqs))
  an <- vapply(assays, `[[`, "", "name"); keys <- if (mode == "rt") an else unique(vapply(assays, `[[`, "", "dye"))
  np <- length(keys) + (mode == "multi" || mode == "rt"); nc <- min(np, if (np > 4) 3 else 2)
  op <- par(mfrow = c(ceiling(np / nc), nc), mar = c(4, 4, 2.5, 1)); on.exit(par(op))
  cts <- list(); all <- list()
  frame <- function(title, col) { plot(NA, xlim = c(0, cycles), ylim = c(0, 1.15), xlab = "Cycle", ylab = "Fluorescence (dRn)",
    main = title, col.main = col, cex.main = 0.95); abline(h = 0.1, lty = 2, col = "grey55")
    lines(0:cycles, rep(0.02, cycles + 1), col = "grey70", lty = 3) }
  for (key in keys) {
    rows <- res[(if (mode == "rt") res$assay else res$dye) == key, ]; d <- rows$dye[1]; col <- .ipcr_dyes[[d]]
    ttl <- if (mode == "rt") paste0(key, " (SYBR Green)") else sprintf("%s channel: %s (Ex %d / Em %d nm)", .ipcr_ch(d), d,
      .ipcr_dye_tab$ex[match(d, .ipcr_dye_tab$dye)], .ipcr_dye_tab$em[match(d, .ipcr_dye_tab$dye)])
    frame(ttl, col); lab <- character(); lt <- integer()
    for (rw in split(rows, seq_len(nrow(rows)))) {
      sh <- spacing * sidx[[rw$template]] + 0.6 * (match(rw$assay, an) - 1)
      cv <- .ipcr_curve(rw, cycles, logN0, eff, probe, sh)
      cts[[length(cts) + 1]] <- data.frame(template = rw$template, assay = rw$assay, channel = .ipcr_ch(d), Ct = cv$ct)
      if (is.na(cv$ct)) next
      k <- length(lab) + 1; lines(0:cycles, cv$y, col = col, lwd = 2, lty = k)
      text(cv$ct, 0.13, sprintf("%.1f", cv$ct), col = col, cex = 0.7, adj = c(1.1, 0))
      lab <- c(lab, sprintf("%s: %s, Ct %.1f", if (mode == "rt") rw$template else rw$assay, rw$template, cv$ct)); lt <- c(lt, k)
      all[[length(all) + 1]] <- list(y = cv$y, col = col, lab = sprintf("%s (%s), Ct %.1f", rw$assay, d, cv$ct), tp = rw$template)
    }
    if (length(lab)) legend("topleft", c(lab, "NTC"), col = c(rep(col, length(lab)), "grey70"), lty = c(lt, 3), lwd = 2, bty = "n", cex = 0.72)
    else text(cycles / 2, 0.5, "No amplification", col = "grey45")
  }
  if (mode == "multi") { frame("All channels (overlay)", "#1e293b")
    for (k in seq_along(all)) lines(0:cycles, all[[k]]$y, col = all[[k]]$col, lwd = 2)
    if (length(all)) { u <- !duplicated(vapply(all, `[[`, "", "lab"))
      legend("topleft", vapply(all[u], function(z) paste0(z$tp, " - ", z$lab), ""), col = vapply(all[u], `[[`, "", "col"), lwd = 2, bty = "n", cex = 0.68) } }
  if (mode == "rt") .ipcr_melt(res)
  do.call(rbind, cts)
}
.ipcr_melt <- function(res) {
  r <- res[!is.na(res$Tm), ]; x <- seq(65, 95, 0.2); col <- .ipcr_dyes[["SYBR Green"]]
  plot(NA, xlim = range(x), ylim = c(0, 1.2), xlab = "Temperature (degC)", ylab = "-dF/dT", main = "Melt curve (SYBR)", col.main = col)
  if (!nrow(r)) return(invisible(text(80, 0.5, "No product", col = "grey45")))
  as <- unique(r$assay)
  for (j in seq_along(as)) { rr <- r[r$assay == as[j], ]; tm <- unique(rr$Tm)
    y <- Reduce(`+`, lapply(tm, function(m) exp(-(x - m)^2 / 0.8))); lines(x, y / max(1, max(y)), col = col, lwd = 2, lty = j)
    text(tm, 1.04, sprintf("%.1f", tm), cex = 0.7, col = col) }
  legend("topleft", paste0(as, " (Tm ", vapply(as, function(a) paste(unique(r$Tm[r$assay == a]), collapse = "/"), ""), ")"),
         col = col, lty = seq_along(as), lwd = 2, bty = "n", cex = 0.72)
}

insilicoPcrUI <- function(id) {
  ns <- shiny::NS(id)
  shiny::div(class = "container-fluid",
    shiny::tags$style(shiny::HTML(paste0(
      ".sg-stick{position:sticky;top:6px;align-self:flex-start;max-height:calc(100vh - 12px);overflow-y:auto;padding-right:4px}",
      "@media (max-width:991px){.sg-stick{position:static;max-height:none}}"))),
    shiny::fluidRow(
    # left: the settings, each part folds; it stays in view while the results are long, so there is no empty column beside them
    shiny::div(class = "col-lg-4 col-xl-3 sg-stick",
      shiny::div(class = "d-grid mb-2", shiny::actionButton(ns("run"), "Run PCR", icon = shiny::icon("play"), class = "btn-primary")),
      sg_fold("Template", open = TRUE,
        shiny::textAreaInput(ns("tpl"), NULL, rows = 6, placeholder = ">sample1\nACGT... (FASTA, DNA or RNA)"),
        shiny::div(class = "d-flex flex-wrap gap-1",
          shiny::actionButton(ns("from_msa"), "Use MSA sequences", icon = shiny::icon("arrows-rotate"), class = "btn-sm"),
          shiny::actionButton(ns("demo"), "Example: TaqMan multiplex", class = "btn-sm"),
          shiny::actionButton(ns("demo_conv"), "Example: conventional multiplex", class = "btn-sm")),
        shiny::checkboxInput(ns("ic_all"), "Conventional example: internal control (hemA) in every sample", FALSE),
        shiny::helpText("Conventional example = for the gel (one band per species, several bands for the mix). For SYBR, TaqMan or multiplex qPCR use the TaqMan example: it has the probes.")),
      sg_fold("PCR type and targets", open = TRUE,
        shiny::radioButtons(ns("type"), NULL, c("Conventional PCR (gel)" = "conv", "RT-qPCR, SYBR Green (curve)" = "rt",
                                                 "TaqMan qPCR (curve)" = "taq", "Multiplex qPCR (one curve per channel)" = "multi")),
        shiny::conditionalPanel(sprintf("input['%s'] != 'taq'", ns("type")),
          shiny::numericInput(ns("nassay"), "Number of targets (primer pairs)", 1, min = 1, max = 5),
          shiny::conditionalPanel(sprintf("input['%s'] == 'rt'", ns("type")),
            shiny::helpText("SYBR Green cannot tell targets apart in one tube, so every target is drawn as its own reaction (one plot per target)."))),
        lapply(1:5, function(i) shiny::conditionalPanel(
          if (i == 1) "true" else sprintf("input['%s'] != 'taq' && input['%s'] >= %d", ns("type"), ns("nassay"), i),
          shiny::div(style = "border-left:4px solid #cbd5e1;padding-left:8px;margin-bottom:10px",
            shiny::textInput(ns(paste0("nm", i)), "Target name", paste("Target", i)),
            shiny::textInput(ns(paste0("f", i)), "Forward primer 5'-3'", ""),
            shiny::textInput(ns(paste0("r", i)), "Reverse primer 5'-3'", ""),
            shiny::conditionalPanel(sprintf("input['%s'] == 'taq' || input['%s'] == 'multi'", ns("type"), ns("type")),
              shiny::textInput(ns(paste0("p", i)), "Probe 5'-3' (sequence only)", ""),
              shiny::fluidRow(
                shiny::column(6, shiny::selectInput(ns(paste0("d", i)), "Reporter (5')", setdiff(.ipcr_dye_tab$dye, "SYBR Green"),
                                                     c("FAM", "VIC", "ROX", "Cy5", "Cy5.5")[i])),
                shiny::column(6, shiny::selectInput(ns(paste0("q", i)), "Quencher (3')", names(.ipcr_quench),
                                                     c("BHQ-1", "MGB-NFQ", "BHQ-2", "BHQ-3", "BHQ-3")[i]))))))),
        shiny::helpText("Multiplex: give each probe a reporter in its own channel (Green, Yellow, Orange, Red, Crimson, Far red); ",
                        "the quencher must cover the reporter's emission (BHQ-1 480-580, BHQ-2 550-650, BHQ-3 620-730 nm ...).")),
      sg_fold("Conditions", open = FALSE,
        shiny::numericInput(ns("mm"), "Max. mismatches per primer / probe", 1, min = 0, max = 5),
        shiny::checkboxInput(ns("end3"), "Last 3 bases at the 3' end must match", TRUE),
        shiny::numericInput(ns("maxlen"), "Max. product size (bp)", 3000, min = 50),
        shiny::conditionalPanel(sprintf("input['%s'] == 'conv'", ns("type")), shiny::selectInput(ns("ladder"), "Ladder", names(.ipcr_ladders))),
        shiny::conditionalPanel(sprintf("input['%s'] != 'conv'", ns("type")),
          shiny::numericInput(ns("cycles"), "Cycles", 40, min = 20, max = 60),
          shiny::numericInput(ns("logN0"), "Starting copies (log10)", 4, min = 0, max = 9),
          shiny::numericInput(ns("spacing"), "Ct step between samples (cycles; 0 = same copies)", 2, min = 0, max = 10, step = 0.5),
          shiny::numericInput(ns("eff"), "Efficiency (0-1)", 0.95, min = 0.5, max = 1, step = 0.01)))),
    shiny::div(class = "col-lg-8 col-xl-9",
      sg_fold("Result", open = TRUE, shiny::plotOutput(ns("plot"), height = "auto"),
        shiny::helpText("Model only: the gel shows the products found; curves use Ct = log(1e10 / copies) / log(1 + E), +1.5 cycles per primer mismatch, lower plateau per probe mismatch. NTC = no template control.")),
      sg_fold("Products and Ct", open = TRUE, shiny::tableOutput(ns("tab"))),
      sg_fold("Annealing temperature (Ta)", open = TRUE, shiny::uiOutput(ns("ta_msg")), shiny::tableOutput(ns("ta_tab")),
        shiny::helpText("Tm: nearest neighbour (50 mM Na+, 1.5 mM Mg2+, 0.2 mM dNTP, 200 nM primer). Ta = lowest primer Tm minus 5 C (conventional) or minus 1 C (probe / SYBR qPCR: annealing and extension in one step, about 60 C). ",
                        "It is a starting value: with primers of similar Tm no gradient is needed. For several targets in one tube choose primers whose Tm values lie within 3 C (tab Multiplex panel in Primer mining and design).")))))
}

insilicoPcrServer <- function(id, pool = shiny::reactive(NULL), incoming = NULL, go = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    nA <- shiny::reactive(switch(input$type, multi = max(2, min(5, input$nassay %||% 2)), taq = 1, max(1, min(5, input$nassay %||% 1))))
    # fill the form: type, assays (list of nm, f, r, p, d, q) and the template FASTA text
    apply_set <- function(type, assays, tpl = NULL) {
      n <- min(5, length(assays))
      if (!is.null(tpl) && nzchar(tpl)) shiny::updateTextAreaInput(session, "tpl", value = tpl)
      shiny::updateRadioButtons(session, "type", selected = type); shiny::updateNumericInput(session, "nassay", value = max(if (type == "multi") 2 else 1, n))
      for (i in seq_len(n)) { e <- assays[[i]]
        shiny::updateTextInput(session, paste0("nm", i), value = e$nm %||% paste("Target", i))
        shiny::updateTextInput(session, paste0("f", i), value = e$f %||% ""); shiny::updateTextInput(session, paste0("r", i), value = e$r %||% "")
        shiny::updateTextInput(session, paste0("p", i), value = e$p %||% "")
        if (!is.null(e$d)) shiny::updateSelectInput(session, paste0("d", i), selected = e$d)
        if (!is.null(e$q)) shiny::updateSelectInput(session, paste0("q", i), selected = e$q) }
      if (length(assays) > 5) shiny::showNotification(sprintf("%d targets received; only the first 5 are used.", length(assays)), type = "warning")
    }
    shiny::observeEvent(input$demo_conv, {
      apply_set("conv", .ipcr_example_conv, .ipcr_tpl_conv(isTRUE(input$ic_all))); shiny::updateSelectInput(session, "ladder", selected = "100 bp")
      shiny::showNotification("Example: conventional multiplex for the gel (virA, 16S rRNA, ompC, eaeA; hemA = internal control) on synthetic templates: one band per species, four for the mixed sample. Press Run PCR.", type = "message", duration = 8)
    })
    if (!is.null(incoming)) shiny::observeEvent(incoming(), {
      x <- incoming(); shiny::req(length(x$assays))
      hasp <- any(vapply(x$assays, function(a) nzchar(a$p %||% ""), TRUE))
      type <- if (hasp) (if (length(x$assays) > 1) "multi" else "taq") else "conv"
      apply_set(type, x$assays, x$tpl); if (is.function(go)) go()
      shiny::showNotification(sprintf("%d target(s) received from Multiplex / Pooler. Check the template, then press Run PCR.", length(x$assays)), type = "message", duration = 8)
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$from_msa, {
      p <- pool(); if (is.null(p) || !nrow(p)) { shiny::showNotification("The MSA tab has no sequences yet.", type = "warning"); return() }
      shiny::updateTextAreaInput(session, "tpl", value = paste0(">", p$id, "\n", gsub("-", "", p$seq), collapse = "\n"))
    })
    shiny::observeEvent(input$type, {
      if (input$type %in% c("taq", "multi") && !any(nzchar(trimws(vapply(1:5, function(i) input[[paste0("p", i)]] %||% "", ""))))) shiny::showNotification(
        "TaqMan and multiplex qPCR need a probe for each target. Type the probes, or load 'Example: TaqMan multiplex'. The conventional example is for the gel.", type = "warning", duration = 9)
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$demo, {
      apply_set("multi", .ipcr_example, .ipcr_tpl_taq())
      shiny::showNotification("Example: 5 published TaqMan assays on synthetic amplicon templates (one per species). Reporters were reassigned to 5 channels.", type = "message", duration = 8)
    })
    res <- shiny::eventReactive(input$run, {
      seqs <- .ipcr_fasta(input$tpl); shiny::validate(shiny::need(length(seqs) > 0, "Paste a template (FASTA) first."))
      tp <- input$type; probe <- tp %in% c("taq", "multi")
      assays <- lapply(seq_len(nA()), function(i) list(name = input[[paste0("nm", i)]] %||% "Target",
        f = .ipcr_clean(input[[paste0("f", i)]] %||% ""), r = .ipcr_clean(input[[paste0("r", i)]] %||% ""),
        p = if (probe) .ipcr_clean(input[[paste0("p", i)]] %||% "") else "",
        dye = if (probe) input[[paste0("d", i)]] %||% "FAM" else if (tp == "rt") "SYBR Green" else "-",
        q = if (probe) input[[paste0("q", i)]] %||% "BHQ-1" else ""))
      shiny::validate(shiny::need(all(vapply(assays, function(a) nchar(a$f) >= 10 && nchar(a$r) >= 10, TRUE)), "Each primer needs at least 10 bases."),
                      shiny::need(!probe || all(vapply(assays, function(a) nchar(a$p) >= 10, TRUE)),
                      "Each probe needs at least 10 bases. The conventional example has no probes (it is for the gel): for TaqMan or multiplex qPCR load 'Example: TaqMan multiplex'."))
      if (tp == "multi") shiny::validate(shiny::need(!anyDuplicated(.ipcr_ch(vapply(assays, `[[`, "", "dye"))),
        "Two probes share one channel (e.g. HEX and VIC are both Yellow). Give each probe a reporter in its own channel."))
      if (probe) { bad <- Filter(function(a) isFALSE(.ipcr_qok(a$dye, a$q)), assays)
        if (length(bad)) shiny::showNotification(paste0("Quencher does not cover the reporter emission: ",
          paste(vapply(bad, function(a) paste0(a$name, " (", a$dye, "-", a$q, ")"), ""), collapse = ", ")), type = "warning", duration = 10) }
      list(seqs = seqs, assays = assays, tp = tp, r = .ipcr_run(seqs, assays, input$mm, isTRUE(input$end3), input$maxlen))
    })
    cts <- shiny::reactiveVal(NULL)
    output$plot <- shiny::renderPlot({
      x <- res()
      if (x$tp == "conv") { cts(NULL); .ipcr_gel(x$r, input$ladder, x$seqs) }
      else cts(.ipcr_qpcr(x$r, x$seqs, x$assays, input$cycles, input$logN0, input$eff, x$tp, input$spacing %||% 2))
    }, height = function() { x <- tryCatch(res(), error = function(e) NULL); if (is.null(x) || x$tp == "conv") return(540)
      np <- if (x$tp == "taq") 1 else length(x$assays) + 1; nc <- min(np, if (np > 4) 3 else 2); 330 * ceiling(np / nc) })
    # Ta of every target typed on the left (it follows the boxes, no need to press Run)
    ta_info <- shiny::reactive({
      tp <- input$type; probe <- tp %in% c("taq", "multi"); mode <- if (identical(tp, "conv")) "conv" else "qpcr"
      rows <- lapply(seq_len(nA()), function(i) {
        f <- .ipcr_clean(input[[paste0("f", i)]] %||% ""); r <- .ipcr_clean(input[[paste0("r", i)]] %||% ""); p <- if (probe) .ipcr_clean(input[[paste0("p", i)]] %||% "") else ""
        if (nchar(f) < 10 || nchar(r) < 10) return(NULL)
        tf <- pr_tm(f)[["mean"]]; tr <- pr_tm(r)[["mean"]]; tpb <- if (nchar(p) >= 10) pr_tm(p)[["mean"]] else NA_real_
        data.frame(Target = input[[paste0("nm", i)]] %||% paste("Target", i), `Tm forward` = round(tf, 1), `Tm reverse` = round(tr, 1), `dTm` = round(abs(tf - tr), 1),
                   `Tm probe` = round(tpb, 1), `Ta (C)` = mx_ta_suggest(c(tf, tr), mode), check.names = FALSE, stringsAsFactors = FALSE)
      })
      rows <- Filter(Negate(is.null), rows); if (!length(rows)) return(NULL)
      list(tab = do.call(rbind, rows), mode = mode)
    })
    output$ta_tab <- shiny::renderTable({ x <- ta_info(); if (is.null(x)) return(NULL); t <- x$tab; if (!probe_col(input$type)) t$`Tm probe` <- NULL; t }, na = "")
    probe_col <- function(tp) tp %in% c("taq", "multi")
    output$ta_msg <- shiny::renderUI({
      x <- ta_info(); if (is.null(x)) return(shiny::helpText("Type the primers on the left to see the annealing temperature."))
      t <- x$tab; tm_all <- c(t$`Tm forward`, t$`Tm reverse`); sp <- max(tm_all) - min(tm_all); ta1 <- mx_ta_suggest(tm_all, x$mode)
      shiny::tags$p(shiny::tags$b(sprintf("Ta for this reaction: %.1f C", ta1)), sprintf(" (lowest Tm %.1f C; Tm spread %.1f C).", min(tm_all), sp),
        if (nrow(t) > 1L && sp > 3) shiny::tags$span(style = "color:#b2182b", " The targets do not share one Ta well (spread over 3 C): choose other primers (tab Multiplex panel) or accept a compromise Ta."),
        if (any(t$dTm > 3)) shiny::tags$span(style = "color:#b2182b", " A pair has a Tm difference over 3 C."))
    })
    output$tab <- shiny::renderTable({
      x <- res(); r <- x$r; if (x$tp != "taq" && x$tp != "multi") r$mm_probe <- NULL
      if (x$tp == "conv") r$dye <- NULL
      if (x$tp %in% c("taq", "multi")) { qq <- stats::setNames(vapply(x$assays, `[[`, "", "q"), vapply(x$assays, `[[`, "", "name"))
        r$probe <- paste0(r$dye, "-probe-", qq[r$assay]); r$channel <- .ipcr_ch(r$dye); r$dye <- NULL }
      ct <- cts(); if (!is.null(ct)) r <- merge(r, unique(ct[, c("template", "assay", "Ct")]), all.x = TRUE)
      r$size_bp[is.na(r$size_bp)] <- NA; r
    }, na = "no product")
  })
}
