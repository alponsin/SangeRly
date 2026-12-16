# =====================================================================
#  multiplex_core.R  -  annealing temperature (Ta) and multiplex panel selection for SangeRly (no Shiny)
#
#  What it does
#   * Ta for ONE primer pair (singleplex): Ta = lowest primer Tm - delta   (conventional: delta 5 C; probe qPCR: delta 1 C, i.e. about 60 C)
#   * Multiplex panel: you have several targets and for each target one or more candidate sets (forward, reverse, optional probe).
#     The tool looks for ONE set per target such that, in one tube and with ONE annealing temperature:
#        - every primer has a Tm that fits the Ta you chose (Tm = Ta + offset, within a window) and all Tm values lie close together,
#        - no primer / probe makes a strong dimer with a primer / probe of another target (any position, and at the 3' end),
#        - conventional PCR: the products differ in size by at least 100 bp (so every band is clear on the gel),
#        - probe qPCR: every target has its own detection channel (5 channels by default).
#     When no combination meets everything, the least bad one is returned and every problem is listed.
#   * Design from templates (one FASTA record per target): candidate pairs (and probes) are designed for each target with sizes spread over
#     the allowed range, then the same selection is run.
#  Needs primer_core.R (Tm, dimer and design functions). In silico cross-check needs primer_pooler_module.R (pp_products).
# =====================================================================

.mx_or <- function(a, b) if (is.null(a) || !length(a) || is.na(a[1])) b else a
# ------------------------------------------------------------ settings
mx_params <- function(...) {
  p <- list(mode = "conv",        # "conv" = conventional PCR (gel), "qpcr" = probe-based RT-qPCR / qPCR
            ta = NA_real_,        # annealing temperature wanted (C); NA = decided from the primers
            tm_off = NA_real_,    # primer Tm - Ta; conv 5 C, qpcr 1 C
            tm_win = 2.5,         # a primer Tm may differ this much from Ta + offset
            tm_spread = 3,        # highest - lowest primer Tm in the tube
            min_gap = NA_real_,   # smallest size difference between two products (conventional): 100 bp
            thr_any = -7, thr_3 = -5,   # dG (kcal/mol, 37 C) at or below which a cross dimer is rejected (any position / involving a 3' end)
            nch = 5L, dyes = c("FAM", "HEX", "ROX", "Cy5", "Cy5.5"),
            k = 12L, beam = 400L,       # candidate sets per target that are compared / width of the search
            probe_min = 4, probe_max = 14)   # probe Tm - highest primer Tm of its own set
  a <- list(...); for (n in names(a)) p[[n]] <- a[[n]]
  p$mode <- if (identical(p$mode, "qpcr")) "qpcr" else "conv"
  if (!is.finite(p$tm_off)) p$tm_off <- if (p$mode == "qpcr") 1 else 5
  if (!is.finite(p$min_gap)) p$min_gap <- if (p$mode == "qpcr") 0 else 100
  p
}

# ------------------------------------------------------------ Ta of a primer pair / set
# Ta = lowest primer Tm - delta, rounded down to 0.5 C, kept between 45 and 72 C
mx_ta_suggest <- function(tm, mode = "conv", delta = NULL) {
  tm <- tm[is.finite(tm)]; if (!length(tm)) return(NA_real_)
  if (is.null(delta)) delta <- if (identical(mode, "qpcr")) 1 else 5
  max(45, min(72, floor((min(tm) - delta) * 2) / 2))
}
# One line for the tables: the Ta and how far apart the two primers are
mx_ta_pair <- function(f_tm, r_tm, mode = "conv", delta = NULL) {
  ta <- mapply(function(a, b) mx_ta_suggest(c(a, b), mode, delta), f_tm, r_tm); d <- abs(f_tm - r_tm)
  note <- character(length(ta))
  note[is.finite(d) & d > 3] <- "Tm difference > 3 C: Ta is set by the lower Tm, the other primer binds less specifically"
  note[is.finite(d) & d > 5] <- "Tm difference > 5 C: redesign one primer"
  data.frame(Ta = ta, dTm = round(d, 1), Ta_note = note, stringsAsFactors = FALSE)
}
# flag of each oligo against a Ta. role "P" = probe
mx_ta_flag <- function(tm, role, ta, mode = "conv") {
  vapply(seq_along(tm), function(i) {
    if (!is.finite(ta) || !is.finite(tm[i])) return("")
    d <- tm[i] - ta
    if (role[i] == "P") { if (d < 5) return(sprintf("probe Tm only %.1f C above Ta (needs 5 or more)", d)); return("") }
    if (identical(mode, "qpcr")) {
      if (d < -2) return(sprintf("Tm %.1f C below Ta", -d)); if (d > 4) return(sprintf("Tm %.1f C above Ta", d)); return("")
    }
    if (d < 0) return(sprintf("Tm %.1f C below Ta: will not anneal", -d)); if (d > 10) return(sprintf("Tm %.1f C above Ta: Ta too low for this primer", d)); ""
  }, "")
}
# The Ta values that suit every primer of a set (conventional: from highest Tm - 10 to lowest Tm; qPCR: lowest Tm - 3 to highest Tm + 1)
mx_ta_window <- function(tm, mode = "conv") {
  tm <- tm[is.finite(tm)]; if (!length(tm)) return(c(lo = NA_real_, hi = NA_real_))
  if (identical(mode, "qpcr")) c(lo = min(tm) - 3, hi = max(tm) + 1) else c(lo = max(tm) - 10, hi = min(tm) - 1)
}

# ------------------------------------------------------------ reading a table of oligos
.mx_norm <- function(x) gsub("[^a-z0-9]", "", tolower(x))
.mx_syn <- list(
  name   = c("name", "oligo", "primer", "primername", "oligoname", "id", "nama", "namaprimer", "nameoligo"),
  seq    = c("seq", "sequence", "sequence53", "sequence5to3", "oligosequence", "primerseq", "primersequence", "sekuens", "sekuen", "urutan", "sequences"),
  target = c("target", "gene", "genetarget", "organism", "species", "bacteria", "bakteri", "assay", "group", "pathogen", "marker", "targetgene", "gen", "grup"),
  role   = c("role", "type", "direction", "dir", "fr", "oligotype", "primertype", "jenis", "peran"),
  set    = c("set", "pair", "candidate", "option", "design", "pairid", "variant", "cand", "pasangan", "kandidat"),
  size   = c("size", "product", "productsize", "productlength", "amplicon", "ampliconsize", "ampliconlength", "productbp", "sizebp", "panjangproduk",
             "panjangproduct", "ukuranproduk", "ukuranproduct", "produk", "ukuran", "ampliconbp", "productsizebp", "sizent"),
  channel = c("channel", "dye", "reporter", "fluor", "fluorophore", "kanal", "warna", "label"),
  conc   = c("conc", "concentration", "konsentrasi", "um", "conc_um", "concum"))
.mx_role_words <- list(F = c("f", "fw", "fwd", "for", "forward", "left", "sense", "fp"), R = c("r", "rv", "rev", "reverse", "right", "antisense", "rp"),
                       P = c("p", "pr", "prb", "probe", "tm", "taqman", "pb", "prob"))
# role, set number and target of a name such as "ompC_F2", "Salmonella-invA-rev", "N1_P"
.mx_split_name <- function(nm) {
  tok <- strsplit(nm, "[-_. /]+")[[1]]; tok <- tok[nzchar(tok)]
  out <- list(role = NA_character_, set = "", target = nm)
  if (!length(tok)) return(out)
  for (i in rev(seq_along(tok))) {
    t0 <- tolower(sub("[0-9]+$", "", tok[i])); dg <- regmatches(tok[i], regexpr("[0-9]+$", tok[i]))
    r <- names(.mx_role_words)[vapply(.mx_role_words, function(w) t0 %in% w, TRUE)]
    if (length(r) == 1L && (i > 1L || nchar(tok[i]) > 1L)) {
      out$role <- r; out$set <- if (length(dg)) dg else ""
      out$target <- if (i > 1L) paste(tok[seq_len(i - 1L)], collapse = "_") else nm
      return(out)
    }
  }
  # "ompCF", "hlyR2": an upper-case F / R / P (and digits) at the very end
  m <- regmatches(nm, regexec("^(.*[a-z0-9])([FRP])([0-9]*)$", nm))[[1]]
  if (length(m) == 4L && nzchar(m[2])) { out$role <- m[3]; out$set <- m[4]; out$target <- m[2] }
  out
}
mx_normalize <- function(df) {
  df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
  if (!nrow(df)) stop("The table is empty.")
  nn <- .mx_norm(names(df)); pick <- function(key) { j <- which(nn %in% .mx_syn[[key]]); if (length(j)) j[1] else NA_integer_ }
  col <- function(key) { j <- pick(key); if (is.na(j)) rep(NA_character_, nrow(df)) else trimws(as.character(df[[j]])) }
  seqv <- col("seq"); if (all(is.na(seqv))) stop("No sequence column found. Use the column names: name, sequence, target (gene), role, set, product (size).")
  nm <- col("name"); if (all(is.na(nm))) nm <- paste0("oligo", seq_len(nrow(df)))
  nm[is.na(nm) | !nzchar(nm)] <- paste0("oligo", which(is.na(nm) | !nzchar(nm)))
  seqv <- toupper(gsub("[^A-Za-z]", "", seqv)); seqv <- gsub("U", "T", seqv)
  sp <- lapply(nm, .mx_split_name)
  role <- toupper(substr(col("role"), 1, 1)); rw <- tolower(col("role"))
  role[!is.na(rw) & grepl("^(for|fw|sens|left)", rw)] <- "F"; role[!is.na(rw) & grepl("^(rev|anti|right)", rw)] <- "R"; role[!is.na(rw) & grepl("^(pro|tm|taq)", rw)] <- "P"
  role[!role %in% c("F", "R", "P")] <- NA_character_
  inf <- vapply(sp, `[[`, "", "role"); role[is.na(role)] <- inf[is.na(role)]
  if (anyNA(role)) stop("The role (F, R or P) of ", paste(nm[is.na(role)], collapse = ", "), " is not clear. Add a column 'role' with F, R or P, or end the names with _F, _R, _P.")
  tg <- col("target"); tgi <- vapply(sp, `[[`, "", "target")
  tg[is.na(tg) | !nzchar(tg)] <- tgi[is.na(tg) | !nzchar(tg)]
  st <- col("set"); sti <- vapply(sp, `[[`, "", "set"); st[is.na(st) | !nzchar(st)] <- sti[is.na(st) | !nzchar(st)]
  sz <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", col("size"))))
  ch <- col("channel"); ch[is.na(ch)] <- ""
  cc <- suppressWarnings(as.numeric(col("conc")))
  out <- data.frame(target = tg, set = st, role = role, name = nm, seq = seqv, size = sz, channel = ch, conc = cc, stringsAsFactors = FALSE)
  ok <- nchar(out$seq) >= 10 & !grepl("[^ACGTRYSWKMBDHVN]", out$seq)
  dropped <- sum(!ok); out <- out[ok, , drop = FALSE]
  if (!nrow(out)) stop("No valid oligo (at least 10 nt, letters A C G T and IUPAC codes).")
  out$name <- make.unique(out$name)
  # sets: an explicit set / digit of the role, else the order inside the target (1st F with 1st R ...); unequal numbers of F and R: all F x R combinations
  res <- list()
  for (g in unique(out$target)) {
    d <- out[out$target == g, , drop = FALSE]; nF <- sum(d$role == "F"); nR <- sum(d$role == "R")
    if (nF == 0L || nR == 0L) next
    expl <- nzchar(d$set)
    if (!any(expl) && nF != nR) {                        # no set given and the numbers differ: every F with every R, the probe(s) with all
      Fs <- d[d$role == "F", , drop = FALSE]; Rs <- d[d$role == "R", , drop = FALSE]; Ps <- d[d$role == "P", , drop = FALSE]
      for (i in seq_len(nrow(Fs))) for (j in seq_len(nrow(Rs))) {
        id <- sprintf("F%dxR%d", i, j); x <- rbind(Fs[i, ], Rs[j, ], if (nrow(Ps)) Ps[1, ]); x$set <- id; x$size <- NA_real_; res[[length(res) + 1L]] <- x
      }
      next
    }
    for (r in c("F", "R", "P")) { k <- which(d$role == r & !nzchar(d$set)); if (length(k)) d$set[k] <- as.character(seq_along(k)) }
    # a single probe of the target belongs to every set
    Ps <- d[d$role == "P", , drop = FALSE]; ids <- unique(d$set[d$role %in% c("F", "R")])
    if (nrow(Ps) == 1L) { d <- d[d$role != "P", , drop = FALSE]; for (id in ids) { x <- Ps; x$set <- id; d <- rbind(d, x) } }
    res[[length(res) + 1L]] <- d
  }
  if (!length(res)) stop("No target has both a forward and a reverse primer.")
  out <- do.call(rbind, res); rownames(out) <- NULL
  k <- paste(out$target, out$set); inc <- unique(k[!(k %in% k[out$role == "F"] & k %in% k[out$role == "R"])])
  out <- out[!(k %in% inc), , drop = FALSE]
  if (!nrow(out)) stop("No set has both a forward and a reverse primer.")
  attr(out, "dropped") <- dropped; attr(out, "incomplete") <- inc; out
}
mx_parse_text <- function(txt) {
  lines <- trimws(unlist(strsplit(txt, "\r?\n"))); lines <- lines[nzchar(lines) & !grepl("^#", lines)]
  if (!length(lines)) stop("Nothing to read.")
  sep <- if (any(grepl("\t", lines))) "\t" else if (any(grepl(";", lines)) && !any(grepl(",", lines))) ";" else ","
  parts <- lapply(strsplit(lines, sep, fixed = TRUE), trimws)
  isdna <- function(z) length(z) && grepl("^[ACGTUacgtuRYSWKMBDHVNrywskmbdhvn]{10,}$", z)
  first <- parts[[1]]
  hdr_ok <- !any(vapply(first, isdna, TRUE))
  if (hdr_ok) { hdr <- first; parts <- parts[-1] } else hdr <- c("name", "sequence", "target", "role", "set", "product")[seq_along(first)]
  if (!length(parts)) stop("The table has a header but no rows.")
  w <- length(hdr); rows <- lapply(parts, function(p) { length(p) <- w; p })
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE); names(df) <- hdr
  mx_normalize(df)
}
mx_read_file <- function(path, fname = path) {
  ext <- tolower(tools::file_ext(fname))
  if (ext %in% c("xlsx", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("Reading an Excel file needs the 'readxl' package; install it or save the table as CSV.")
    return(mx_normalize(as.data.frame(readxl::read_excel(path, sheet = 1), stringsAsFactors = FALSE)))
  }
  mx_parse_text(paste(readLines(path, warn = FALSE), collapse = "\n"))
}
# FASTA text -> named character vector of cleaned sequences (one record per target)
mx_fasta <- function(txt) {
  lines <- trimws(unlist(strsplit(txt, "\r?\n"))); lines <- lines[nzchar(lines)]
  if (!length(lines)) return(character())
  if (!any(grepl("^>", lines))) return(c(target1 = toupper(gsub("[^A-Za-z]", "", paste(lines, collapse = "")))))
  hdr <- grep("^>", lines); nm <- trimws(sub("^>", "", lines[hdr])); en <- c(hdr[-1] - 1L, length(lines))
  sq <- mapply(function(a, b) if (b > a) paste(lines[(a + 1L):b], collapse = "") else "", hdr, en)
  out <- toupper(gsub("[^A-Za-z]", "", sq)); out <- gsub("U", "T", out); names(out) <- make.unique(nm)
  out[nzchar(out)]
}

# ------------------------------------------------------------ product sizes from templates
# F binds the plus strand, R the minus strand; the smallest product is taken. tpls = named character vector (one per target or one per sample)
mx_sizes_from_templates <- function(ol, tpls, max_mm = 1L) {
  ol$size_tpl <- NA_real_; ol$tpl_name <- ""
  if (!length(tpls)) return(ol)
  key <- paste(ol$target, ol$set, sep = "\r")
  for (k in unique(key)) {
    ix <- which(key == k); f <- ol$seq[ix[ol$role[ix] == "F"][1]]; r <- ol$seq[ix[ol$role[ix] == "R"][1]]
    if (is.na(f) || is.na(r) || grepl("[^ACGT]", f) || grepl("[^ACGT]", r)) next
    tg <- ol$target[ix[1]]; tn <- names(tpls)
    own <- which(tolower(tn) == tolower(tg) | vapply(tolower(tn), function(z) grepl(tolower(tg), z, fixed = TRUE) || grepl(z, tolower(tg), fixed = TRUE), TRUE))
    pool <- if (length(own)) own else seq_along(tpls)
    best <- NA_real_; bn <- ""
    for (i in pool) {
      fs <- pp_find_sites(tpls[[i]], f, max_mm, 4); rs <- pp_find_sites(tpls[[i]], r, max_mm, 4)
      fs <- fs[fs$strand == "+", , drop = FALSE]; rs <- rs[rs$strand == "-", , drop = FALSE]
      if (!nrow(fs) || !nrow(rs)) next
      for (a in seq_len(nrow(fs))) for (b in seq_len(nrow(rs))) { s <- rs$end[b] - fs$pos[a] + 1; if (s > 0 && (is.na(best) || s < best)) { best <- s; bn <- tn[i] } }
    }
    ol$size_tpl[ix] <- best; ol$tpl_name[ix] <- bn
  }
  ol$size <- ifelse(is.finite(ol$size_tpl), ol$size_tpl, ol$size)
  ol
}

# ------------------------------------------------------------ properties of every oligo and the dimer matrices
mx_props <- function(seqs, prm) {
  u <- unique(seqs)
  rows <- lapply(u, function(s) {
    v <- .pr_variants(.pr_clean(s), 1L)[1]; n <- nchar(v)
    hp <- .pr_hairpin(v); sd <- .pr_dimer(v, v)
    data.frame(seq = s, v = v, len = n, tm = pr_tm(s, prm)[["mean"]], gc = .pr_gc(s), clamp = .pr_ngc(substr(v, max(1L, n - 4L), n)),
               run = .pr_maxrun(v), hp = hp$any, sd = sd$any, sd3 = sd$end, g5 = substr(v, 1, 1) == "G", stringsAsFactors = FALSE)
  })
  d <- do.call(rbind, rows); rownames(d) <- d$seq; d
}
mx_dimers <- function(v, progress = NULL) {
  n <- length(v); A <- matrix(0, n, n); E <- A
  for (i in seq_len(n)) for (j in i:n) {
    z <- .pr_dimer(v[i], v[j]); A[i, j] <- A[j, i] <- z$any; E[i, j] <- E[j, i] <- min(z$end, .pr_dimer(v[j], v[i])$end)
    if (!is.null(progress) && j == n) progress(i / n)
  }
  list(any = A, end = E)
}

# ------------------------------------------------------------ evaluation of every candidate set and of every pair of sets
# ol: output of mx_normalize (+ sizes); returns the sets, the oligo properties and the pair costs
mx_eval <- function(ol, prm = pr_params(), mxp = mx_params(), progress = NULL) {
  prog <- function(x, m = NULL) if (is.function(progress)) try(progress(x, m), silent = TRUE)
  key <- paste(ol$target, ol$set, sep = "\r"); ks <- unique(key)
  S <- lapply(ks, function(k) {
    d <- ol[key == k, , drop = FALSE]; f <- d[d$role == "F", , drop = FALSE]; r <- d[d$role == "R", , drop = FALSE]; p <- d[d$role == "P", , drop = FALSE]
    if (!nrow(f) || !nrow(r)) return(NULL)
    data.frame(target = d$target[1], set = d$set[1], F_name = f$name[1], F_seq = f$seq[1], R_name = r$name[1], R_seq = r$seq[1],
               P_name = if (nrow(p)) p$name[1] else "", P_seq = if (nrow(p)) p$seq[1] else "",
               size = .mx_or(d$size[!is.na(d$size)][1], NA_real_), channel = .mx_or(d$channel[nzchar(d$channel)][1], ""), stringsAsFactors = FALSE)
  })
  S <- do.call(rbind, S[!vapply(S, is.null, TRUE)])
  if (is.null(S) || !nrow(S)) stop("No complete set (forward + reverse) found.")
  S$size <- suppressWarnings(as.numeric(S$size)); S$channel[is.na(S$channel)] <- ""
  qp <- identical(mxp$mode, "qpcr")
  # a very large input: keep the best 'k' sets of each target by the cheap rules before the dimers are computed
  allseq <- unique(c(S$F_seq, S$R_seq, S$P_seq[nzchar(S$P_seq)]))
  prop <- mx_props(allseq, prm)
  tmF <- prop[S$F_seq, "tm"]; tmR <- prop[S$R_seq, "tm"]
  center <- if (is.finite(mxp$ta)) mxp$ta + mxp$tm_off else stats::median(c(tmF, tmR))
  S$Tm_F <- tmF; S$Tm_R <- tmR; S$Tm_P <- if (any(nzchar(S$P_seq))) ifelse(nzchar(S$P_seq), prop[ifelse(nzchar(S$P_seq), S$P_seq, S$F_seq), "tm"], NA_real_) else NA_real_
  cheap <- abs(tmF - center) + abs(tmR - center) + 0.5 * abs(tmF - tmR)
  S$.cheap <- cheap
  cnt <- table(S$target)
  if (any(cnt > 60L)) {
    keep <- unlist(lapply(names(cnt), function(g) { ix <- which(S$target == g); ix[order(S$.cheap[ix])][seq_len(min(60L, length(ix)))] }))
    S <- S[sort(keep), , drop = FALSE]
  }
  allseq <- unique(c(S$F_seq, S$R_seq, S$P_seq[nzchar(S$P_seq)])); prop <- prop[allseq, , drop = FALSE]
  prog(0.05, "Dimers ...")
  D <- mx_dimers(prop$v, function(x) prog(0.05 + 0.75 * x, "Dimers ..."))
  ix <- function(s) match(s, allseq)
  S$iF <- ix(S$F_seq); S$iR <- ix(S$R_seq); S$iP <- ifelse(nzchar(S$P_seq), ix(S$P_seq), NA_integer_)
  # ---- own quality of every set
  win <- mxp$tm_win
  own <- lapply(seq_len(nrow(S)), function(i) {
    ii <- c(S$iF[i], S$iR[i]); pr <- prop[ii, , drop = FALSE]; rl <- c("F", "R"); fl <- character(); hard <- 0L; cost <- 0
    add <- function(txt, h = 0L, c0 = 0) { fl <<- c(fl, txt); hard <<- hard + h; cost <<- cost + c0 }
    for (k in 1:2) {
      p <- pr[k, ]; nm <- c("forward", "reverse")[k]
      dev <- p$tm - center; cost <- cost + abs(dev)
      if (abs(dev) > win) add(sprintf("%s Tm %.1f C is %.1f C from the target %.1f C", nm, p$tm, abs(dev), center), 1L)
      if (p$gc < 35 || p$gc > 65) add(sprintf("%s GC %.0f%% outside 35-65", nm, p$gc), 0L, 1)
      cost <- cost + 0.05 * abs(p$gc - 50)
      if (p$clamp < 1) add(sprintf("%s: no G/C in the last 5 nt", nm), 0L, 1)
      if (p$clamp > 3) add(sprintf("%s: GC-rich 3' end", nm), 0L, 1)
      if (p$run >= 5) add(sprintf("%s: run of %d identical bases", nm, p$run), 0L, 1)
      if (p$hp <= -3) add(sprintf("%s hairpin %.1f kcal/mol", nm, p$hp), 0L, 0.5 * (-p$hp - 2))
      if (p$sd <= mxp$thr_any) add(sprintf("%s self-dimer %.1f kcal/mol", nm, p$sd), 1L, 2)
      if (p$sd3 <= mxp$thr_3) add(sprintf("%s 3' self-dimer %.1f kcal/mol", nm, p$sd3), 1L, 2)
      cost <- cost + 0.25 * max(0, -p$sd - 3) + 0.25 * max(0, -p$hp - 2)
    }
    dt <- abs(pr$tm[1] - pr$tm[2]); cost <- cost + 0.5 * dt
    if (dt > 3) add(sprintf("forward / reverse Tm differ by %.1f C", dt), 0L, 2)
    fr <- c(D$any[S$iF[i], S$iR[i]], D$end[S$iF[i], S$iR[i]])
    if (fr[1] <= mxp$thr_any) add(sprintf("forward x reverse dimer %.1f kcal/mol", fr[1]), 1L, 2)
    if (fr[2] <= mxp$thr_3) add(sprintf("forward x reverse 3' dimer %.1f kcal/mol", fr[2]), 1L, 2)
    cost <- cost + 0.25 * max(0, -fr[1] - 3) + 0.5 * max(0, -fr[2] - 2)
    if (!is.na(S$iP[i])) {
      pp <- prop[S$iP[i], ]; d <- pp$tm - max(pr$tm)
      if (d < mxp$probe_min || d > mxp$probe_max) add(sprintf("probe Tm is %.1f C above the highest primer (aim %g-%g)", d, mxp$probe_min + 2, mxp$probe_max - 4), if (d < 3) 1L else 0L, 1 + abs(d - 8) / 2)
      if (pp$g5) add("probe starts with G (quenches the reporter)", 0L, 1)
      if (pp$gc < 30 || pp$gc > 80) add(sprintf("probe GC %.0f%%", pp$gc), 0L, 1)
      for (j in ii) { z <- c(D$any[S$iP[i], j], D$end[S$iP[i], j]); if (z[1] <= mxp$thr_any || z[2] <= mxp$thr_3) add(sprintf("probe x primer dimer %.1f / %.1f kcal/mol", z[1], z[2]), 1L, 2) }
      if (pp$sd <= mxp$thr_any) add(sprintf("probe self-dimer %.1f", pp$sd), 0L, 1)
    } else if (qp) add("no probe in this set", 1L)
    if (!is.finite(S$size[i]) && !qp) add("product size unknown (give the size or a template)", 0L, 3)
    data.frame(own_cost = cost, own_hard = hard, own_flags = if (length(fl)) paste(fl, collapse = "; ") else "OK", stringsAsFactors = FALSE)
  })
  S <- cbind(S, do.call(rbind, own))
  # ---- pairs of sets (different targets)
  n <- nrow(S); prog(0.85, "Pairs of sets ...")
  oligo_ix <- lapply(seq_len(n), function(i) c(S$iF[i], S$iR[i], if (!is.na(S$iP[i])) S$iP[i]))
  PC <- matrix(0, n, n); PV <- matrix(0L, n, n); WA <- matrix(0, n, n); WE <- matrix(0, n, n); GP <- matrix(NA_real_, n, n)
  for (a in seq_len(n - 1L)) for (b in (a + 1L):n) {
    if (S$target[a] == S$target[b]) next
    ia <- oligo_ix[[a]]; ib <- oligo_ix[[b]]
    ma <- D$any[ia, ib, drop = FALSE]; me <- D$end[ia, ib, drop = FALSE]
    v <- sum(ma <= mxp$thr_any) + sum(me <= mxp$thr_3)
    soft <- sum(pmax(0, -ma - 3)) * 0.25 + sum(pmax(0, -me - 2)) * 0.5
    gap <- if (!qp && is.finite(S$size[a]) && is.finite(S$size[b])) abs(S$size[a] - S$size[b]) else NA_real_
    if (!qp && mxp$min_gap > 0) {
      if (is.na(gap)) soft <- soft + 3 else if (gap < mxp$min_gap) { v <- v + 1L; soft <- soft + (mxp$min_gap - gap) / 50 } else soft <- soft + max(0, 150 - gap) / 500
    }
    PC[a, b] <- PC[b, a] <- soft + 100 * v; PV[a, b] <- PV[b, a] <- v; WA[a, b] <- WA[b, a] <- min(ma); WE[a, b] <- WE[b, a] <- min(me); GP[a, b] <- GP[b, a] <- gap
  }
  prog(1)
  list(sets = S, prop = prop, allseq = allseq, D = D, PC = PC, PV = PV, WA = WA, WE = WE, GP = GP, center = center, mxp = mxp, prm = prm)
}

# ------------------------------------------------------------ choice of one set per target (beam search)
mx_select <- function(ev, targets = NULL) {
  S <- ev$sets; mxp <- ev$mxp; tg <- if (is.null(targets)) unique(S$target) else targets
  cand <- lapply(tg, function(g) { ix <- which(S$target == g); ix <- ix[order(S$own_hard[ix] * 100 + S$own_cost[ix])]; ix[seq_len(min(length(ix), mxp$k))] })
  names(cand) <- tg; o <- order(vapply(cand, length, 1L)); cand <- cand[o]
  tmv <- function(i) c(S$Tm_F[i], S$Tm_R[i]); spread_pen <- function(lo, hi) { x <- hi - lo - mxp$tm_spread; if (x > 0) 100 + 20 * x else 0 }
  beam <- list(list(ix = integer(), cost = 0, lo = Inf, hi = -Inf))
  for (g in seq_along(cand)) {
    nxt <- list()
    for (st in beam) for (c0 in cand[[g]]) {
      inc <- S$own_cost[c0] + 100 * S$own_hard[c0]
      if (length(st$ix)) inc <- inc + sum(ev$PC[c0, st$ix])
      lo <- min(st$lo, tmv(c0)); hi <- max(st$hi, tmv(c0))
      inc <- inc + spread_pen(lo, hi) - (if (length(st$ix)) spread_pen(st$lo, st$hi) else 0)
      nxt[[length(nxt) + 1L]] <- list(ix = c(st$ix, c0), cost = st$cost + inc, lo = lo, hi = hi)
    }
    cs <- vapply(nxt, function(z) z$cost, 0); nxt <- nxt[order(cs)]; beam <- nxt[seq_len(min(length(nxt), mxp$beam))]
  }
  best <- beam[[1]]; best$ix
}

# tubes: sets that conflict (a violated rule) go to different tubes; qPCR: at most nch targets per tube (one per channel)
mx_tubes <- function(ev, chosen) {
  n <- length(chosen); if (!n) return(integer())
  cap <- if (identical(ev$mxp$mode, "qpcr")) ev$mxp$nch else Inf
  conf <- ev$PV[chosen, chosen, drop = FALSE] > 0
  tube <- rep(NA_integer_, n); deg <- rowSums(conf)
  for (i in order(-deg)) {
    k <- 1L
    repeat {
      mem <- which(tube == k)
      if (!length(mem) || (!any(conf[i, mem]) && length(mem) < cap)) { tube[i] <- k; break }
      k <- k + 1L
    }
  }
  tube
}
mx_channels <- function(dyes_user, tube, mxp) {
  n <- length(tube); out <- rep("", n)
  chan <- function(d) if (exists(".ipcr_ch", mode = "function")) get(".ipcr_ch", mode = "function")(d) else d
  canon <- c(FAM = "FAM", HEX = "HEX", VIC = "VIC", JOE = "JOE", TET = "TET", CY3 = "Cy3", TAMRA = "TAMRA", ROX = "ROX", TEXASRED = "Texas Red",
             CY5 = "Cy5", "CY5.5" = "Cy5.5", CY55 = "Cy5.5")
  fix <- function(x) { k <- toupper(gsub("[^A-Za-z0-9.]", "", x)); ifelse(k %in% names(canon), unname(canon[k]), x) }
  du <- fix(dyes_user)
  for (t in unique(tube)) {
    ii <- which(tube == t); used <- character()
    for (i in ii) if (nzchar(du[i])) { out[i] <- du[i]; used <- c(used, chan(du[i])) }
    free <- fix(mxp$dyes)
    for (i in ii) if (!nzchar(out[i])) {
      pick <- free[!(vapply(free, chan, "") %in% used)][1]
      if (is.na(pick)) pick <- ""
      out[i] <- pick; if (nzchar(pick)) used <- c(used, chan(pick))
    }
  }
  out
}

# ------------------------------------------------------------ complete analysis: evaluate, choose, report
mx_analyse <- function(ol, prm = pr_params(), mxp = mx_params(), tpls = NULL, progress = NULL) {
  if (length(tpls)) ol <- mx_sizes_from_templates(ol, tpls)
  ev <- mx_eval(ol, prm, mxp, progress)
  chosen <- mx_select(ev)
  S <- ev$sets; qp <- identical(mxp$mode, "qpcr")
  tube <- mx_tubes(ev, chosen)
  ch <- if (qp) mx_channels(S$channel[chosen], tube, mxp) else rep("", length(chosen))
  # tm of everything chosen -> Ta
  tms <- c(S$Tm_F[chosen], S$Tm_R[chosen]); lo <- min(tms); hi <- max(tms)
  ta_auto <- mx_ta_suggest(tms, mxp$mode, mxp$tm_off)
  ta <- if (is.finite(mxp$ta)) mxp$ta else ta_auto
  win <- mx_ta_window(tms, mxp$mode)
  panel <- data.frame(Tube = tube, Target = S$target[chosen], Set = S$set[chosen],
                      Forward = S$F_name[chosen], Forward_seq = S$F_seq[chosen], Reverse = S$R_name[chosen], Reverse_seq = S$R_seq[chosen],
                      Probe = S$P_name[chosen], Probe_seq = S$P_seq[chosen], Tm_F = round(S$Tm_F[chosen], 1), Tm_R = round(S$Tm_R[chosen], 1),
                      Tm_P = round(S$Tm_P[chosen], 1), Ta_pair = NA_real_,
                      Size = S$size[chosen], Channel = ch, Own_check = S$own_flags[chosen], stringsAsFactors = FALSE)
  panel$Ta_pair <- vapply(seq_along(chosen), function(i) mx_ta_suggest(c(S$Tm_F[chosen[i]], S$Tm_R[chosen[i]]), mxp$mode, mxp$tm_off), 0)
  panel <- panel[order(panel$Tube, panel$Size, panel$Target), , drop = FALSE]; rownames(panel) <- NULL
  # problems of the chosen combination
  issues <- character()
  nt <- length(unique(S$target))
  if (length(chosen) > 1L) for (a in seq_len(length(chosen) - 1L)) for (b in (a + 1L):length(chosen)) {
    i <- chosen[a]; j <- chosen[b]
    if (tube[a] != tube[b]) next
    if (ev$PV[i, j] > 0) {
      why <- character()
      if (ev$WA[i, j] <= mxp$thr_any) why <- c(why, sprintf("cross dimer %.1f kcal/mol", ev$WA[i, j]))
      if (ev$WE[i, j] <= mxp$thr_3) why <- c(why, sprintf("3' cross dimer %.1f kcal/mol", ev$WE[i, j]))
      if (!qp && is.finite(ev$GP[i, j]) && ev$GP[i, j] < mxp$min_gap) why <- c(why, sprintf("products differ by only %d bp", round(ev$GP[i, j])))
      issues <- c(issues, sprintf("%s (set %s) x %s (set %s): %s", S$target[i], S$set[i], S$target[j], S$set[j], paste(why, collapse = ", ")))
    }
  }
  if (length(unique(tube)) > 1L) issues <- c(issues, sprintf("The targets cannot share one tube: %d tubes are needed (see the column Tube).", length(unique(tube))))
  if ((hi - lo) > mxp$tm_spread) issues <- c(issues, sprintf("The primer Tm values span %.1f C (limit %g C): one Ta suits them only as a compromise.", hi - lo, mxp$tm_spread))
  for (i in chosen) if (S$own_hard[i] > 0) issues <- c(issues, sprintf("%s set %s: %s", S$target[i], S$set[i], S$own_flags[i]))
  if (qp && any(!nzchar(ch))) issues <- c(issues, "More targets in one tube than channels: add channels or split the targets into tubes.")
  # compatibility of every set with the chosen sets of the OTHER targets (what can be pooled)
  comp <- lapply(seq_len(nrow(S)), function(i) {
    oth <- chosen[S$target[chosen] != S$target[i]]
    nv <- if (length(oth)) sum(ev$PV[i, oth] > 0) else 0L
    c(conflicts = nv, worst_any = if (length(oth)) min(ev$WA[i, oth]) else NA_real_, worst_3 = if (length(oth)) min(ev$WE[i, oth]) else NA_real_,
      min_gap = if (!qp && length(oth)) suppressWarnings(min(ev$GP[i, oth], na.rm = TRUE)) else NA_real_)
  })
  comp <- as.data.frame(do.call(rbind, comp))
  cand <- data.frame(Target = S$target, Set = S$set, Forward = S$F_name, Reverse = S$R_name, Probe = S$P_name, Size = S$size,
                     Tm_F = round(S$Tm_F, 1), Tm_R = round(S$Tm_R, 1), Tm_P = round(S$Tm_P, 1), Ta_pair = vapply(seq_len(nrow(S)), function(i) mx_ta_suggest(c(S$Tm_F[i], S$Tm_R[i]), mxp$mode, mxp$tm_off), 0),
                     Own_check = S$own_flags, Conflicts_with_chosen = comp$conflicts, Worst_cross_dG = round(comp$worst_any, 1),
                     Worst_cross_dG_3 = round(comp$worst_3, 1), Smallest_size_gap = round(comp$min_gap), Chosen = seq_len(nrow(S)) %in% chosen, stringsAsFactors = FALSE)
  cand$Usable <- ifelse(cand$Chosen, "chosen", ifelse(S$own_hard > 0, "no (own quality)", ifelse(comp$conflicts > 0, "no (conflict)", "yes")))
  cand <- cand[order(match(cand$Target, unique(cand$Target)), -cand$Chosen, S$own_cost), , drop = FALSE]; rownames(cand) <- NULL
  oligos <- do.call(rbind, lapply(seq_along(chosen), function(a) { i <- chosen[a]
    rr <- data.frame(Name = c(S$F_name[i], S$R_name[i], if (nzchar(S$P_name[i])) S$P_name[i]), Seq = c(S$F_seq[i], S$R_seq[i], if (nzchar(S$P_name[i])) S$P_seq[i]),
                     Role = c("F", "R", if (nzchar(S$P_name[i])) "P"), stringsAsFactors = FALSE)
    rr$Target <- S$target[i]; rr$Tube <- tube[a]; rr$Channel <- ch[a]; rr }))
  oligos$Tm <- round(ev$prop[oligos$Seq, "tm"], 1); oligos$GC <- round(ev$prop[oligos$Seq, "gc"], 1); oligos$Len <- ev$prop[oligos$Seq, "len"]
  oligos$Tm_minus_Ta <- round(oligos$Tm - ta, 1); oligos$Ta_flag <- mx_ta_flag(oligos$Tm, oligos$Role, ta, mxp$mode); rownames(oligos) <- NULL
  list(ev = ev, chosen = chosen, panel = panel, cand = cand, oligos = oligos, issues = issues, feasible = !length(issues),
       ta = ta, ta_auto = ta_auto, ta_lo = win[["lo"]], ta_hi = win[["hi"]], tm_lo = lo, tm_hi = hi, spread = hi - lo, center = ev$center,
       tubes = length(unique(tube)), mxp = mxp)
}

# the dimer matrix of the chosen oligos (for the heat map)
mx_chosen_matrix <- function(res) {
  o <- res$oligos; ev <- res$ev; ii <- match(o$Seq, ev$allseq)
  A <- ev$D$any[ii, ii, drop = FALSE]; E <- ev$D$end[ii, ii, drop = FALSE]
  dimnames(A) <- dimnames(E) <- list(o$Name, o$Name); list(any = A, end3 = E)
}

# ------------------------------------------------------------ design candidates from templates (one FASTA record per target)
# Returns the same long table as mx_normalize(): target, set, role, name, seq, size, ...
mx_design <- function(tpls, prm = pr_params(), mxp = mx_params(), per_target = 12L, prod = NULL, probe = NULL, probe_delta = 8, progress = NULL) {
  qp <- identical(mxp$mode, "qpcr"); if (is.null(probe)) probe <- qp
  if (is.null(prod)) prod <- if (qp) c(70L, 200L) else c(100L, 700L)
  prod <- as.integer(prod)
  prm$prod_min <- prod[1]; prm$prod_max <- prod[2]
  if (is.finite(mxp$ta)) { cen <- mxp$ta + mxp$tm_off; prm$tm_opt <- cen; prm$tm_min <- cen - mxp$tm_win; prm$tm_max <- cen + mxp$tm_win }
  out <- list(); msgs <- character(); nt <- length(tpls)
  for (g in seq_along(tpls)) {
    nm <- names(tpls)[g]; tpl <- .pr_clean(tpls[[g]]); n <- nchar(tpl)
    if (is.function(progress)) try(progress((g - 1) / nt, paste("Designing", nm)), silent = TRUE)
    if (n < prod[1] + 2 * prm$len_min) { msgs <- c(msgs, sprintf("%s: the sequence (%d nt) is too short for products of %d-%d bp.", nm, n, prod[1], prod[2])); next }
    if (n > 20000L) { msgs <- c(msgs, sprintf("%s: the sequence is longer than 20 000 nt; cut out the region of interest.", nm)); next }
    Fc <- tryCatch(pr_primer_cands_top(tpl, prm, 1L, n - prm$len_min, "F", top = 150L), error = function(e) NULL)
    Rc <- tryCatch(pr_primer_cands_top(tpl, prm, prm$len_min, n, "R", top = 150L), error = function(e) NULL)
    if (is.null(Fc) || is.null(Rc)) { msgs <- c(msgs, sprintf("%s: no primer fits the Tm / GC limits (Tm %.1f-%.1f C). Widen the Tm window or the GC range.", nm, prm$tm_min, prm$tm_max)); next }
    # pairs in size bins, so the candidates are spread over the allowed range (a gap of 100 bp between targets needs different sizes)
    bw <- if (qp) 25L else 50L; lows <- seq(prod[1], prod[2] - 1L, by = bw); pairs <- list()
    for (lo in lows) {
      pw <- prm; pw$prod_min <- lo; pw$prod_max <- min(prod[2], lo + bw - 1L)
      z <- tryCatch(pr_pair_cands(Fc, Rc, pw, top = 150L, keep = 2L), error = function(e) NULL)
      if (!is.null(z) && nrow(z)) pairs[[length(pairs) + 1L]] <- z
    }
    if (!length(pairs)) { msgs <- c(msgs, sprintf("%s: no primer pair found (%d forward / %d reverse candidates). Widen the product size range or the Tm window.", nm, nrow(Fc), nrow(Rc))); next }
    P <- do.call(rbind, pairs); P <- P[order(P$penalty), , drop = FALSE]
    # keep the best of every bin first, then fill with the best remaining
    P$bin <- (P$product - prod[1]) %/% bw; first <- !duplicated(P$bin); sel <- c(which(first), which(!first))
    P <- P[sel[seq_len(min(per_target, length(sel)))], , drop = FALSE]
    if (probe) {
      P <- .pr_add_probe(P, tpl, prm, probe_delta, n_pairs = nrow(P)); P <- P[!is.na(P$Probe), , drop = FALSE]
      if (!nrow(P)) { msgs <- c(msgs, sprintf("%s: no probe fits between the primers.", nm)); next }
    }
    for (i in seq_len(nrow(P))) {
      id <- as.character(i)
      d <- data.frame(target = nm, set = id, role = c("F", "R", if (probe) "P"), name = paste0(nm, c("_F", "_R", if (probe) "_P"), id),
                      seq = c(P$F_seq[i], P$R_seq[i], if (probe) P$Probe[i]), size = P$product[i], channel = "", conc = NA_real_, stringsAsFactors = FALSE)
      out[[length(out) + 1L]] <- d
    }
  }
  res <- if (length(out)) do.call(rbind, out) else NULL
  if (!is.null(res)) rownames(res) <- NULL
  attr(res, "messages") <- msgs
  res
}

# ------------------------------------------------------------ in silico check of the chosen oligos on the templates
mx_crosscheck <- function(res, tpls, max_mm = 2L, max_size = 3000L) {
  o <- res$oligos; if (!length(tpls)) return(NULL)
  df <- data.frame(name = o$Name, seq = o$Seq, role = o$Role, group = o$Target, stringsAsFactors = FALSE)
  df <- df[!grepl("[^ACGT]", df$seq), , drop = FALSE]
  z <- pp_products(as.list(tpls), df, max_mm, max_size)
  p <- z$products; if (is.null(p)) return(data.frame(Note = "No product found on the templates."))
  p$Expected <- vapply(seq_len(nrow(p)), function(i) {
    own <- tolower(p$Group[i]) == tolower(p$Template[i]) || grepl(tolower(p$Group[i]), tolower(p$Template[i]), fixed = TRUE)
    own && identical(p$Status[i], "Target")
  }, TRUE)
  p
}

# ------------------------------------------------------------ text for the oligo table (CSV for ordering / the Pooler)
mx_to_pooler <- function(res) {
  o <- res$oligos
  data.frame(name = o$Name, seq = o$Seq, role = o$Role, group = o$Target, channel = o$Channel, stringsAsFactors = FALSE)
}

# ------------------------------------------------------------ examples
mx_example_conv_templates <- function() {              # five synthetic targets that carry the published primers (sizes 759, 600, 450, 299, 150)
  set.seed(5); ex <- .ipcr_example_conv
  rs <- function(n, gc = 0.5) paste(sample(c("A", "C", "G", "T"), n, TRUE, prob = c((1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2)), collapse = "")
  gcs <- c(0.52, 0.42, 0.46, 0.55, 0.48)
  x <- vapply(seq_along(ex), function(i) { e <- ex[[i]]; gap <- e$len - nchar(e$f) - nchar(e$r)
    paste0(rs(150, gcs[i]), e$f, rs(gap, gcs[i]), .ipcr_rc(e$r), rs(150, gcs[i])) }, "")
  names(x) <- gsub("[ .]+", "_", vapply(ex, `[[`, "", "nm")); x
}
mx_example_conv_table <- function() {                    # the published primers, plus a second candidate pair designed on the same sequences
  ex <- .ipcr_example_conv; tp <- mx_example_conv_templates()
  g <- gsub("[ .]+", "_", vapply(ex, `[[`, "", "nm"))
  d1 <- do.call(rbind, lapply(seq_along(ex), function(i) data.frame(target = g[i], set = "1", role = c("F", "R"), name = paste0(g[i], c("_F1", "_R1")),
                                                                  sequence = c(ex[[i]]$f, ex[[i]]$r), product = ex[[i]]$len, stringsAsFactors = FALSE)))
  d1
}
mx_example_qpcr_table <- function() {                    # five published TaqMan assays (one per channel)
  ex <- .ipcr_example
  do.call(rbind, lapply(ex, function(e) { g <- gsub("[ .]+", "_", e$nm)
    data.frame(target = g, set = "1", role = c("F", "R", "P"), name = paste0(g, c("_F1", "_R1", "_P1")), sequence = c(e$f, e$r, e$p), product = e$len,
               channel = c("", "", e$d), stringsAsFactors = FALSE) }))
}
