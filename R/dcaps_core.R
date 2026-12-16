# SangeRly - CAPS / dCAPS: choose the restriction enzyme that tells two alleles of a SNP apart (no Shiny).
#
# CAPS  : the SNP itself creates / destroys a recognition site (no mismatch in the primer needed).
# dCAPS : the primer is made so that its 3' end stops just before the SNP and 0..max_mm of its last bases are changed
#         (mismatches on purpose), so that a recognition site appears in the PCR product of ONE allele only.
#         As in dCAPS Finder, the primer can sit on either side of the SNP (forward / reverse) and either allele
#         (wild type / mutant) can be the one that is cut.
# With a complete sequence (an amplicon) the fragment sizes of both alleles are given; with a short sequence
# (e.g. 50 bases around the SNP) only the enzymes and primers are listed.
#
# Needs primer_core.R (IUPAC helpers, Tm) and enzymes_data.R (dc_enzymes).

.dc_bit   <- c(A = 1L, C = 2L, G = 4L, T = 8L)
.dc_bases <- c("A", "C", "G", "T")
.dc_cls   <- c(A = "A", C = "C", G = "G", T = "T", R = "[AG]", Y = "[CT]", S = "[GC]", W = "[AT]", K = "[GT]", M = "[AC]",
               B = "[CGT]", D = "[AGT]", H = "[ACT]", V = "[ACG]", N = "[ACGT]")
.dc_re    <- function(site) paste0(unname(.dc_cls[strsplit(site, "")[[1]]]), collapse = "")
.dc_mask  <- function(s) { m <- unname(.pr_iupac[strsplit(s, "")[[1]]]); m[is.na(m)] <- 15L; m }
.dc_comp1 <- function(b) unname(.pr_comp[b])
.dc_trans <- c(A = "G", G = "A", C = "T", T = "C")                                  # preferred substitution: a transition

# ---- enzyme set ------------------------------------------------------------------------------------------------
# only: names (or aliases) to keep, empty = all; iis = FALSE drops the enzymes that cut outside their recognition site;
# known = TRUE drops the enzymes whose cut position had to be estimated
dc_enzyme_set <- function(only = NULL, iis = TRUE, known = FALSE, enz = dc_enzymes) {
  only <- toupper(trimws(unlist(strsplit(paste(only, collapse = ","), "[,; \n]+"))))
  only <- only[nzchar(only)]
  if (length(only)) {
    hit <- toupper(enz$Enzyme) %in% only | vapply(strsplit(enz$Aliases, " "), function(a) any(toupper(a) %in% only), NA)
    enz <- enz[hit, , drop = FALSE]
  }
  if (known) enz <- enz[enz$CutSource != "estimated", , drop = FALSE]                   # only enzymes whose cut position is in the lists
  if (!iis) { L <- nchar(enz$Site); enz <- enz[enz$Top >= 0 & enz$Top <= L & enz$Bot >= 0 & enz$Bot <= L, , drop = FALSE] }
  enz
}

# ---- recognition sites and cuts in a sequence --------------------------------------------------------------------
# CutTop / CutBot: the cut falls AFTER that base (1-based) on the top / bottom strand of the sequence as written.
# Strand "+": the site reads as in the table; "-": the reverse complement of the site is on the top strand.
dc_sites <- function(seq, enz = dc_enzymes) {
  seq <- toupper(seq); n <- nchar(seq); out <- vector("list", 2L * nrow(enz)); k <- 0L
  for (i in seq_len(nrow(enz))) {
    site <- enz$Site[i]; L <- nchar(site); rcs <- .pr_rc(site)
    for (o in if (identical(rcs, site)) "+" else c("+", "-")) {
      pat <- if (o == "+") site else rcs
      m <- gregexpr(paste0("(?=", .dc_re(pat), ")"), seq, perl = TRUE)[[1]]
      if (m[1] == -1L) next
      s <- as.integer(m)
      ct <- if (o == "+") s - 1L + enz$Top[i] else s + L - 1L - enz$Bot[i]
      cb <- if (o == "+") s - 1L + enz$Bot[i] else s + L - 1L - enz$Top[i]
      ok <- pmin(ct, cb) >= 1L & pmax(ct, cb) <= n - 1L                              # both strands must be cut inside the sequence
      if (!any(ok)) next
      k <- k + 1L
      out[[k]] <- data.frame(Enzyme = enz$Enzyme[i], Site = site, Strand = o, Start = s[ok], End = s[ok] + L - 1L,
                             CutTop = as.integer(ct[ok]), CutBot = as.integer(cb[ok]), stringsAsFactors = FALSE)
    }
  }
  if (!k) return(data.frame(Enzyme = character(), Site = character(), Strand = character(), Start = integer(), End = integer(),
                            CutTop = integer(), CutBot = integer(), stringsAsFactors = FALSE))
  do.call(rbind, out[seq_len(k)])
}
dc_fragments <- function(n, cuts) { cuts <- sort(unique(as.integer(cuts))); as.integer(diff(c(0L, cuts, as.integer(n)))) }
dc_cuts <- function(seq, enz_row) { s <- dc_sites(seq, enz_row); if (nrow(s)) sort(unique(s$CutTop)) else integer() }
# fragment sizes of a digest of a linear sequence, one row per enzyme that cuts
dc_digest <- function(seq, enz = dc_enzymes) {
  s <- dc_sites(seq, enz); n <- nchar(seq)
  if (!nrow(s)) return(data.frame(Enzyme = character(), Cuts = integer(), Fragments = character(), stringsAsFactors = FALSE))
  do.call(rbind, lapply(split(s, factor(s$Enzyme, levels = unique(s$Enzyme))), function(d) {
    f <- dc_fragments(n, d$CutTop)
    data.frame(Enzyme = d$Enzyme[1], Cuts = length(f) - 1L, Fragments = paste(sort(f, decreasing = TRUE), collapse = " + "), stringsAsFactors = FALSE)
  }))
}

# ---- reading the input -----------------------------------------------------------------------------------------
# text (lines of FASTA or plain sequence, the SNP may be written [C/T] or [C>T]); header lines are dropped
dc_clean_input <- function(txt) {
  ln <- unlist(strsplit(paste(txt, collapse = "\n"), "\r?\n"))
  ln <- ln[!startsWith(trimws(ln), ">")]
  toupper(gsub("[^A-Za-z\\[\\]/>]", "", paste(ln, collapse = "")))
}
# Returns list(seq, pos, wt, mut, note). Priority: bracket notation > position given > a single IUPAC code in the sequence.
# [C/T] means wild type C, mutant T.
dc_parse_snp <- function(txt, pos = NA, wt = "", mut = "") {
  raw <- dc_clean_input(txt); note <- ""
  wt <- toupper(trimws(as.character(wt)[1])); mut <- toupper(trimws(as.character(mut)[1]))
  if (is.na(wt)) wt <- ""; if (is.na(mut)) mut <- ""
  pos <- suppressWarnings(as.integer(pos)[1])
  br <- gregexpr("\\[[A-Z]/?>?[A-Z]?\\]", raw)[[1]]
  if (br[1] != -1L) {
    if (length(br) > 1L) stop("More than one [x/y] SNP is marked in the sequence. Mark only the SNP to test.")
    tok <- regmatches(raw, list(br))[[1]]
    al <- regmatches(tok, gregexpr("[ACGT]", tok))[[1]]
    if (length(al) != 2L || al[1] == al[2]) stop("Write the SNP as [C/T]: two different bases (A, C, G or T).")
    left <- gsub("[^A-Z]", "", substr(raw, 1L, br[1] - 1L)); right <- gsub("[^A-Z]", "", substr(raw, br[1] + attr(br, "match.length"), nchar(raw)))
    seq <- .pr_clean(paste0(left, al[1], right))
    return(list(seq = seq, pos = nchar(.pr_clean(left)) + 1L, wt = al[1], mut = al[2], note = "SNP read from the brackets"))
  }
  seq <- .pr_clean(gsub("[^A-Z]", "", raw))
  if (!nzchar(seq)) stop("No sequence.")
  if (is.na(pos)) {
    amb <- which(strsplit(seq, "")[[1]] %in% c("R", "Y", "S", "W", "K", "M"))
    if (length(amb) == 1L) { pos <- amb; note <- "SNP read from the IUPAC letter in the sequence" }
    else if (length(amb) > 1L) stop("The sequence has ", length(amb), " ambiguity letters: give the SNP position, or mark it as [C/T].")
    else stop("Mark the SNP in the sequence like [C/T] (wild type / mutant), or give its position and the two alleles.")
  }
  if (pos < 1L || pos > nchar(seq)) stop("The SNP position (", pos, ") is outside the sequence (", nchar(seq), " bases).")
  cur <- substr(seq, pos, pos)
  two <- .pr_iupac[cur]; two <- if (!is.na(two) && .pr_nbits[two] == 2L) .dc_bases[bitwAnd(.dc_bit, two) > 0L] else character()
  if (!nzchar(wt) && !nzchar(mut) && length(two) == 2L) { wt <- two[1]; mut <- two[2] }
  if (!nzchar(wt) && cur %in% .dc_bases) wt <- cur
  if (!nzchar(wt) || !nzchar(mut)) stop("Give the wild-type and the mutant allele of the SNP (one base each).")
  if (!wt %in% .dc_bases || !mut %in% .dc_bases || wt == mut) stop("The two alleles must be two different bases (A, C, G or T).")
  if (cur %in% .dc_bases && !cur %in% c(wt, mut))
    stop("The base at position ", pos, " of the sequence is ", cur, ", which is neither the wild-type (", wt, ") nor the mutant (", mut, ") allele. Check the position.")
  list(seq = seq, pos = pos, wt = wt, mut = mut, note = note)
}

# where a primer sits in a sequence: list(strand = "+"/"-", start, end, mm), allowing up to max_mm mismatches; NULL if absent
dc_locate_primer <- function(seq, primer, max_mm = 2L) {
  primer <- .pr_clean(primer); if (!nzchar(primer)) return(NULL)
  b <- strsplit(seq, "")[[1]]; n <- length(b); L <- nchar(primer)
  if (L > n) return(NULL)
  best <- NULL
  for (st in c("+", "-")) {
    pb <- strsplit(if (st == "+") primer else .pr_rc(primer), "")[[1]]
    mm <- vapply(seq_len(n - L + 1L), function(i) sum(b[i:(i + L - 1L)] != pb), 0L)
    i <- which.min(mm)
    if (mm[i] <= max_mm && (is.null(best) || mm[i] < best$mm)) best <- list(strand = st, start = i, end = i + L - 1L, mm = mm[i])
  }
  best
}

# ---- the search: primer on the LEFT of the SNP (the caller reverse-complements the sequence for a reverse primer) ---
# fs: the sequence (the base at p is not used), p: SNP position, cut_al / oth_al: the allele that must be cut / not cut.
# Returns one row per (enzyme, site placement) with the bases of the primer that must be changed (frame coordinates).
.dc_search <- function(fs, p, cut_al, oth_al, max_mm, enz, end3 = FALSE) {
  n <- nchar(fs); b <- strsplit(fs, "")[[1]]
  tm <- unname(.pr_iupac[b]); tm[is.na(tm)] <- 15L
  bc <- .dc_bit[[cut_al]]; bo <- .dc_bit[[oth_al]]
  rows <- list(); k <- 0L
  for (i in seq_len(nrow(enz))) {
    site <- enz$Site[i]; L <- nchar(site); rcs <- .pr_rc(site)
    pats <- if (identical(rcs, site)) site else c(site, rcs)
    lo <- max(1L, p - L + 1L); hi <- min(p, n - L + 1L)
    if (hi < lo) next
    for (pj in seq_along(pats)) {
      m <- .dc_mask(pats[pj])
      for (s in lo:hi) {
        kk <- p - s + 1L; mk <- m[kk]                                                 # index of the SNP inside the site
        if (bitwAnd(mk, bc) == 0L || bitwAnd(mk, bo) != 0L) next                      # the site must tell the alleles apart
        if (kk < L && any(bitwAnd(tm[(p + 1L):(s + L - 1L)], bitwNot(m[(kk + 1L):L])) != 0L)) next   # after the SNP: template only
        qpos <- integer(); nb <- character()
        if (kk > 1L) {
          li <- s - 1L + seq_len(kk - 1L)
          bad <- which(bitwAnd(tm[li], bitwNot(m[seq_len(kk - 1L)])) != 0L)
          if (length(bad) > max_mm) next
          if (!end3 && any(li[bad] == p - 1L)) next                                    # no change at the last base of the primer
          for (q in bad) {
            ok <- .dc_bases[bitwAnd(.dc_bit, m[q]) != 0L]
            tr <- unname(.dc_trans[b[li[q]]])
            nb <- c(nb, if (!is.na(tr) && tr %in% ok) tr else ok[1]); qpos <- c(qpos, li[q])
          }
        }
        k <- k + 1L
        rows[[k]] <- data.frame(Enzyme = enz$Enzyme[i], Pattern = pats[pj], Orient = if (pj == 1L) "+" else "-", Start = s, nmm = length(qpos),
                                ChPos = paste(qpos, collapse = ","), ChBase = paste(nb, collapse = ","), stringsAsFactors = FALSE)
      }
    }
  }
  if (!k) return(NULL)
  do.call(rbind, rows[seq_len(k)])
}
.dc_ints <- function(x) if (!nzchar(x)) integer() else as.integer(strsplit(x, ",")[[1]])
.dc_chrs <- function(x) if (!nzchar(x)) character() else strsplit(x, ",")[[1]]

# ---- the design --------------------------------------------------------------------------------------------------
# seq, pos, wt, mut : template, SNP position and the two alleles (see dc_parse_snp)
# max_mm            : most bases of the primer that may be changed (0 = CAPS only)
# amp_from / amp_to : first and last base of the amplicon on the template (outer ends of the two primers); default the whole sequence
# sizes             : TRUE = give the fragment sizes of both alleles (the sequence is a complete amplicon)
# end3              : allow a change at the last base of the primer (3' end)
dc_design <- function(seq, pos, wt, mut, max_mm = 1L, enz = dc_enzymes, prm = pr_params(), amp_from = 1L, amp_to = NA,
                      sizes = TRUE, end3 = FALSE, len_range = c(18L, 30L)) {
  seq <- .pr_clean(seq); n <- nchar(seq); pos <- as.integer(pos); wt <- toupper(wt); mut <- toupper(mut)
  if (is.na(pos) || pos < 1L || pos > n) stop("The SNP position is outside the sequence.")
  if (!wt %in% .dc_bases || !mut %in% .dc_bases || wt == mut) stop("The two alleles must be two different bases (A, C, G or T).")
  if (!nrow(enz)) stop("No restriction enzyme selected.")
  max_mm <- max(0L, as.integer(max_mm))
  amp_from <- if (is.na(amp_from)) 1L else max(1L, as.integer(amp_from)); amp_to <- if (is.na(amp_to)) n else min(n, as.integer(amp_to))
  if (amp_from > pos || amp_to < pos) stop("The amplicon (", amp_from, "-", amp_to, ") must contain the SNP (position ", pos, ").")
  b <- strsplit(seq, "")[[1]]; b[pos] <- wt; seq_wt <- paste(b, collapse = "")
  rcseq <- .pr_rc(seq_wt); prc <- n + 1L - pos
  frames <- list()
  for (al in c("WT", "Mutant")) {
    ca <- if (al == "WT") wt else mut; oa <- if (al == "WT") mut else wt
    f <- .dc_search(seq_wt, pos, ca, oa, max_mm, enz, end3)
    if (!is.null(f)) { f$Dir <- "F"; f$Allele <- al; frames[[length(frames) + 1L]] <- f }
    r <- .dc_search(rcseq, prc, .dc_comp1(ca), .dc_comp1(oa), max_mm, enz, end3)
    if (!is.null(r)) { r <- r[r$nmm > 0L, , drop = FALSE]; if (nrow(r)) { r$Dir <- "R"; r$Allele <- al; frames[[length(frames) + 1L]] <- r } }   # a site without change needs no primer: listed once (F)
  }
  empty <- data.frame()
  if (!length(frames)) return(list(table = empty, n = n, pos = pos, wt = wt, mut = mut, checked = nrow(enz), dropped = 0L, amp = c(amp_from, amp_to)))
  cand <- do.call(rbind, frames); out <- vector("list", nrow(cand)); dropped <- 0L
  for (i in seq_len(nrow(cand))) {
    cr <- cand[i, ]; erow <- enz[enz$Enzyme == cr$Enzyme, , drop = FALSE]
    fwd <- cr$Dir == "F"; fs <- if (fwd) seq_wt else rcseq; p <- if (fwd) pos else prc
    cp <- .dc_ints(cr$ChPos); cb <- .dc_chrs(cr$ChBase)
    mf <- strsplit(fs, "")[[1]]; tpl_b <- mf[cp]; mf[cp] <- cb
    caps <- cr$nmm == 0L
    Lp <- NA_integer_; prim <- tprim <- NA_character_; tmv <- NA_real_
    if (!caps) {                                                                       # primer length: Tm closest to the optimum
      reach <- p - min(cp)
      lo <- max(reach, min(len_range[1], p - 1L)); hi <- min(len_range[2], p - 1L)
      if (hi < lo) { dropped <- dropped + 1L; next }
      L <- lo:hi
      pr <- vapply(L, function(l) paste(mf[(p - l):(p - 1L)], collapse = ""), "")
      tms <- vapply(pr, function(s) .pr_tm1(s, prm), 0)
      j <- which.min(abs(tms - prm$tm_opt) + 0.2 * abs(L - prm$len_opt)); Lp <- L[j]; prim <- pr[j]; tmv <- unname(tms[j])
      tprim <- paste(strsplit(fs, "")[[1]][(p - Lp):(p - 1L)], collapse = "")
    }
    # forward coordinates of the changes and of the amplicon
    if (caps) { fpos <- integer(); fb <- character(); a1 <- amp_from; a2 <- amp_to }
    else if (fwd) { fpos <- cp; fb <- cb; a1 <- pos - Lp; a2 <- amp_to }
    else { fpos <- n + 1L - cp; fb <- .dc_comp1(cb); a1 <- amp_from; a2 <- pos + Lp }
    if (a1 < 1L || a2 > n || a1 >= pos || a2 <= pos) { if (!caps) { dropped <- dropped + 1L; next } }
    if (!caps && !fwd && a1 > pos - 1L) { dropped <- dropped + 1L; next }
    sw <- strsplit(seq_wt, "")[[1]]; sw[fpos] <- fb
    amp <- function(allele) { x <- sw; x[pos] <- allele; paste(x[a1:a2], collapse = "") }
    aw <- amp(wt); am <- amp(mut)
    cw <- dc_cuts(aw, erow); cm <- dc_cuts(am, erow)
    if (identical(cw, cm)) { dropped <- dropped + 1L; next }                           # the alleles must be cut differently
    len <- a2 - a1 + 1L; fw <- dc_fragments(len, cw); fm <- dc_fragments(len, cm)
    common <- length(intersect(cw, cm))
    notes <- character()
    d <- if (length(cp)) p - cp else integer()
    if (any(d == 1L)) notes <- c(notes, "change at the last base (3' end)")
    small <- min(c(fw, fm)[c(fw, fm) > 0L]); if (small < 15L) notes <- c(notes, sprintf("a fragment of %d bp is hard to see", small))
    if (common > 0L) notes <- c(notes, sprintf("%d other site(s) in the amplicon (cut in both alleles)", common))
    if (erow$CutSource == "estimated") notes <- c(notes, "cut position estimated: fragment sizes may be a few bp off")
    after <- paste(strsplit(fs, "")[[1]][min(p + 1L, n):min(p + 12L, n)], collapse = "")
    if (p == n) after <- ""
    out[[i]] <- data.frame(
      Type = if (caps) "CAPS" else "dCAPS", Category = if (caps) cr$Allele else paste0(cr$Allele, " (", if (fwd) "forward" else "reverse", " primer)"),
      Allele = cr$Allele, Dir = if (caps) "-" else cr$Dir, Enzyme = cr$Enzyme, Aliases = erow$Aliases, Site = erow$Site, CutSource = erow$CutSource, Mismatches = cr$nmm,
      Change = if (caps) "-" else paste(sprintf("%s>%s (-%d)", tpl_b, cb, d), collapse = ", "),
      Primer = prim, PrimerTpl = tprim, PrimerTm = round(tmv, 1), PrimerLen = Lp,
      PStart = if (caps) NA_integer_ else if (fwd) pos - Lp else pos + 1L, PEnd = if (caps) NA_integer_ else if (fwd) pos - 1L else pos + Lp,
      After = after, CutBase = if (fwd) .dc_al(cr$Allele, wt, mut) else .dc_comp1(.dc_al(cr$Allele, wt, mut)),
      OthBase = if (fwd) .dc_al(if (cr$Allele == "WT") "Mutant" else "WT", wt, mut) else .dc_comp1(.dc_al(if (cr$Allele == "WT") "Mutant" else "WT", wt, mut)),
      SiteStart = cr$Start, SiteLen = nchar(cr$Pattern), SiteOrient = cr$Orient, FrameStart = if (caps) NA_integer_ else p - Lp,
      AmpFrom = a1, AmpTo = a2, Amplicon = len, ChFPos = paste(fpos, collapse = ","), ChFBase = paste(fb, collapse = ","),
      CutsWT = length(cw), CutsMut = length(cm),
      FragWT = paste(sort(fw, decreasing = TRUE), collapse = " + "), FragMut = paste(sort(fm, decreasing = TRUE), collapse = " + "),
      Common = common, End3 = any(d == 1L), Notes = paste(notes, collapse = "; "), stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, out[!vapply(out, is.null, NA)])
  if (is.null(tab)) return(list(table = empty, n = n, pos = pos, wt = wt, mut = mut, checked = nrow(enz), dropped = dropped, amp = c(amp_from, amp_to)))
  # best design per enzyme and category: fewest changes, then not at the 3' end, then the fewest other sites
  tab <- tab[order(tab$Mismatches, tab$End3, tab$Common, -nchar(tab$Site), tab$Enzyme), , drop = FALSE]
  tab <- tab[!duplicated(paste(tab$Enzyme, tab$Category)), , drop = FALSE]
  cat_order <- c("WT", "Mutant", "WT (forward primer)", "WT (reverse primer)", "Mutant (forward primer)", "Mutant (reverse primer)")
  tab <- tab[order(match(tab$Category, cat_order), tab$Mismatches, tab$End3, tab$Common, tab$Enzyme), , drop = FALSE]
  rownames(tab) <- NULL
  list(table = tab, n = n, pos = pos, wt = wt, mut = mut, checked = nrow(enz), dropped = dropped, amp = c(amp_from, amp_to))
}
.dc_al <- function(allele, wt, mut) if (allele == "WT") wt else mut

# ---- the product of a design -----------------------------------------------------------------------------------------
# row: one row of dc_design()$table. Returns the sequence of the whole template with the allele and the primer changes,
# and the amplicon cut out of it.
dc_product <- function(seq, pos, wt, mut, row, allele = c("WT", "Mutant")) {
  allele <- match.arg(allele); b <- strsplit(.pr_clean(seq), "")[[1]]
  fp <- .dc_ints(row$ChFPos); fb <- .dc_chrs(row$ChFBase); if (length(fp)) b[fp] <- fb
  b[pos] <- if (allele == "WT") wt else mut
  list(full = paste(b, collapse = ""), amp = paste(b[row$AmpFrom:row$AmpTo], collapse = ""), from = row$AmpFrom)
}
# sites (and cut positions) of the enzyme of the row in the amplicon of one allele, in the coordinates of the template
dc_row_sites <- function(seq, pos, wt, mut, row, allele = c("WT", "Mutant")) {
  pr <- dc_product(seq, pos, wt, mut, row, allele)
  s <- dc_sites(pr$amp, dc_enzymes[dc_enzymes$Enzyme == row$Enzyme, , drop = FALSE])
  if (nrow(s)) { o <- pr$from - 1L; s$Start <- s$Start + o; s$End <- s$End + o; s$CutTop <- s$CutTop + o; s$CutBot <- s$CutBot + o }
  s
}
# the bands of a genotype: size and share of the DNA of the lane (heterozygote: half of the DNA comes from each allele)
dc_genotype_bands <- function(fw, fm, amp) {
  one <- function(f, w) data.frame(size = f, share = w * f / amp)
  agg <- function(d) { d <- aggregate(share ~ size, d, sum); d[order(-d$size), , drop = FALSE] }
  list(uncut = data.frame(size = amp, share = 1),
       wt = agg(one(fw, 1)), het = agg(rbind(one(fw, 0.5), one(fm, 0.5))), mut = agg(one(fm, 1)))
}

# Find in the sequence map: a position ("250"), a range ("250-300") or a sequence (IUPAC letters, both strands).
# Returns data.frame(start, end, strand) ("" for a position or range, "+" / "-" for a sequence).
dc_find_motif <- function(seq, query) {
  q <- gsub("\\s", "", .pr_nz(query, "")); n <- nchar(seq); none <- data.frame(start = integer(), end = integer(), strand = character())
  if (!nzchar(q)) return(none)
  if (grepl("^[0-9]+$", q)) { p <- as.integer(q); if (p < 1L || p > n) stop("Position ", p, " is outside the sequence (1-", n, ")."); return(data.frame(start = p, end = p, strand = "")) }
  if (grepl("^[0-9]+[-:.]+[0-9]+$", q)) {
    v <- as.integer(strsplit(q, "[-:.]+")[[1]]); a <- max(1L, min(v)); z <- min(n, max(v))
    if (a > n) stop("The range is outside the sequence (1-", n, ")."); return(data.frame(start = a, end = z, strand = ""))
  }
  q <- toupper(gsub("U", "T", q)); if (grepl("[^ACGTRYSWKMBDHVN]", q)) stop("Find: type a sequence (A, C, G, T, IUPAC letters), a position or a range like 250-300.")
  hit <- function(pat, strand) {
    m <- gregexpr(paste0("(?=(", pat, "))"), toupper(seq), perl = TRUE)[[1]]
    if (m[1] < 0) return(none)
    data.frame(start = as.integer(m), end = as.integer(m) + nchar(q) - 1L, strand = strand)
  }
  cls <- c(A = "A", C = "C", G = "G", T = "T", R = "[AG]", Y = "[CT]", S = "[CG]", W = "[AT]", K = "[GT]", M = "[AC]", B = "[CGT]", D = "[AGT]", H = "[ACT]", V = "[ACG]", N = ".")
  pat <- function(x) paste(unname(cls[strsplit(x, "")[[1]]]), collapse = "")
  r <- hit(pat(q), "+"); rq <- .pr_rc(q)
  if (rq != q) r <- rbind(r, hit(pat(rq), "-"))
  r[order(r$start), , drop = FALSE]
}
