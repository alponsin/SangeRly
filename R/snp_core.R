# SangeRly - SNP genotyping primers: ARMS-PCR and KASP (no Shiny).
#
# ARMS (amplification-refractory mutation system, allele-specific PCR):
#   tetra  = one tube, four primers (Ye et al. 2001): two outer primers (OF, OR) give a control band; two inner allele-specific
#            primers (FI, RI, facing each other, 3' base on the SNP) give one band per allele. The two allele bands must
#            differ in size from each other and from the control band, so the SNP is NOT in the middle of the outer product.
#   two    = two tubes: one allele-specific primer per allele + one common primer (+ optionally the same outer pair as control).
# KASP (competitive allele-specific PCR): two allele-specific forward primers (3' base = allele, tails FAM / HEX) and one common
#   reverse primer; the product is short (50-120 bp). The tails are not part of the Tm.
# A deliberate extra mismatch in the allele-specific primer (3rd base from the 3' end, or 2nd) is added for ARMS when asked for:
#   it makes the primer more specific. The base chosen follows the usual rule (a weak 3' mismatch gets a strong extra mismatch and the
#   other way round); it is a starting point and has to be tested.
# Tm and dimers are the internal estimates of primer_core.R.
#
# Needs primer_core.R (pr_tm, .pr_dimer, .pr_hairpin, .pr_rc, .pr_gc).

.sn_comp <- c(A = "T", C = "G", G = "C", T = "A")
.sn_purine <- c(A = TRUE, G = TRUE, C = FALSE, T = FALSE)
.sn_rc1 <- function(s) paste(rev(.sn_comp[strsplit(s, "")[[1]]]), collapse = "")
.sn_or <- function(a, b) if (is.null(a) || (length(a) == 1L && is.na(a))) b else a

SN_TAIL_FAM <- "GAAGGTGACCAAGTTCATGCT"
SN_TAIL_HEX <- "GAAGGTCGGAGTCAACGGATT"

snp_params <- function(...) {
  p <- list(asp_len = c(16L, 30L), asp_tm = c(58, 64), asp_opt = 61,              # allele-specific primers
            out_len = c(18L, 26L), out_tm = c(58, 63), out_opt = 60,              # outer / common primers
            gc = c(35, 65), tm_diff = 3,                                          # GC % of a primer, largest Tm difference inside the set
            inner_min = 100L, inner_max = 500L, outer_min = 300L, outer_max = 900L,
            min_diff = 100L,                                                       # smallest size difference between two bands (tetra ARMS)
            mm = "auto",                                                          # deliberate extra mismatch: auto | none | 2 | 3 (position from the 3' end)
            amp_min = 50L, amp_max = 120L,                                        # KASP product
            max_hits = 1L, n_out = 6L, top_each = 6L, top_outer = 60L, prm = NULL)
  a <- list(...); for (k in names(a)) p[[k]] <- a[[k]]
  if (is.null(p$prm)) p$prm <- pr_params()
  p
}

# ---- the SNP -----------------------------------------------------------------------------------------------------------
snp_context <- function(seq, pos, wt, mut) {
  seq <- .pr_clean(seq); n <- nchar(seq); pos <- as.integer(pos); wt <- toupper(wt); mut <- toupper(mut)
  if (is.na(pos) || pos < 1L || pos > n) stop("The SNP position is outside the sequence.")
  if (!wt %in% names(.sn_comp) || !mut %in% names(.sn_comp) || wt == mut) stop("The two alleles must be two different bases (A, C, G or T).")
  b <- strsplit(seq, "")[[1]]; b[pos] <- wt
  list(seq = paste(b, collapse = ""), n = n, pos = pos, wt = wt, mut = mut)
}
.sn_with <- function(cx, allele) { b <- strsplit(cx$seq, "")[[1]]; b[cx$pos] <- allele; paste(b, collapse = "") }

# ---- allele-specific primer ------------------------------------------------------------------------------------------
# strand "F": 3' base on the SNP, primer = bases pos-len+1 .. pos of the sequence with the allele at pos.
# strand "R": primer is the reverse complement of bases pos .. pos+len-1.  mm_pos: position of the extra mismatch counted from the 3' end (2 or 3) or 0.
.sn_mm_base <- function(p_end, other, pos_from3, orig, strand) {
  # q: the base the primer sits opposite at the terminal position, on the other allele
  q <- if (strand == "F") .sn_comp[[other]] else other
  term_strong <- .sn_purine[[p_end]] == .sn_purine[[q]] && p_end != q            # purine/purine or pyrimidine/pyrimidine mismatch
  q2 <- .sn_comp[[orig]]                                                         # template base opposite the extra position
  cand <- setdiff(names(.sn_comp), orig)
  strong <- cand[vapply(cand, function(x) .sn_purine[[x]] == .sn_purine[[q2]] && x != q2, NA)]
  weak <- setdiff(cand, strong)
  pick <- if (term_strong) weak else strong
  if (!length(pick)) pick <- cand
  # among the possible bases prefer one that keeps the GC content moderate: A or T when the primer is GC rich handled by caller
  pick
}
snp_asp <- function(cx, allele, strand, len, mm_pos = 0L) {
  other <- if (allele == cx$wt) cx$mut else cx$wt
  full <- .sn_with(cx, allele)
  if (strand == "F") {
    s0 <- cx$pos - len + 1L; if (s0 < 1L) return(NULL)
    sq <- substr(full, s0, cx$pos); st <- s0; en <- cx$pos; p_end <- allele
  } else {
    e0 <- cx$pos + len - 1L; if (e0 > cx$n) return(NULL)
    sq <- .sn_rc1(substr(full, cx$pos, e0)); st <- cx$pos; en <- e0; p_end <- .sn_comp[[allele]]
  }
  mmv <- ""
  out <- list(seq = sq, start = st, end = en, strand = strand, allele = allele, len = len, mm_pos = 0L, mm_base = "")
  if (mm_pos >= 2L && nchar(sq) > mm_pos + 4L) {
    ix <- nchar(sq) - mm_pos + 1L; orig <- substr(sq, ix, ix)
    pk <- .sn_mm_base(p_end, other, mm_pos, orig, strand)
    gcrich <- .pr_gc(sq) > 55
    pk <- if (gcrich) c(intersect(pk, c("A", "T")), setdiff(pk, c("A", "T"))) else pk       # a GC rich primer: use A / T when possible
    b <- strsplit(sq, "")[[1]]; b[ix] <- pk[1]; out$seq <- paste(b, collapse = ""); out$mm_pos <- as.integer(mm_pos); out$mm_base <- pk[1]
    out$mm_from <- orig
  }
  out
}

# ---- single primer score (lower = better) ----------------------------------------------------------------------------------
snp_pscore <- function(s, tm_opt, tm_rng, gc_rng, prm) {
  tm <- unname(pr_tm(s, prm)["mean"]); gc <- .pr_gc(s); n <- nchar(s)
  hp <- .pr_hairpin(s); sd <- .pr_dimer(s, s)
  pen <- abs(tm - tm_opt)
  if (tm < tm_rng[1] || tm > tm_rng[2]) pen <- pen + 20
  if (gc < gc_rng[1] || gc > gc_rng[2]) pen <- pen + 6
  if (hp$any < prm$hp_min) pen <- pen + 3 * (prm$hp_min - hp$any)
  if (hp$end < prm$hp_min - 0.5) pen <- pen + 2 * (prm$hp_min - 0.5 - hp$end)
  if (sd$any < prm$sd_min) pen <- pen + 2 * (prm$sd_min - sd$any)
  if (sd$end < prm$sd3_min) pen <- pen + 3 * (prm$sd3_min - sd$end)
  if (grepl("(A{5,}|C{5,}|G{5,}|T{5,})", s)) pen <- pen + 5
  last5 <- substr(s, n - 4L, n); if (sum(strsplit(last5, "")[[1]] %in% c("G", "C")) > 3L) pen <- pen + 3
  c(score = pen, tm = tm, gc = gc)
}
.sn_sc <- function(s, tm_opt, tm_rng, gc_rng, prm) { v <- snp_pscore(s, tm_opt, tm_rng, gc_rng, prm); v }

# how often the 3' end (last 10 bases) of a primer occurs in the template (both strands): 1 = only its own site
.sn_hits3 <- function(primer, seq) {
  n <- nchar(primer); e <- substr(primer, n - 9L, n)
  a <- gregexpr(e, seq, fixed = TRUE)[[1]]; b <- gregexpr(.sn_rc1(e), seq, fixed = TRUE)[[1]]
  sum(a > 0) + sum(b > 0)
}

# ---- candidates of the allele-specific primers ---------------------------------------------------------------------------
.sn_asp_cands <- function(cx, allele, strand, sp, mm) {
  prm <- sp$prm; out <- list()
  mmp <- if (identical(mm, "none")) 0L else if (identical(mm, "auto")) 3L else as.integer(mm)
  for (L in sp$asp_len[1]:sp$asp_len[2]) {
    a <- snp_asp(cx, allele, strand, L, mmp); if (is.null(a) || grepl("[^ACGT]", a$seq)) next
    v <- snp_pscore(a$seq, sp$asp_opt, sp$asp_tm, sp$gc, prm)
    a$score <- v[["score"]]; a$tm <- v[["tm"]]; a$gc <- v[["gc"]]; out[[length(out) + 1L]] <- a
  }
  out
}
.sn_plain_cands <- function(cx, strand, from, to, sp, tm_opt, tm_rng, lens, top, tpl = cx$seq) {
  # primers on the sequence (no SNP at their 3' end): strand F: start in [from..to-L+1]; R: ends inside; coordinates on the top strand
  out <- list(); n <- cx$n
  for (L in lens[1]:lens[2]) {
    st <- seq.int(max(1L, from), min(n - L + 1L, to - L + 1L)); if (!length(st)) next
    for (s0 in st) {
      sub <- substr(tpl, s0, s0 + L - 1L); if (grepl("[^ACGT]", sub)) next
      sq <- if (strand == "F") sub else .sn_rc1(sub)
      # the 3' end of a plain primer: G/C clamp (1-2 of the last 2 bases), not 4+ in the last 5
      v <- snp_pscore(sq, tm_opt, tm_rng, sp$gc, sp$prm)
      if (v[["score"]] >= 20) next
      out[[length(out) + 1L]] <- list(seq = sq, start = s0, end = s0 + L - 1L, strand = strand, len = L, score = v[["score"]], tm = v[["tm"]], gc = v[["gc"]])
    }
  }
  if (!length(out)) return(out)
  o <- order(vapply(out, function(x) x$score, 0))
  st <- vapply(out, function(x) x$start, 0L)[o]; keep <- !duplicated(st %/% 6L)         # the best primer of every 6 bp of start positions: the sizes of the products can vary
  o <- o[keep]; out[o[seq_len(min(top, length(o)))]]
}

.sn_pair_pen <- function(a, b, prm) {
  d <- .pr_dimer(a, b); pen <- 0
  if (d$any < prm$sd_min) pen <- pen + (prm$sd_min - d$any)
  if (d$end < prm$sd3_min) pen <- pen + 2 * (prm$sd3_min - d$end)
  c(pen = pen, any = d$any, end = d$end)
}

# ---- tetra-primer ARMS -----------------------------------------------------------------------------------------------
snp_arms_tetra <- function(cx, sp = snp_params(), progress = NULL) {
  prm <- sp$prm; mm <- sp$mm; res <- list()
  for (assign in c("wt_F", "mut_F")) {
    aF <- if (assign == "wt_F") cx$wt else cx$mut; aR <- if (assign == "wt_F") cx$mut else cx$wt
    FI <- .sn_asp_cands(cx, aF, "F", sp, mm); RI <- .sn_asp_cands(cx, aR, "R", sp, mm)
    if (!length(FI) || !length(RI)) next
    FI <- FI[order(vapply(FI, function(x) x$score, 0))]; RI <- RI[order(vapply(RI, function(x) x$score, 0))]
    FI <- FI[seq_len(min(sp$top_each, length(FI)))]; RI <- RI[seq_len(min(sp$top_each, length(RI)))]
    OF <- .sn_plain_cands(cx, "F", max(1L, cx$pos - sp$outer_max), cx$pos - 12L - 18L, sp, sp$out_opt, sp$out_tm, sp$out_len, sp$top_outer)
    OR <- .sn_plain_cands(cx, "R", cx$pos + 12L + 18L, min(cx$n, cx$pos + sp$outer_max), sp, sp$out_opt, sp$out_tm, sp$out_len, sp$top_outer)
    if (!length(OF) || !length(OR)) next
    g <- expand.grid(i = seq_along(FI), j = seq_along(RI), k = seq_along(OF), l = seq_along(OR), KEEP.OUT.ATTRS = FALSE)
    fs <- vapply(FI, function(x) x$start, 0L); re <- vapply(RI, function(x) x$end, 0L)
    ofs <- vapply(OF, function(x) x$start, 0L); ore <- vapply(OR, function(x) x$end, 0L)
    A <- ore[g$l] - fs[g$i] + 1L; B <- re[g$j] - ofs[g$k] + 1L; C <- ore[g$l] - ofs[g$k] + 1L        # A: FI + OR (allele aF), B: OF + RI (allele aR), C: OF + OR (control)
    ok <- A >= sp$inner_min & A <= sp$inner_max & B >= sp$inner_min & B <= sp$inner_max & C >= sp$outer_min & C <= sp$outer_max &
          abs(A - B) >= sp$min_diff & abs(C - A) >= sp$min_diff & abs(C - B) >= sp$min_diff
    g <- g[ok, , drop = FALSE]; A <- A[ok]; B <- B[ok]; C <- C[ok]
    if (!nrow(g)) next
    sc <- vapply(FI, function(x) x$score, 0)[g$i] + vapply(RI, function(x) x$score, 0)[g$j] +
          vapply(OF, function(x) x$score, 0)[g$k] + vapply(OR, function(x) x$score, 0)[g$l]
    tms <- cbind(vapply(FI, function(x) x$tm, 0)[g$i], vapply(RI, function(x) x$tm, 0)[g$j], vapply(OF, function(x) x$tm, 0)[g$k], vapply(OR, function(x) x$tm, 0)[g$l])
    spread <- apply(tms, 1, function(r) max(r) - min(r))
    sc <- sc + 3 * pmax(0, spread - sp$tm_diff) + 0.5 * spread
    # bands of similar brightness: the inner products should not differ too much in length; a gap of >= 2 x min_diff to each other is comfortable
    sc <- sc + 0.02 * abs(A - B)
    o <- order(sc); o <- o[seq_len(min(60L, length(o)))]
    for (ii in o) {
      pf <- FI[[g$i[ii]]]; pr <- RI[[g$j[ii]]]; of <- OF[[g$k[ii]]]; orr <- OR[[g$l[ii]]]
      seqs <- c(FI = pf$seq, RI = pr$seq, OF = of$seq, OR = orr$seq)
      pen <- 0; worst_any <- 0; worst_end <- 0
      nm <- names(seqs)
      for (x in seq_along(seqs)) for (y in x:length(seqs)) {
        d <- .sn_pair_pen(seqs[[x]], seqs[[y]], prm); pen <- pen + d[["pen"]]
        worst_any <- min(worst_any, d[["any"]]); worst_end <- min(worst_end, d[["end"]])
      }
      res[[length(res) + 1L]] <- list(assign = assign, FI = pf, RI = pr, OF = of, OR = orr, sizeA = A[ii], sizeB = B[ii], sizeC = C[ii],
                                      aF = aF, aR = aR, score = sc[ii] + 2 * pen, dimer_any = worst_any, dimer_end = worst_end,
                                      tm_spread = spread[ii])
    }
  }
  if (!length(res)) return(NULL)
  res <- res[order(vapply(res, function(x) x$score, 0))]
  # unique by the four primers
  key <- vapply(res, function(x) paste(x$FI$seq, x$RI$seq, x$OF$seq, x$OR$seq), "")
  res <- res[!duplicated(key)]; res[seq_len(min(sp$n_out, length(res)))]
}

# one design -> table of the four primers
snp_arms_table <- function(d, id = "ARMS1", prm = pr_params()) {
  P <- list(list(n = "FI", p = d$FI, role = sprintf("Inner forward, allele %s", d$aF)), list(n = "RI", p = d$RI, role = sprintf("Inner reverse, allele %s", d$aR)),
            list(n = "OF", p = d$OF, role = "Outer forward"), list(n = "OR", p = d$OR, role = "Outer reverse"))
  data.frame(Name = sprintf("%s_%s", id, vapply(P, function(x) x$n, "")), Role = vapply(P, function(x) x$role, ""),
             Seq = vapply(P, function(x) x$p$seq, ""), Length = vapply(P, function(x) nchar(x$p$seq), 0L),
             Tm = round(vapply(P, function(x) x$p$tm, 0), 1), GC = round(vapply(P, function(x) x$p$gc, 0), 0),
             Start = vapply(P, function(x) x$p$start, 0L), End = vapply(P, function(x) x$p$end, 0L),
             Strand = c("+", "-", "+", "-"),
             Extra_mismatch = vapply(P, function(x) if (!is.null(x$p$mm_pos) && x$p$mm_pos > 0L) sprintf("%s>%s at -%d", x$p$mm_from, x$p$mm_base, x$p$mm_pos) else "", ""),
             stringsAsFactors = FALSE)
}
# gel lanes per genotype (tetra): the control band is always there; the allele band(s) depend on the genotype
snp_arms_lanes <- function(d, cx) {
  # band of allele aF = A (FI + OR); band of allele aR = B (OF + RI); control C
  bands <- function(has_F, has_R) {
    s <- c(d$sizeC, if (has_F) d$sizeA, if (has_R) d$sizeB); data.frame(size = s, share = c(1, rep(0.8, length(s) - 1L)))
  }
  gt <- function(a, b) paste0(a, "/", b)
  # homozygote for aF carries allele aF only (band A), homozygote for aR: band B
  list(list(title = paste0(d$aF, d$aF), sub = "homozygote", bands = bands(TRUE, FALSE)),
       list(title = paste0(d$aF, d$aR), sub = "heterozygote", bands = bands(TRUE, TRUE)),
       list(title = paste0(d$aR, d$aR), sub = "homozygote", bands = bands(FALSE, TRUE)),
       list(title = "NTC", sub = "no template", bands = data.frame(size = numeric(), share = numeric())))
}

# ---- ARMS with two allele-specific primers + a common primer (two tubes) ----------------------------------------------------
snp_arms_two <- function(cx, sp = snp_params(), strand = c("F", "R")) {
  strand <- match.arg(strand); prm <- sp$prm; mm <- sp$mm
  W <- .sn_asp_cands(cx, cx$wt, strand, sp, mm); M <- .sn_asp_cands(cx, cx$mut, strand, sp, mm)
  if (!length(W) || !length(M)) return(NULL)
  # common primer on the other side, size window inner_min..inner_max (product = ASP start .. common end)
  from <- if (strand == "F") cx$pos + 10L + 18L else max(1L, cx$pos - sp$inner_max)
  to <- if (strand == "F") min(cx$n, cx$pos + sp$inner_max) else cx$pos - 10L - 18L
  CP <- .sn_plain_cands(cx, if (strand == "F") "R" else "F", from, to, sp, sp$out_opt, sp$out_tm, sp$out_len, sp$top_outer)
  if (!length(CP)) return(NULL)
  rows <- list()
  for (w in W) for (m in M) for (cp in CP) {
    sz <- function(a) if (strand == "F") cp$end - a$start + 1L else a$end - cp$start + 1L
    s1 <- sz(w); if (s1 < sp$inner_min || s1 > sp$inner_max) next
    tms <- c(w$tm, m$tm, cp$tm); spread <- max(tms) - min(tms)
    sc <- w$score + m$score + cp$score + 3 * max(0, spread - sp$tm_diff) + 0.5 * spread
    rows[[length(rows) + 1L]] <- list(W = w, M = m, C = cp, size = s1, score = sc, tm_spread = spread, strand = strand)
  }
  if (!length(rows)) return(NULL)
  rows <- rows[order(vapply(rows, function(x) x$score, 0))][seq_len(min(40L, length(rows)))]
  for (i in seq_along(rows)) {
    r <- rows[[i]]; s <- c(r$W$seq, r$M$seq, r$C$seq); pen <- 0; wa <- 0; we <- 0
    for (x in 1:3) for (y in x:3) { d <- .sn_pair_pen(s[x], s[y], prm); pen <- pen + d[["pen"]]; wa <- min(wa, d[["any"]]); we <- min(we, d[["end"]]) }
    rows[[i]]$score <- r$score + 2 * pen; rows[[i]]$dimer_any <- wa; rows[[i]]$dimer_end <- we
  }
  rows <- rows[order(vapply(rows, function(x) x$score, 0))]
  key <- vapply(rows, function(x) paste(x$W$seq, x$M$seq, x$C$seq), ""); rows <- rows[!duplicated(key)]
  rows[seq_len(min(sp$n_out, length(rows)))]
}
snp_two_table <- function(d, id = "ARMS1", cx) {
  P <- list(list(n = sprintf("%s", cx$wt), p = d$W, role = sprintf("Allele-specific, allele %s (wild type)", cx$wt)),
            list(n = sprintf("%s", cx$mut), p = d$M, role = sprintf("Allele-specific, allele %s (mutant)", cx$mut)),
            list(n = "common", p = d$C, role = "Common primer"))
  data.frame(Name = c(sprintf("%s_%s", id, c(cx$wt, cx$mut)), sprintf("%s_common", id)), Role = vapply(P, function(x) x$role, ""),
             Seq = vapply(P, function(x) x$p$seq, ""), Length = vapply(P, function(x) nchar(x$p$seq), 0L),
             Tm = round(vapply(P, function(x) x$p$tm, 0), 1), GC = round(vapply(P, function(x) x$p$gc, 0), 0),
             Start = vapply(P, function(x) x$p$start, 0L), End = vapply(P, function(x) x$p$end, 0L),
             Strand = c(rep(if (d$strand == "F") "+" else "-", 2L), if (d$strand == "F") "-" else "+"),
             Extra_mismatch = vapply(P, function(x) if (!is.null(x$p$mm_pos) && x$p$mm_pos > 0L) sprintf("%s>%s at -%d", x$p$mm_from, x$p$mm_base, x$p$mm_pos) else "", ""),
             stringsAsFactors = FALSE)
}

# ---- KASP ----------------------------------------------------------------------------------------------------------------
snp_kasp <- function(cx, sp = snp_params(), tails = c(FAM = SN_TAIL_FAM, HEX = SN_TAIL_HEX), strand = c("both", "F", "R"), mm = "none") {
  strand <- match.arg(strand); prm <- sp$prm
  sp$mm <- mm; rows <- list()
  for (st in if (strand == "both") c("F", "R") else strand) {
    W <- .sn_asp_cands(cx, cx$wt, st, sp, mm); M <- .sn_asp_cands(cx, cx$mut, st, sp, mm)
    if (!length(W) || !length(M)) next
    from <- if (st == "F") cx$pos + 18L else max(1L, cx$pos - sp$amp_max)
    to <- if (st == "F") min(cx$n, cx$pos + sp$amp_max) else cx$pos - 18L
    CP <- .sn_plain_cands(cx, if (st == "F") "R" else "F", from, to, sp, sp$out_opt, sp$out_tm, sp$out_len, sp$top_outer)
    for (w in W) {
      for (cp in CP) {
        sz <- if (st == "F") cp$end - w$start + 1L else w$end - cp$start + 1L
        if (sz < sp$amp_min || sz > sp$amp_max) next
        # allele-specific primers of the two alleles: closest Tm first
        mt <- M[[which.min(vapply(M, function(a) abs(a$tm - w$tm) + abs(a$len - w$len) * 0.01, 0))]]
        tms <- c(w$tm, mt$tm, cp$tm); spread <- max(tms) - min(tms)
        sc <- w$score + mt$score + cp$score + 3 * max(0, spread - sp$tm_diff) + 0.5 * spread
        rows[[length(rows) + 1L]] <- list(W = w, M = mt, C = cp, size = sz, score = sc, tm_spread = spread, strand = st)
      }
    }
  }
  if (!length(rows)) return(NULL)
  rows <- rows[order(vapply(rows, function(x) x$score, 0))][seq_len(min(40L, length(rows)))]
  for (i in seq_along(rows)) {
    r <- rows[[i]]; s <- c(r$W$seq, r$M$seq, r$C$seq); pen <- 0; wa <- 0; we <- 0
    for (x in 1:3) for (y in x:3) { d <- .sn_pair_pen(s[x], s[y], prm); pen <- pen + d[["pen"]]; wa <- min(wa, d[["any"]]); we <- min(we, d[["end"]]) }
    h <- max(.sn_hits3(r$W$seq, cx$seq), .sn_hits3(r$M$seq, cx$seq), .sn_hits3(r$C$seq, cx$seq))
    rows[[i]]$hits <- h; rows[[i]]$score <- r$score + 2 * pen + 4 * max(0, h - 1); rows[[i]]$dimer_any <- wa; rows[[i]]$dimer_end <- we
    # a G/C at the 3' end of the common primer is good; a 3' end with 4 G/C of the last 5 is penalised in snp_pscore already
  }
  rows <- rows[order(vapply(rows, function(x) x$score, 0))]
  key <- vapply(rows, function(x) paste(x$W$seq, x$M$seq, x$C$seq), ""); rows <- rows[!duplicated(key)]
  out <- rows[seq_len(min(sp$n_out, length(rows)))]
  for (i in seq_along(out)) out[[i]]$tails <- tails
  out
}
snp_kasp_table <- function(d, id = "KASP1", cx) {
  fam <- d$tails[["FAM"]]; hex <- d$tails[["HEX"]]
  # the wild-type allele gets the FAM tail, the mutant the HEX tail
  df <- data.frame(
    Name = c(sprintf("%s_%s_FAM", id, cx$wt), sprintf("%s_%s_HEX", id, cx$mut), sprintf("%s_common", id)),
    Role = c(sprintf("Allele-specific, allele %s (FAM tail)", cx$wt), sprintf("Allele-specific, allele %s (HEX tail)", cx$mut), "Common primer"),
    Seq_specific = c(d$W$seq, d$M$seq, d$C$seq),
    Seq_ordered = c(paste0(fam, d$W$seq), paste0(hex, d$M$seq), d$C$seq),
    Length = c(nchar(d$W$seq), nchar(d$M$seq), nchar(d$C$seq)),
    Tm = round(c(d$W$tm, d$M$tm, d$C$tm), 1), GC = round(c(d$W$gc, d$M$gc, d$C$gc), 0),
    Start = c(d$W$start, d$M$start, d$C$start), End = c(d$W$end, d$M$end, d$C$end),
    Strand = if (d$strand == "F") c("+", "+", "-") else c("-", "-", "+"),
    stringsAsFactors = FALSE)
  df
}

# ---- examples ----------------------------------------------------------------------------------------------------------------
# A synthetic 600 bp sequence (not a real gene) with a C/T SNP at 300
snp_example_seq <- function() {
  set.seed(7)
  b <- sample(c("A", "C", "G", "T"), 600, TRUE, prob = c(0.25, 0.25, 0.25, 0.25))
  b[300] <- "C"; paste(b, collapse = "")
}

# ---- RFLP / CAPS / dCAPS with the primers designed too -----------------------------------------------------------------------------
# For the best flanking pairs (plain primers on both sides of the SNP, product prod[1]-prod[2] bp) the enzymes are looked for with dc_design():
#   CAPS  : the SNP itself changes a site: both primers are ordinary primers;
#   dCAPS : the primer next to the SNP is replaced by a primer with 1-3 deliberate mismatches (the other primer stays the ordinary one).
# gap = smallest size difference between a band of one allele and a band of the other allele (the bands both alleles share are not counted).
.sn_gap <- function(fw, fm) {
  uw <- setdiff(fw, fm); um <- setdiff(fm, fw)
  if (!length(uw) || !length(um)) return(Inf)
  min(abs(outer(uw, um, "-")))
}
snp_rflp_design <- function(cx, enz, sp = snp_params(), mm = 1L, end3 = FALSE, prod = c(150L, 600L), n_pairs = 8L, n_out = 60L, min_gap = 25L) {
  prm <- sp$prm
  Fp <- .sn_plain_cands(cx, "F", max(1L, cx$pos - prod[2]), cx$pos - 30L, sp, sp$out_opt, sp$out_tm, sp$out_len, 40L)
  Rp <- .sn_plain_cands(cx, "R", cx$pos + 30L, min(cx$n, cx$pos + prod[2]), sp, sp$out_opt, sp$out_tm, sp$out_len, 40L)
  if (!length(Fp) || !length(Rp)) return(NULL)
  g <- expand.grid(i = seq_along(Fp), j = seq_along(Rp), KEEP.OUT.ATTRS = FALSE)
  fs <- vapply(Fp, function(x) x$start, 0L); re <- vapply(Rp, function(x) x$end, 0L)
  size <- re[g$j] - fs[g$i] + 1L; g <- g[size >= prod[1] & size <= prod[2], , drop = FALSE]; size <- size[size >= prod[1] & size <= prod[2]]
  if (!nrow(g)) return(NULL)
  tf <- vapply(Fp, function(x) x$tm, 0)[g$i]; tr <- vapply(Rp, function(x) x$tm, 0)[g$j]; dt <- abs(tf - tr)
  sc <- vapply(Fp, function(x) x$score, 0)[g$i] + vapply(Rp, function(x) x$score, 0)[g$j] + 3 * pmax(0, dt - sp$tm_diff) + 0.5 * dt
  # pairs: the best ones, but not all with the same forward primer
  o <- order(sc); pick <- integer(); usedF <- integer(); usedR <- integer()
  for (k in o) { if (length(pick) >= n_pairs) break
    if (sum(usedF == g$i[k]) >= 2L || sum(usedR == g$j[k]) >= 2L) next
    pick <- c(pick, k); usedF <- c(usedF, g$i[k]); usedR <- c(usedR, g$j[k]) }
  rows <- list()
  for (k in pick) {
    f <- Fp[[g$i[k]]]; r <- Rp[[g$j[k]]]
    d <- tryCatch(dc_design(cx$seq, cx$pos, cx$wt, cx$mut, max_mm = mm, enz = enz, prm = prm, amp_from = f$start, amp_to = r$end, sizes = TRUE, end3 = end3), error = function(e) NULL)
    if (is.null(d) || !nrow(d$table)) next
    tb <- d$table
    for (i in seq_len(nrow(tb))) {
      w <- tb[i, ]; fw <- .dc_frag_num(w$FragWT); fm <- .dc_frag_num(w$FragMut)
      dF <- identical(w$Type, "dCAPS") && identical(w$Dir, "F"); dR <- identical(w$Type, "dCAPS") && identical(w$Dir, "R")
      fseq <- if (dF) w$Primer else f$seq; rseq <- if (dR) w$Primer else r$seq
      ftm <- if (dF) w$PrimerTm else f$tm; rtm <- if (dR) w$PrimerTm else r$tm
      rows[[length(rows) + 1L]] <- data.frame(Type = w$Type, Enzyme = w$Enzyme, Site = w$Site, Cut = w$Category, Mismatches = w$Mismatches, Change = w$Change,
        Forward = fseq, Reverse = rseq, Fwd_Tm = round(ftm, 1), Rev_Tm = round(rtm, 1), Product = w$Amplicon, Frag_WT = w$FragWT, Frag_Mut = w$FragMut,
        Gap = if (is.finite(.sn_gap(fw, fm))) .sn_gap(fw, fm) else 9999L, Bands = max(length(fw), length(fm)), Pair_score = round(sc[k], 1), Plain_F = f$seq, Plain_R = r$seq, Notes = w$Notes, stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  out <- out[!duplicated(paste(out$Enzyme, out$Cut, out$Forward, out$Reverse)), , drop = FALSE]
  out <- out[order(out$Type != "CAPS", out$Gap < min_gap, out$Bands > 3L, out$Mismatches, -pmin(out$Gap, 200L), out$Pair_score), , drop = FALSE]
  out <- out[!duplicated(paste(out$Enzyme, out$Cut)), , drop = FALSE]                 # one design per enzyme and cut allele: the best pair
  out$Gap[out$Gap == 9999L] <- NA_integer_
  rownames(out) <- NULL; out[seq_len(min(n_out, nrow(out))), , drop = FALSE]
}
