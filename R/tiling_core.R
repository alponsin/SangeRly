# SangeRly - tiled amplicon scheme (PrimalScheme style) for a genome or a long region (no Shiny).
#
# The genome is covered by overlapping amplicons of about the same size. Neighbouring amplicons overlap, so they go into DIFFERENT
# pools (1, 2, 1, 2 ...; with 3 or more pools round-robin): the primers of one pool never amplify the product of a neighbour in a way
# that skips a stretch. A pool is a normal multiplex PCR: every primer of the pool is checked against the others (dimers).
# Steps: (1) walk along the reference: for amplicon i the left primer starts about `overlap` bp before the end of amplicon i-1, the right primer
#        gives the amplicon length wanted (+-tol); the best pair of primers by Tm, GC, hairpin, self-dimer and coverage of the other genomes;
#        (2) if a stretch cannot be covered, go back and take another pair for the previous amplicon (backtrack);
#        (3) check the dimers inside every pool and swap a primer for the next best when two of them pair.
# Other genomes of the same species (variants) are used to give every primer its coverage (% of the genomes where it binds: its 3' end
# of 12 bases matches exactly and at most 2 other mismatches); a primer that does not bind a part of the genomes is avoided.
# Primers are not degenerate (varVAMP and PrimalScheme v3 with a multiple alignment can do that). Tm and dimers are the internal estimates of primer_core.R.
#
# Needs primer_core.R (.pr_tm1, .pr_gc, .pr_rc, .pr_hairpin, .pr_dimer) and snp_core.R (snp_pscore).

tl_params <- function(...) {
  p <- list(amp_len = 400L, tol = 0.10, overlap = NA_integer_, n_pools = 2L, tm_opt = 65, tm_win = 2.5, len = c(22L, 30L), gc = c(35, 65),
            from = 1L, to = NA_integer_, avoid = integer(), first_slack = 60L, search = 30L, k_pairs = 4L, budget = 3000L,
            thr_any = -9, thr_3 = -6, repair_rounds = 3L, min_cov = 0.8, name = "scheme", prm = NULL)
  a <- list(...); for (k in names(a)) p[[k]] <- a[[k]]
  if (is.na(p$overlap)) p$overlap <- as.integer(round(0.1 * p$amp_len))
  if (is.null(p$prm)) p$prm <- pr_params()
  p
}

# ---- coverage of a primer in other genomes -------------------------------------------------------------------------------
# seg: the primer as it reads on the TOP strand; side "left" = the primer's 3' end is the right end of seg (left primer), "right" = the left end of seg
.tl_hit <- function(seg, g, left, k = 12L, max_mm = 2L) {
  L <- nchar(seg); if (L < k + 4L) return(FALSE)
  anchor <- if (left) substr(seg, L - k + 1L, L) else substr(seg, 1L, k)
  p <- regexpr(anchor, g, fixed = TRUE); if (p < 0L) return(FALSE)
  s <- if (left) p - (L - k) else p
  if (s < 1L || s + L - 1L > nchar(g)) return(FALSE)
  a <- strsplit(seg, "")[[1]]; b <- strsplit(substr(g, s, s + L - 1L), "")[[1]]
  sum(a != b) <= max_mm
}
tl_coverage <- function(seg, left, others) {
  if (!length(others)) return(1)
  mean(vapply(others, function(g) .tl_hit(seg, g, left), NA))
}

# ---- primer candidates -------------------------------------------------------------------------------------------------------
# One candidate per start position: the length (len range) whose Tm is closest to tm_opt. Cached in env (pos, side).
.tl_cand <- function(env, g, pos, left, tp, others) {
  key <- paste0(if (left) "L" else "R", pos)
  if (!is.null(env$c[[key]])) return(if (isFALSE(env$c[[key]])) NULL else env$c[[key]])
  n <- nchar(g); prm <- tp$prm; res <- FALSE
  best <- NULL
  for (L in tp$len[1]:tp$len[2]) {
    # left primer: top-strand segment starts at pos; right primer: the segment ends at pos
    st <- if (left) pos else pos - L + 1L; en <- st + L - 1L
    if (st < 1L || en > n) break
    seg <- substr(g, st, en); if (grepl("[^ACGT]", seg)) break
    tm <- .pr_tm1(if (left) seg else .pr_rc(seg), prm)
    d <- abs(tm - tp$tm_opt)
    if (is.null(best) || d < best$d) best <- list(d = d, st = st, en = en, seg = seg, tm = tm, L = L)
    if (tm > tp$tm_opt + 1) break
  }
  if (!is.null(best) && best$d <= tp$tm_win) {
    seq <- if (left) best$seg else .pr_rc(best$seg)
    ok <- !any(tp$avoid >= best$st & tp$avoid <= best$en)
    gc <- .pr_gc(seq); lastgc <- sum(strsplit(substr(seq, nchar(seq) - 4L, nchar(seq)), "")[[1]] %in% c("G", "C"))
    if (ok && gc >= tp$gc[1] && gc <= tp$gc[2] && lastgc <= 3L && !grepl("(A{5,}|C{5,}|G{5,}|T{5,})", seq)) {
      v <- snp_pscore(seq, tp$tm_opt, c(tp$tm_opt - tp$tm_win, tp$tm_opt + tp$tm_win), tp$gc, prm)
      cov <- tl_coverage(best$seg, left, others)
      res <- list(seq = seq, start = best$st, end = best$en, strand = if (left) "+" else "-", tm = v[["tm"]], gc = v[["gc"]], cov = cov,
                  score = v[["score"]] + 25 * (1 - cov) + if (cov < tp$min_cov) 15 else 0)
    }
  }
  env$c[[key]] <- res
  if (isFALSE(res)) NULL else res
}

# ---- walk along the genome ---------------------------------------------------------------------------------------------------------
# returns a list of amplicons: list(L = candidate, R = candidate); NULL if the genome cannot be covered
.tl_walk <- function(g, tp, others, env, progress = NULL) {
  amp_min0 <- as.integer(round(tp$amp_len * (1 - tp$tol))); amp_max0 <- as.integer(round(tp$amp_len * (1 + tp$tol)))
  amp_min <- amp_min0
  to <- tp$to; ov <- tp$overlap; nodes <- 0L
  pairs_for <- function(lo_start, hi_start, prev_prev_end, amp_min = amp_min0, amp_max = amp_max0) {
    out <- list()
    for (s in lo_start:hi_start) {
      if (s < tp$from || (!is.na(prev_prev_end) && s <= prev_prev_end)) next             # amplicons of the same pool must not overlap
      Lc <- .tl_cand(env, g, s, TRUE, tp, others); if (is.null(Lc)) next
      last <- (to - Lc$start + 1L) <= amp_max                                                   # this amplicon can reach the end of the region
      rlo <- if (last) max(Lc$end + 40L, to - tp$first_slack) else Lc$start + amp_min - 1L
      rhi <- if (last) to else min(to, Lc$start + amp_max - 1L)
      if (rhi < rlo) next
      for (e in rlo:rhi) {
        Rc <- .tl_cand(env, g, e, FALSE, tp, others); if (is.null(Rc)) next
        len <- Rc$end - Lc$start + 1L; if (len < amp_min && !last) next
        if (Rc$start <= Lc$end) next
        dtm <- abs(Lc$tm - Rc$tm)
        sc <- Lc$score + Rc$score + 1.5 * dtm + 3 * abs(len - tp$amp_len) / tp$amp_len * 10
        out[[length(out) + 1L]] <- list(L = Lc, R = Rc, score = sc, last = (Rc$end >= to - tp$first_slack))
      }
    }
    if (!length(out)) return(out)
    o <- order(vapply(out, function(x) x$score, 0)); out[o[seq_len(min(tp$k_pairs, length(o)))]]
  }
  rec <- function(path, i) {
    nodes <<- nodes + 1L; if (nodes > tp$budget) return(NULL)
    prev <- if (length(path)) path[[length(path)]] else NULL
    if (!is.null(prev) && prev$last) return(path)
    if (!is.null(prev) && !is.null(progress)) progress(min(0.9, prev$R$end / to), sprintf("amplicon %d", i))
    # a stretch that cannot be covered: first look wider (more positions, then bigger size tolerance), only then go back
    for (lev in 0:2) {
      mult <- c(1, 2.5, 4)[lev + 1L]; tol <- c(tp$tol, tp$tol, max(tp$tol, 0.25))[lev + 1L]
      amin <- as.integer(round(tp$amp_len * (1 - tol))); amax <- as.integer(round(tp$amp_len * (1 + tol)))
      if (is.null(prev)) { lo <- tp$from; hi <- tp$from + tp$first_slack; pp <- NA_integer_ }
      else {
        tgt <- prev$R$end - ov + 1L; lo <- max(tgt - as.integer(tp$search * mult), prev$L$start + as.integer(amin / 2)); hi <- tgt
        pp <- if (tp$n_pools > 1L && length(path) >= tp$n_pools) path[[length(path) - tp$n_pools + 1L]]$R$end else NA_integer_
      }
      if (hi < lo) next
      for (pr in pairs_for(lo, hi, pp, amin, amax)) { r <- rec(c(path, list(pr)), i + 1L); if (!is.null(r)) return(r); if (nodes > tp$budget) return(NULL) }
    }
    NULL
  }
  rec(list(), 1L)
}

# ---- dimers inside a pool ----------------------------------------------------------------------------------------------------------------
.tl_conflicts <- function(seqs, names, tp) {
  n <- length(seqs); out <- list()
  for (i in seq_len(n)) for (j in i:n) {
    d <- .pr_dimer(seqs[i], seqs[j])
    if (d$any < tp$thr_any || d$end < tp$thr_3) out[[length(out) + 1L]] <- data.frame(A = names[i], B = names[j], i = i, j = j, dG_any = round(d$any, 1), dG_3 = round(d$end, 1), stringsAsFactors = FALSE)
  }
  if (!length(out)) data.frame(A = character(), B = character(), i = integer(), j = integer(), dG_any = numeric(), dG_3 = numeric(), stringsAsFactors = FALSE) else do.call(rbind, out)
}

# ---- the whole design -----------------------------------------------------------------------------------------------------------------------------
# genomes: named character vector; the first is the reference. Returns a list(amplicons, primers, conflicts, ...), or stops with a message.
tl_design <- function(genomes, tp = tl_params(), progress = NULL) {
  genomes <- vapply(genomes, function(x) toupper(gsub("[^A-Za-z]", "", gsub("U", "T", x))), ""); ref <- genomes[[1]]; others <- unname(genomes[-1])
  n <- nchar(ref); if (is.na(tp$to) || tp$to > n) tp$to <- n; tp$from <- max(1L, as.integer(tp$from))
  if (tp$to - tp$from + 1L < tp$amp_len) stop("The region (", tp$to - tp$from + 1L, " bp) is shorter than one amplicon (", tp$amp_len, " bp): use a normal primer design.")
  if (tp$to - tp$from > 200000L) stop("The region is longer than 200 kb: design it in parts or use PrimalScheme locally.")
  if (tp$overlap >= tp$amp_len * 0.5) stop("The overlap must be smaller than half of the amplicon length.")
  env <- new.env(); env$c <- list()
  path <- .tl_walk(ref, tp, others, env, progress)
  if (is.null(path)) stop("No scheme found: the primers do not fit (Tm window, GC or excluded regions). Widen the Tm window, the amplicon size tolerance or the search; or lower the overlap.")
  np <- tp$n_pools; k <- length(path)
  pool <- ((seq_len(k) - 1L) %% np) + 1L
  # --- primer table + repair of the pools
  alts <- function(i, left) {                                     # other primers of the same amplicon and side, good ones first
    a <- path[[i]]; amp_min <- round(tp$amp_len * (1 - tp$tol)); amp_max <- round(tp$amp_len * (1 + tp$tol))
    cs <- list()
    if (left) { for (s in max(tp$from, a$L$start - 15L):(a$L$start + 15L)) { c1 <- .tl_cand(env, ref, s, TRUE, tp, others); if (!is.null(c1)) cs[[length(cs) + 1L]] <- c1 } }
    else { for (e in (a$R$end - 15L):min(tp$to, a$R$end + 15L)) { c1 <- .tl_cand(env, ref, e, FALSE, tp, others); if (!is.null(c1)) cs[[length(cs) + 1L]] <- c1 } }
    cs <- Filter(function(c1) {
      Ls <- if (left) c1$start else a$L$start; Re <- if (left) a$R$end else c1$end
      okl <- Re - Ls + 1L >= amp_min && Re - Ls + 1L <= amp_max
      prevok <- i == 1L || (path[[i - 1L]]$R$end - Ls + 1L) >= tp$overlap * 0.5
      nextok <- i == k || (Re - path[[i + 1L]]$L$start + 1L) >= tp$overlap * 0.5
      okl && prevok && nextok && (!left || c1$end < a$R$start) && (left || c1$start > a$L$end)
    }, cs)
    cs[order(vapply(cs, function(c1) c1$score, 0))]
  }
  build <- function() {
    P <- do.call(rbind, lapply(seq_len(k), function(i) data.frame(
      Name = sprintf("%s_%d_%s", tp$name, i, c("LEFT", "RIGHT")), Amplicon = i, Pool = pool[i], Side = c("LEFT", "RIGHT"),
      Seq = c(path[[i]]$L$seq, path[[i]]$R$seq), Start = c(path[[i]]$L$start, path[[i]]$R$start), End = c(path[[i]]$L$end, path[[i]]$R$end),
      Strand = c("+", "-"), Tm = round(c(path[[i]]$L$tm, path[[i]]$R$tm), 1), GC = round(c(path[[i]]$L$gc, path[[i]]$R$gc), 0),
      Coverage = round(100 * c(path[[i]]$L$cov, path[[i]]$R$cov)), stringsAsFactors = FALSE)))
    P
  }
  P <- build(); conf_all <- NULL
  for (round_i in seq_len(tp$repair_rounds + 1L)) {
    conf_all <- do.call(rbind, lapply(seq_len(np), function(pl) {
      q <- P[P$Pool == pl, , drop = FALSE]; if (nrow(q) < 2L) return(NULL)
      cf <- .tl_conflicts(q$Seq, q$Name, tp); if (!nrow(cf)) return(NULL); cf$Pool <- pl; cf
    }))
    if (is.null(conf_all) || !nrow(conf_all) || round_i > tp$repair_rounds) break
    if (!is.null(progress)) progress(0.92, sprintf("pool check %d: %d conflict(s)", round_i, nrow(conf_all)))
    changed <- FALSE
    for (r in seq_len(nrow(conf_all))) {                           # replace one primer of each conflicting pair by the next best
      pr <- c(conf_all$A[r], conf_all$B[r]); pr <- unique(pr)
      for (nm in pr) {
        row <- P[P$Name == nm, ]; i <- row$Amplicon; left <- row$Side == "LEFT"
        pool_seqs <- P$Seq[P$Pool == row$Pool & P$Name != nm]
        for (cand in alts(i, left)) {
          if (identical(cand$seq, row$Seq)) next
          bad <- any(vapply(pool_seqs, function(o) { d <- .pr_dimer(cand$seq, o); d$any < tp$thr_any || d$end < tp$thr_3 }, NA)) || { d <- .pr_dimer(cand$seq, cand$seq); d$any < tp$thr_any || d$end < tp$thr_3 }
          if (!bad) { if (left) path[[i]]$L <- cand else path[[i]]$R <- cand; changed <- TRUE; break }
        }
        if (changed) break
      }
      if (changed) { P <- build(); break }                         # rebuild and look again (the pool changed)
    }
    if (!changed) break
  }
  P <- build()
  # --- amplicon table
  A <- do.call(rbind, lapply(seq_len(k), function(i) {
    a <- path[[i]]; data.frame(Amplicon = i, Pool = pool[i], Start = a$L$start, End = a$R$end, Length = a$R$end - a$L$start + 1L,
      Insert_start = a$L$end + 1L, Insert_end = a$R$start - 1L,
      Overlap_prev = if (i > 1L) path[[i - 1L]]$R$end - a$L$start + 1L else NA_integer_, Tm_diff = round(abs(a$L$tm - a$R$tm), 1),
      Min_coverage = round(100 * min(a$L$cov, a$R$cov)), stringsAsFactors = FALSE)
  }))
  # --- gaps: bases of the region not covered by any amplicon
  cov <- logical(n); for (i in seq_len(k)) cov[A$Start[i]:A$End[i]] <- TRUE
  reg <- seq.int(tp$from, tp$to); unc <- reg[!cov[reg]]
  gaps <- if (length(unc)) { r <- rle(diff(unc) == 1L); e <- cumsum(c(1L, ifelse(diff(unc) == 1L, 0L, 1L))); data.frame(Start = tapply(unc, e, min), End = tapply(unc, e, max)) } else data.frame(Start = integer(), End = integer())
  pooltm <- tapply(P$Tm, P$Pool, function(x) c(min(x), max(x)))
  list(amplicons = A, primers = P, conflicts = conf_all, gaps = gaps, n = n, from = tp$from, to = tp$to, tp = tp, n_genomes = length(genomes),
       pool_tm = pooltm, ta = mx_ta_suggest(P$Tm, 5), nodes = NULL)
}

# ---- exports --------------------------------------------------------------------------------------------------------------------------------------
# PrimalScheme primer.bed: chrom, start (0-based), end, name, pool name, strand, sequence
tl_bed_primers <- function(res, chrom = "reference") {
  P <- res$primers; nm <- res$tp$name
  data.frame(chrom = chrom, start = P$Start - 1L, end = P$End, name = P$Name, pool = sprintf("%s_%d", nm, P$Pool), strand = P$Strand, seq = P$Seq, stringsAsFactors = FALSE)
}
tl_bed_amplicons <- function(res, chrom = "reference") {
  A <- res$amplicons; nm <- res$tp$name
  data.frame(chrom = chrom, start = A$Start - 1L, end = A$End, name = sprintf("%s_%d", nm, A$Amplicon), pool = sprintf("%s_%d", nm, A$Pool), stringsAsFactors = FALSE)
}
tl_write_bed <- function(df, file) utils::write.table(df, file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
# ordering sheet per pool (name, sequence, pool, scale) - plates are filled pool by pool
tl_order_sheet <- function(res) { P <- res$primers[order(res$primers$Pool, res$primers$Amplicon, res$primers$Side), ]; data.frame(Pool = P$Pool, Name = P$Name, Sequence = P$Seq, Length = nchar(P$Seq), Tm = P$Tm, stringsAsFactors = FALSE) }
# for the pooling / dimer tab: one group per amplicon
tl_to_pooler <- function(res, pool = NULL) {
  P <- res$primers; if (!is.null(pool)) P <- P[P$Pool %in% pool, , drop = FALSE]
  data.frame(name = P$Name, seq = P$Seq, role = ifelse(P$Side == "LEFT", "F", "R"), group = sprintf("%s_%d", res$tp$name, P$Amplicon), channel = "", stringsAsFactors = FALSE)
}

# ---- a synthetic example (not a real genome): 3 kb reference + 3 variants with 1.5 % changes --------------------------------------------------------
tl_example <- function(n = 3000L, seed = 11L) {
  set.seed(seed); b <- sample(c("A", "C", "G", "T"), n, TRUE); ref <- paste(b, collapse = "")
  mut <- function(p) { x <- b; k <- sample(n, round(n * p)); x[k] <- sample(c("A", "C", "G", "T"), length(k), TRUE); paste(x, collapse = "") }
  c(reference = ref, variant_1 = mut(0.015), variant_2 = mut(0.015), variant_3 = mut(0.015))
}
