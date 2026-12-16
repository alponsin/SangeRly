# =====================================================================
#  primer_pooler_module.R  -  Multiplex / Pooler for SangeRly
#  Features: oligo check, all-vs-all dimer matrix (primers + probes), automatic
#  pooling (graph colouring), multiplex RT-PCR mode (channels + master mix),
#  annealing temperature (Ta) for conventional and probe-based PCR,
#  in silico cross-amplification on a template.
#  Dependencies: shiny, DT. Thermodynamics: ntthal (Primer3) when it is on the
#  PATH; otherwise an internal nearest-neighbour estimate (ungapped duplexes
#  only, so it is more permissive than ntthal).
#  In SangeRly: sub-tab "Multiplex / Pooler" of the Primer page (see primer_module.R).
#  Oligos that are loaded (upload / paste / "From the Primers tab" / Example) are analysed at once.
#  Use in app.R:
#     source("primer_pooler_module.R")
#     UI    : tabPanel("Multiplex / Pooler", primerPoolerUI("pooler"))
#     Server: primerPoolerServer("pooler",
#               external_oligos  = reactive(<data.frame name, seq, role>),
#               external_template = reactive(<sequence string that is open>))
#     (both external_* arguments are optional)
# =====================================================================

library(shiny)

# ----------------------------- Core ----------------------------------
pp_comp <- function(s) chartr("ACGT", "TGCA", s)
pp_rev  <- function(s) vapply(strsplit(s, ""), function(x) paste(rev(x), collapse = ""), "")
pp_rc   <- function(s) pp_rev(pp_comp(toupper(s)))

.NN_DG <- c(AA=-1.00,TT=-1.00,AT=-0.88,TA=-0.58,CA=-1.45,TG=-1.45,GT=-1.44,AC=-1.44,
            CT=-1.28,AG=-1.28,GA=-1.30,TC=-1.30,CG=-2.17,GC=-2.24,GG=-1.84,CC=-1.84)
.NN_DH <- c(AA=-7.9,TT=-7.9,AT=-7.2,TA=-7.2,CA=-8.5,TG=-8.5,GT=-8.4,AC=-8.4,
            CT=-7.8,AG=-7.8,GA=-8.2,TC=-8.2,CG=-10.6,GC=-9.8,GG=-8.0,CC=-8.0)
.NN_DS <- c(AA=-22.2,TT=-22.2,AT=-20.4,TA=-21.3,CA=-22.7,TG=-22.7,GT=-22.4,AC=-22.4,
            CT=-21.0,AG=-21.0,GA=-22.2,TC=-22.2,CG=-27.2,GC=-24.4,GG=-19.9,CC=-19.9)
.COMP <- c(A = "T", C = "G", G = "C", T = "A")

pp_dinucs <- function(s) { n <- nchar(s); substring(s, 1:(n - 1), 2:n) }

# Tm nearest-neighbour (SantaLucia 1998); mv / dv / dntp in mM, dna in nM
pp_tm <- function(s, mv = 50, dv = 1.5, dntp = 0.2, dna = 250) {
  s <- toupper(s); n <- nchar(s)
  if (n < 2) return(NA_real_)
  d <- pp_dinucs(s)
  dH <- sum(.NN_DH[d]); dS <- sum(.NN_DS[d])
  for (e in c(substr(s, 1, 1), substr(s, n, n))) {
    if (e %in% c("G", "C")) { dH <- dH + 0.1; dS <- dS - 2.8 } else { dH <- dH + 2.3; dS <- dS + 4.1 }
  }
  na <- (mv + 120 * sqrt(max(dv - dntp, 0))) / 1000
  dS <- dS + 0.368 * (n - 1) * log(na)
  1000 * dH / (dS + 1.987 * log(dna * 1e-9 / 4)) - 273.15
}

# dG (kcal/mol) of one duplex stretch without mismatch, at temp (C). 37 C uses the dG table; another temperature uses dH - T*dS
pp_run_dg <- function(stem, temp = 37) {
  n <- nchar(stem); d <- pp_dinucs(stem)
  if (isTRUE(all.equal(temp, 37))) {
    dg <- sum(.NN_DG[d])
    for (e in c(substr(stem, 1, 1), substr(stem, n, n))) dg <- dg + if (e %in% c("G", "C")) 0.98 else 1.03
    return(dg)
  }
  dH <- sum(.NN_DH[d]); dS <- sum(.NN_DS[d])
  for (e in c(substr(stem, 1, 1), substr(stem, n, n))) {
    if (e %in% c("G", "C")) { dH <- dH + 0.1; dS <- dS - 2.8 } else { dH <- dH + 2.3; dS <- dS + 4.1 }
  }
  dH - (temp + 273.15) * dS / 1000
}

pp_has_ntthal <- function() nzchar(Sys.which("ntthal"))

pp_ntthal <- function(s1, s2 = NULL, mode = "ANY", mv = 50, dv = 1.5, dntp = 0.2, dna = 250, temp = 37) {
  args <- c("-a", mode, "-mv", mv, "-dv", dv, "-n", dntp, "-d", dna, "-t", temp, "-s1", s1)
  if (!is.null(s2)) args <- c(args, "-s2", s2)
  out <- tryCatch(suppressWarnings(system2("ntthal", args, stdout = TRUE, stderr = TRUE)),
                  error = function(e) character())
  m <- regmatches(out, regexpr("dG = *-?[0-9.]+", out))
  if (!length(m)) return(0)
  min(as.numeric(sub("dG = *", "", m[1])) / 1000, 0)   # ntthal: cal/mol -> kcal/mol
}

# Internal estimate: best complementary stretch (any) and the best one that touches the 3' end
pp_dimer_heur <- function(a, b, temp = 37) {
  A <- strsplit(a, "")[[1]]; B <- rev(strsplit(b, "")[[1]])   # B[1] = ujung 3' b
  na <- length(A); nb <- length(B)
  best <- 0; best3 <- 0
  for (k in -(nb - 1):(na - 1)) {            # A[i] pairs with B[i-k]
    i <- max(1, k + 1):min(na, nb + k)
    if (!length(i)) next
    ok <- B[i - k] == unname(.COMP[A[i]])
    r <- rle(ok); en <- cumsum(r$lengths); st <- en - r$lengths + 1
    for (j in which(r$values & r$lengths >= 3)) {
      ii <- i[st[j]:en[j]]
      dg <- pp_run_dg(paste(A[ii], collapse = ""), temp)
      best <- min(best, dg)
      if (max(ii) == na || (min(ii) - k) == 1) best3 <- min(best3, dg)
    }
  }
  c(any = best, end3 = best3)
}

pp_hairpin_heur <- function(s, temp = 37) {
  S <- strsplit(s, "")[[1]]; n <- length(S); best <- 0
  if (n < 12) return(0)
  for (p in 3:(n - 5)) for (q in (p + 4):n) {
    t <- 0
    while ((p - t) >= 1 && (q + t) <= n && S[q + t] == unname(.COMP[S[p - t]])) t <- t + 1
    if (t >= 3) best <- min(best, pp_run_dg(paste(S[(p - t + 1):p], collapse = ""), temp) + 3.5)
  }
  best
}

pp_pair <- function(a, b, use_nt, temp = 37, ...) {
  if (use_nt) {
    e3 <- min(pp_ntthal(a, b, "END1", temp = temp, ...), pp_ntthal(a, b, "END2", temp = temp, ...))
    c(any = min(pp_ntthal(a, b, "ANY", temp = temp, ...), e3), end3 = e3)
  } else pp_dimer_heur(a, b, temp)
}

pp_matrix <- function(seqs, use_nt, tick = NULL, ...) {
  n <- length(seqs)
  M <- matrix(0, n, n, dimnames = list(names(seqs), names(seqs))); M3 <- M
  for (i in seq_len(n)) for (j in i:n) {
    r <- pp_pair(seqs[i], seqs[j], use_nt, ...)
    M[i, j] <- M[j, i] <- r["any"]; M3[i, j] <- M3[j, i] <- r["end3"]
    if (!is.null(tick)) tick()
  }
  list(any = M, end3 = M3)
}

# ------------------------- Parsing input ------------------------------
pp_infer_role <- function(nm) {
  x <- toupper(nm)
  if (grepl("(PROBE|PRB)$|([-_. ]|[0-9])P$", x)) "P"
  else if (grepl("(REVERSE|REV)$|([-_. ]|[0-9])R$", x)) "R"
  else "F"
}
pp_infer_group <- function(nm) {
  g <- sub("([-_. ]?(PROBE|PRB|REVERSE|REV|FORWARD|FWD|FOR))$", "", nm, ignore.case = TRUE)
  sub("([-_. ]|(?<=[0-9]))(F|R|P)$", "", g, perl = TRUE, ignore.case = TRUE)
}

pp_normalize <- function(df) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  names(df) <- tolower(names(df))
  if (!all(c("name", "seq") %in% names(df))) stop("The columns 'name' and 'seq' are required")
  df$name <- trimws(as.character(df$name))
  df$seq  <- toupper(gsub("[^A-Za-z]", "", as.character(df$seq)))
  if (!"role" %in% names(df)) df$role <- NA_character_
  df$role <- toupper(substr(trimws(as.character(df$role)), 1, 1))
  bad <- is.na(df$role) | !df$role %in% c("F", "R", "P")
  if (any(bad)) df$role[bad] <- vapply(df$name[bad], pp_infer_role, "")
  if (!"group" %in% names(df)) df$group <- NA_character_
  gb <- is.na(df$group) | !nzchar(trimws(df$group))
  if (any(gb)) df$group[gb] <- vapply(df$name[gb], pp_infer_group, "")
  if (!"channel" %in% names(df)) df$channel <- ""
  df$channel[is.na(df$channel)] <- ""
  if (!"conc" %in% names(df)) df$conc <- NA_real_
  df$conc <- suppressWarnings(as.numeric(df$conc))
  df$conc[is.na(df$conc)] <- ifelse(df$role[is.na(df$conc)] == "P", 0.2, 0.4)
  ok <- nzchar(df$name) & nchar(df$seq) >= 10 & !grepl("[^ACGT]", df$seq)
  df <- df[ok, c("name", "seq", "role", "group", "channel", "conc"), drop = FALSE]
  df$name <- make.unique(df$name)
  attr(df, "dropped") <- sum(!ok)
  rownames(df) <- NULL
  df
}

pp_read_fasta <- function(txt) {
  lines <- trimws(unlist(strsplit(txt, "\r?\n")))
  lines <- lines[nzchar(lines)]
  if (!length(lines)) return(character())
  if (!any(grepl("^>", lines))) return(c(template = toupper(gsub("[^A-Za-z]", "", paste(lines, collapse = "")))))
  hdr <- grep("^>", lines)
  nm <- sub("\\s.*$", "", sub("^>\\s*", "", lines[hdr]))
  en <- c(hdr[-1] - 1, length(lines))
  sq <- mapply(function(a, b) if (b > a) paste(lines[(a + 1):b], collapse = "") else "", hdr, en)
  out <- toupper(gsub("[^A-Za-z]", "", sq)); names(out) <- nm
  out
}

pp_parse_text <- function(txt) {
  lines <- trimws(unlist(strsplit(txt, "\r?\n")))
  lines <- lines[nzchar(lines) & !grepl("^#", lines)]
  if (!length(lines)) return(NULL)
  if (grepl("^>", lines[1])) {
    f <- pp_read_fasta(txt)
    return(pp_normalize(data.frame(name = names(f), seq = unname(f), stringsAsFactors = FALSE)))
  }
  parts <- strsplit(lines, "[,;\t ]+")
  first <- parts[[1]]
  if (length(first) >= 2 && !grepl("^[ACGTacgt]+$", first[2])) {
    hdr <- tolower(first); parts <- parts[-1]
  } else hdr <- c("name", "seq", "role", "group", "channel", "conc")
  rows <- lapply(parts, function(p) { length(p) <- length(hdr); p })
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(df) <- hdr
  pp_normalize(df)
}

# ----------------------- Oligo and pool analysis ----------------------
pp_oligo_table <- function(df, mats, hp, thr_any, prm, ta = NA_real_, qpcr = FALSE) {
  n <- nrow(df)
  tm <- vapply(df$seq, pp_tm, 0, mv = prm$mv, dv = prm$dv, dntp = prm$dntp, dna = prm$dna, USE.NAMES = FALSE)
  gc <- vapply(df$seq, function(s) 100 * mean(strsplit(s, "")[[1]] %in% c("G", "C")), 0, USE.NAMES = FALSE)
  clamp <- vapply(df$seq, function(s) sum(strsplit(substring(s, nchar(s) - 4), "")[[1]] %in% c("G", "C")), 0, USE.NAMES = FALSE)
  self <- diag(mats$any)
  prim <- df$role != "P"
  med <- if (any(prim)) median(tm[prim]) else NA
  flags <- vapply(seq_len(n), function(i) {
    f <- character()
    s <- df$seq[i]
    if (df$role[i] != "P" && !is.na(med) && abs(tm[i] - med) > 2) f <- c(f, "Tm differs by more than 2 C from the primer median")
    if (df$role[i] == "P") {
      gp <- df$group == df$group[i] & prim
      if (any(gp)) { d <- tm[i] - mean(tm[gp]); if (d < 5 || d > 12) f <- c(f, sprintf("Probe Tm - primer Tm = %.1f C (ideal about 6-10)", d)) }
      if (substr(s, 1, 1) == "G") f <- c(f, "5' G (quenches FAM)")
    } else {
      if (clamp[i] == 0) f <- c(f, "no GC clamp")
      if (clamp[i] > 3) f <- c(f, "GC clamp too strong")
    }
    if (is.finite(ta)) {                                    # against the annealing temperature
      d <- tm[i] - ta
      if (df$role[i] == "P") { if (d < 5) f <- c(f, sprintf("Probe Tm is only %.1f C above Ta (needs at least 5)", d)) }
      else if (qpcr) {                                      # annealing + extension in one step: Tm close to Ta
        if (d < -2) f <- c(f, sprintf("Tm is %.1f C below Ta (more than 2 C)", -d))
        if (d > 4)  f <- c(f, sprintf("Tm is %.1f C above Ta (more than 4 C)", d))
      } else {                                              # conventional: Ta is a few degrees below Tm
        if (d < 0)  f <- c(f, sprintf("Tm is %.1f C below Ta: the primer will not anneal", -d))
        if (d > 10) f <- c(f, sprintf("Tm is %.1f C above Ta: Tm spread too wide for one Ta", d))
      }
    }
    if (gc[i] < 35 || gc[i] > 65) f <- c(f, "GC% outside 35-65")
    if (hp[i] <= -3) f <- c(f, "hairpin")
    if (self[i] <= thr_any) f <- c(f, "self-dimer")
    if (grepl("(A{5,}|C{5,}|G{4,}|T{5,})", s)) f <- c(f, "homopolymer")
    if (length(f)) paste(f, collapse = "; ") else "OK"
  }, "")
  out <- data.frame(Name = df$name, Role = df$role, Group = df$group, Len = nchar(df$seq),
             GC = round(gc, 1), Tm = round(tm, 1), Hairpin = round(hp, 1),
             SelfDimer = round(self, 1), Clamp3 = clamp, Flags = flags, stringsAsFactors = FALSE)
  if (is.finite(ta)) out$Tm_minus_Ta <- round(tm - ta, 1)
  out
}

# Suggested annealing temperature from the primer Tm values (probes are left out).
#  conventional PCR : Ta = lowest primer Tm - 5 C (the usual rule: 3-5 C below the lowest Tm)
#  probe-based qPCR : annealing and extension in one step, usually 60 C; Ta = 60 when the primers lie within 58-64 C, else lowest Tm - 1 C
pp_suggest_ta <- function(df, tm, qpcr = FALSE) {
  pt <- tm[df$role != "P" & is.finite(tm)]
  if (!length(pt)) return(list(ta = NA_real_, lo = NA_real_, hi = NA_real_, spread = NA_real_, note = ""))
  lo <- min(pt); hi <- max(pt); sp <- hi - lo
  ta <- if (qpcr) { if (lo >= 58 && hi <= 64) 60 else round(lo - 1) } else floor((lo - 5) * 2) / 2
  ta <- max(45, min(72, ta))
  note <- if (qpcr) {
    if (sp > 4) sprintf("The primer Tm values span %.1f C. In one tube they should lie within about 4 C: redesign the outliers.", sp) else ""
  } else {
    if (sp > 5) sprintf("The primer Tm values span %.1f C (more than 5 C). One Ta is a compromise: use touchdown PCR, redesign the outliers or split the targets into pools (each pool then gets its own Ta).", sp) else ""
  }
  list(ta = ta, lo = lo, hi = hi, spread = sp, note = note)
}

# Ta per pool (conventional): lowest primer Tm of the pool - 5 C
pp_pool_ta <- function(df, tm, pool, qpcr = FALSE) {
  d <- merge(data.frame(group = df$group, role = df$role, tm = tm, stringsAsFactors = FALSE), pool, by.x = "group", by.y = "Group")
  d <- d[d$role != "P", , drop = FALSE]
  if (!nrow(d)) return(NULL)
  do.call(rbind, lapply(sort(unique(d$Pool)), function(k) {
    x <- d[d$Pool == k, ]; sg <- pp_suggest_ta(data.frame(role = "F"), x$tm, qpcr)
    data.frame(Pool = k, Targets = length(unique(x$group)), Tm_min = round(min(x$tm), 1), Tm_max = round(max(x$tm), 1),
               Spread = round(max(x$tm) - min(x$tm), 1), Ta_suggested = sg$ta, stringsAsFactors = FALSE)
  }))
}

# A simple cycling program that uses Ta
pp_program <- function(ta, qpcr = FALSE) {
  if (!is.finite(ta)) return(NULL)
  if (qpcr) c(sprintf("One-step RT-qPCR: 50 C 10 min (reverse transcription); 95 C 2 min; then 40-45 cycles of 95 C 10-15 s and %.1f C 30-60 s (annealing and extension together, read the fluorescence here).", ta),
              "Two-step (cDNA made before): skip the 50 C step.")
  else c(sprintf("95 C 3 min; 30-35 cycles of 95 C 30 s, %.1f C 30-60 s, 72 C 1 min per kb of the longest product; final extension 72 C 5-7 min.", ta),
         "A multiplex mix often works better with a longer annealing and extension (1-2 min) and a lower primer concentration for the strong targets.")
}

pp_conflicts <- function(mats, df, thr_any, thr_3) {
  M <- mats$any; M3 <- mats$end3
  idx <- which(upper.tri(M, diag = FALSE) & (M <= thr_any | M3 <= thr_3), arr.ind = TRUE)
  data.frame(ia = idx[, 1], ib = idx[, 2],
             A = df$name[idx[, 1]], B = df$name[idx[, 2]],
             dG_any = round(M[idx], 1), dG_3prime = round(M3[idx], 1),
             Same_group = df$group[idx[, 1]] == df$group[idx[, 2]],
             stringsAsFactors = FALSE)
}

# DSatur: groups (targets) that have a conflicting pair must not share a pool
pp_pool <- function(df, conf, max_pools) {
  grp <- unique(df$group); G <- length(grp)
  cg <- matrix(FALSE, G, G)
  for (r in seq_len(nrow(conf))) {
    a <- match(df$group[conf$ia[r]], grp); b <- match(df$group[conf$ib[r]], grp)
    if (a != b) cg[a, b] <- cg[b, a] <- TRUE
  }
  col <- rep(NA_integer_, G); unres <- rep(FALSE, G); deg <- rowSums(cg)
  while (anyNA(col)) {
    un <- which(is.na(col))
    sat <- vapply(un, function(g) length(unique(stats::na.omit(col[cg[g, ]]))), 1L)
    g <- un[order(-sat, -deg[un])[1]]
    used <- unique(stats::na.omit(col[cg[g, ]]))
    free <- setdiff(seq_len(max_pools), used)
    if (length(free)) col[g] <- min(free) else {
      cnt <- vapply(seq_len(max_pools), function(k) sum(col[cg[g, ]] == k, na.rm = TRUE), 1L)
      col[g] <- which.min(cnt); unres[g] <- TRUE
    }
  }
  col <- match(col, sort(unique(col)))
  data.frame(Group = grp, Pool = col, Unresolved = unres, stringsAsFactors = FALSE)
}

# ------------------------ In silico PCR -------------------------------
pp_find_sites <- function(tpl, seq, max_mm = 2, exact3 = 4) {
  n <- nchar(tpl); L <- nchar(seq)
  empty <- data.frame(pos = integer(), end = integer(), strand = character(), mm = integer(), stringsAsFactors = FALSE)
  if (L > n) return(empty)
  tc <- utf8ToInt(tpl); res <- list()
  for (st in c("+", "-")) {
    pc <- utf8ToInt(if (st == "+") seq else pp_rc(seq))
    mm <- 0; mm3 <- 0
    for (k in seq_len(L)) {
      d <- tc[k:(n - L + k)] != pc[k]
      mm <- mm + d
      in3 <- if (st == "+") k > L - exact3 else k <= exact3
      if (exact3 > 0 && in3) mm3 <- mm3 + d
    }
    hit <- which(mm <= max_mm & mm3 == 0)
    if (length(hit)) res[[length(res) + 1]] <- data.frame(pos = hit, end = hit + L - 1, strand = st, mm = mm[hit], stringsAsFactors = FALSE)
  }
  if (length(res)) do.call(rbind, res) else empty
}

pp_products <- function(tpls, df, max_mm = 2, max_size = 3000) {
  prods <- list(); probes <- list()
  for (tn in names(tpls)) {
    tpl <- tpls[[tn]]
    sites <- list()
    for (i in seq_len(nrow(df))) {
      s <- pp_find_sites(tpl, df$seq[i], max_mm, exact3 = if (df$role[i] == "P") 0 else 4)
      if (nrow(s)) sites[[length(sites) + 1]] <- cbind(name = df$name[i], group = df$group[i], role = df$role[i], s, stringsAsFactors = FALSE)
    }
    if (!length(sites)) next
    all <- do.call(rbind, sites)
    pr <- all[all$role != "P", ]; fw <- pr[pr$strand == "+", ]; rv <- pr[pr$strand == "-", ]
    for (a in seq_len(nrow(fw))) for (b in seq_len(nrow(rv))) {
      size <- rv$end[b] - fw$pos[a] + 1
      if (rv$end[b] >= fw$pos[a] && size <= max_size)
        prods[[length(prods) + 1]] <- data.frame(Template = tn, Fwd = fw$name[a], Rev = rv$name[b],
          Group = fw$group[a], Start = fw$pos[a], End = rv$end[b], Size = size, Mismatch = fw$mm[a] + rv$mm[b],
          Status = if (fw$group[a] == rv$group[b]) "Target" else "Unexpected", stringsAsFactors = FALSE)
    }
    pb <- all[all$role == "P", ]
    if (nrow(pb)) probes[[length(probes) + 1]] <- cbind(Template = tn, pb[, c("name", "group", "pos", "end", "strand", "mm")], stringsAsFactors = FALSE)
  }
  prods <- if (length(prods)) do.call(rbind, prods) else NULL
  probes <- if (length(probes)) do.call(rbind, probes) else NULL
  if (!is.null(probes)) {
    probes$In_target_amplicon <- vapply(seq_len(nrow(probes)), function(i) {
      if (is.null(prods)) return(FALSE)
      p <- prods[prods$Status == "Target" & prods$Template == probes$Template[i] & prods$Group == probes$group[i], ]
      any(p$Start <= probes$pos[i] & p$End >= probes$end[i])
    }, TRUE)
  }
  list(products = prods, probes = probes)
}

# ----------------------------- Plot -----------------------------------
pp_heatmap <- function(M, thr, title) {
  n <- nrow(M); nm <- rownames(M)
  pal <- grDevices::colorRampPalette(c("#b2182b", "#ef8a62", "#fddbc7", "#f7f7f7"))(100)
  op <- par(mar = c(8, 8, 3, 1)); on.exit(par(op))
  image(1:n, 1:n, M[, n:1, drop = FALSE], col = pal, zlim = c(min(-12, min(M)), 0),
        axes = FALSE, xlab = "", ylab = "", main = title)
  axis(1, 1:n, nm, las = 2, cex.axis = 0.7); axis(2, 1:n, rev(nm), las = 2, cex.axis = 0.7)
  for (i in 1:n) for (j in 1:n) {
    v <- M[i, n - j + 1]
    if (v <= thr) rect(i - .5, j - .5, i + .5, j + .5, border = "black", lwd = 1.5)
    if (n <= 25) text(i, j, sprintf("%.1f", v), cex = 0.55)
  }
  box()
}

# ------------------------------ UI ------------------------------------
primerPoolerUI <- function(id) {
  ns <- NS(id)
  fluidRow(
    column(4,
      h4("Oligo input"),
      p(tags$small("Format: name,seq,role,group,channel,conc (role F/R/P; columns other than name and seq are optional). FASTA also works. Role and group are guessed from the name, e.g. N1_F, N1_R, N1_P.")),
      textAreaInput(ns("txt"), NULL, rows = 8, width = "100%", placeholder = "N1_F,ACGT...\nN1_R,ACGT...\nN1_P,ACGT..."),
      fileInput(ns("file"), "or upload a CSV / FASTA file", accept = c(".csv", ".txt", ".fa", ".fasta", ".tsv")),
      div(actionButton(ns("load"), "Load"), actionButton(ns("load_ext"), "From the Primers tab"),
          actionButton(ns("demo"), "Example"), actionButton(ns("demo_conv"), "Conventional multiplex example")),
      div(style = "margin-top:6px", actionButton(ns("to_ipcr"), "Send to in silico PCR", icon = icon("vial"), class = "btn-success btn-sm")),
      hr(),
      radioButtons(ns("mode"), "Mode", c("Primer pooling (PrimerPooler style)" = "pool", "Multiplex RT-PCR (1 tube)" = "rt")),
      fluidRow(column(4, numericInput(ns("mv"), "Na+ mM", 50)), column(4, numericInput(ns("dv"), "Mg2+ mM", 1.5)),
               column(4, numericInput(ns("dntp"), "dNTP mM", 0.2))),
      fluidRow(column(4, numericInput(ns("dna"), "Oligo nM", 250)),
               column(4, numericInput(ns("thr_any"), "dG threshold (kcal)", -6, step = 0.5)),
               column(4, numericInput(ns("thr_3"), "dG threshold 3'", -5, step = 0.5))),
      fluidRow(column(6, numericInput(ns("max_pools"), "Max. number of pools", 10, min = 1)),
               column(6, numericInput(ns("nch"), "Number of channels", 5, min = 1, max = 8))),
      h6(class = "mt-2", "Annealing temperature (Ta)"),
      checkboxInput(ns("ta_auto"), "Suggest Ta from the primers (conventional: lowest primer Tm - 5 C; RT-qPCR: 60 C)", TRUE),
      conditionalPanel(sprintf("!input['%s']", ns("ta_auto")), numericInput(ns("ta_val"), "Ta (C)", 58, min = 40, max = 75, step = 0.5)),
      checkboxInput(ns("dg_at_ta"), "Evaluate the dimers at Ta (otherwise at 37 C, a strict screen)", FALSE),
      uiOutput(ns("ta_info")),
      actionButton(ns("run"), "Run analysis", class = "btn-primary"),
      uiOutput(ns("engine"))
    ),
    column(8,
      tabsetPanel(
        tabPanel("Oligos", br(), p(tags$small("The table can be edited (double-click a cell), then run the analysis again.")),
                 DT::DTOutput(ns("tbl")), br(), h5("Check per oligo"), DT::DTOutput(ns("check"))),
        tabPanel("Dimer heatmap", br(),
                 radioButtons(ns("hm"), NULL, c("All (ANY)" = "any", "3' end" = "end3"), inline = TRUE),
                 plotOutput(ns("heat"), height = "620px"),
                 downloadButton(ns("dl_png"), "PNG"), downloadButton(ns("dl_svg"), "SVG")),
        tabPanel("Conflicts & pools", br(), h5("Conflicting pairs"), DT::DTOutput(ns("conf")),
                 downloadButton(ns("dl_conf"), "CSV"), br(), h5("Pool assignment"), uiOutput(ns("poolmsg")),
                 DT::DTOutput(ns("pool")), downloadButton(ns("dl_pool"), "CSV"),
                 h5(class = "mt-3", "Annealing temperature per pool"), DT::DTOutput(ns("pool_ta"))),
        tabPanel("Annealing (Ta)", br(), uiOutput(ns("ta_msg")),
                 h5("Tm of every oligo against Ta"), DT::DTOutput(ns("ta_tbl")),
                 h5(class = "mt-3", "Suggested cycling program"), uiOutput(ns("ta_prog"))),
        tabPanel("RT-PCR: channels & mix", br(), h5("Channel assignment"), DT::DTOutput(ns("chan")),
                 hr(), h5("Master mix setup (oligos)"),
                 fluidRow(column(3, numericInput(ns("vol"), "Reaction volume (uL)", 20)),
                          column(3, numericInput(ns("stock"), "Oligo stock (uM)", 10)),
                          column(3, numericInput(ns("nrxn"), "Number of reactions", 8)),
                          column(3, numericInput(ns("over"), "Excess (%)", 10))),
                 DT::DTOutput(ns("mix")), uiOutput(ns("mixsum")), downloadButton(ns("dl_mix"), "CSV")),
        tabPanel("Template / amplicon", br(),
                 textAreaInput(ns("tpl"), "Template sequence (FASTA, one or many)", rows = 6, width = "100%"),
                 div(actionButton(ns("tpl_ext"), "Take from the viewer"), actionButton(ns("tpl_run"), "Find products")),
                 fluidRow(column(3, numericInput(ns("mm"), "Max. mismatches", 2, min = 0)),
                          column(3, numericInput(ns("maxsz"), "Max. size (bp)", 3000))),
                 h5("Amplification products"), DT::DTOutput(ns("prod")),
                 h5("Probe sites"), DT::DTOutput(ns("psite")))
      )
    )
  )
}

# ---------------------------- Server ----------------------------------
primerPoolerServer <- function(id, external_oligos = NULL, external_template = NULL, incoming = NULL) {
  moduleServer(id, function(input, output, session) {
    oligos <- reactiveVal(NULL)
    auto <- reactiveVal(0L)          # goes up every time new oligos are loaded -> the analysis runs by itself
    dts <- list(scrollX = TRUE, pageLength = 25)

    set_oligos <- function(df) {
      if (is.null(df) || !nrow(df)) { showNotification("No valid oligo (at least 10 nt, only ACGT).", type = "error"); return() }
      d <- attr(df, "dropped"); if (!is.null(d) && d > 0) showNotification(sprintf("%d row(s) skipped (not ACGT / too short).", d), type = "warning")
      oligos(df)
      auto(isolate(auto()) + 1L)     # a file / text that was just loaded is analysed at once (the Run button repeats it after a table edit)
    }
    observeEvent(input$load, set_oligos(tryCatch(pp_parse_text(input$txt), error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL })))
    observeEvent(input$file, {
      txt <- paste(readLines(input$file$datapath, warn = FALSE), collapse = "\n")
      updateTextAreaInput(session, "txt", value = txt)
      set_oligos(tryCatch(pp_parse_text(txt), error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL }))
    })
    # oligos sent from the Multiplex panel tab (name, seq, role, group, channel): loaded and analysed at once
    if (!is.null(incoming)) observeEvent(incoming(), {
      x <- incoming(); req(is.data.frame(x), nrow(x) > 0)
      txt <- paste(paste(x$name, x$seq, x$role, x$group, x$channel, sep = ","), collapse = "\n")
      updateTextAreaInput(session, "txt", value = txt)
      updateRadioButtons(session, "mode", selected = if (any(x$role == "P")) "rt" else "pool")
      set_oligos(pp_normalize(x))
      showNotification("Oligos received from the Multiplex panel.", type = "message", duration = 6)
    }, ignoreInit = TRUE)
    observeEvent(input$load_ext, {
      if (is.null(external_oligos)) return(showNotification("The Primers tab is not connected.", type = "warning"))
      set_oligos(tryCatch(pp_normalize(external_oligos()), error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL }))
    })
    observeEvent(input$demo, {   # EXAMPLE DATA (invented sequences, only to try the tool)
      txt <- paste("A_F,GACCTGATCGTAGCTAGCTTAC,F,A,FAM",
                   "A_R,CGTTAGCCATGGATCCATAGC,R,A,FAM",
                   "A_P,TGCATCGATTCGGATCCAGTCAAGT,P,A,FAM",
                   "B_F,TTGACCGATGCATCGGATACG,F,B,HEX",
                   "B_R,AGCTTCGGATACCGTAGGTCA,R,B,HEX",
                   "B_P,CCATGGTACGATCCGTAAGCTAGG,P,B,HEX",
                   "C_F,GGATCCTTAGCGATCGTTAGC,F,C,ROX",
                   "C_R,CATGCCTAGGATTCGATCGAA,R,C,ROX",
                   "C_P,ACGGTCATGCAAGTCCGATTAGC,P,C,ROX", sep = "\n")
      updateTextAreaInput(session, "txt", value = txt); set_oligos(pp_parse_text(txt))
    })
    observeEvent(input$demo_conv, {   # conventional multiplex PCR of enteric bacteria + internal control; template = synthetic amplicons
      ex <- .ipcr_example_conv; g <- c("IC_hemA", "Shigella_virA", "Campylobacter_16S", "Salmonella_ompC", "EHEC_eaeA")
      txt <- paste(unlist(lapply(seq_along(ex), function(i) c(paste(paste0(g[i], "_F"), ex[[i]]$f, "F", g[i], sep = ","),
                                                             paste(paste0(g[i], "_R"), ex[[i]]$r, "R", g[i], sep = ",")))), collapse = "\n")
      updateTextAreaInput(session, "txt", value = txt); updateRadioButtons(session, "mode", selected = "pool")
      updateTextAreaInput(session, "tpl", value = .ipcr_tpl_conv()); set_oligos(pp_parse_text(txt))
      showNotification("Example loaded: 5 primer pairs (hemA, virA, 16S rRNA, ompC, eaeA). The synthetic template is in the tab Template / amplicon.", type = "message", duration = 8)
    })
    # Send to in silico PCR: one target per group (F, R, optional P), channel -> reporter
    send <- reactiveVal(NULL)
    observeEvent(input$to_ipcr, {
      df <- oligos(); if (is.null(df) || !nrow(df)) return(showNotification("Load the oligos first.", type = "warning"))
      grp <- if (!is.null(df$group)) ifelse(is.na(df$group) | !nzchar(df$group), df$name, df$group) else df$name
      dmap <- c(FAM = "FAM", HEX = "HEX", VIC = "VIC", JOE = "JOE", TET = "TET", CY3 = "Cy3", TAMRA = "TAMRA", ROX = "ROX",
                TEXASRED = "Texas Red", CY5 = "Cy5", "CY5.5" = "Cy5.5", CY55 = "Cy5.5")
      as <- lapply(unique(grp), function(g) { d <- df[grp == g, , drop = FALSE]; rl <- toupper(d$role %||% rep("", nrow(d)))
        pick <- function(r) { k <- which(rl == r); if (length(k)) d$seq[k[1]] else "" }
        ch <- if (!is.null(d$channel)) toupper(gsub("[^A-Za-z0-9.]", "", d$channel[!is.na(d$channel)][1])) else NA
        dy <- if (length(ch) && !is.na(ch) && ch %in% names(dmap)) dmap[[ch]] else NULL
        list(nm = g, f = pick("F"), r = pick("R"), p = pick("P"), d = dy) })
      as <- Filter(function(a) nzchar(a$f) && nzchar(a$r), as)
      if (!length(as)) return(showNotification("No F + R pair found (check the columns role / group).", type = "warning"))
      send(list(assays = as, tpl = input$tpl %||% "", t = Sys.time()))
    })
    observeEvent(input$mode, updateNumericInput(session, "max_pools", value = if (input$mode == "rt") 1 else 10))
    output$engine <- renderUI(tags$p(tags$small(if (pp_has_ntthal()) "Engine: ntthal (Primer3)" else
      "Engine: internal estimate (ntthal was not found on the PATH; the result is more permissive, install Primer3 for accuracy)")))

    output$tbl <- DT::renderDT(DT::datatable(req(oligos()), editable = "cell", rownames = FALSE, options = dts))
    observeEvent(input$tbl_cell_edit, {
      i <- input$tbl_cell_edit; d <- oligos(); j <- i$col + 1
      d[i$row, j] <- DT::coerceValue(i$value, d[i$row, j])
      if (names(d)[j] == "seq") d$seq <- toupper(gsub("[^A-Za-z]", "", d$seq))
      oligos(d)
    })

    prm <- reactive(list(mv = input$mv, dv = input$dv, dntp = input$dntp, dna = input$dna))
    qpcr <- reactive(identical(input$mode, "rt"))
    tm_all <- reactive({ df <- req(oligos()); p <- prm()
      vapply(df$seq, pp_tm, 0, mv = p$mv, dv = p$dv, dntp = p$dntp, dna = p$dna, USE.NAMES = FALSE) })
    sug <- reactive(pp_suggest_ta(req(oligos()), tm_all(), qpcr()))
    ta <- reactive(if (isTRUE(input$ta_auto)) sug()$ta else input$ta_val %||% NA_real_)
    output$ta_info <- renderUI({
      if (is.null(oligos())) return(NULL)
      tags$p(tags$small(if (is.finite(ta())) sprintf("Ta used: %.1f C%s.", ta(), if (isTRUE(input$ta_auto)) " (suggested)" else "") else "Ta: load the primers first."))
    })

    res <- eventReactive(list(input$run, auto()), {
      df <- req(oligos())
      validate(need(nrow(df) >= 2, "At least 2 oligos (the analysis runs by itself after the oligos are loaded)."))
      use_nt <- pp_has_ntthal(); p <- prm(); tmp <- if (isTRUE(input$dg_at_ta) && is.finite(ta())) ta() else 37   # temperature of the dimer calculation
      pd <- c(p, list(temp = tmp))
      n <- nrow(df); total <- n * (n + 1) / 2 + n
      withProgress(message = "Calculating dimers...", value = 0, {
        tick <- function() incProgress(1 / total)
        seqs <- setNames(df$seq, df$name)
        mats <- do.call(pp_matrix, c(list(seqs, use_nt, tick), pd))
        hp <- vapply(df$seq, function(s) {
          incProgress(1 / total)
          if (use_nt) do.call(pp_ntthal, c(list(s, NULL, "HAIRPIN"), pd)) else pp_hairpin_heur(s, tmp)
        }, 0, USE.NAMES = FALSE)
      })
      chk  <- pp_oligo_table(df, mats, hp, input$thr_any, p, ta = ta(), qpcr = qpcr())
      conf <- pp_conflicts(mats, df, input$thr_any, input$thr_3)
      pool <- pp_pool(df, conf, max(1, input$max_pools))
      list(df = df, mats = mats, chk = chk, conf = conf, pool = pool, ta = ta(), qpcr = qpcr(), dg_temp = tmp)
    })

    output$check <- DT::renderDT({
      d <- res()$chk
      DT::datatable(d, rownames = FALSE, options = dts) |>
        DT::formatStyle("Flags", color = DT::styleEqual("OK", "darkgreen"))
    })
    output$heat <- renderPlot({ r <- res(); pp_heatmap(r$mats[[input$hm]], if (input$hm == "any") input$thr_any else input$thr_3,
                                                       paste("dG heterodimer (kcal/mol) -", input$hm)) })
    dl_heat <- function(dev) downloadHandler(
      filename = function() paste0("dimer_heatmap.", dev),
      content = function(file) {
        r <- res()
        if (dev == "png") png(file, 1800, 1800, res = 200) else svg(file, 9, 9)
        pp_heatmap(r$mats[[input$hm]], if (input$hm == "any") input$thr_any else input$thr_3, paste("dG heterodimer -", input$hm))
        dev.off()
      })
    output$dl_png <- dl_heat("png"); output$dl_svg <- dl_heat("svg")

    output$conf <- DT::renderDT({
      c <- res()$conf[, c("A", "B", "dG_any", "dG_3prime", "Same_group")]
      DT::datatable(c, rownames = FALSE, options = dts)
    })
    output$dl_conf <- downloadHandler("primer_conflicts.csv", function(f) write.csv(res()$conf[, -(1:2)], f, row.names = FALSE))
    output$poolmsg <- renderUI({
      r <- res(); np <- length(unique(r$pool$Pool)); bad <- r$pool$Group[r$pool$Unresolved]
      wg <- r$conf[r$conf$Same_group, ]
      tagList(
        p(sprintf("%d pool(s) used for %d target(s) / group(s).", np, nrow(r$pool))),
        if (length(bad)) p(style = "color:#b2182b", "Does not fit in the pool limit, conflicts remain for: ", paste(bad, collapse = ", "),
                           ". Raise the number of pools or redesign the conflicting oligos."),
        if (nrow(wg)) p(style = "color:#b2182b", "Conflicts inside one target (pooling cannot solve them, redesign is needed): ",
                        paste(paste(wg$A, wg$B, sep = " x "), collapse = "; "))
      )
    })
    output$pool <- DT::renderDT({
      r <- res(); d <- merge(r$df[, c("name", "role", "group")], r$pool, by.x = "group", by.y = "Group")
      DT::datatable(d[order(d$Pool, d$group), c("Pool", "group", "name", "role", "Unresolved")], rownames = FALSE, options = dts)
    })
    output$dl_pool <- downloadHandler("primer_pools.csv", function(f) {
      r <- res(); d <- merge(r$df[, c("name", "seq", "role", "group")], r$pool, by.x = "group", by.y = "Group")
      write.csv(d[order(d$Pool), ], f, row.names = FALSE)
    })

    output$chan <- DT::renderDT({
      r <- res(); df <- r$df
      g <- unique(df$group)
      ch <- vapply(g, function(x) { v <- df$channel[df$group == x & nzchar(df$channel)]; if (length(v)) v[1] else "" }, "")
      pl <- r$pool$Pool[match(g, r$pool$Group)]
      dup <- paste(pl, ch)
      status <- ifelse(!nzchar(ch), "Channel empty",
                ifelse(duplicated(dup) | duplicated(dup, fromLast = TRUE), "Channel clash in the same pool", "OK"))
      tm <- tapply(r$chk$Tm, r$chk$Group, mean)[g]
      d <- data.frame(Target = g, Channel = ch, Pool = pl, Tm_mean = round(as.numeric(tm), 1), Status = status)
      if (length(unique(ch[nzchar(ch)])) > input$nch) d$Status <- paste(d$Status, "(more channels than the instrument has)")
      DT::datatable(d, rownames = FALSE, options = dts)
    })

    mix <- reactive({
      df <- req(oligos()); ul <- df$conc * input$vol / input$stock
      data.frame(Name = df$name, Target = df$group, Role = df$role, Channel = df$channel, Conc_uM = df$conc,
                 uL_per_reaction = round(ul, 3), uL_total = round(ul * input$nrxn * (1 + input$over / 100), 2))
    })
    # ---- annealing temperature
    output$ta_msg <- renderUI({
      r <- res(); g <- sug(); ta0 <- r$ta; q <- r$qpcr
      if (!is.finite(ta0)) return(p("Load the primers first."))
      bad <- r$chk[grepl("Ta", r$chk$Flags) & r$chk$Flags != "OK", , drop = FALSE]
      tagList(
        p(tags$b(sprintf("Ta used: %.1f C", ta0)), sprintf(" (%s). Primer Tm: %.1f to %.1f C (spread %.1f C).",
          if (isTRUE(input$ta_auto)) "suggested" else "set by you", g$lo, g$hi, g$spread)),
        p(tags$small(if (q) "RT-qPCR (probes): annealing and extension happen at one temperature; the primers should have a Tm close to Ta and the probe at least 5 C above it."
                     else "Conventional PCR: Ta is usually 3-5 C below the lowest primer Tm. A higher Ta is more specific, a lower Ta gives more product but also more non-specific bands.")),
        if (nzchar(g$note)) p(style = "color:#b2182b", g$note),
        if (nrow(bad)) p(style = "color:#b2182b", sprintf("%d oligo(s) do not fit this Ta (see the table).", nrow(bad)))
        else p(style = "color:#1b7837", "Every oligo fits this Ta."),
        p(tags$small("The Tm values are calculated (nearest neighbour, with the salt and oligo concentrations on the left). They are a starting point: confirm Ta with a temperature gradient PCR on your template, because the real optimum depends on the polymerase, the buffer and the template.")))
    })
    output$ta_tbl <- DT::renderDT({
      r <- res(); d <- r$chk[, intersect(c("Name", "Role", "Group", "Len", "GC", "Tm", "Tm_minus_Ta", "Flags"), names(r$chk))]
      DT::datatable(d, rownames = FALSE, options = dts) |> DT::formatStyle("Flags", color = DT::styleEqual("OK", "darkgreen"))
    })
    output$ta_prog <- renderUI({ r <- res(); x <- pp_program(r$ta, r$qpcr); if (is.null(x)) NULL else tagList(lapply(x, p)) })
    output$pool_ta <- DT::renderDT({
      r <- res(); d <- pp_pool_ta(r$df, r$chk$Tm, r$pool, r$qpcr); validate(need(!is.null(d), "No primers."))
      DT::datatable(d, rownames = FALSE, options = dts)
    })

    output$mix <- DT::renderDT(DT::datatable(mix(), rownames = FALSE, options = dts))
    output$mixsum <- renderUI({
      m <- mix(); tot <- sum(m$uL_per_reaction); left <- input$vol - tot
      p(sprintf("Total oligo %.2f uL per reaction; %.2f uL left for master mix, enzyme, water and template.", tot, left),
        if (left < 0) tags$b(style = "color:#b2182b", " The oligo volume is larger than the reaction volume: raise the stock or lower the concentration."))
    })
    output$dl_mix <- downloadHandler("setup_mix.csv", function(f) write.csv(mix(), f, row.names = FALSE))

    observeEvent(input$tpl_ext, {
      if (is.null(external_template)) return(showNotification("The viewer is not connected.", type = "warning"))
      updateTextAreaInput(session, "tpl", value = paste0(">viewer\n", external_template()))
    })
    pr <- eventReactive(input$tpl_run, {
      df <- req(oligos()); tp <- pp_read_fasta(input$tpl)
      validate(need(length(tp) > 0, "Enter the template sequence first."))
      withProgress(message = "Searching sites...", pp_products(as.list(tp), df, input$mm, input$maxsz))
    })
    output$prod <- DT::renderDT({
      p <- pr()$products; validate(need(!is.null(p), "No product found."))
      DT::datatable(p, rownames = FALSE, options = dts) |> DT::formatStyle("Status", color = DT::styleEqual("Unexpected", "#b2182b"))
    })
    output$psite <- DT::renderDT({
      p <- pr()$probes; validate(need(!is.null(p), "No probe site found."))
      DT::datatable(p, rownames = FALSE, options = dts)
    })
    send
  })
}
