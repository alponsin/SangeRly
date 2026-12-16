# SangeRly - "SNP genotyping (CAPS / dCAPS)" tab of the Primer page (after BLAST). The calculations are in dcaps_core.R.
# dcapsTab(ns) gives the tab; dcapsServer(...) is called once inside primerServer().
# The tab only looks for the enzyme: the primers come from the Design tab, from the Quality list, or are typed (or are left out).

.dc_css <- ".dc-seq{font-family:Consolas,Menlo,monospace;font-size:14px;line-height:1.7;white-space:pre;overflow-x:auto;background:#fffff4;border:1px solid #d8d8b0;border-radius:4px;padding:8px 12px}
.dc-mm{background:#ffd0d0;color:#b00020;font-weight:bold}
.dc-snp{background:#cfe3ff;color:#0b3d91;font-weight:bold}
.dc-site{border-bottom:3px solid #2c7be5}
.dc-lab{color:#6b7785;display:inline-block;width:175px}
.dc-gel{border-radius:8px;max-width:100%;height:auto}
.dc-map{background:#fff;border:1px solid #dde3ea;border-radius:8px;padding:6px 4px;max-height:640px;overflow-y:auto}
.dc-map svg{display:block;width:100%;height:auto}
.dc-where td,.dc-where th{padding:3px 10px 3px 0;font-size:13px;vertical-align:top}
.dc-geno{display:flex;gap:14px;flex-wrap:wrap;align-items:flex-start}
.dc-geno .dc-one{text-align:center;font-size:12px;color:#44505c}
.dc-save{font-size:11px;margin:2px 3px;padding:0 6px}
.dc-map rect.dcsel{fill-opacity:.85}
.dc-map [data-pos]{cursor:pointer}
.dc-map text{user-select:none}"

dcapsTab <- function(ns) {
  tabPanel("RFLP / CAPS / dCAPS", value = "dcaps", br(),
    tags$style(HTML(.dc_css)),
    tags$script(HTML("
Shiny.addCustomMessageHandler('dc_scroll', function(m){ var e=document.getElementById(m.id); if(e){ e.scrollIntoView({behavior:'smooth', block:'center'}); } });
(function regsv(){
  if (!(window.Shiny && Shiny.addCustomMessageHandler && window.SeqView && window.SeqIO)) return setTimeout(regsv, 60);
  if (window.__dcSv) return; window.__dcSv = true; var V = {};
  function get(id, mark){ if (V[id]) return V[id]; var el = document.getElementById(id); if (!el) return null;
    V[id] = SeqView.mount(el, { extraMenu: function(p, b){ if (!p || !mark) return [];
      return [['Mark as SNP position (' + p + (b ? ', ' + b : '') + ')', function(){ Shiny.setInputValue(mark, {pos: p, base: b, n: Math.random()}, {priority: 'event'}); }],
              ['Clear the SNP mark', function(){ Shiny.setInputValue(mark, {pos: 0, base: '', n: Math.random()}, {priority: 'event'}); }]]; } });
    return V[id]; }
  Shiny.addCustomMessageHandler('dc_sv_load', function(m){ var v = get(m.id, m.mark); if (!v) return;
    var old = v._dcKey; v._dcKey = m.key; v.openBytes(m.key, m.name, SeqIO.b64ToU8(m.b64), {local: false}); if (old && old !== m.key) v.close(old); v.select(m.key);
    if (m.a > 0) setTimeout(function(){ try { v.setSel(m.a - 1, m.b); v.scrollToPos(m.a - 1, true); v.invalidate(); } catch(e){} }, 80); });
  Shiny.addCustomMessageHandler('dc_toggle', function(m){ var e = document.getElementById(m.id); if (e) e.style.display = m.show ? '' : 'none'; });
  Shiny.addCustomMessageHandler('dc_sv_sel', function(m){ var v = V[m.id]; if (!v || !v.doc) return;
    try { v.setSel(m.a - 1, m.b); v.scrollToPos(m.a - 1, true); v.invalidate(); } catch(e){} });
})();
(function(){
  var menu=null, sel=[];
  function box(t){ return t.closest ? t.closest('.dc-map') : null; }
  function paint(){ document.querySelectorAll('rect[data-pos]').forEach(function(e){ var q=parseInt(e.getAttribute('data-pos')); if(sel.indexOf(q)>=0) e.classList.add('dcsel'); else e.classList.remove('dcsel'); }); }
  function closeMenu(){ if(menu){ menu.remove(); menu=null; } }
  document.addEventListener('click', function(ev){
    if(menu && !menu.contains(ev.target)) closeMenu();
    var t=ev.target.closest && ev.target.closest('.dc-map [data-pos]'); if(!t) return;
    var p=parseInt(t.getAttribute('data-pos')); sel=[p]; paint();
  });
  document.addEventListener('contextmenu', function(ev){
    var t=ev.target.closest && ev.target.closest('.dc-map [data-pos]'); if(!t) return;
    ev.preventDefault(); closeMenu();
    var p=parseInt(t.getAttribute('data-pos')), b=t.getAttribute('data-base')||''; sel=[p]; paint();
    var holder=t.closest('[data-mark]'); var id=holder?holder.getAttribute('data-mark'):null; if(!id) return;
    menu=document.createElement('div');
    menu.style.cssText='position:fixed;z-index:9999;background:#fff;border:1px solid #c9d2dc;border-radius:6px;box-shadow:0 4px 14px rgba(0,0,0,.2);padding:4px 0;font-size:14px;min-width:230px;left:'+ev.clientX+'px;top:'+ev.clientY+'px';
    function item(txt, fn){ var d=document.createElement('div'); d.textContent=txt; d.style.cssText='padding:6px 14px;cursor:pointer'; d.onmouseenter=function(){d.style.background='#e7f0ff';}; d.onmouseleave=function(){d.style.background='';}; d.onclick=function(){ fn(); closeMenu(); }; menu.appendChild(d); }
    item('Mark as SNP position ('+p+(b?', '+b:'')+')', function(){ Shiny.setInputValue(id, {pos:p, base:b, n:Math.random()}, {priority:'event'}); });
    item('Clear the SNP mark', function(){ Shiny.setInputValue(id, {pos:0, base:'', n:Math.random()}, {priority:'event'}); });
    document.body.appendChild(menu);
  });
  function dl(b,n){ var a=document.createElement('a'); a.href=URL.createObjectURL(b); a.download=n; document.body.appendChild(a); a.click(); setTimeout(function(){ URL.revokeObjectURL(a.href); a.remove(); }, 800); }
  function out(xml, w, h, fmt, fn){
    if(fmt==='svg'){ dl(new Blob([xml],{type:'image/svg+xml'}), fn+'.svg'); return; }
    var img=new Image();
    img.onload=function(){ var k=Math.min(3, 16000/Math.max(w,h)), cv=document.createElement('canvas'); cv.width=Math.round(w*k); cv.height=Math.round(h*k); var x=cv.getContext('2d');
      if(fmt==='jpg'){ x.fillStyle='#ffffff'; x.fillRect(0,0,cv.width,cv.height); }
      x.drawImage(img,0,0,cv.width,cv.height); cv.toBlob(function(b){ dl(b, fn+'.'+fmt); }, fmt==='jpg'?'image/jpeg':'image/png', 0.95); };
    img.src='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(xml);
  }
  window.dcSave=function(id, fmt){
    var s=document.getElementById(id); if(!s) return; var fn=s.getAttribute('data-fn')||'gel';
    var vb=s.viewBox.baseVal, w=vb.width, h=vb.height, c=s.cloneNode(true); c.setAttribute('width', w); c.setAttribute('height', h);
    out(new XMLSerializer().serializeToString(c), w, h, fmt, fn);
  };
  window.dcSaveMap=function(id, fmt){
    var box=document.getElementById(id); if(!box) return; var svgs=box.querySelectorAll('svg'); if(!svgs.length) return;
    var W=0, H=0, parts=[], ser=new XMLSerializer();
    svgs.forEach(function(s){ var vb=s.viewBox.baseVal; W=Math.max(W, vb.width);
      var inner=''; for(var i=0;i<s.childNodes.length;i++){ inner+=ser.serializeToString(s.childNodes[i]); }
      parts.push('<g transform=\\'translate(0,'+H+')\\'>'+inner+'</g>'); H+=vb.height+4; });
    var xml='<svg xmlns=\\'http://www.w3.org/2000/svg\\' viewBox=\\'0 0 '+W+' '+H+'\\' width=\\''+W+'\\' height=\\''+H+'\\' font-family=\\'Consolas,Menlo,DejaVu Sans Mono,monospace\\'><rect width=\\'100%\\' height=\\'100%\\' fill=\\'#ffffff\\'/>'+parts.join('')+'</svg>';
    out(xml, W, H, fmt, 'sequence_map');
  };
})();
")),
    fluidRow(class = "sg-siderow",
      column(4,
        .pr_card("Sequence and SNP",
          radioButtons(ns("dc_src"), NULL, c("Paste or upload" = "paste", "The template of the Design tab" = "design", "A sequence of step 1" = "pool")),
          conditionalPanel(sprintf("input['%s'] == 'paste'", ns("dc_src")),
            textAreaInput(ns("dc_txt"), NULL, rows = 6, placeholder = "Plain sequence or FASTA: the complete amplicon, or only about 50 bases around the SNP. Mark the SNP like [C/T] (wild type / mutant)."),
            fileInput(ns("dc_file"), NULL, buttonLabel = "File ...", placeholder = "no file")),
          conditionalPanel(sprintf("input['%s'] == 'pool'", ns("dc_src")), selectInput(ns("dc_pick"), "Sequence", choices = NULL)),
          fluidRow(column(4, numericInput(ns("dc_pos"), "SNP position", NA, 1, step = 1)),
                   column(4, textInput(ns("dc_wt"), "Wild type", "")), column(4, textInput(ns("dc_mut"), "Mutant", ""))),
          helpText("The SNP can be marked in the sequence as [C/T], or by an IUPAC letter (R, Y, S, W, K, M), or given here by its position and the two alleles. ",
                   "The position and alleles typed here are used when the sequence has no mark.")),
        .pr_card("What do you want?",
          radioButtons(ns("dc_mode"), NULL, c("Design the primers and the enzyme" = "design", "I have my primers: find the enzyme only" = "own")),
          conditionalPanel(sprintf("input['%s'] == 'design'", ns("dc_mode")),
            fluidRow(column(6, numericInput(ns("dc_pmin"), "Product (bp) from", 150, 80, step = 10)), column(6, numericInput(ns("dc_pmax"), "to", 600, 100, step = 10))),
            helpText("Primers on both sides of the SNP, then the enzymes for the best pairs: CAPS first (the SNP itself changes the site), dCAPS (a primer with a mismatch) when more mismatches are allowed below. ",
                     "The fragments of the two alleles should differ by 25 bp or more to be seen on a gel."),
            actionButton(ns("dc_dgo"), "Design primers and enzymes", class = "btn-primary", icon = icon("scissors")))),
        conditionalPanel(sprintf("input['%s'] == 'own'", ns("dc_mode")),
        .pr_card("Primers and amplicon (optional)",
          uiOutput(ns("dc_annsum")),
          fluidRow(column(6, selectInput(ns("dc_af"), "Forward primer annotated in the sequence", choices = c("(none)" = ""))),
                   column(6, selectInput(ns("dc_ar"), "Reverse primer annotated in the sequence", choices = c("(none)" = "")))),
          selectInput(ns("dc_pair"), "Primer pair of the Design tab", choices = c("(none)" = "")),
          fluidRow(column(6, selectInput(ns("dc_lf"), "Forward from the Quality list", choices = c("(none)" = ""))),
                   column(6, selectInput(ns("dc_lr"), "Reverse from the Quality list", choices = c("(none)" = "")))),
          textInput(ns("dc_f"), "Forward primer (5' end of the amplicon)", "", placeholder = "optional, 5'->3'"),
          textInput(ns("dc_r"), "Reverse primer (3' end of the amplicon)", "", placeholder = "optional, 5'->3'"),
          helpText("Leave all empty to use the whole sequence as the amplicon. For a dCAPS design the primer next to the SNP replaces the primer on that side; ",
                   "the other end of the amplicon stays where it is here."))),
        .pr_card("Options",
          numericInput(ns("dc_mm"), "Most mismatches in the primer (0 = CAPS only)", 1, 0, 3, 1),
          checkboxInput(ns("dc_end3"), "Allow a mismatch at the last base (3' end) of the primer", FALSE),
          checkboxInput(ns("dc_iis"), "Include enzymes that cut outside their site (type IIS)", TRUE),
          checkboxInput(ns("dc_known"), "Only enzymes with a known cut position (hides 13 whose cut is estimated)", FALSE),
          textInput(ns("dc_only"), "Only these enzymes (optional)", "", placeholder = "e.g. HaeIII, MspI, TaqI"),
          radioButtons(ns("dc_sizes"), "Fragment sizes", c("Automatic (sequence of 100 bases or more)" = "auto", "Always" = "yes", "Never" = "no")),
          conditionalPanel(sprintf("input['%s'] == 'own'", ns("dc_mode")), actionButton(ns("dc_go"), "Find enzymes", class = "btn-primary", icon = icon("scissors"))))),
      column(8,
        .pr_card("Sequence",
          uiOutput(ns("dc_seq_hint")),
          fluidRow(
            column(3, radioButtons(ns("dc_allele"), "Allele shown", c("Wild type" = "WT", "Mutant" = "Mutant"), inline = TRUE)),
            column(9, div(style = "padding-top:26px",
              checkboxInput(ns("dc_prod"), "Show the PCR product (primer changes included)", TRUE)))),
          div(class = "mb-2", actionButton(ns("dc_go_snp"), "Go to the SNP", icon = icon("crosshairs")), " ",
              actionButton(ns("dc_go_site"), "Go to the site", icon = icon("scissors")),
              tags$span(class = "text-muted pr-small", " Right-click a base > Mark as SNP position. Feature, Primer, Find, Enzymes and Save are in the toolbar of the viewer.")),
          tags$style(HTML(sprintf("#%s{height:680px} #%s .sgv{height:680px}", ns("dc_sv"), ns("dc_sv")))),
          div(id = ns("dc_sv"), class = "sgv-host")),

        conditionalPanel(sprintf("input['%s'] == 'design'", ns("dc_mode")),
          .pr_card("Designed primers and enzymes",
            uiOutput(ns("dz_msg")), DT::DTOutput(ns("dz_tbl")),
            helpText("Click a row: the sizes, the map and the gel of that design appear below and in the viewer."),
            div(class = "mt-2 d-flex flex-wrap gap-2", actionButton(ns("dz_send"), "Send the primers to the Quality list", icon = icon("arrow-right")),
                downloadButton(ns("dz_dl"), "Designs (CSV)"), downloadButton(ns("dz_dlq"), "Quality (CSV)")),
            h6(class = "mt-3", "Quality of the primers of the selected design"), DT::DTOutput(ns("dz_q")))),
        .pr_card("Enzymes that tell the two alleles apart",
          uiOutput(ns("dc_msg")),
          selectInput(ns("dc_show"), "Show", c("All" = "all")),
          DT::DTOutput(ns("dc_tbl")),
          div(class = "mt-2", downloadButton(ns("dc_dl"), "CSV"), " ",
              actionButton(ns("dc_send"), "Send the dCAPS primer to Quality", icon = icon("arrow-right")))),
        .pr_card("Selected design", uiOutput(ns("dc_detail")), uiOutput(ns("dc_where"))),
        .pr_card("Genotypes on the gel", uiOutput(ns("dc_gel"))))))
}

# ---- drawing helpers: genotype gel ------------------------------------------------------------------------------------
.dc_marked <- function(chars, mm = integer(), snp = integer(), site = integer()) {
  cls <- character(length(chars)); cls[mm] <- "dc-mm"; cls[snp] <- "dc-snp"
  cls[site] <- trimws(paste(cls[site], "dc-site"))
  r <- rle(cls); pos <- 0L
  paste(vapply(seq_along(r$lengths), function(k) {
    t <- paste(chars[pos + seq_len(r$lengths[k])], collapse = ""); pos <<- pos + r$lengths[k]
    if (nzchar(r$values[k])) sprintf('<span class="%s">%s</span>', r$values[k], t) else t
  }, ""), collapse = "")
}
.dc_line <- function(label, html) sprintf('<span class="dc-lab">%s</span>5\' %s 3\'', label, html)

.dc_esc <- function(x) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", x, fixed = TRUE), fixed = TRUE), fixed = TRUE)
.dc_txt <- function(x, y, t, anchor = "start", sz = 10, fill = "#cfd8e3", weight = "normal")
  sprintf('<text x="%.1f" y="%.1f" font-size="%s" fill="%s" text-anchor="%s" font-weight="%s">%s</text>', x, y, sz, fill, anchor, weight, .dc_esc(t))
# one band: soft glow plus a sharp core; brightness follows the share of the DNA of the lane
.dc_band <- function(uid, cx, y, w, share) {
  op <- min(1, 0.25 + 0.75 * sqrt(share))
  sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="6" rx="3" fill="#bfe0ff" opacity="%.2f" filter="url(#%sglow)"/><rect x="%.1f" y="%.1f" width="%.1f" height="2.8" rx="1.4" fill="#f2f9ff" opacity="%.2f"/>',
          cx - w / 2, y - 1.6, w, op * 0.85, uid, cx - w / 2, y, w, op)
}
.dc_gel_defs <- function(uid) sprintf('<defs><linearGradient id="%1$sbg" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#232a33"/><stop offset="1" stop-color="#0c1016"/></linearGradient><filter id="%1$sglow" x="-30%%" y="-400%%" width="160%%" height="900%%"><feGaussianBlur stdDeviation="2.4"/></filter></defs>', uid)

# lanes: list of list(title, sub, bands = data.frame(size, share)); same size scale for every picture.
# axis = TRUE writes the sizes at the left (no ladder); labels = TRUE writes each size next to its band.
.dc_gel_svg <- function(lanes, scale_sizes, uid, axis = TRUE, labels = FALSE, lane_w = 78, h = 300, fn = "gel") {
  h0 <- 66; h1 <- h - 18
  lo <- log10(min(scale_sizes) * 0.7); hi <- log10(max(scale_sizes) * 1.3)
  yof <- function(s) h0 + (hi - log10(s)) / (hi - lo) * (h1 - h0)
  x0 <- if (axis) 56 else 8; w <- x0 + length(lanes) * lane_w + (if (labels) 34 else 8)
  el <- c(.dc_gel_defs(uid), sprintf('<rect x="0" y="0" width="%d" height="%d" rx="8" fill="url(#%sbg)"/>', w, h, uid))
  if (axis) {
    sz <- sort(unique(unlist(lapply(lanes, function(l) l$bands$size))), decreasing = TRUE); y <- yof(sz); ty <- y
    for (i in seq_along(ty)[-1]) ty[i] <- max(ty[i], ty[i - 1] + 11)
    el <- c(el, vapply(seq_along(sz), function(i) sprintf('<path d="M48 %.1f h5" stroke="#6b7785" stroke-width="1"/>', y[i]), ""),
            vapply(seq_along(sz), function(i) .dc_txt(44, ty[i] + 3.5, sz[i], "end", 10, "#9fb0c3"), ""))
  }
  for (k in seq_along(lanes)) {
    l <- lanes[[k]]; cx <- x0 + (k - 0.5) * lane_w; bw <- lane_w * 0.62
    el <- c(el, .dc_txt(cx, 20, l$title, "middle", 15, "#ffffff", "bold"), if (nzchar(l$sub)) .dc_txt(cx, 34, l$sub, "middle", 9.5, "#9fb0c3"),
            sprintf('<rect x="%.1f" y="46" width="%.1f" height="10" rx="2" fill="#05070a" stroke="#3b4754" stroke-width="1"/>', cx - bw / 2, bw))
    for (j in seq_len(nrow(l$bands))) {
      s <- l$bands$size[j]; el <- c(el, .dc_band(uid, cx, yof(s), bw, l$bands$share[j]))
    }
    if (labels && nrow(l$bands)) {
      o <- order(l$bands$size, decreasing = TRUE); sz <- l$bands$size[o]; ly <- yof(sz)
      for (i in seq_along(ly)[-1]) ly[i] <- max(ly[i], ly[i - 1] + 12)
      el <- c(el, vapply(seq_along(sz), function(i) .dc_txt(cx + bw / 2 + 5, ly[i] + 4, sz[i], "start", 10.5, "#dbe6f2"), ""))
    }
  }
  HTML(sprintf('<svg id="%ssvg" data-fn="%s" class="dc-gel" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" font-family="Arial,Helvetica,sans-serif">%s</svg>', uid, fn, w, h, w, h, paste(el, collapse = "")))
}
.dc_save_btns <- function(uid) {
  b <- function(f) sprintf('<button type="button" class="btn btn-outline-secondary btn-sm dc-save" onclick="dcSave(\'%ssvg\',\'%s\')">%s</button>', uid, f, toupper(f))
  HTML(paste0('<div><span class="text-muted pr-small">Save</span> ', b("svg"), b("png"), b("jpg"), '</div>'))
}

# ---- drawing helpers: sequence map (like a SnapGene sequence view) ----------------------------------------------------------
# seq: the sequence drawn (template, or the PCR product); tpl: the template (primers are compared with it); chg: bases changed by the primer
# prim: list of list(start, end, strand "+"/"-", name, seq 5'->3', kind); sites: data.frame(Start, End, CutTop, CutBot); label: text of the site bar
.dc_map_html <- function(seq, tpl, snp, chg, prim, sites, label, amp, hits, win, per_line, color, id_prefix) {
  b <- strsplit(seq, "")[[1]]; tb <- strsplit(tpl, "")[[1]]
  cmp <- function(x) { y <- unname(.pr_comp[x]); y[is.na(y)] <- "N"; y }
  cb <- cmp(b); tcb <- cmp(tb)
  cw <- 9.6; ml <- 58; mr <- 58; W <- ml + per_line * cw + mr; RH <- list(prim = 32, amp = 16, snp = 28, site = 30)
  basecol <- c(A = "#2e9e5b", C = "#2b6fd6", G = "#d98200", T = "#d33f49")
  starts <- seq.int(win[1], win[2], by = per_line); out <- character(length(starts))
  for (k in seq_along(starts)) {
    s0 <- starts[k]; e0 <- min(win[2], s0 + per_line - 1L); len <- e0 - s0 + 1L
    xl <- function(i) ml + (i - s0) * cw; xc <- function(i) xl(i) + cw / 2
    clip <- function(a, z) { a2 <- max(a, s0); z2 <- min(z, e0); if (a2 <= z2) c(a2, z2) else NULL }
    pcs <- function(strand) Filter(Negate(is.null), lapply(Filter(function(p) p$strand == strand, prim), function(p) { r <- clip(p$start, p$end); if (is.null(r)) NULL else c(p, list(a = r[1], z = r[2])) }))
    fw <- pcs("+"); rv <- pcs("-")
    ampc <- if (!is.null(amp)) clip(amp[1], amp[2]) else NULL
    snp_here <- !is.na(snp$pos) && snp$pos >= s0 && snp$pos <= e0
    sit <- list(); if (!is.null(sites) && nrow(sites)) for (j in seq_len(nrow(sites))) { r <- clip(sites$Start[j], sites$End[j]); if (!is.null(r)) sit[[length(sit) + 1L]] <- list(a = r[1], z = r[2], j = j) }
    # greedy rows for overlapping site bars
    srow <- integer(length(sit)); ends <- integer()
    for (j in seq_along(sit)) { r <- which(ends < sit[[j]]$a - 1L)[1]; if (is.na(r)) { ends <- c(ends, sit[[j]]$z); r <- length(ends) } else ends[r] <- sit[[j]]$z; srow[j] <- r }
    # vertical layout
    y <- 6; ya_amp <- NA; ya <- numeric()
    if (!is.null(ampc)) { ya_amp <- y; y <- y + RH$amp }
    for (i in seq_along(fw)) { ya[i] <- y; y <- y + RH$prim }
    ruler_y <- y + 2; top_y <- ruler_y + 18; lad_y <- top_y + 18; bot_y <- lad_y + 9; y <- bot_y + 18 + 10
    ys_snp <- NA; if (snp_here) { ys_snp <- y; y <- y + RH$snp }
    ys_site <- numeric(); for (r in seq_len(max(c(0L, srow)))) { ys_site[r] <- y; y <- y + RH$site }
    yb <- numeric(); for (i in seq_along(rv)) { yb[i] <- y; y <- y + RH$prim }
    H <- y + 12
    el <- character()
    # background marks: sites, found text, SNP column
    for (s in sit) el <- c(el, sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="#ffe9c2"/>', xl(s$a), top_y - 2, (s$z - s$a + 1) * cw, bot_y + 20 - top_y))
    if (!is.null(hits) && nrow(hits)) for (j in seq_len(nrow(hits))) { r <- clip(hits$start[j], hits$end[j]); if (!is.null(r)) el <- c(el, sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="#ffe14d"/>', xl(r[1]), top_y - 2, (r[2] - r[1] + 1) * cw, bot_y + 20 - top_y)) }
    if (snp_here) el <- c(el, sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="#cfe3ff" stroke="#2c7be5" stroke-width="1.2" rx="2"/>', xl(snp$pos), top_y - 3, cw, bot_y + 22 - top_y))
    # ruler and the ladder between the strands
    idx <- s0:e0; tk <- idx[idx %% 10L == 0L]
    el <- c(el, sprintf('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#9aa5b1"/>', ml, lad_y + 4.5, ml + len * cw, lad_y + 4.5),
            sprintf('<path d="%s" stroke="#9aa5b1" stroke-width="1"/>', paste0("M", sprintf("%.1f", xc(idx)), " ", lad_y + 1.5, "v6", collapse = "")))
    if (length(tk)) el <- c(el, sprintf('<path d="%s" stroke="#6b7785" stroke-width="1.2"/>', paste0("M", sprintf("%.1f", xc(tk)), " ", ruler_y + 10, "v7", collapse = "")),
                            vapply(tk, function(i) .dc_txt(xc(i), ruler_y + 8, i, "middle", 10, "#6b7785"), ""))
    # letters
    ischg <- idx %in% chg; isnp <- !is.na(snp$pos) & idx == snp$pos
    fillv <- if (color) unname(basecol[b[idx]]) else rep("#1f2933", len); fillv[is.na(fillv)] <- "#1f2933"
    fillc <- if (color) unname(basecol[cb[idx]]) else rep("#1f2933", len); fillc[is.na(fillc)] <- "#1f2933"
    fillv[ischg] <- "#c0172b"; fillc[ischg] <- "#c0172b"; fillv[isnp] <- "#0b3d91"; fillc[isnp] <- "#0b3d91"
    wt_ <- ifelse(ischg | isnp, "bold", "normal")
    el <- c(el, sprintf('<rect data-pos="%d" data-base="%s" x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="#ffe14d" fill-opacity="0"/>', idx, tb[idx], xl(idx), top_y - 2, cw, bot_y + 20 - top_y),
            sprintf('<text data-pos="%d" data-base="%s" x="%.1f" y="%.1f" font-size="14.5" text-anchor="middle" fill="%s" font-weight="%s">%s</text>', idx, tb[idx], xc(idx), top_y + 13.5, fillv, wt_, b[idx]),
            sprintf('<text data-pos="%d" data-base="%s" x="%.1f" y="%.1f" font-size="14.5" text-anchor="middle" fill="%s" font-weight="%s">%s</text>', idx, tb[idx], xc(idx), bot_y + 13.5, fillc, wt_, cb[idx]),
            .dc_txt(ml - 8, top_y + 13, s0, "end", 10.5, "#9aa5b1"), .dc_txt(ml + len * cw + 8, top_y + 13, e0, "start", 10.5, "#6b7785"))
    # cuts of the enzyme (top strand, bottom strand, joined through the ladder)
    if (!is.null(sites) && nrow(sites)) for (j in seq_len(nrow(sites))) {
      ct <- sites$CutTop[j]; cbm <- sites$CutBot[j]; tin <- ct >= s0 && ct <= e0; bin <- cbm >= s0 && cbm <= e0
      xt <- xl(ct) + cw; xb <- xl(cbm) + cw
      if (tin) el <- c(el, sprintf('<path d="M%.1f %.1f V%.1f" stroke="#e03131" stroke-width="2.2"/><path d="M%.1f %.1f h8 l-4 7 z" fill="#e03131"/>', xt, top_y - 1, top_y + 17, xt - 4, top_y - 9))
      if (bin) el <- c(el, sprintf('<path d="M%.1f %.1f V%.1f" stroke="#e03131" stroke-width="2.2"/><path d="M%.1f %.1f h8 l-4 -7 z" fill="#e03131"/>', xb, bot_y + 1, bot_y + 19, xb - 4, bot_y + 28))
      if (tin && bin && abs(xt - xb) > 0.5) el <- c(el, sprintf('<path d="M%.1f %.1f V%.1f H%.1f V%.1f" stroke="#e03131" stroke-width="1.4" fill="none" stroke-dasharray="2 2"/>', xt, top_y + 17, lad_y + 4.5, xb, bot_y + 1))
    }
    # amplicon bar
    if (!is.null(ampc)) el <- c(el, sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="6" rx="3" fill="#33475b" opacity="0.8"><title>Amplicon %d-%d (%d bp)</title></rect>', xl(ampc[1]), ya_amp + 5, (ampc[2] - ampc[1] + 1) * cw, amp[1], amp[2], amp[2] - amp[1] + 1L),
                            if (amp[1] >= s0) .dc_txt(xl(ampc[1]) + 2, ya_amp + 3.5, sprintf("Amplicon %d-%d (%d bp)", amp[1], amp[2], amp[2] - amp[1] + 1L), "start", 10, "#33475b"))
    # primers: an arrow with the bases inside; red where the primer differs from the template
    draw_prim <- function(p, y0, rev) {
      pr_b <- strsplit(p$seq, "")[[1]]; L <- length(pr_b)
      pos <- p$a:p$z
      let <- if (!rev) pr_b[pos - p$start + 1L] else rev(pr_b)[pos - p$start + 1L]      # letters as they stand under the strand they are read on
      ref <- if (!rev) tb[pos] else tcb[pos]
      bad <- !is.na(let) & let != ref
      x1 <- xl(p$a); x2 <- xl(p$z) + cw; bh <- 18; by <- y0 + 12; hd <- 8
      tail_ok <- if (!rev) p$a == p$start else p$z == p$end; head_ok <- if (!rev) p$z == p$end else p$a == p$start
      pts <- if (!rev) { if (head_ok) c(x1, by, x2 - hd, by, x2, by + bh / 2, x2 - hd, by + bh, x1, by + bh) else c(x1, by, x2, by, x2, by + bh, x1, by + bh) }
             else      { if (head_ok) c(x2, by, x1 + hd, by, x1, by + bh / 2, x1 + hd, by + bh, x2, by + bh) else c(x2, by, x1, by, x1, by + bh, x2, by + bh) }
      fillc <- if (identical(p$kind, "dCAPS")) "#fbe4ff" else "#ece4fb"; strk <- if (identical(p$kind, "dCAPS")) "#c026d3" else "#7c3aed"
      e <- sprintf('<polygon points="%s" fill="%s" stroke="%s" stroke-width="1.4"><title>%s %d-%d  5\'-%s-3\'</title></polygon>', paste(sprintf("%.1f,%.1f", pts[c(TRUE, FALSE)], pts[c(FALSE, TRUE)]), collapse = " "), fillc, strk, .dc_esc(p$name), p$start, p$end, p$seq)
      if (any(bad)) e <- c(e, sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="%d" fill="#ffb3b3"/>', xl(pos[bad]), by + 1, cw, bh - 2))
      e <- c(e, sprintf('<text x="%.1f" y="%.1f" font-size="12" text-anchor="middle" fill="%s" font-weight="%s">%s</text>', xc(pos), by + 13, ifelse(bad, "#b00020", "#4a1d73"), ifelse(bad, "bold", "normal"), let))
      if (p$a == max(p$start, s0) || p$a == s0) e <- c(e, .dc_txt(if (!rev) x1 else x1, y0 + 8.5, p$name, "start", 11, strk, "bold"))
      e
    }
    for (i in seq_along(fw)) el <- c(el, draw_prim(fw[[i]], ya[i], FALSE))
    for (i in seq_along(rv)) el <- c(el, draw_prim(rv[[i]], yb[i], TRUE))
    # SNP label
    if (snp_here) {
      t <- if (nzchar(snp$wt) && nzchar(snp$mut)) sprintf("SNP %s>%s (%d)", snp$wt, snp$mut, snp$pos) else sprintf("SNP (%d)", snp$pos); bw <- nchar(t) * 6.6 + 14; cx <- xc(snp$pos)
      bx <- min(max(cx - bw / 2, ml - 20), ml + len * cw - bw + 40)
      el <- c(el, sprintf('<path d="M%.1f %.1f V%.1f" stroke="#2c7be5" stroke-width="1.4"/><rect x="%.1f" y="%.1f" width="%.1f" height="19" rx="9" fill="#e7f0ff" stroke="#2c7be5"/>', cx, bot_y + 22, ys_snp + 6, bx, ys_snp + 5, bw),
              .dc_txt(bx + bw / 2, ys_snp + 18, t, "middle", 11.5, "#0b3d91", "bold"))
    }
    # site bars with the enzyme name
    for (jj in seq_along(sit)) { s <- sit[[jj]]; yy <- ys_site[srow[jj]]; x1 <- xl(s$a); wd <- (s$z - s$a + 1) * cw
      tl <- nchar(label) * 6.4; ta <- if (x1 + tl > ml + len * cw + 40) "end" else "start"
      el <- c(el, sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="9" rx="3" fill="#f08c00"><title>%s</title></rect>', x1, yy + 2, wd, .dc_esc(label)),
              .dc_txt(if (ta == "start") x1 else x1 + wd, yy + 22, label, ta, 11.5, "#8a4b00", "bold")) }
    out[k] <- sprintf('<svg id="%s-%d" viewBox="0 0 %.0f %.0f" font-family="Consolas,Menlo,\'DejaVu Sans Mono\',monospace" xmlns="http://www.w3.org/2000/svg" style="max-width:%.0fpx">%s</svg>',
                      id_prefix, k, W, H, W, paste(el, collapse = ""))
  }
  HTML(paste0('<div class="dc-map">', paste(out, collapse = ""), "</div>"))
}

.dc_frag_num <- function(x) as.integer(strsplit(x, " \\+ ")[[1]])

# the sequence at the SNP for the selected design (what the primer looks like and which allele gets the site)
.dc_detail_ui <- function(r, snp, sizes, fprimer = "", rprimer = "") {
  amp <- sprintf("Amplicon: bases %s-%s of the sequence (%s bp).", format(r$AmpFrom, big.mark = ","), format(r$AmpTo, big.mark = ","), format(r$Amplicon, big.mark = ","))
  head <- tags$p(strong(r$Enzyme), if (nzchar(r$Aliases)) paste0(" (", gsub(" ", ", ", r$Aliases), ")"), sprintf(" - %s - %s", r$Site, r$Category),
                 if (nzchar(r$Notes)) tags$span(class = "text-muted", paste0(" - ", r$Notes)))
  if (r$Type == "CAPS") {
    ch <- strsplit(snp$seq, "")[[1]]; a <- max(1L, snp$pos - 14L); b <- min(length(ch), snp$pos + 14L)
    one <- function(base) { x <- ch; x[snp$pos] <- base; i <- a:b
                            .dc_marked(x[i], snp = snp$pos - a + 1L, site = if (base == r$CutBase) intersect(seq_along(i), (r$SiteStart:(r$SiteStart + r$SiteLen - 1L)) - a + 1L) else integer()) }
    lines <- if (r$CutBase == snp$wt) c(.dc_line("Wild type (cut)", one(snp$wt)), .dc_line("Mutant", one(snp$mut))) else c(.dc_line("Wild type", one(snp$wt)), .dc_line("Mutant (cut)", one(snp$mut)))
    body <- tagList(tags$p("The SNP itself creates the site: no mismatch is needed, use ordinary primers on both sides."),
                    tags$pre(class = "dc-seq", HTML(paste(lines, collapse = "\n"))))
  } else {
    tp <- strsplit(r$PrimerTpl, "")[[1]]; pm <- strsplit(r$Primer, "")[[1]]; af <- strsplit(r$After, "")[[1]]
    mmi <- which(tp != pm); np <- length(pm); snpi <- np + 1L
    s0 <- r$SiteStart - r$FrameStart + 1L; sitei <- s0:(s0 + r$SiteLen - 1L); sitei <- sitei[sitei >= 1L & sitei <= np + 1L + length(af)]
    prod <- function(base) c(pm, base, af)
    lines <- c(.dc_line("Template", .dc_marked(c(tp, r$CutBase, af), snp = snpi)),
               .dc_line("Product, site made", .dc_marked(prod(r$CutBase), mm = mmi, snp = snpi, site = sitei)),
               .dc_line("Product, no site", .dc_marked(prod(r$OthBase), mm = mmi, snp = snpi)))
    other <- if (r$Dir == "F") rprimer else fprimer
    body <- tagList(
      tags$p(sprintf("%s primer (5'->3'): ", if (r$Dir == "F") "Forward" else "Reverse"), tags$code(r$Primer),
             sprintf(" - %d nt, Tm %.1f C, %d mismatch(es): %s. Its 3' end stops just before the SNP.", r$PrimerLen, r$PrimerTm, r$Mismatches, r$Change)),
      if (nzchar(other)) tags$p(sprintf("%s primer (your own): ", if (r$Dir == "F") "Reverse" else "Forward"), tags$code(other)),
      tags$pre(class = "dc-seq", HTML(paste(lines, collapse = "\n"))),
      tags$p(class = "text-muted pr-small", "Red: bases changed in the primer. Blue: the SNP (shown for the allele that gets the site, then for the other allele). Underlined: the recognition site (read on the strand of the primer)."))
  }
  tagList(head, body, if (sizes) tags$p(amp))
}

# ---- server ----------------------------------------------------------------------------------------------------
# input / output / session of the primer module, rv = its reactiveValues, prm = its primer parameters (reactive)
dcapsServer <- function(input, output, session, rv, prm, notify, add_primers) {
  ns <- session$ns
  hits <- reactiveVal(NULL)

  # --- choices: sequences of step 1, the pairs of the Design tab, the primers of the Quality list
  observe({
    p <- rv$pool
    ch <- if (is.null(p)) character() else setNames(seq_len(nrow(p)), paste0(p$ID, " ", p$Species, " (", p$Length, " nt)"))
    updateSelectInput(session, "dc_pick", choices = ch)
  })
  observe({
    d <- rv$design; pr <- if (!is.null(d) && identical(d$mode, "pcr")) d$pairs else NULL
    ch <- if (is.null(pr) || !nrow(pr)) c("(none)" = "") else c("(none)" = "", setNames(seq_len(nrow(pr)), sprintf("#%d  %s bp  %s ... / %s ...", seq_len(nrow(pr)), round(pr$product), substr(pr$F_seq, 1, 12), substr(pr$R_seq, 1, 12))))
    updateSelectInput(session, "dc_pair", choices = ch)
  })
  qlist <- reactive(tryCatch(pr_parse_primers(input$prim_txt), error = function(e) NULL))
  observe({
    q <- qlist(); ch <- if (is.null(q) || !nrow(q)) c("(none)" = "") else c("(none)" = "", setNames(q$Name, q$Name))
    updateSelectInput(session, "dc_lf", choices = ch); updateSelectInput(session, "dc_lr", choices = ch)
  })
  observeEvent(input$dc_pair, {
    i <- suppressWarnings(as.integer(input$dc_pair)); d <- rv$design
    if (is.na(i) || is.null(d$pairs) || i > nrow(d$pairs)) return()
    updateTextInput(session, "dc_f", value = d$pairs$F_seq[i]); updateTextInput(session, "dc_r", value = d$pairs$R_seq[i])
    updateSelectInput(session, "dc_lf", selected = ""); updateSelectInput(session, "dc_lr", selected = "")
  })
  observeEvent(input$dc_lf, { q <- qlist(); if (nzchar(.pr_nz(input$dc_lf, "")) && !is.null(q)) updateTextInput(session, "dc_f", value = q$Sequence[match(input$dc_lf, q$Name)]) })
  observeEvent(input$dc_lr, { q <- qlist(); if (nzchar(.pr_nz(input$dc_lr, "")) && !is.null(q)) updateTextInput(session, "dc_r", value = q$Sequence[match(input$dc_lr, q$Name)]) })

  # --- annotations: features and primers of a GenBank / SnapGene file (uploaded here, or sent from "Open and view files")
  dc_ann <- reactive({
    src <- .pr_nz(input$dc_src, "paste")
    if (src == "paste") {
      f <- input$dc_file; if (is.null(f) || !nrow(f)) return(NULL)
      tryCatch(pr_read_annot(f$datapath[1], f$name[1]), error = function(e) NULL)
    } else if (src == "pool") {
      p <- rv$pool; i <- suppressWarnings(as.integer(input$dc_pick))
      if (is.null(p) || length(i) != 1L || is.na(i) || i > nrow(p)) return(NULL)
      rv$ann[[p$ID[i]]]
    } else NULL
  })
  # the primers that can be used (a sequence of 12 bases or more), with a label for the lists
  dc_aprim <- reactive({
    a <- dc_ann(); if (is.null(a) || is.null(a$primers) || !nrow(a$primers)) return(NULL)
    pr <- a$primers[nchar(a$primers$Seq) >= 12L & a$primers$Strand %in% c("+", "-"), , drop = FALSE]
    if (!nrow(pr)) return(NULL)
    pr$Label <- sprintf("%s  (%d-%d, %s)", pr$Name, pr$Start, pr$End, ifelse(pr$Strand == "+", "forward", "reverse")); pr
  })
  # the forward / reverse pair that flanks the SNP (the closest pair); without a SNP the closest pair of the file
  dc_pick_pair <- function(pr, pos) {
    Fi <- which(pr$Strand == "+"); Ri <- which(pr$Strand == "-")
    if (!length(Fi) || !length(Ri)) return(list(f = if (length(Fi)) Fi[1] else NA_integer_, r = if (length(Ri)) Ri[1] else NA_integer_))
    g <- expand.grid(f = Fi, r = Ri); g <- g[pr$Start[g$f] < pr$End[g$r], , drop = FALSE]
    if (!nrow(g)) return(list(f = Fi[1], r = Ri[1]))
    span <- pr$End[g$r] - pr$Start[g$f]
    if (!is.na(pos)) { fl <- pr$End[g$f] < pos & pr$Start[g$r] > pos; if (any(fl)) { g <- g[fl, , drop = FALSE]; span <- span[fl] } }
    k <- which.min(span); list(f = g$f[k], r = g$r[k])
  }
  auto <- new.env(parent = emptyenv())            # the primers put in the boxes by this tab (they are replaced when the SNP changes, yours are not)
  fill_primers <- function() {
    pr <- dc_aprim(); pos <- suppressWarnings(as.integer(input$dc_pos)[1])
    curf <- toupper(trimws(.pr_nz(input$dc_f, ""))); curr <- toupper(trimws(.pr_nz(input$dc_r, "")))
    if (is.null(pr)) {                            # no annotated primers: take away the ones this tab had put
      if (!is.null(auto$f) && identical(curf, auto$f)) updateTextInput(session, "dc_f", value = "")
      if (!is.null(auto$r) && identical(curr, auto$r)) updateTextInput(session, "dc_r", value = "")
      auto$f <- auto$r <- NULL
      updateSelectInput(session, "dc_af", choices = c("(none)" = "")); updateSelectInput(session, "dc_ar", choices = c("(none)" = "")); return()
    }
    pk <- dc_pick_pair(pr, pos)
    fch <- c("(none)" = "", setNames(which(pr$Strand == "+"), pr$Label[pr$Strand == "+"])); rch <- c("(none)" = "", setNames(which(pr$Strand == "-"), pr$Label[pr$Strand == "-"]))
    fs <- if (is.na(pk$f)) "" else toupper(pr$Seq[pk$f]); rs <- if (is.na(pk$r)) "" else toupper(pr$Seq[pk$r])
    if (!nzchar(curf) || identical(curf, auto$f)) { updateTextInput(session, "dc_f", value = fs); auto$f <- if (nzchar(fs)) fs else NULL }
    if (!nzchar(curr) || identical(curr, auto$r)) { updateTextInput(session, "dc_r", value = rs); auto$r <- if (nzchar(rs)) rs else NULL }
    updateSelectInput(session, "dc_af", choices = fch, selected = if (is.na(pk$f)) "" else pk$f)
    updateSelectInput(session, "dc_ar", choices = rch, selected = if (is.na(pk$r)) "" else pk$r)
  }
  observeEvent(list(dc_ann(), input$dc_pos), fill_primers(), ignoreInit = FALSE)
  observeEvent(input$dc_af, { pr <- dc_aprim(); i <- suppressWarnings(as.integer(input$dc_af)); if (is.null(pr) || is.na(i) || i > nrow(pr)) return()
    s <- toupper(pr$Seq[i]); if (!identical(s, auto$f)) { auto$f <- NULL; updateTextInput(session, "dc_f", value = s); updateSelectInput(session, "dc_lf", selected = "") } })
  observeEvent(input$dc_ar, { pr <- dc_aprim(); i <- suppressWarnings(as.integer(input$dc_ar)); if (is.null(pr) || is.na(i) || i > nrow(pr)) return()
    s <- toupper(pr$Seq[i]); if (!identical(s, auto$r)) { auto$r <- NULL; updateTextInput(session, "dc_r", value = s); updateSelectInput(session, "dc_lr", selected = "") } })
  # a file that marks exactly one single-base variation (SNP / variation / mutation): its position is the SNP
  observeEvent(dc_ann(), {
    a <- dc_ann(); if (is.null(a) || !nrow(a$features) || !is.na(suppressWarnings(as.integer(input$dc_pos)[1]))) return()
    v <- a$features[a$features$Start == a$features$End & grepl("variation|snp|mutation|misc_difference|variant|polymorphism", a$features$Type, ignore.case = TRUE), , drop = FALSE]
    if (nrow(v) == 1L) { updateNumericInput(session, "dc_pos", value = v$Start); notify(sprintf("SNP position %d taken from the feature '%s'.", v$Start, v$Name), "message", 6) }
  })
  # the wild type base is read from the sequence as soon as the SNP position is set (it can still be typed over)
  observeEvent(input$dc_pos, {
    pre <- tryCatch(dc_pre(), error = function(e) NULL); p <- suppressWarnings(as.integer(input$dc_pos)[1])
    if (is.null(pre) || is.na(p) || p < 1L || p > nchar(pre$seq) || nzchar(trimws(.pr_nz(input$dc_wt, "")))) return()
    b <- substr(pre$seq, p, p); if (b %in% c("A", "C", "G", "T")) updateTextInput(session, "dc_wt", value = b)
  }, ignoreInit = TRUE)
  output$dc_annsum <- renderUI({
    a <- dc_ann(); pr <- dc_aprim(); if (is.null(a)) return(NULL)
    tags$p(class = "pr-small text-success", sprintf("%d feature(s) and %d primer(s) read from the sequence. %s", nrow(a$features), if (is.null(pr)) 0L else nrow(pr),
      if (is.null(pr)) "No primer is annotated: type or choose the primers below." else "The primer pair around the SNP is put in the boxes below: only the SNP position is left to set."))
  })
  output$dc_anncard <- renderUI({
    a <- dc_ann(); if (is.null(a) || (!nrow(a$features) && !nrow(a$primers))) return(NULL)
    .pr_card("Features and primers of the sequence",
      uiOutput(ns("dc_annhint")), DT::DTOutput(ns("dc_anntbl")),
      div(class = "mt-2", actionButton(ns("dc_ann_snp"), "Use the start of the selected row as the SNP position", icon = icon("crosshairs"))))
  })
  ann_table <- reactive({
    a <- dc_ann(); req(a)
    f <- if (nrow(a$features)) data.frame(Kind = "Feature", Name = a$features$Name, Type = a$features$Type, Start = a$features$Start, End = a$features$End, Strand = a$features$Strand, stringsAsFactors = FALSE) else NULL
    q <- if (nrow(a$primers)) data.frame(Kind = "Primer", Name = a$primers$Name, Type = "primer", Start = a$primers$Start, End = a$primers$End, Strand = a$primers$Strand, stringsAsFactors = FALSE) else NULL
    d <- rbind(f, q); d[order(d$Start, d$End), , drop = FALSE]
  })
  output$dc_anntbl <- DT::renderDT(DT::datatable(ann_table(), rownames = FALSE, selection = "single", options = list(scrollX = TRUE, pageLength = 10, dom = "ftp")))
  output$dc_annhint <- renderUI({
    pos <- suppressWarnings(as.integer(input$dc_pos)[1]); d <- ann_table()
    if (is.na(pos)) return(helpText("Select a row and use the button to take its start as the SNP position, or right-click the SNP base on the map."))
    k <- d[d$Start <= pos & d$End >= pos, , drop = FALSE]
    tags$p(class = "pr-small", if (nrow(k)) sprintf("The SNP (position %d) is inside: %s.", pos, paste(sprintf("%s (%s)", k$Name, k$Type), collapse = ", ")) else sprintf("The SNP (position %d) is not inside an annotated feature.", pos))
  })
  observeEvent(input$dc_ann_snp, {
    i <- input$dc_anntbl_rows_selected; if (!length(i)) return(notify("Select a row of the table first.", "warning"))
    updateNumericInput(session, "dc_pos", value = ann_table()$Start[i[1]])
  })

  # --- run
  dc_run <- function(over = list()) {
    ov <- function(k) if (!is.null(over[[k]])) over[[k]] else input[[k]]
    res <- tryCatch(withProgress(message = "Looking for enzymes ...", value = 0.3, {
      txt <- switch(.pr_nz(input$dc_src, "paste"),
        pool = { p <- rv$pool; i <- as.integer(input$dc_pick)
                 if (is.null(p) || length(i) != 1L || is.na(i)) stop("No sequence of step 1 chosen."); p$Sequence[i] },
        design = { d <- rv$design; if (is.null(d$tpl)) stop("Run the Design tab first: there is no template there yet."); d$tpl },
        .pr_read_txt(input$dc_txt, input$dc_file))
      if (!length(txt) || !any(nzchar(trimws(txt)))) stop("Paste a sequence first.")
      sn <- dc_parse_snp(txt, input$dc_pos, input$dc_wt, input$dc_mut)
      n <- nchar(sn$seq); af <- 1L; at <- n; fpos <- rpos <- NULL
      f <- .pr_clean(gsub("[^A-Za-z]", "", .pr_nz(ov("dc_f"), ""))); r <- .pr_clean(gsub("[^A-Za-z]", "", .pr_nz(ov("dc_r"), "")))
      if (nzchar(f)) {
        h <- dc_locate_primer(sn$seq, f); if (is.null(h)) stop("The forward primer was not found in the sequence (up to 2 mismatches allowed).")
        if (h$strand != "+") stop("The forward primer matches the opposite strand of this sequence: check that it is the forward primer.")
        af <- h$start; fpos <- h
      }
      if (nzchar(r)) {
        h <- dc_locate_primer(sn$seq, r); if (is.null(h)) stop("The reverse primer was not found in the sequence (up to 2 mismatches allowed).")
        if (h$strand != "-") stop("The reverse primer matches the same strand as the sequence: check that it is the reverse primer.")
        at <- h$end; rpos <- h
      }
      if (af > sn$pos || at < sn$pos) stop("The primers do not enclose the SNP (position ", sn$pos, ").")
      sz <- switch(.pr_nz(input$dc_sizes, "auto"), yes = TRUE, no = FALSE, n >= 100L)
      enz <- dc_enzyme_set(.pr_nz(ov("dc_only"), ""), isTRUE(input$dc_iis), isTRUE(input$dc_known))
      if (!nrow(enz)) stop("None of the enzymes you typed is in the list (", nrow(dc_enzymes), " enzymes).")
      mm <- as.integer(.pr_nz(ov("dc_mm"), 1)); if (is.na(mm) || mm < 0L || mm > 3L) stop("The number of mismatches must be 0 to 3.")
      d <- dc_design(sn$seq, sn$pos, sn$wt, sn$mut, max_mm = mm, enz = enz, prm = prm(), amp_from = af, amp_to = at,
                     sizes = sz, end3 = isTRUE(input$dc_end3))
      list(d = d, snp = sn, sizes = sz, f = f, r = r, fpos = fpos, rpos = rpos, mm = mm)
    }), error = function(e) { notify(conditionMessage(e), dur = 15); NULL })
    req(!is.null(res)); rv$dc <- res; hits(NULL)
    cats <- unique(res$d$table$Category)
    updateSelectInput(session, "dc_show", choices = c("All" = "all", setNames(cats, cats)), selected = "all")
    invisible(TRUE)
  }
  observeEvent(input$dc_go, dc_run())

  # --- design mode: primers and enzyme in one step (snp_rflp_design in snp_core.R)
  dz <- reactiveVal(NULL)
  observeEvent(input$dc_dgo, {
    dz(NULL)
    r <- tryCatch(withProgress(message = "Designing primers and enzymes ...", value = 0.2, {
      txt <- switch(.pr_nz(input$dc_src, "paste"),
        pool = { p <- rv$pool; i <- as.integer(input$dc_pick)
                 if (is.null(p) || length(i) != 1L || is.na(i)) stop("No sequence of step 1 chosen."); p$Sequence[i] },
        design = { d <- rv$design; if (is.null(d$tpl)) stop("Run the Design tab first: there is no template there yet."); d$tpl },
        .pr_read_txt(input$dc_txt, input$dc_file))
      if (!length(txt) || !any(nzchar(trimws(txt)))) stop("Paste or load a sequence first.")
      sn <- dc_parse_snp(txt, input$dc_pos, input$dc_wt, input$dc_mut)
      cx <- snp_context(sn$seq, sn$pos, sn$wt, sn$mut)
      if (cx$n < 200L) stop("The sequence is short (", cx$n, " bases): give at least 200 bases (400-1000 is better) so that primers fit on both sides of the SNP. ",
                            "With a short sequence use 'I have my primers' or paste the amplicon.")
      enz <- dc_enzyme_set(.pr_nz(input$dc_only, ""), isTRUE(input$dc_iis), isTRUE(input$dc_known))
      if (!nrow(enz)) stop("None of the enzymes you typed is in the list.")
      mm <- as.integer(.pr_nz(input$dc_mm, 1)); if (is.na(mm) || mm < 0L || mm > 3L) stop("The number of mismatches must be 0 to 3.")
      pm <- as.integer(c(.pr_nz(input$dc_pmin, 150), .pr_nz(input$dc_pmax, 600))); if (pm[1] >= pm[2]) stop("The product size range is wrong.")
      d <- snp_rflp_design(cx, enz, snp_params(prm = prm()), mm, isTRUE(input$dc_end3), prod = pm)
      if (is.null(d)) stop("No primer pair with an enzyme was found. Allow more mismatches (dCAPS), a wider product size, or a longer sequence.")
      list(d = d, sn = sn, mm = mm, pm = pm)
    }), error = function(e) { notify(conditionMessage(e), dur = 15); NULL })
    req(!is.null(r)); dz(r)
  })
  output$dz_msg <- renderUI({
    r <- dz()
    if (is.null(r)) return(helpText("Paste or load the sequence, mark the SNP like [C/T] (wild type / mutant) and press the button."))
    d <- r$d; s <- r$sn
    tagList(tags$p(sprintf("SNP at position %d: %s (wild type) / %s (mutant). %d design(s): %d CAPS (no mismatch), %d dCAPS. ", s$pos, s$wt, s$mut, nrow(d), sum(d$Type == "CAPS"), sum(d$Type == "dCAPS")),
                   if (nzchar(s$note)) tags$span(class = "text-muted", paste0(s$note, "."))),
            tags$p(class = "text-muted pr-small", "Sorted: CAPS first, bands that are easy to tell apart (gap of 25 bp or more), few bands, few mismatches. Tm are internal estimates; check the primers in the Quality tab."))
  })
  dz_disp <- reactive({
    r <- dz(); req(r); d <- r$d
    data.frame(Type = d$Type, Enzyme = d$Enzyme, Site = d$Site, `Cut allele` = d$Cut, Mismatches = d$Mismatches, `Forward 5'->3'` = d$Forward, `Reverse 5'->3'` = d$Reverse,
               `Fwd Tm` = d$Fwd_Tm, `Rev Tm` = d$Rev_Tm, `Product (bp)` = d$Product, `Wild type (bp)` = d$Frag_WT, `Mutant (bp)` = d$Frag_Mut, `Gap (bp)` = d$Gap, Notes = d$Notes,
               check.names = FALSE, stringsAsFactors = FALSE)
  })
  output$dz_tbl <- DT::renderDT(DT::datatable(dz_disp(), rownames = FALSE, selection = list(mode = "single", selected = 1), options = list(pageLength = 10, scrollX = TRUE, dom = "ltip")), server = FALSE)
  dz_sel <- reactive({ r <- dz(); req(r); i <- input$dz_tbl_rows_selected; r$d[if (length(i)) i[1] else 1L, , drop = FALSE] })
  dz_prim <- function(w) data.frame(Name = sprintf("%s_%s_F", if (w$Type == "CAPS") "CAPS" else "dCAPS", w$Enzyme), Sequence = w$Forward, stringsAsFactors = FALSE)
  dz_prim2 <- function(w) data.frame(Name = c(sprintf("%s_%s_F", w$Type, w$Enzyme), sprintf("%s_%s_R", w$Type, w$Enzyme)), Sequence = c(w$Forward, w$Reverse), stringsAsFactors = FALSE)
  dz_q <- reactive({ w <- dz_sel(); p <- dz_prim2(w); .sn_quality(p$Name, p$Sequence, prm()) })
  output$dz_q <- DT::renderDT({ q <- dz_q(); if (is.null(q)) return(NULL); DT::datatable(q, rownames = FALSE, selection = "none", options = list(dom = "t", scrollX = TRUE)) })
  output$dz_dlq <- downloadHandler(filename = function() "rflp_primer_quality.csv", content = function(file) { q <- dz_q(); utils::write.csv(if (is.null(q)) data.frame() else q, file, row.names = FALSE) })
  output$dz_dl <- downloadHandler(filename = function() "rflp_designs.csv", content = function(file) { r <- dz(); utils::write.csv(if (is.null(r)) data.frame() else r$d[, setdiff(names(r$d), c("Plain_F", "Plain_R"))], file, row.names = FALSE) })
  observeEvent(input$dz_send, { w <- dz_sel(); p <- dz_prim2(w); add_primers(paste0(p$Name, "\t", p$Sequence)); notify("Primers added to the Quality list.", "message", 5) })
  # the selected design is analysed at once (sizes, map, gel), as when you give your own primers
  observeEvent(list(dz(), input$dz_tbl_rows_selected), {
    r <- dz(); req(r); w <- dz_sel()
    dc_run(list(dc_f = w$Plain_F, dc_r = w$Plain_R, dc_only = w$Enzyme, dc_mm = max(w$Mismatches, 0L)))
    updateSelectInput(session, "dc_show", selected = w$Cut)
  }, ignoreNULL = FALSE)
  dc_tab <- reactive({
    x <- rv$dc; if (is.null(x) || !nrow(x$d$table)) return(NULL)
    t <- x$d$table; if (!identical(input$dc_show, "all") && !is.null(input$dc_show)) t <- t[t$Category == input$dc_show, , drop = FALSE]
    t
  })
  output$dc_msg <- renderUI({
    x <- rv$dc
    if (is.null(x)) return(helpText("Paste the sequence, mark the SNP like [C/T] (wild type / mutant) and press Find enzymes."))
    d <- x$d; s <- x$snp; tb <- d$table
    top <- tags$p(sprintf("SNP at position %d: %s (wild type) / %s (mutant), in a sequence of %d bases. %d enzymes checked. ", s$pos, s$wt, s$mut, d$n, d$checked),
                  if (nzchar(s$note)) tags$span(class = "text-muted", paste0(s$note, ".")))
    if (!nrow(tb)) return(tagList(top, tags$div(class = "alert alert-warning",
      if (x$mm == 0L) "No enzyme tells the two alleles apart without a mismatch (CAPS). Allow 1 to 3 mismatches in the primer (dCAPS)."
      else "No enzyme found. Allow more mismatches, allow a change at the 3' end of the primer, or include the enzymes that cut outside their site (type IIS).")))
    nc <- sum(tb$Type == "CAPS"); nd <- sum(tb$Type == "dCAPS")
    tagList(top, tags$p(class = "text-success", sprintf("%d design(s): %d CAPS (no mismatch), %d dCAPS. ", nrow(tb), nc, nd),
      if (x$sizes) "Fragment sizes are for the amplicon (a dCAPS primer starts the amplicon next to the SNP, so it is shorter than the sequence)."
      else "The sequence is short: fragment sizes are not given (paste the complete amplicon to get them)."),
      if (d$dropped > 0L) tags$p(class = "text-muted pr-small", sprintf("%d candidate(s) left out: not enough sequence for the primer, or both alleles are cut the same way.", d$dropped)))
  })
  dc_disp <- reactive({
    t <- dc_tab(); req(t); x <- rv$dc
    o <- data.frame(Category = t$Category, Type = t$Type, Enzyme = t$Enzyme, `Also sold as` = t$Aliases, Site = t$Site, Mismatches = t$Mismatches, Change = t$Change,
                    `Primer 5'->3'` = ifelse(is.na(t$Primer), "-", t$Primer), `Primer Tm` = t$PrimerTm, check.names = FALSE, stringsAsFactors = FALSE)
    if (x$sizes) { o$`Amplicon (bp)` <- t$Amplicon; o$`Wild type (bp)` <- t$FragWT; o$`Mutant (bp)` <- t$FragMut }
    o$Notes <- t$Notes
    o
  })
  output$dc_tbl <- DT::renderDT({
    o <- dc_disp()
    DT::datatable(o, rownames = FALSE, selection = list(mode = "single", selected = 1), options = list(pageLength = 10, lengthMenu = c(5, 10, 25, 50, 100), scrollX = TRUE, dom = "ltip"))
  }, server = FALSE)
  dc_sel <- reactive({ i <- input$dc_tbl_rows_selected; t <- dc_tab(); req(t); t[if (length(i)) i[1] else 1L, , drop = FALSE] })
  # the map starts with the allele that is cut by the chosen enzyme
  observeEvent(dc_sel(), { r <- dc_sel(); updateRadioButtons(session, "dc_allele", selected = r$Allele) })

  output$dc_detail <- renderUI({
    x <- rv$dc; t <- dc_tab()
    if (is.null(x) || is.null(t)) return(helpText("Select a row of the table to see the primer, the site and the fragments."))
    .dc_detail_ui(dc_sel(), x$snp, x$sizes, x$f, x$r)
  })

  # --- genotypes on the gel: undigested, wild type homozygote, heterozygote, mutant homozygote (no ladder)
  output$dc_gel <- renderUI({
    x <- rv$dc; t <- dc_tab()
    if (is.null(x) || is.null(t)) return(helpText("Select a row of the table."))
    if (!x$sizes) return(helpText("Paste the complete amplicon to see the bands of the three genotypes."))
    r <- dc_sel(); sn <- x$snp
    fw <- .dc_frag_num(r$FragWT); fm <- .dc_frag_num(r$FragMut); gb <- dc_genotype_bands(fw, fm, r$Amplicon)
    nm <- c(sprintf("%s%s", sn$wt, sn$wt), sprintf("%s%s", sn$wt, sn$mut), sprintf("%s%s", sn$mut, sn$mut))
    lanes <- list(list(title = nm[1], sub = "wild type homozygote", bands = gb$wt),
                  list(title = nm[2], sub = "heterozygote", bands = gb$het), list(title = nm[3], sub = "mutant homozygote", bands = gb$mut))
    allsz <- c(unlist(lapply(lanes, function(l) l$bands$size)), r$Amplicon)
    cap <- c(paste(.dc_frag_num(r$FragWT), collapse = " + "), paste(gb$het$size, collapse = " + "), paste(.dc_frag_num(r$FragMut), collapse = " + "))
    fn <- function(k) gsub("[^A-Za-z0-9_-]", "", sprintf("gel_%s_%s", r$Enzyme, k))
    tagList(
      tags$p(class = "text-muted pr-small", sprintf("Enzyme %s on the amplicon of %d bp. Wild type homozygote %s, heterozygote %s / %s, mutant homozygote %s.", r$Enzyme, r$Amplicon, nm[1], sn$wt, sn$mut, nm[3])),
      div(class = "dc-geno",
        div(class = "dc-one", .dc_gel_svg(lanes, allsz, "dca", axis = TRUE, labels = FALSE, lane_w = 96, fn = fn("all")), .dc_save_btns("dca")),
        lapply(seq_along(lanes), function(k) div(class = "dc-one", .dc_gel_svg(list(lanes[[k]]), allsz, paste0("dcb", k), axis = FALSE, labels = TRUE, lane_w = 110, fn = fn(nm[k])),
                                                   tags$div(paste0(cap[k], " bp")), .dc_save_btns(paste0("dcb", k))))))
  })

  # --- the sequence as soon as it is there (before any search): the map shows it, with the SNP and the primers typed so far
  dc_text <- reactive({
    switch(.pr_nz(input$dc_src, "paste"),
      pool = { p <- rv$pool; i <- suppressWarnings(as.integer(input$dc_pick)); if (is.null(p) || length(i) != 1L || is.na(i) || i > nrow(p)) NULL else p$Sequence[i] },
      design = rv$design$tpl,
      .pr_read_txt(input$dc_txt, input$dc_file))
  })
  dc_pre <- reactive({
    txt <- dc_text(); if (!length(txt) || !any(nzchar(trimws(txt)))) return(NULL)
    sn <- tryCatch(dc_parse_snp(txt, input$dc_pos, input$dc_wt, input$dc_mut), error = function(e) NULL)
    if (!is.null(sn)) return(list(seq = sn$seq, pos = sn$pos, wt = sn$wt, mut = sn$mut))
    seq <- .pr_clean(gsub("[^A-Z]", "", dc_clean_input(txt))); if (!nzchar(seq)) return(NULL)
    pos <- suppressWarnings(as.integer(input$dc_pos)[1]); if (is.na(pos) || pos < 1L || pos > nchar(seq)) pos <- NA_integer_
    wt <- toupper(trimws(.pr_nz(input$dc_wt, ""))); mut <- toupper(trimws(.pr_nz(input$dc_mut, "")))
    if (!is.na(pos) && !nzchar(wt) && substr(seq, pos, pos) %in% c("A", "C", "G", "T")) wt <- substr(seq, pos, pos)
    list(seq = seq, pos = pos, wt = wt, mut = mut)
  })
  # what the map draws: the chosen design when there is one, otherwise the plain sequence
  dc_cur <- reactive({
    pre <- dc_pre(); req(pre)
    if (!is.null(rv$dc) && !is.null(dc_tab())) { v <- tryCatch(dc_view(), error = function(e) NULL); if (!is.null(v)) return(v) }
    prim <- list()
    for (k in c("f", "r")) {
      q <- .pr_clean(gsub("[^A-Za-z]", "", .pr_nz(input[[paste0("dc_", k)]], "")))
      if (nchar(q) >= 12L) { h <- tryCatch(dc_locate_primer(pre$seq, q), error = function(e) NULL)
        if (!is.null(h)) prim[[length(prim) + 1L]] <- list(start = h$start, end = h$end, strand = h$strand, name = toupper(k), seq = q, kind = "yours") }
    }
    list(seq = pre$seq, tpl = pre$seq, sn = list(pos = pre$pos, wt = pre$wt, mut = pre$mut), chg = integer(), prim = prim, sites = NULL, label = "", amp = NULL)
  })
  # a new sequence, SNP or primer makes the old search results out of date
  observeEvent(list(input$dc_src, input$dc_txt, input$dc_file, input$dc_pick, input$dc_pos, input$dc_wt, input$dc_mut, input$dc_f, input$dc_r),
               { rv$dc <- NULL; hits(NULL) }, ignoreInit = TRUE)
  output$dc_seq_hint <- renderUI({
    pre <- dc_pre()
    if (is.null(pre)) return(helpText("Paste a sequence on the left: it is drawn here at once, like in a sequence viewer. Use Find to look for a position, then right-click the SNP base and choose Mark as SNP position."))
    snp <- if (is.na(pre$pos)) tags$span(class = "text-warning", "No SNP marked yet: right-click the SNP base and choose Mark as SNP position.")
           else tags$span(class = "text-success", sprintf("SNP at position %d%s.", pre$pos, if (nzchar(pre$wt) && nzchar(pre$mut)) sprintf(" (%s > %s)", pre$wt, pre$mut) else ": type the Wild type and Mutant bases on the left"))
    tags$p(class = "pr-small", sprintf("%s bases. ", format(nchar(pre$seq), big.mark = ",")), snp)
  })

  # --- where things are
  dc_geom <- reactive({
    pre <- dc_pre(); req(pre); n <- nchar(pre$seq); pl <- as.integer(.pr_nz(input$dc_perline, 90)); w <- c(1L, n)
    if (n > 5000L) { a <- if (is.na(pre$pos)) 1L else max(1L, pre$pos - 2500L); w <- c(a, min(n, a + 4999L)) }
    list(win = w, per_line = pl)
  })
  map_prims <- function(r, x) {
    pf <- function(h, nm, st, seq) if (is.null(h)) NULL else list(start = h$start, end = h$end, strand = st, name = nm, seq = seq, kind = "yours")
    out <- list()
    if (r$Type == "dCAPS" && r$Dir == "F") {
      out[[1]] <- list(start = r$PStart, end = r$PEnd, strand = "+", name = paste0("dCAPS F (", r$Enzyme, ")"), seq = r$Primer, kind = "dCAPS")
      out[[2]] <- pf(x$rpos, "R", "-", x$r)
    } else if (r$Type == "dCAPS") {
      out[[1]] <- pf(x$fpos, "F", "+", x$f)
      out[[2]] <- list(start = r$PStart, end = r$PEnd, strand = "-", name = paste0("dCAPS R (", r$Enzyme, ")"), seq = r$Primer, kind = "dCAPS")
    } else { out[[1]] <- pf(x$fpos, "F", "+", x$f); out[[2]] <- pf(x$rpos, "R", "-", x$r) }
    Filter(Negate(is.null), out)
  }
  dc_view <- reactive({
    x <- rv$dc; t <- dc_tab(); req(x, t); r <- dc_sel(); sn <- x$snp
    al <- .pr_nz(input$dc_allele, "WT"); pr <- dc_product(sn$seq, sn$pos, sn$wt, sn$mut, r, al)
    tpl <- strsplit(sn$seq, "")[[1]]; tpl[sn$pos] <- if (al == "WT") sn$wt else sn$mut; tpl <- paste(tpl, collapse = "")
    sites <- dc_row_sites(sn$seq, sn$pos, sn$wt, sn$mut, r, al)
    show <- if (isTRUE(input$dc_prod)) pr$full else tpl
    list(r = r, sn = sn, seq = show, tpl = tpl, chg = .dc_ints(r$ChFPos), prim = map_prims(r, x), sites = sites, al = al,
         label = sprintf("%s (%s)", r$Enzyme, r$Site), amp = c(r$AmpFrom, r$AmpTo))
  })
  output$dc_where <- renderUI({
    x <- rv$dc; t <- dc_tab(); if (is.null(x) || is.null(t)) return(NULL)
    v <- dc_view(); r <- v$r; sn <- v$sn
    rows <- list(c("SNP", sn$pos, sn$pos, sprintf("%s (wild type) / %s (mutant)", sn$wt, sn$mut)))
    for (p in v$prim) rows[[length(rows) + 1L]] <- c(if (p$strand == "+") "Forward primer" else "Reverse primer", p$start, p$end, paste0(p$name, "  5'-", p$seq, "-3'"))
    rows[[length(rows) + 1L]] <- c("Amplicon", r$AmpFrom, r$AmpTo, sprintf("%d bp", r$Amplicon))
    s <- v$sites
    if (nrow(s)) for (j in seq_len(nrow(s))) rows[[length(rows) + 1L]] <- c(sprintf("Site of %s (%s allele)", r$Enzyme, if (v$al == "WT") "wild type" else "mutant"), s$Start[j], s$End[j],
                                                                           sprintf("cuts after base %d (top strand) and after base %d (bottom strand)", s$CutTop[j], s$CutBot[j]))
    tags$div(class = "mt-2", tags$h6("Where things are"), tags$table(class = "dc-where", tags$tr(tags$th("What"), tags$th("From"), tags$th("To"), tags$th("Detail")),
      lapply(rows, function(z) tags$tr(tags$td(z[1]), tags$td(z[2]), tags$td(z[3]), tags$td(z[4])))))
  })

  # --- sequence map
  # --- SnapGene-like viewer: the sequence on screen as a GenBank record (your features, primers, SNP, amplicon, enzyme site)
  sv_n <- 0L
  dc_gb <- reactive({
    cur <- dc_cur(); sq <- toupper(cur$seq); L <- nchar(sq); req(L > 0)
    loc <- function(a, b, st) { a <- max(1L, as.integer(a)); b <- min(L, as.integer(b)); if (identical(st, "-") || identical(st, -1L)) sprintf("complement(%d..%d)", a, b) else sprintf("%d..%d", a, b) }
    ft <- function(type, lc, ...) { q <- list(...); c(sprintf("     %-16s%s", type, lc), vapply(names(q), function(k) sprintf("                     /%s=\"%s\"", k, gsub("\"", "'", q[[k]])), "")) }
    f <- character(); pre <- tryCatch(dc_pre(), error = function(e) NULL); a <- tryCatch(dc_ann(), error = function(e) NULL)
    if (!is.null(a) && !is.null(pre) && nchar(pre$seq) == L && nrow(a$features)) for (i in seq_len(nrow(a$features))) { x <- a$features[i, ]
      if (!is.na(x$Start) && !is.na(x$End) && !grepl("^source$", x$Type)) f <- c(f, ft(x$Type, loc(x$Start, x$End, x$Strand), label = x$Name)) }
    if (!is.null(cur$amp) && length(cur$amp) == 2 && all(!is.na(cur$amp))) f <- c(f, ft("misc_feature", loc(cur$amp[1], cur$amp[2], "+"), label = sprintf("Amplicon %d bp", cur$amp[2] - cur$amp[1] + 1L)))
    s <- cur$sites; if (!is.null(s) && nrow(s)) for (j in seq_len(nrow(s))) f <- c(f, ft("misc_feature", loc(s$Start[j], s$End[j], "+"), label = paste("Site", cur$label)))
    sn <- cur$sn; if (!is.null(sn$pos) && !is.na(sn$pos)) f <- c(f, ft("variation", sprintf("%d", sn$pos), label = if (nzchar(.pr_nz(sn$wt, "")) && nzchar(.pr_nz(sn$mut, ""))) sprintf("SNP %s>%s", sn$wt, sn$mut) else "SNP"))
    for (p in cur$prim) if (!is.null(p$start) && !is.na(p$start)) f <- c(f, ft("primer_bind", loc(p$start, p$end, p$strand), label = p$name, note = paste("sequence:", tolower(p$seq))))
    body <- tolower(sq); st <- seq(1L, L, by = 60L)
    ori <- vapply(st, function(i) { e <- min(L, i + 59L); k <- seq(i, e, 10L); sprintf("%9d %s", i, paste(substring(body, k, pmin(k + 9L, e)), collapse = " ")) }, "")
    paste(c(sprintf("LOCUS       snp_seq %11d bp    DNA     linear   UNK %s", L, toupper(format(Sys.Date(), "%d-%b-%Y"))),
            "DEFINITION  SNP genotyping sequence.", "FEATURES             Location/Qualifiers", sprintf("     source          1..%d", L),
            f, "ORIGIN", ori, "//"), collapse = "\n")
  })
  observe({
    gb <- tryCatch(dc_gb(), error = function(e) NULL); if (is.null(gb)) return()
    sv_n <<- sv_n + 1L; p <- isolate(tryCatch(dc_cur()$sn$pos, error = function(e) NA))
    session$sendCustomMessage("dc_sv_load", list(id = ns("dc_sv"), mark = ns("dc_mark"), key = paste0("dc", sv_n), name = "snp_seq.gb",
      b64 = jsonlite::base64_enc(charToRaw(gb)), a = if (is.null(p) || is.na(p)) 0L else p, b = if (is.null(p) || is.na(p)) 0L else p))
  })
  scroll_to <- function(p, q = p) session$sendCustomMessage("dc_sv_sel", list(id = ns("dc_sv"), a = p, b = q))
  observeEvent(input$dc_find_go, {
    cur <- dc_cur(); h <- tryCatch(dc_find_motif(cur$seq, input$dc_find), error = function(e) { notify(conditionMessage(e)); NULL })
    hits(h); if (!is.null(h) && nrow(h)) scroll_to(h$start[1])
  })
  observeEvent(input$dc_go_snp, { p <- dc_cur()$sn$pos; if (is.na(p)) notify("No SNP marked yet: right-click a base and choose Mark as SNP position.", "warning") else scroll_to(p) })
  observeEvent(input$dc_go_site, { s <- dc_cur()$sites; if (!is.null(s) && nrow(s)) { hits(NULL); scroll_to(s$Start[1], s$End[1]) } else notify("Select an enzyme in the table first (or this allele has no site of it).", "warning") })
  # right-click on a base of the map: Mark as SNP position
  observeEvent(input$dc_mark, {
    m <- input$dc_mark; p <- suppressWarnings(as.integer(m$pos)); b <- toupper(.pr_nz(m$base, ""))
    if (is.na(p) || p < 1L) { updateNumericInput(session, "dc_pos", value = NA); updateTextInput(session, "dc_wt", value = ""); updateTextInput(session, "dc_mut", value = ""); return() }
    updateNumericInput(session, "dc_pos", value = p)
    if (b %in% c("A", "C", "G", "T")) updateTextInput(session, "dc_wt", value = b)
    if (toupper(trimws(.pr_nz(input$dc_mut, ""))) == b) updateTextInput(session, "dc_mut", value = "")
    notify(sprintf("SNP position set to %d (base %s). Type the other base as Mutant, then press Find enzymes.", p, b), "message", 8)
  })
  output$dc_find_msg <- renderUI({
    h <- hits(); if (is.null(h)) return(NULL)
    if (!nrow(h)) return(tags$p(class = "text-warning pr-small", "Not found."))
    lab <- sprintf("%d-%d%s", h$start, h$end, ifelse(h$strand == "", "", paste0(" (", h$strand, ")")))
    tags$p(class = "pr-small", strong(sprintf("%d found: ", nrow(h))), paste(head(lab, 12), collapse = ",  "), if (nrow(h) > 12) " ...")
  })

  output$dc_dl <- downloadHandler(filename = function() "snp_caps_dcaps.csv", content = function(file) {
    t <- dc_tab(); req(t)
    utils::write.csv(t[, setdiff(names(t), c("PrimerTpl", "After", "CutBase", "OthBase", "End3", "Allele", "Dir", "SiteOrient", "FrameStart", "SiteLen", "SiteStart", "ChFPos", "ChFBase")), drop = FALSE], file, row.names = FALSE)
  })
  observeEvent(input$dc_send, {
    x <- rv$dc; t <- dc_tab()
    if (is.null(x) || is.null(t)) { notify("Run Find enzymes first."); return() }
    r <- dc_sel()
    if (r$Type == "CAPS") { notify("This is a CAPS design: the SNP creates the site, ordinary primers are enough (no dCAPS primer to send).", "warning"); return() }
    nm <- sprintf("dCAPS_%s_%s", r$Enzyme, if (r$Dir == "F") "F" else "R")
    lines <- paste0(nm, "\t", r$Primer)
    other <- if (r$Dir == "F") x$r else x$f
    if (nzchar(other)) lines <- c(lines, paste0(sprintf("dCAPS_%s_%s", r$Enzyme, if (r$Dir == "F") "R" else "F"), "\t", other))
    add_primers(lines); updateTabsetPanel(session, "pt", selected = "ana")
  })
}
