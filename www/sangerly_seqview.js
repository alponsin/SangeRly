/* SangeRly - SnapGene-like sequence viewer / editor (Open tab).  Needs sangerly_seqio.js and sangerly_enzymes.js.
 * Views: Map (circular / linear), Sequence, Enzymes, Features, Primers.  Edit, find, ORFs, save as GenBank / SnapGene (.dna .rna) / FASTA.
 * Usage:  var v = SeqView.mount(element, { onDirty(key, dirty), onSave(info), onToMsa(info), lang })
 *         v.openBytes(key, filename, Uint8Array, { local:true })      // GenBank, SnapGene .dna/.rna, FASTA
 */
(function (root) {
  'use strict';
  var SG = root.SeqIO;
  var SVGNS = 'http://www.w3.org/2000/svg';
  var MONO = 'ui-monospace, SFMono-Regular, Menlo, Consolas, "Liberation Mono", monospace';

  // ------------------------------------------------------------------ tiny DOM helpers
  function h(tag, attrs, kids) {
    var e = document.createElement(tag);
    if (attrs) for (var k in attrs) {
      var v = attrs[k]; if (v === null || v === undefined || v === false) continue;
      if (k === 'class') e.className = v; else if (k === 'text') e.textContent = v; else if (k === 'html') e.innerHTML = v;
      else if (k.slice(0, 2) === 'on' && typeof v === 'function') e.addEventListener(k.slice(2), v);
      else if (k === 'style' && typeof v === 'object') Object.assign(e.style, v);
      else e.setAttribute(k, v === true ? '' : v);
    }
    (kids || []).forEach(function (c) { if (c === null || c === undefined || c === false) return; e.appendChild(typeof c === 'string' ? document.createTextNode(c) : c); });
    return e;
  }
  function s(tag, attrs, parent) {
    var e = document.createElementNS(SVGNS, tag);
    if (attrs) for (var k in attrs) { if (attrs[k] !== null && attrs[k] !== undefined) e.setAttribute(k, attrs[k]); }
    if (parent) parent.appendChild(e); return e;
  }
  var clamp = function (x, a, b) { return Math.max(a, Math.min(b, x)); };
  var fmt = function (n) { return String(n).replace(/\B(?=(\d{3})+(?!\d))/g, ','); };
  var esc = function (t) { return String(t).replace(/[&<>"]/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]; }); };
  function download(name, data, mime) {
    var blob = new Blob([data], { type: mime || 'application/octet-stream' }), a = document.createElement('a');
    a.href = URL.createObjectURL(blob); a.download = name; document.body.appendChild(a); a.click();
    setTimeout(function () { URL.revokeObjectURL(a.href); a.remove(); }, 800);
  }
  function lighten(hex, f) {
    var m = /^#?([0-9a-f]{6})$/i.exec(hex || ''); if (!m) return '#e8e8e8';
    var n = parseInt(m[1], 16), r = n >> 16, g = (n >> 8) & 255, b = n & 255;
    r = Math.round(r + (255 - r) * f); g = Math.round(g + (255 - g) * f); b = Math.round(b + (255 - b) * f);
    return '#' + ((1 << 24) + (r << 16) + (g << 8) + b).toString(16).slice(1);
  }
  function textColor(hex) {
    var m = /^#?([0-9a-f]{6})$/i.exec(hex || ''); if (!m) return '#111';
    var n = parseInt(m[1], 16), r = n >> 16, g = (n >> 8) & 255, b = n & 255;
    return (0.299 * r + 0.587 * g + 0.114 * b) > 150 ? '#111' : '#fff';
  }
  function niceStep(L, target) {
    var raw = L / target, p = Math.pow(10, Math.floor(Math.log10(raw))), f = raw / p;
    return (f <= 1 ? 1 : f <= 2 ? 2 : f <= 5 ? 5 : 10) * p;
  }
  // greedy lane assignment; items need a (start px / pos) and b (end), returns number of lanes and sets item.lane
  function assignLanes(items, pad) {
    pad = pad || 0; var ends = [];
    items.sort(function (x, y) { return x.a - y.a || y.b - x.b; });
    items.forEach(function (it) {
      var k = 0; while (k < ends.length && ends[k] + pad > it.a) k++;
      it.lane = k; ends[k] = it.b;
    });
    return ends.length;
  }

  // ------------------------------------------------------------------ analysis: restriction sites
  var IUPAC_CLS = { A: 'A', C: 'C', G: 'G', T: 'T', R: '[AG]', Y: '[CT]', K: '[GT]', M: '[AC]', S: '[CG]', W: '[AT]', B: '[CGT]', D: '[AGT]', H: '[ACT]', V: '[ACG]', N: '[ACGT]' };
  function sitePat(site) { return site.split('').map(function (c) { return IUPAC_CLS[c] || c; }).join(''); }
  function nSpecific(site) { return site.replace(/N/g, '').length; }

  function computeSites(doc) {
    var S = doc.seq, L = S.length, circ = doc.topology === 'circular', ENZ = root.SG_ENZYMES || [], res = [];
    if (!L || L > 3e6) return res;
    ENZ.forEach(function (e, idx) {
      var site = e[1], n = site.length, top = e[2], bot = e[3], pal = SG.revcomp(site) === site;
      var hits = [], seen = {};
      var scan = function (pattern, strand) {
        var Sx = circ ? S + S.slice(0, n - 1) : S, rx = new RegExp('(?=(' + pattern + '))', 'g'), m;
        while ((m = rx.exec(Sx))) {
          var i = m.index; if (i >= L) break;
          var p1, p2;
          if (strand === 1) { p1 = i + top; p2 = i + bot; } else { p1 = i + n - bot; p2 = i + n - top; }
          if (circ) { p1 = ((p1 % L) + L) % L; p2 = ((p2 % L) + L) % L; if (p1 === 0) p1 = L; if (p2 === 0) p2 = L; }
          else if (p1 < 1 || p1 >= L || p2 < 1 || p2 >= L) { rx.lastIndex = i + 1; continue; }
          var key = p1 + ':' + strand; if (!seen[key]) { seen[key] = 1; hits.push({ pos: p1, pos2: p2, start: i, strand: strand }); }
          rx.lastIndex = i + 1;
        }
      };
      scan(sitePat(site), 1);
      if (!pal) scan(sitePat(SG.revcomp(site)), -1);
      res.push({ idx: idx, name: e[0], site: site, alias: e[4] || '', top: top, bot: bot, hits: hits.sort(function (a, b) { return a.pos - b.pos; }), spec: nSpecific(site) });
    });
    return res;
  }

  // ------------------------------------------------------------------ analysis: ORFs
  function findORFs(doc, minAA, table) {
    var S = doc.seq, L = S.length, out = [], aa = (SG.TABLES[table || 1] || SG.TABLES[1])[1], B = 'TCAG';
    if (L < 3 || L > 3e6) return out;
    var amino = function (c) { var a = B.indexOf(c.charAt(0)), b = B.indexOf(c.charAt(1)), d = B.indexOf(c.charAt(2)); return (a < 0 || b < 0 || d < 0) ? 'X' : aa.charAt(a * 16 + b * 4 + d); };
    [1, -1].forEach(function (strand) {
      var T = strand === 1 ? S : SG.revcomp(S);
      for (var f = 0; f < 3; f++) {
        var start = -1;
        for (var i = f; i + 3 <= L; i += 3) {
          var cod = T.substr(i, 3), a = amino(cod);
          if (start < 0 && cod === 'ATG') start = i;
          if (a === '*') {
            if (start >= 0 && (i - start) / 3 >= minAA) {
              var s0 = start + 1, e0 = i + 3;
              out.push(strand === 1 ? { s: s0, e: e0, strand: 1, frame: f + 1, aa: (i - start) / 3 } : { s: L - e0 + 1, e: L - s0 + 1, strand: -1, frame: f + 1, aa: (i - start) / 3 });
            }
            start = -1;
          }
        }
      }
    });
    return out.sort(function (a, b) { return a.s - b.s; });
  }

  // ------------------------------------------------------------------ primers: where does a primer bind?
  function bindPrimer(doc, p) {
    var S = doc.seq, L = S.length, q = p.seq.toUpperCase().replace(/[^ACGTN]/g, ''), n = q.length;
    p.start = p.end = 0; p.tail = 0; p.mism = 0; p.sites = 0;
    if (n < 10 || !L) return p;
    var best = null, tot = 0, k = Math.min(n, 12);
    var test = function (strand) {
      var T = strand === 1 ? S : SG.revcomp(S);
      var kmer = q.slice(n - k), at = -1;
      while ((at = T.indexOf(kmer, at + 1)) >= 0) {
        // extend toward the 5' end of the primer while bases agree
        var m = k, endIdx = at + k - 1;
        while (m < n && endIdx - m >= 0 && T.charAt(endIdx - m) === q.charAt(n - 1 - m)) m++;
        tot++;
        var cand = { m: m, strand: strand, a: endIdx - m + 1, b: endIdx };
        if (!best || m > best.m) best = cand;
      }
    };
    test(1); test(-1);
    if (best) {
      if (best.strand === 1) { p.start = best.a + 1; p.end = best.b + 1; }
      else { p.start = L - best.b; p.end = L - best.a; }
      p.strand = best.strand; p.tail = n - best.m; p.sites = tot;
    }
    return p;
  }
  function primerStats(p) {
    var b = p.seq.toUpperCase();
    return { len: b.length, tm: b.length >= 8 ? SG.tm(b) : 0, gc: SG.gc(b) };
  }

  // ------------------------------------------------------------------ editing with feature bookkeeping
  function shiftFeatures(doc, from, to, n) {              // 0-based half-open [from,to) replaced by n bases
    var delta = n - (to - from), ins = from === to;
    var mapA = function (a) { return ins ? (a >= from ? a + delta : a) : (a <= from ? a : (a >= to ? a + delta : from + n)); };
    var mapB = function (b) { return ins ? (b > from ? b + delta : b) : (b <= from ? b : (b >= to ? b + delta : from)); };
    var fix = function (segs) {
      var out = [];
      segs.forEach(function (sg) {
        var a = mapA(sg.s - 1), b = mapB(sg.e);
        if (b > a) { var c = Object.assign({}, sg); c.s = a + 1; c.e = b; out.push(c); }
      });
      return out;
    };
    var feats = [];
    doc.features.forEach(function (f) { var sg = fix(f.segs); if (sg.length) { f.segs = sg; feats.push(f); } });
    doc.features = feats;
  }

  // ------------------------------------------------------------------ annotation helpers
  function featureRange(f) { var a = 1e12, b = 0; f.segs.forEach(function (x) { a = Math.min(a, x.s); b = Math.max(b, x.e); }); return [a, b]; }
  function featureLen(f) { var n = 0; f.segs.forEach(function (x) { n += x.e - x.s + 1; }); return n; }
  // coding positions (0-based, in reading order) of a feature
  function codingPositions(f) {
    var segs = f.segs.slice(), out = [];
    if (f.dir === 2) { segs.reverse(); segs.forEach(function (x) { for (var i = x.e - 1; i >= x.s - 1; i--) out.push(i); }); }
    else segs.forEach(function (x) { for (var i = x.s - 1; i <= x.e - 1; i++) out.push(i); });
    var cs = 1; for (var i = 0; i < f.q.length; i++) if (f.q[i][0] === 'codon_start') cs = parseInt(f.q[i][1], 10) || 1;
    return out.slice(cs - 1);
  }
  function featureTable(f) { var t = 1; f.q.forEach(function (kv) { if (kv[0] === 'transl_table') t = parseInt(kv[1], 10) || 1; }); return t; }
  function translateFeature(doc, f) {
    var pos = codingPositions(f), S = doc.seq, rev = f.dir === 2, bases = [];
    pos.forEach(function (p) { var c = S.charAt(p); bases.push(rev ? (SG.COMP[c] || 'N') : c); });
    var prot = SG.translate(bases.join(''), featureTable(f), false);
    return { pos: pos, prot: prot };
  }

  // ------------------------------------------------------------------ icons (small line icons, 24 x 24)
  var ICONS = {
    save: '<path d="M19 21H5a2 2 0 0 1-2-2V5a2 2 0 0 1 2-2h11l5 5v11a2 2 0 0 1-2 2z"/><path d="M17 21v-8H7v8M7 3v5h8"/>',
    undo: '<path d="M3 7v6h6"/><path d="M21 17a9 9 0 0 0-15-6.7L3 13"/>',
    redo: '<path d="M21 7v6h-6"/><path d="M3 17a9 9 0 0 1 15-6.7L21 13"/>',
    cut: '<circle cx="6" cy="6" r="3"/><circle cx="6" cy="18" r="3"/><path d="M20 4 8.1 15.9M14.5 14.5 20 20M8.1 8.1 12 12"/>',
    copy: '<rect x="9" y="9" width="13" height="13" rx="2"/><path d="M5 15H4a2 2 0 0 1-2-2V4a2 2 0 0 1 2-2h9a2 2 0 0 1 2 2v1"/>',
    paste: '<path d="M16 4h2a2 2 0 0 1 2 2v14a2 2 0 0 1-2 2H6a2 2 0 0 1-2-2V6a2 2 0 0 1 2-2h2"/><rect x="8" y="2" width="8" height="4" rx="1"/>',
    find: '<circle cx="11" cy="11" r="7"/><path d="m21 21-4.3-4.3"/>',
    tag: '<path d="M20.6 13.4 13.4 20.6a2 2 0 0 1-2.8 0L2 12V2h10l8.6 8.6a2 2 0 0 1 0 2.8z"/><circle cx="7" cy="7" r="1.4"/>',
    flask: '<path d="M9 3h6M10 3v6L4.5 19a2 2 0 0 0 1.8 3h11.4a2 2 0 0 0 1.8-3L14 9V3"/><path d="M7.5 15h9"/>',
    orf: '<path d="M3 12h4l3-8 4 16 3-8h4"/>',
    chev: '<path d="m6 9 6 6 6-6"/>',
    arrow: '<path d="M5 12h14M12 5l7 7-7 7"/>',
    panel: '<rect x="3" y="3" width="18" height="18" rx="2"/><path d="M15 3v18"/>',
    sliders: '<path d="M4 21v-7M4 10V3M12 21v-9M12 8V3M20 21v-5M20 12V3M1 14h6M9 8h6M17 16h6"/>',
    layers: '<path d="m12 2 10 5-10 5L2 7z"/><path d="m2 17 10 5 10-5M2 12l10 5 10-5"/>',
    aa: '<path d="M4 7V4h16v3M9 20h6M12 4v16"/>',
    strand: '<path d="M3 8h18M3 16h18"/><path d="M7 8v8M12 8v8M17 8v8" stroke-dasharray="2 2.5"/>',
    palette: '<circle cx="13.5" cy="6.5" r="1"/><circle cx="17.5" cy="10.5" r="1"/><circle cx="8.5" cy="7.5" r="1"/><circle cx="6.5" cy="12.5" r="1"/><path d="M12 2C6.5 2 2 6.5 2 12s4.5 10 10 10c.9 0 1.5-.7 1.5-1.5 0-.4-.2-.8-.4-1-.3-.3-.4-.6-.4-1 0-.8.7-1.5 1.5-1.5H16c3.3 0 6-2.7 6-6 0-4.9-4.5-9-10-9z"/>',
    x: '<path d="M18 6 6 18M6 6l12 12"/>',
    plus: '<path d="M12 5v14M5 12h14"/>'
  };
  function ico(name, sz) {
    return '<svg class="sgv-i" width="' + (sz || 16) + '" height="' + (sz || 16) + '" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.9" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">' + (ICONS[name] || '') + '</svg>';
  }

  root.SeqViewCore = { ico: ico, h: h, s: s, clamp: clamp, fmt: fmt, esc: esc, download: download, lighten: lighten, textColor: textColor, niceStep: niceStep, assignLanes: assignLanes,
    computeSites: computeSites, findORFs: findORFs, bindPrimer: bindPrimer, primerStats: primerStats, shiftFeatures: shiftFeatures, featureRange: featureRange, featureLen: featureLen,
    codingPositions: codingPositions, translateFeature: translateFeature, featureTable: featureTable, MONO: MONO, nSpecific: nSpecific, sitePat: sitePat };
  root.SeqViewCore.mapLabel = function (d) { return root.SeqIO.mapLabel(d); };
  root.SeqViewCore.writeLabelComments = function (d) { return root.SeqIO.writeLabel(d); };
})(typeof window !== 'undefined' ? window : globalThis);
/* SangeRly sequence viewer, part 2: the shell (toolbar, tabs, info panel, state, undo, find, save) */
(function (root) {
  'use strict';
  var SG = root.SeqIO, C = root.SeqViewCore, h = C.h, clamp = C.clamp, fmt = C.fmt;

  var DEFAULT_CFG = { features: true, hiddenFeatures: false, enzymes: 'unique6', enzLast: 'unique6', orfs: false, minOrf: 75, primers: true, trans: 'cds', bottom: true, editable: true, info: false, mapMode: 'auto', view: 'map', showCuts: true, colorBases: true };

  function Viewer(host, opts) {
    this.host = host; this.opts = opts || {}; this.files = {}; this.key = null; this.doc = null;
    this.cfg = Object.assign({}, DEFAULT_CFG);
    try { var sv = JSON.parse(localStorage.getItem('sg_seqview_cfg2') || '{}'); Object.keys(sv).forEach(function (k) { if (k in DEFAULT_CFG && k !== 'view') this.cfg[k] = sv[k]; }, this); } catch (e) {}
    this.customEnz = {}; this.findState = { q: '', mode: 'dna', mism: 0, both: true, hits: [], idx: -1, open: false };
    this.build();
  }
  var P = Viewer.prototype;

  P.saveCfg = function () { try { var c = Object.assign({}, this.cfg); localStorage.setItem('sg_seqview_cfg2', JSON.stringify(c)); } catch (e) {} };

  // ---------------------------------------------------------------- DOM
  P.btn = function (label, title, fn, cls) { return h('button', { type: 'button', class: 'sgv-btn ' + (cls || ''), title: title || label, onclick: fn }, [label]); };
  P.ibtn = function (icon, label, title, fn, cls) {
    return h('button', { type: 'button', class: 'sgv-btn sgv-ib ' + (cls || '') + (label ? '' : ' icon-only'), title: title || label, onclick: fn, html: C.ico(icon) + (label ? '<span>' + label + '</span>' : '') });
  };
  P.build = function () {
    var self = this, host = this.host; host.innerHTML = ''; host.classList.add('sgv');
    host.setAttribute('tabindex', '-1');
    this.el = {};
    var E = this.el, ib = function () { return self.ibtn.apply(self, arguments); };
    E.recSel = h('select', { class: 'sgv-sel sgv-hide', title: 'Records in this file', onchange: function () { self.pickRecord(+this.value); } });
    E.title = h('div', { class: 'sgv-title' });
    E.save = ib('save', 'Save', 'Save (Ctrl+S)', function () { self.save('save'); });
    E.saveAs = ib('chev', 'Save as', 'Save as another format', function (e) { self.menu(e.currentTarget, [
      ['GenBank (.gb)', function () { self.save('as', 'gb'); }], ['SnapGene DNA (.dna)', function () { self.save('as', 'dna'); }],
      ['SnapGene RNA (.rna)', function () { self.save('as', 'rna'); }], ['FASTA (.fasta)', function () { self.save('as', 'fasta'); }]].concat(self.imageItems())); });
    E.undo = ib('undo', '', 'Undo (Ctrl+Z)', function () { self.undo(); });
    E.redo = ib('redo', '', 'Redo (Ctrl+Y)', function () { self.redo(); });
    E.cut = ib('cut', '', 'Cut (Ctrl+X)', function () { self.doCopy(true); });
    E.copy = ib('copy', '', 'Copy (Ctrl+C); the arrow gives more ways to copy', function (e) { self.menu(e.currentTarget, [
      ['Copy', function () { self.doCopy(false); }], ['Copy reverse complement', function () { self.doCopy(false, 'rc'); }], ['Copy complement', function () { self.doCopy(false, 'c'); }],
      ['Copy as protein (translation)', function () { self.doCopy(false, 'aa'); }]]); });
    E.paste = ib('paste', '', 'Paste (Ctrl+V)', function () { self.doPaste(); });
    E.find = ib('find', 'Find', 'Find (Ctrl+F)', function () { self.openFind(); });
    E.addFeat = ib('tag', 'Feature', 'Mark the selected bases as a feature', function () { self.editFeature(null); });
    E.insertSeq = ib('plus', 'Insert', 'Insert a sequence or a saved common feature at the cursor (cloning)', function () { self.insertDlg(); });
    E.addPrimer = ib('flask', 'Primer', 'Add a primer', function (e) { self.menu(e.currentTarget, [
      ['Forward primer from the selection', function () { self.primerFromSel(1); }], ['Reverse primer from the selection', function () { self.primerFromSel(-1); }],
      ['New primer (type or paste the sequence)...', function () { self.editPrimer(null); }]]); });
    E.enzMain = ib('cut', 'Enzymes', 'Show or hide the restriction enzymes', function () { self.toggleEnzymes(); }, 'sgv-split-l');
    E.enzCaret = ib('chev', '', 'Choose which enzymes are shown', function (e) { self.enzMenu(e.currentTarget); }, 'sgv-split-r');
    E.enz = h('span', { class: 'sgv-split' }, [E.enzMain, E.enzCaret]);
    E.orfBtn = ib('orf', 'ORFs', 'Show or hide the open reading frames', function () { self.toggleCfg('orfs'); });
    E.edit = h('label', { class: 'sgv-chk', title: 'When off, the sequence cannot be changed by typing' }, [h('input', { type: 'checkbox', onchange: function () { self.cfg.editable = this.checked; self.saveCfg(); self.refreshChrome(); } }), ' Edit']);
    E.toMsa = this.opts.onToMsa ? ib('arrow', 'To MSA', 'Send the sequences of this file to the MSA tab', function () { self.toMsa(); }) : null;
    E.toTool = this.opts.onToTool ? ib('arrow', 'Send to', 'Send this sequence to Primer design or SNP genotyping (CAPS / dCAPS)', function (e) { self.menu(e.currentTarget, [
      ['Primer design (Design tab)', function () { self.toTool('design'); }],
      ['SNP genotyping (CAPS / dCAPS)', function () { self.toTool('snp'); }]]); }) : null;
    E.infoBtn = ib('panel', 'Info', 'Show or hide the information panel', function () { self.cfg.info = !self.cfg.info; self.saveCfg(); self.refreshChrome(); self.relayout(); });

    var sep = function () { return h('span', { class: 'sgv-sep' }); };
    var tb = h('div', { class: 'sgv-toolbar' }, [E.save, E.saveAs, sep(), E.undo, E.redo, sep(), E.copy, E.paste, sep(),
      E.find, E.addFeat, E.addPrimer, E.insertSeq, E.enz, E.orfBtn, E.toMsa ? sep() : null, E.toMsa, E.toTool, h('span', { class: 'sgv-grow' }), E.recSel, E.title, E.edit, E.infoBtn]);

    // tabs
    E.tabs = h('div', { class: 'sgv-tabs' });
    this.tabDefs = [['map', 'Map'], ['seq', 'Sequence'], ['split', 'Split'], ['enz', 'Enzymes'], ['feat', 'Features'], ['primer', 'Primers']];
    this.tabBtns = {};
    this.tabDefs.forEach(function (t) { var b = h('button', { type: 'button', class: 'sgv-tab', onclick: function () { self.setView(t[0]); } }, [t[1]]); self.tabBtns[t[0]] = b; E.tabs.appendChild(b); });
    E.viewTools = h('div', { class: 'sgv-viewtools' });
    E.mapCirc = this.btn('Circular', 'Circular map', function () { self.setMapMode('circular'); }, 'sgv-tog');
    E.mapLin = this.btn('Linear', 'Linear map', function () { self.setMapMode('linear'); }, 'sgv-tog');
    E.display = ib('sliders', 'Display', 'What is shown', function (e) { self.displayMenu(e.currentTarget); });
    E.viewTools.appendChild(E.mapCirc); E.viewTools.appendChild(E.mapLin); E.viewTools.appendChild(E.display);
    var tabbar = h('div', { class: 'sgv-tabbar' }, [E.tabs, E.viewTools]);

    // panes
    E.panes = {};
    ['map', 'seq', 'enz', 'feat', 'primer'].forEach(function (k) { E.panes[k] = h('div', { class: 'sgv-pane sgv-pane-' + k }); });
    E.mapBox = h('div', { class: 'sgv-mapbox' }); E.panes.map.appendChild(E.mapBox);
    E.mini = h('canvas', { class: 'sgv-mini', title: 'Overview: click or drag to move along the sequence' });
    E.seqWrap = h('div', { class: 'sgv-seqwrap', tabindex: '0' });
    E.seqCanvas = h('canvas', { class: 'sgv-canvas' }); E.seqSpacer = h('div', { class: 'sgv-spacer' });
    E.seqWrap.appendChild(E.seqSpacer); E.seqWrap.appendChild(E.seqCanvas); E.panes.seq.appendChild(E.mini); E.panes.seq.appendChild(E.seqWrap);
    // selection pill: marks features and primers in one click
    E.pillTxt = h('span', { class: 'sgv-pill-t' });
    E.pill = h('div', { class: 'sgv-pill', style: { display: 'none' } }, [E.pillTxt,
      ib('tag', 'Feature', 'Mark the selection as a feature', function () { self.editFeature(null); }),
      ib('flask', 'Forward primer', 'The selected bases become a forward primer', function () { self.primerFromSel(1); }),
      ib('flask', 'Reverse primer', 'The reverse complement of the selection becomes a reverse primer', function () { self.primerFromSel(-1); }),
      ib('flask', 'Probe', 'Mark the selection as a probe (+ as selected, − reverse complement)', function (e) { self.menu(e.currentTarget, [['Probe (+)   as selected', function () { self.primerFromSel(1, 'probe'); }], ['Probe (−)   reverse complement', function () { self.primerFromSel(-1, 'probe'); }]]); }),
      ib('copy', '', 'Copy the selection', function () { self.doCopy(false); }),
      ib('x', '', 'Clear the selection (Esc)', function () { var u = self.doc && self.doc._ui; if (u) self.setSel(u.sel.a, u.sel.a); })]);
    E.main = h('div', { class: 'sgv-main' }, Object.keys(E.panes).map(function (k) { return E.panes[k]; }).concat([E.pill]));
    // tool rail: show / hide what is drawn (like the strip at the left of SnapGene)
    E.rail = h('div', { class: 'sgv-rail' }); E.railBtns = {};
    var rb = function (key, icon, fn) { var b = h('button', { type: 'button', class: 'sgv-rb', html: C.ico(icon, 17), onclick: fn }); E.railBtns[key] = b; E.rail.appendChild(b); return b; };
    rb('enz', 'cut', function () { self.toggleEnzymes(); });
    var car = h('button', { type: 'button', class: 'sgv-rb-car', title: 'Choose which enzymes are shown', html: C.ico('chev', 12), onclick: function (e) { self.enzMenu(e.currentTarget); } }); E.rail.appendChild(car);
    E.rail.appendChild(h('span', { class: 'sgv-rsep' }));
    rb('features', 'layers', function () { self.toggleCfg('features'); });
    rb('primers', 'flask', function () { self.toggleCfg('primers'); });
    rb('orfs', 'orf', function () { self.toggleCfg('orfs'); });
    rb('trans', 'aa', function () { self.cycleTrans(); });
    E.rail.appendChild(h('span', { class: 'sgv-rsep' }));
    rb('bottom', 'strand', function () { self.toggleCfg('bottom'); });
    rb('colorBases', 'palette', function () { self.toggleCfg('colorBases'); });
    E.side = h('div', { class: 'sgv-side' });
    E.empty = h('div', { class: 'sgv-empty' }, ['Nothing is open. Use the folder button at the left of the page to open a GenBank, SnapGene (.dna / .rna) or FASTA file.']);
    E.body = h('div', { class: 'sgv-body' }, [E.rail, E.main, E.side]);
    E.status = h('div', { class: 'sgv-status' });
    E.findBar = this.buildFind();
    E.tip = h('div', { class: 'sgv-tip' });
    E.card = h('div', { class: 'sgv-card' }, [tabbar, E.findBar, E.body, E.status]);
    host.appendChild(tb); host.appendChild(E.card); host.appendChild(E.empty); host.appendChild(E.tip);
    this.initSeqEvents(); this.initMapEvents();

    host.addEventListener('keydown', function (e) { self.onKey(e); });
    document.addEventListener('copy', function (e) { if (self.hasFocus()) { var t = self.selText(); if (t) { e.clipboardData.setData('text/plain', t); e.preventDefault(); } } });
    document.addEventListener('cut', function (e) { if (self.hasFocus() && self.cfg.editable) { var t = self.selText(); if (t) { e.clipboardData.setData('text/plain', t); e.preventDefault(); self.deleteSel(); } } });
    document.addEventListener('paste', function (e) { if (self.hasFocus() && !(e.target.closest && e.target.closest('input,textarea'))) { var t = (e.clipboardData || window.clipboardData).getData('text'); e.preventDefault(); self.pasteText(t); } });
    document.addEventListener('mousedown', function (e) { if (!e.target.closest || !e.target.closest('.sgv-menu,.sgv-btn,.sgv-rb-car')) self.closeMenu(); });
    if (window.ResizeObserver) new ResizeObserver(function () { self.relayout(); }).observe(host);
    this.refreshChrome();
  };
  P.seqOn = function () { var v = this.cfg.view; return v === 'seq' || v === 'split'; };

  // ---------------------------------------------------------------- show / hide helpers (enzymes, features, primers, ORFs, translation ...)
  var ENZ_SETS = [['unique6', 'Unique 6+ cutters'], ['unique6dual', 'Unique & dual 6+ cutters'], ['unique', 'Unique cutters'], ['uniquedual', 'Unique & dual cutters'], ['custom', 'Custom (tick them in the Enzymes tab)']];
  P.toggleEnzymes = function () {
    var c = this.cfg;
    if (c.enzymes === 'none') c.enzymes = c.enzLast && c.enzLast !== 'none' ? c.enzLast : 'unique6'; else { c.enzLast = c.enzymes; c.enzymes = 'none'; }
    this.saveCfg(); this.refreshChrome(); this.relayout();
  };
  P.setEnzymeSet = function (m) { var c = this.cfg; c.enzymes = m; if (m !== 'none') c.enzLast = m; this.saveCfg(); this.refreshChrome(); this.relayout(); };
  P.enzMenu = function (anchor) {
    var self = this, cur = this.cfg.enzymes, items = [[(cur === 'none' ? '  ' : '✓ ') + 'Show enzymes', function () { self.setEnzymeSet(cur === 'none' ? (self.cfg.enzLast || 'unique6') : 'none'); }], '-'];
    ENZ_SETS.forEach(function (o) { items.push([(cur === o[0] ? '✓ ' : '   ') + o[1], function () { self.setEnzymeSet(o[0]); }]); });
    items.push('-', ['Choose enzymes in the Enzymes tab...', function () { self.setView('enz'); }]);
    this.menu(anchor, items);
  };
  P.toggleCfg = function (key) { this.cfg[key] = !this.cfg[key]; this.saveCfg(); this.refreshChrome(); this.relayout(); };
  P.cycleTrans = function () { var o = ['none', 'cds', 'f3', 'f6'], i = o.indexOf(this.cfg.trans); this.cfg.trans = o[(i + 1) % o.length]; this.saveCfg(); this.refreshChrome(); this.relayout(); this.notify('Translation: ' + ({ none: 'off', cds: 'CDS features', f3: '3 forward frames', f6: '6 frames' })[this.cfg.trans]); };
  P.updatePill = function () {
    var E = this.el, d = this.doc, show = false;
    if (d && E.pill && /^(map|seq|split)$/.test(this.cfg.view)) { var s = d._ui.sel; if (s.b > s.a) { show = true; E.pillTxt.textContent = fmt(s.a + 1) + '..' + fmt(s.b) + '   ·   ' + fmt(s.b - s.a) + (d.type === 'RNA' ? ' nt' : ' bp'); } }
    if (E.pill) E.pill.style.display = show ? '' : 'none';
  };
  P.hasFocus = function () { var a = document.activeElement; return !!(a && this.host.contains(a) && !/^(INPUT|TEXTAREA|SELECT)$/.test(a.tagName)); };

  // ---------------------------------------------------------------- menus & dialogs
  P.closeMenu = function () { if (this._menu) { this._menu.remove(); this._menu = null; } };
  P.menu = function (anchor, items) {
    var self = this; this.closeMenu();
    var m = h('div', { class: 'sgv-menu' });
    items.forEach(function (it) {
      if (it === '-') { m.appendChild(h('div', { class: 'sgv-menu-sep' })); return; }
      if (it.el) { m.appendChild(it.el); return; }
      m.appendChild(h('div', { class: 'sgv-menu-it' + (it[2] ? ' off' : ''), onclick: function () { self.closeMenu(); if (!it[2]) it[1](); } }, [it[0]]));
    });
    var r = anchor.getBoundingClientRect(), hr = this.host.getBoundingClientRect();
    m.style.left = Math.max(4, Math.min(r.left - hr.left, hr.width - 260)) + 'px'; m.style.top = (r.bottom - hr.top + 2) + 'px';
    this.host.appendChild(m); this._menu = m;
    var mh = m.offsetHeight, top0 = r.bottom - hr.top + 2;
    if (top0 + mh > hr.height - 6) m.style.top = Math.max(4, r.top - hr.top - mh - 2) + 'px';
    return m;
  };
  P.displayMenu = function (anchor) {
    var self = this, cfg = this.cfg;
    var chk = function (label, key, after) { return { el: h('label', { class: 'sgv-menu-chk' }, [h('input', Object.assign({ type: 'checkbox', onchange: function () { cfg[key] = this.checked; self.saveCfg(); self.relayout(); if (after) after(); } }, cfg[key] ? { checked: '' } : {})), ' ' + label]) }; };
    var sel = function (label, key, opts) {
      var s = h('select', { class: 'sgv-sel', onchange: function () { cfg[key] = this.value; if (key === 'enzymes' && this.value !== 'none') cfg.enzLast = this.value; self.saveCfg(); self.relayout(); } }, opts.map(function (o) { return h('option', Object.assign({ value: o[0] }, o[0] === cfg[key] ? { selected: '' } : {}), [o[1]]); }));
      return { el: h('div', { class: 'sgv-menu-row' }, [h('span', {}, [label]), s]) };
    };
    var orfMin = h('input', { type: 'number', min: 20, max: 2000, value: cfg.minOrf, class: 'sgv-num', onchange: function () { cfg.minOrf = clamp(+this.value || 75, 20, 2000); self.saveCfg(); if (self.doc) self.doc._ui.orfs = null; self.invalidate(); } });
    this.menu(anchor, [chk('Features', 'features'), chk('Show hidden features (gene, source...)', 'hiddenFeatures'),
      sel('Enzymes', 'enzymes', [['none', 'None'], ['unique6', 'Unique 6+ cutters'], ['unique6dual', 'Unique & dual 6+ cutters'], ['unique', 'Unique cutters'], ['uniquedual', 'Unique & dual cutters'], ['custom', 'Custom (tick them in the Enzymes tab)']]),
      '-', chk('ORFs', 'orfs'), { el: h('div', { class: 'sgv-menu-row' }, [h('span', {}, ['Shortest ORF (aa)']), orfMin]) },
      chk('Primers', 'primers'), '-', sel('Translations', 'trans', [['none', 'None'], ['cds', 'CDS features'], ['f3', '3 forward frames'], ['f6', '6 frames']]),
      chk('Bottom strand (Sequence view)', 'bottom'), chk('Colour the bases', 'colorBases'), chk('Cut sites on the sequence', 'showCuts')]
      .concat(this.doc && this.doc.genomic ? ['-', { el: h('button', { type: 'button', class: 'sgv-btn', onclick: function () { self.pickTranscript(); } }, ['Exons and introns: choose the transcript...']) }] : []));
  };
  // genomic record: choose, per gene, the transcript whose exons and introns are numbered
  P.pickTranscript = function () {
    var self = this, doc = this.doc; if (!doc || !doc.genomic) return;
    var sels = {}, rows = Object.keys(doc.genomic.by).map(function (g) {
      var s = h('select', { class: 'sgv-sel' }, doc.genomic.by[g].map(function (t, i) { return h('option', Object.assign({ value: String(i) }, i === doc.genomic.chosen[g] ? { selected: 'selected' } : {}), [t.label]); }));
      sels[g] = s; return h('div', { class: 'sgv-menu-row' }, [h('span', {}, [g || 'transcript']), s]);
    });
    this.dialog('Exons and introns: transcript', h('div', {}, [h('p', {}, ['The exons are the parts of the chosen transcript (mRNA), the introns are the gaps between them. They are numbered in transcript order, per gene.'])].concat(rows)), [
      { label: 'Cancel' },
      { label: 'Apply', primary: true, fn: function () {
        var ch = {}; Object.keys(sels).forEach(function (g) { ch[g] = +sels[g].value; });
        SG.genomicExons(doc, ch); doc.features.forEach(function (f) { if (f.visible === undefined) f.visible = true; });
        self.markDirty(true); self.relayout(); self.notify('Exons and introns numbered from the chosen transcript.'); } }], true);
  };
  P.dialog = function (title, body, buttons, wide) {
    var self = this, back = h('div', { class: 'sgv-modal-back' });
    var box = h('div', { class: 'sgv-modal' + (wide ? ' wide' : '') }, [h('div', { class: 'sgv-modal-h' }, [title]), h('div', { class: 'sgv-modal-b' }, [body]),
      h('div', { class: 'sgv-modal-f' }, buttons.map(function (b) { return h('button', { type: 'button', class: 'sgv-btn' + (b.primary ? ' primary' : ''), onclick: function () { var r = b.fn ? b.fn() : true; if (r !== false) close(); } }, [b.label]); }))]);
    back.appendChild(box); this.host.appendChild(back);
    var close = function () { back.remove(); self.host.focus(); };
    back.addEventListener('mousedown', function (e) { if (e.target === back) close(); });
    var f = box.querySelector('input,textarea,select'); if (f) setTimeout(function () { f.focus(); }, 30);
    box.addEventListener('keydown', function (e) { if (e.key === 'Escape') close(); e.stopPropagation(); });
    return { close: close, box: box };
  };
  P.notify = function (msg, kind) {
    var n = h('div', { class: 'sgv-note ' + (kind || '') }, [msg]); this.host.appendChild(n);
    setTimeout(function () { n.classList.add('out'); setTimeout(function () { n.remove(); }, 400); }, kind === 'error' ? 6000 : 2800);
  };

  // ---------------------------------------------------------------- documents
  function initDoc(doc) {
    doc._ui = doc._ui || { sel: { a: 0, b: 0 }, anchor: 0, undo: [], redo: [], dirty: false, sites: null, orfs: null, scroll: 0 };
    doc.features.forEach(function (f) { if (f.visible === undefined) f.visible = true; });
    (doc.primers || []).forEach(function (p) { if (p.start === undefined || (p.seq && !p.start)) C.bindPrimer(doc, p); if (p.probe === undefined) p.probe = /^probe\b|[_\- ]probe\b/i.test(p.name || '') || /\bprobe\b/i.test(p.note || ''); });
    return doc;
  }
  // SnapGene gives the position of a primer in the file; keep it, bind only when it is missing
  P.openBytes = function (key, name, u8, info) {
    info = info || {};
    var docs;
    try { docs = SG.parseAny(u8, name); } catch (e) { this.notify(e.message, 'error'); this.files[key] = null; return false; }
    docs.forEach(function (d) { try { SG.genomicExons(d); } catch (e) {} });       // genomic GenBank record: exons and introns, numbered
    docs.forEach(initDoc);
    docs.forEach(function (d) { if (!d.name || d.name === 'sequence') d.name = name.replace(/\.[^.]+$/, ''); });
    this.files[key] = { docs: docs, idx: 0, name: name, local: !!info.local, ext: (name.match(/\.([^.]+)$/) || [0, ''])[1].toLowerCase(), view0: docs[0] && docs[0].format === 'fasta' ? 'seq' : null };
    this.select(key); return true;
  };
  P.has = function (key) { return !!this.files[key]; };
  P.close = function (key) { delete this.files[key]; if (this.key === key) { this.key = null; this.doc = null; this.refreshChrome(); this.invalidate(); } };
  P.select = function (key) {
    var f = this.files[key];
    if (!f) { this.key = null; this.doc = null; this.refreshChrome(); this.invalidate(); return; }
    this.key = key; this.doc = f.docs[f.idx]; this.fileInfo = f; this.findState.hits = []; this.findState.idx = -1;
    if (!f.seen) { f.seen = true; if (f.view0) this.cfg.view = f.view0; }
    if (this.cfg.mapMode === 'auto' || !this.doc._mapMode) this.doc._mapMode = this.doc._mapMode || (this.doc.topology === 'circular' ? 'circular' : 'linear');
    this.refreshChrome(); this.buildSide(); this.invalidate(true);
  };
  P.pickRecord = function (i) { var f = this.fileInfo; if (!f) return; f.idx = clamp(i, 0, f.docs.length - 1); this.doc = f.docs[f.idx]; this.doc._mapMode = this.doc._mapMode || (this.doc.topology === 'circular' ? 'circular' : 'linear'); this.buildSide(); this.refreshChrome(); this.invalidate(true); };
  P.setView = function (v) { this.cfg.view = v; this.refreshChrome(); this.relayout(); if (v === 'seq' || v === 'split') setTimeout(function (s) { s.el.seqWrap.focus({ preventScroll: true }); }, 0, this); };
  P.setMapMode = function (m) { if (!this.doc) return; this.doc._mapMode = m; this.refreshChrome(); this.invalidate(); };

  P.refreshChrome = function () {
    var E = this.el, has = !!this.doc, self = this, v = this.cfg.view, cfg = this.cfg;
    E.empty.style.display = has ? 'none' : ''; E.card.style.display = has ? '' : 'none';
    Object.keys(this.tabBtns).forEach(function (k) { self.tabBtns[k].classList.toggle('on', v === k); });
    Object.keys(E.panes).forEach(function (k) { E.panes[k].style.display = (v === k || (v === 'split' && (k === 'map' || k === 'seq'))) ? '' : 'none'; });
    E.main.classList.toggle('split', v === 'split');
    var drawn = v === 'map' || v === 'seq' || v === 'split';
    E.rail.style.display = drawn ? '' : 'none';
    E.edit.firstChild.checked = !!cfg.editable; E.side.style.display = cfg.info && has ? '' : 'none'; E.infoBtn.classList.toggle('on', !!cfg.info);
    var map = v === 'map';
    E.mapCirc.style.display = E.mapLin.style.display = map ? '' : 'none';
    if (has) { E.mapCirc.classList.toggle('on', this.doc._mapMode === 'circular'); E.mapLin.classList.toggle('on', this.doc._mapMode !== 'circular'); }
    E.display.style.display = drawn ? '' : 'none';
    // show / hide buttons
    var enzOn = cfg.enzymes !== 'none';
    E.enzMain.classList.toggle('on', enzOn); E.enzMain.title = enzOn ? 'Hide the restriction enzymes' : 'Show the restriction enzymes';
    E.orfBtn.classList.toggle('on', !!cfg.orfs);
    var R = E.railBtns, st = function (k, on, tip) { R[k].classList.toggle('on', !!on); R[k].setAttribute('data-tip', tip); };
    st('enz', enzOn, enzOn ? 'Hide enzymes' : 'Show enzymes');
    st('features', cfg.features, cfg.features ? 'Hide features' : 'Show features');
    st('primers', cfg.primers, cfg.primers ? 'Hide primers' : 'Show primers');
    st('orfs', cfg.orfs, cfg.orfs ? 'Hide ORFs' : 'Show ORFs');
    st('trans', cfg.trans !== 'none', 'Translation: ' + ({ none: 'off', cds: 'CDS features', f3: '3 forward frames', f6: '6 frames' })[cfg.trans] + ' (click to change)');
    st('bottom', cfg.bottom, cfg.bottom ? 'Hide the bottom strand' : 'Show the bottom strand');
    st('colorBases', cfg.colorBases, cfg.colorBases ? 'Plain bases' : 'Colour the bases');
    var d = this.doc, f = this.fileInfo;
    E.title.textContent = d ? d.name + '  (' + fmt(d.seq.length) + (d.type === 'RNA' ? ' nt' : ' bp') + ')' : '';
    E.title.title = E.title.textContent;
    E.recSel.classList.toggle('sgv-hide', !(f && f.docs.length > 1));
    if (f && f.docs.length > 1) { E.recSel.innerHTML = ''; f.docs.forEach(function (x, i) { E.recSel.appendChild(h('option', Object.assign({ value: i }, i === f.idx ? { selected: '' } : {}), [x.name])); }); }
    var u = d ? d._ui : null;
    E.undo.disabled = !u || !u.undo.length; E.redo.disabled = !u || !u.redo.length;
    E.save.classList.toggle('dirty', !!(u && u.dirty));
    this.updatePill();
  };

  P.invalidate = function (full) {
    var self = this; if (this._raf) return; this._raf = requestAnimationFrame(function () { self._raf = 0; self.render(full); });
  };
  P.relayout = function () { this._seqLayout = null; this.invalidate(); };
  P.render = function () {
    var d = this.doc; this.refreshChrome(); this.updateStatus();
    if (!d) return;
    var v = this.cfg.view;
    if (v === 'map') this.drawMap(); else if (v === 'seq') this.drawSeq(); else if (v === 'split') { this.drawMap(); this.drawSeq(); } else if (v === 'enz') this.buildEnzTab(); else if (v === 'feat') this.buildFeatTab(); else if (v === 'primer') this.buildPrimerTab();
  };

  // ---------------------------------------------------------------- caches: sites, ORFs
  P.sites = function () { var u = this.doc._ui; if (!u.sites) u.sites = C.computeSites(this.doc); return u.sites; };
  P.orfs = function () { var u = this.doc._ui; if (!u.orfs) u.orfs = C.findORFs(this.doc, this.cfg.minOrf, 1); return u.orfs; };
  // enzymes drawn on the map / sequence
  P.shownEnzymes = function () {
    var m = this.cfg.enzymes, out = [];
    if (m === 'none') return out;
    var sites = this.sites(), cust = this.customEnz;
    sites.forEach(function (e) {
      var n = e.hits.length, ok = false;
      if (m === 'custom') ok = !!cust[e.name] && n > 0;
      else if (n === 1 || ((m === 'unique6dual' || m === 'uniquedual') && n === 2)) ok = (m === 'unique6' || m === 'unique6dual') ? e.spec >= 6 : true;
      if (ok) out.push(e);
    });
    return out;
  };
  P.enzymeHits = function () {            // flat list of {name, pos, pos2, strand, n}
    var out = []; this.shownEnzymes().forEach(function (e) { e.hits.forEach(function (x) { out.push({ name: e.name, pos: x.pos, pos2: x.pos2, strand: x.strand, n: e.hits.length, start: x.start, len: e.site.length }); }); });
    return out.sort(function (a, b) { return a.pos - b.pos; });
  };
  P.visibleFeatures = function () { var self = this; return this.doc.features.filter(function (f) { return self.cfg.hiddenFeatures || f.visible !== false; }); };

  // ---------------------------------------------------------------- selection
  P.setSel = function (a, b, keepAnchor) {
    var d = this.doc; if (!d) return; var L = d.seq.length, u = d._ui;
    a = clamp(a, 0, L); b = clamp(b, 0, L); if (a > b) { var t = a; a = b; b = t; }
    u.sel = { a: a, b: b }; this.updateStatus(); this.onSel();
  };
  P.onSel = function () { this.paintSel(); };
  P.selText = function (mode) {
    var d = this.doc; if (!d) return ''; var u = d._ui.sel, s = d.seq.slice(u.a, u.b);
    if (!s) return '';
    if (mode === 'rc') s = SG.revcomp(s); else if (mode === 'c') s = s.split('').map(function (c) { return SG.COMP[c] || 'N'; }).join('');
    else if (mode === 'aa') return SG.translate(s, 1, false);
    return d.type === 'RNA' ? s.replace(/T/g, 'U') : s;
  };
  P.updateStatus = function () {
    var d = this.doc, E = this.el; if (!d) { E.status.textContent = ''; return; }
    var u = d._ui, a = u.sel.a, b = u.sel.b, t;
    if (a === b) t = 'Caret after base ' + fmt(a) + '  |  ' + fmt(d.seq.length) + (d.type === 'RNA' ? ' nt' : ' bp') + '  |  ' + d.topology;
    else { var s = d.seq.slice(a, b); t = 'Selection ' + fmt(a + 1) + '..' + fmt(b) + '  (' + fmt(b - a) + (d.type === 'RNA' ? ' nt' : ' bp') + ')  |  GC ' + SG.gc(s).toFixed(1) + '%' + (b - a >= 8 && b - a <= 200 ? '  |  Tm ' + SG.tm(s).toFixed(1) + ' °C' : '') + (b - a >= 3 && (b - a) % 3 === 0 && b - a <= 3000 ? '  |  ' + SG.translate(s, 1, false).slice(0, 40) : ''); }
    var fs = this.findState; if (fs.hits.length) t += '  |  Find: ' + (fs.idx + 1) + ' of ' + fs.hits.length;
    E.status.textContent = t + (u.dirty ? '  |  changed' : '');
    this.updatePill();
  };

  // ---------------------------------------------------------------- undo and editing
  function snapshot(d) { return JSON.stringify({ seq: d.seq, features: d.features, primers: d.primers, topology: d.topology, type: d.type, meta: d.meta, name: d.name, sel: d._ui.sel }); }
  function restore(d, js) { var o = JSON.parse(js); d.seq = o.seq; d.features = o.features; d.primers = o.primers; d.topology = o.topology; d.type = o.type; d.meta = o.meta; d.name = o.name; d._ui.sel = o.sel; d._ui.sites = null; d._ui.orfs = null; d._ui.gc = null; }
  P.markDirty = function (v) {
    var u = this.doc._ui; if (u.dirty === v) return; u.dirty = v;
    if (this.opts.onDirty) this.opts.onDirty(this.key, v);
  };
  P.change = function (fn, keepSel) {
    var d = this.doc, u = d._ui; if (!d) return;
    u.undo.push(snapshot(d)); if (u.undo.length > 100) u.undo.shift(); u.redo = [];
    fn(d); u._edited = true; u.sites = null; u.orfs = null; u.gc = null; this.findState.hits = []; this.findState.idx = -1; this._seqLayout = null; this._mapCache = null;
    this.markDirty(true); this.invalidate();
  };
  P.undo = function () { var d = this.doc; if (!d || !d._ui.undo.length) return; var u = d._ui; u.redo.push(snapshot(d)); restore(d, u.undo.pop()); this.markDirty(true); this._seqLayout = null; this.buildSide(); this.invalidate(); };
  P.redo = function () { var d = this.doc; if (!d || !d._ui.redo.length) return; var u = d._ui; u.undo.push(snapshot(d)); restore(d, u.redo.pop()); this.markDirty(true); this._seqLayout = null; this.buildSide(); this.invalidate(); };
  P.cleanSeq = function (t) {
    var d = this.doc; t = String(t).replace(/^>.*$/gm, '').replace(/[\s\d]/g, '').toUpperCase().replace(/U/g, 'T');
    return t.replace(/[^ACGTRYKMSWBDHVN]/g, '');
  };
  P.replaceRange = function (a, b, text) {
    var self = this; if (!this.cfg.editable) { this.notify('Editing is switched off (tick "Edit" in the toolbar).', 'warn'); return; }
    var d = this.doc; text = text || '';
    if (a === b && !text) return;
    this.change(function (d) {
      C.shiftFeatures(d, a, b, text.length);
      d.seq = d.seq.slice(0, a) + text + d.seq.slice(b);
      (d.primers || []).forEach(function (p) { C.bindPrimer(d, p); });
      d._ui.sel = { a: a + text.length, b: a + text.length };
    });
  };
  P.deleteSel = function (back) {
    var d = this.doc, s = d._ui.sel;
    if (s.a !== s.b) this.replaceRange(s.a, s.b, '');
    else if (back && s.a > 0) this.replaceRange(s.a - 1, s.a, '');
    else if (!back && s.a < d.seq.length) this.replaceRange(s.a, s.a + 1, '');
  };
  P.pasteText = function (t) {
    var c = this.cleanSeq(t); if (!c) { this.notify('Nothing that looks like a DNA sequence was pasted.', 'warn'); return; }
    var s = this.doc._ui.sel; this.replaceRange(s.a, s.b, c);
  };
  P.doCopy = function (cut, mode) {
    var t = this.selText(mode); if (!t) { this.notify('Select some bases first.', 'warn'); return; }
    var self = this, done = function () { self.notify('Copied ' + t.length + (mode === 'aa' ? ' aa' : ' bases') + '.'); if (cut && !mode) self.deleteSel(); };
    if (navigator.clipboard && navigator.clipboard.writeText) navigator.clipboard.writeText(t).then(done, function () { self.fallbackCopy(t, done); });
    else this.fallbackCopy(t, done);
  };
  P.fallbackCopy = function (t, done) {
    var ta = h('textarea', { style: { position: 'fixed', left: '-9999px' } }); ta.value = t; document.body.appendChild(ta); ta.select();
    try { document.execCommand('copy'); done(); } catch (e) { this.notify('The browser did not allow copying.', 'error'); } ta.remove(); this.host.focus();
  };
  P.doPaste = function () {
    var self = this;
    if (navigator.clipboard && navigator.clipboard.readText) navigator.clipboard.readText().then(function (t) { self.pasteText(t); }, function () { self.notify('The browser blocked reading the clipboard: click the sequence and press Ctrl+V.', 'warn'); });
    else this.notify('Click the sequence and press Ctrl+V.', 'warn');
  };

  // ---------------------------------------------------------------- keyboard
  P.onKey = function (e) {
    if (!this.doc) return;
    var tgt = e.target, inField = tgt && /^(INPUT|TEXTAREA|SELECT)$/.test(tgt.tagName), ctrl = e.ctrlKey || e.metaKey, k = e.key;
    if (ctrl && !e.altKey) {
      var kl = k.toLowerCase();
      if (kl === 'f') { e.preventDefault(); this.openFind(); return; }
      if (kl === 's') { e.preventDefault(); this.save('save'); return; }
      if (kl === 'g') { e.preventDefault(); this.gotoDialog(); return; }
      if (inField) return;
      if (kl === 'z' && !e.shiftKey) { e.preventDefault(); this.undo(); return; }
      if (kl === 'y' || (kl === 'z' && e.shiftKey)) { e.preventDefault(); this.redo(); return; }
      if (kl === 'a') { e.preventDefault(); this.setSel(0, this.doc.seq.length); return; }
      return;                                     // copy, cut, paste: browser events
    }
    if (inField) return;
    if (this.cfg.view !== 'seq' && this.cfg.view !== 'map' && this.cfg.view !== 'split') return;
    var u = this.doc._ui, L = this.doc.seq.length, a = u.sel.a, b = u.sel.b, shift = e.shiftKey;
    var move = function (self, np) { np = clamp(np, 0, L); if (shift) { var an = u.anchor; self.setSel(Math.min(an, np), Math.max(an, np)); u.focus = np; } else { u.anchor = np; u.focus = np; self.setSel(np, np); } self.scrollToPos(np); };
    var foc = u.focus === undefined ? b : u.focus;
    if (k === 'ArrowLeft') { e.preventDefault(); move(this, (a !== b && !shift ? a : foc - 1)); }
    else if (k === 'ArrowRight') { e.preventDefault(); move(this, (a !== b && !shift ? b : foc + 1)); }
    else if (k === 'ArrowUp' && this.seqOn()) { e.preventDefault(); move(this, foc - (this._bpr || 60)); }
    else if (k === 'ArrowDown' && this.seqOn()) { e.preventDefault(); move(this, foc + (this._bpr || 60)); }
    else if (k === 'Home') { e.preventDefault(); move(this, ctrl ? 0 : Math.floor(foc / (this._bpr || 60)) * (this._bpr || 60)); }
    else if (k === 'End') { e.preventDefault(); move(this, ctrl ? L : Math.min(L, (Math.floor(foc / (this._bpr || 60)) + 1) * (this._bpr || 60))); }
    else if (k === 'Backspace') { e.preventDefault(); this.deleteSel(true); }
    else if (k === 'Delete') { e.preventDefault(); this.deleteSel(false); }
    else if (k === 'Escape') { if (this.findState.open) this.closeFind(); else if (a !== b) this.setSel(a, a); }
    else if (k.length === 1 && /[A-Za-z]/.test(k) && !e.altKey && this.seqOn()) {
      var c = k.toUpperCase(); if (c === 'U') c = 'T';
      if ('ACGTRYKMSWBDHVN'.indexOf(c) < 0) return;
      e.preventDefault(); this.replaceRange(a, b, c);
    }
  };

  // ---------------------------------------------------------------- find
  P.buildFind = function () {
    var self = this, fs = this.findState, E = this.el;
    E.fq = h('input', { type: 'text', class: 'sgv-fq', placeholder: 'Find (A C G T, IUPAC letters ok)', oninput: function () { self.runFind(true); }, onkeydown: function (e) { if (e.key === 'Enter') { e.preventDefault(); e.shiftKey ? self.nextHit(-1) : self.nextHit(1); } else if (e.key === 'Escape') self.closeFind(); } });
    E.fmode = h('select', { class: 'sgv-sel', onchange: function () { fs.mode = this.value; self.runFind(true); } }, [['dna', 'DNA sequence'], ['aa', 'Amino acids'], ['feat', 'Feature / primer name'], ['pos', 'Position']].map(function (o) { return h('option', { value: o[0] }, [o[1]]); }));
    E.fmism = h('select', { class: 'sgv-sel', title: 'Mismatches allowed', onchange: function () { fs.mism = +this.value; self.runFind(true); } }, [0, 1, 2, 3].map(function (n) { return h('option', { value: n }, [n + ' mismatch' + (n === 1 ? '' : 'es')]); }));
    E.fboth = h('label', { class: 'sgv-chk' }, [h('input', { type: 'checkbox', checked: '', onchange: function () { fs.both = this.checked; self.runFind(true); } }), ' Both strands']);
    E.fcount = h('span', { class: 'sgv-fcount' });
    return h('div', { class: 'sgv-findbar', style: { display: 'none' } }, [E.fq, E.fmode, E.fmism, E.fboth, this.btn('◀', 'Previous (Shift+Enter)', function () { self.nextHit(-1); }), this.btn('▶', 'Next (Enter)', function () { self.nextHit(1); }), this.btn('Select all', 'Select the hit list', function () { self.listHits(); }), E.fcount, this.btn('✕', 'Close (Esc)', function () { self.closeFind(); })]);
  };
  P.openFind = function () {
    var E = this.el, sel = this.doc && this.selText(); this.findState.open = true; E.findBar.style.display = '';
    if (sel && sel.length > 0 && sel.length < 80 && this.findState.mode === 'dna') E.fq.value = sel;
    E.fq.focus(); E.fq.select(); this.runFind(true); this.relayout();
  };
  P.closeFind = function () { var fs = this.findState; fs.open = false; fs.hits = []; fs.idx = -1; this.el.findBar.style.display = 'none'; this.invalidate(); this.relayout(); this.host.focus(); };
  P.runFind = function (jump) {
    var d = this.doc, fs = this.findState, q = this.el.fq.value.trim(), E = this.el; fs.q = q; fs.hits = []; fs.idx = -1;
    this.el.fq.classList.remove('bad');
    if (!d || !q) { E.fcount.textContent = ''; this.invalidate(); return; }
    var L = d.seq.length, S = d.seq, hits = [], circ = d.topology === 'circular';
    var IU = SG.IUPAC;
    if (fs.mode === 'dna') {
      var qq = q.toUpperCase().replace(/U/g, 'T').replace(/[^ACGTRYKMSWBDHVN]/g, ''), n = qq.length;
      if (!n) { E.fcount.textContent = 'No bases in the query'; this.invalidate(); return; }
      var scan = function (pat, strand) {
        var T = circ ? S + S.slice(0, n - 1) : S, m;
        if (fs.mism === 0) {
          var rx = new RegExp('(?=(' + pat.split('').map(function (c) { return C.sitePat(c); }).join('') + '))', 'g');
          while ((m = rx.exec(T)) && m.index < L) { hits.push({ a: m.index, b: m.index + n, strand: strand }); rx.lastIndex = m.index + 1; }
        } else {
          var sets = pat.split('').map(function (c) { return IU[c] || 'ACGT'; });
          var cap = 20000;
          for (var i = 0; i <= T.length - n && i < L; i++) {
            var bad = 0;
            for (var j = 0; j < n && bad <= fs.mism; j++) if (sets[j].indexOf(T.charAt(i + j)) < 0) bad++;
            if (bad <= fs.mism) { hits.push({ a: i, b: i + n, strand: strand, mism: bad }); if (hits.length > cap) break; }
          }
        }
      };
      scan(qq, 1);
      if (fs.both && SG.revcomp(qq) !== qq) {
        var rc = SG.revcomp(qq), before = hits.length; scan(rc, -1);
      }
    } else if (fs.mode === 'aa') {
      var qa = q.toUpperCase().replace(/[^A-Z*]/g, ''), n3 = qa.length * 3;
      if (qa.length < 2) { E.fcount.textContent = 'Type at least 2 amino acids'; this.invalidate(); return; }
      [1, -1].forEach(function (strand) {
        if (strand === -1 && !fs.both) return;
        var T = strand === 1 ? S : SG.revcomp(S);
        for (var f = 0; f < 3; f++) {
          var prot = SG.translate(T.slice(f), 1, false), at = -1;
          while ((at = prot.indexOf(qa, at + 1)) >= 0) {
            var s0 = f + at * 3, e0 = s0 + n3;
            hits.push(strand === 1 ? { a: s0, b: e0, strand: 1 } : { a: L - e0, b: L - s0, strand: -1 });
          }
        }
      });
    } else if (fs.mode === 'feat') {
      var ql = q.toLowerCase();
      d.features.forEach(function (f) { var nm = (f.name + ' ' + f.type + ' ' + f.q.map(function (kv) { return kv[0] === 'translation' ? '' : kv[1]; }).join(' ')).toLowerCase(); if (nm.indexOf(ql) >= 0) { var r = C.featureRange(f); hits.push({ a: r[0] - 1, b: r[1], strand: f.dir === 2 ? -1 : 1, feat: f }); } });
      (d.primers || []).forEach(function (p) { if (p.start && (p.name + ' ' + p.seq).toLowerCase().indexOf(ql) >= 0) hits.push({ a: p.start - 1, b: p.end, strand: p.strand, primer: p }); });
    } else if (fs.mode === 'pos') {
      var m2 = /^(\d+)\s*(?:[-.:]+\s*(\d+))?$/.exec(q);
      if (m2) { var p1 = clamp(+m2[1], 1, L), p2 = m2[2] ? clamp(+m2[2], 1, L) : p1; hits.push({ a: Math.min(p1, p2) - 1, b: Math.max(p1, p2), strand: 1 }); }
    }
    hits.sort(function (x, y) { return x.a - y.a; });
    fs.hits = hits;
    E.fcount.textContent = hits.length ? hits.length + ' match' + (hits.length === 1 ? '' : 'es') : 'No match';
    this.el.fq.classList.toggle('bad', !hits.length);
    if (hits.length && jump) { var caret = d._ui.sel.a, k = 0; while (k < hits.length && hits[k].a < caret) k++; this.gotoHit(k % hits.length); }
    else this.invalidate();
  };
  P.nextHit = function (dir) { var fs = this.findState; if (!fs.hits.length) { this.runFind(true); return; } this.gotoHit((fs.idx + dir + fs.hits.length) % fs.hits.length); };
  P.gotoHit = function (i) {
    var fs = this.findState, hit = fs.hits[i]; if (!hit) return; fs.idx = i;
    this.setSel(hit.a, hit.b); this.doc._ui.anchor = hit.a; this.doc._ui.focus = hit.b; this.scrollToPos(hit.a, true); this.invalidate();
  };
  P.listHits = function () {
    var self = this, fs = this.findState; if (!fs.hits.length) return;
    var rows = fs.hits.slice(0, 500).map(function (x, i) { return h('tr', { class: 'sgv-row', onclick: function () { self.gotoHit(i); } }, [h('td', {}, [String(i + 1)]), h('td', {}, [fmt(x.a + 1) + '..' + fmt(x.b)]), h('td', {}, [x.strand === -1 ? '−' : '+']), h('td', {}, [self.doc.seq.slice(x.a, Math.min(x.b, x.a + 40)) + (x.b - x.a > 40 ? '...' : '')])]); });
    this.dialog('Find results (' + fs.hits.length + ')', h('div', { class: 'sgv-scroll' }, [h('table', { class: 'sgv-table' }, [h('thead', {}, [h('tr', {}, ['#', 'Position', 'Strand', 'Sequence'].map(function (t) { return h('th', {}, [t]); }))]), h('tbody', {}, rows)])]), [{ label: 'Close' }]);
  };
  // Map label (the name shown on the map) and alias, like SnapGene's "Edit Map Label and Alias"; kept in the file's comments
  P.mapLabelDlg = function () {
    var self = this, d = this.doc; if (!d) return; var m = d.meta || {}, nm = 'sgvml' + Math.random().toString(36).slice(2);
    var r1 = h('input', { type: 'radio', name: nm }), r2 = h('input', { type: 'radio', name: nm });
    var inp = h('input', { type: 'text', class: 'sgv-in', style: { width: '100%' }, oninput: function () { r2.checked = true; } }), al = h('input', { type: 'text', class: 'sgv-in', style: { width: '100%' } });
    inp.value = m.mapLabel || ''; al.value = m.alias || ''; if (m.mapLabel) r2.checked = true; else r1.checked = true;
    var row = function (r, t) { return h('label', { style: { display: 'flex', gap: '6px', alignItems: 'center', margin: '4px 0 4px 12px' } }, [r, t]); };
    var body = h('div', {}, [h('div', {}, ['For the sequence label in Map view:']), row(r1, 'Use the file name (' + d.name + ')'), row(r2, 'Use the following name:'),
      h('div', { style: { margin: '2px 0 12px 34px' } }, [inp]), h('div', {}, ['Alias:']), al]);
    this.dialog('Edit Map Label and Alias', body, [{ label: 'Cancel' }, { label: 'OK', primary: true, fn: function () {
      var lab = r2.checked ? inp.value.trim() : '', alias = al.value.trim();
      self.change(function (dd) { dd.meta = dd.meta || {}; dd.meta.mapLabel = lab; dd.meta.alias = alias; C.writeLabelComments(dd); });
      self.buildSide(); self.refreshChrome(); self.invalidate(true);
    } }]);
  };
  P.gotoDialog = function () {
    var self = this, inp = h('input', { type: 'text', class: 'sgv-fq', placeholder: 'e.g. 1500  or  200..350', style: { width: '100%' } });
    this.dialog('Go to position', h('div', {}, [inp, h('div', { class: 'sgv-hint' }, ['A single number moves the caret after that base; two numbers select that range.'])]), [{ label: 'Cancel' }, { label: 'Go', primary: true, fn: function () {
      var m = /^(\d+)\s*(?:[-.:]+\s*(\d+))?$/.exec(inp.value.trim()); if (!m) { self.notify('Type a number or a range.', 'warn'); return false; }
      var L = self.doc.seq.length, a = clamp(+m[1], 1, L), b = m[2] ? clamp(+m[2], 1, L) : null;
      if (b) self.setSel(Math.min(a, b) - 1, Math.max(a, b)); else self.setSel(a, a); self.scrollToPos(a - 1, true); self.invalidate(); } }]);
  };

  // ---------------------------------------------------------------- save
  P.fileBase = function () { return (this.doc.name || 'sequence').replace(/[^A-Za-z0-9._-]+/g, '_'); };
  P.build_data = function (fmtName, all) {
    var d = this.doc, te = new TextEncoder(), docs = all && this.fileInfo ? this.fileInfo.docs : [d];
    if (fmtName === 'gb') return { bytes: te.encode(docs.map(function (x) { return SG.toGenBank(x); }).join('')), mime: 'text/plain', ext: '.gb' };
    if (fmtName === 'fasta') return { bytes: te.encode(docs.map(function (x) { return SG.toFasta(x); }).join('')), mime: 'text/plain', ext: '.fasta' };
    if (fmtName === 'dna') return { bytes: SG.toSnapGene(d, false), mime: 'application/octet-stream', ext: '.dna' };
    if (fmtName === 'rna') return { bytes: SG.toSnapGene(d, true), mime: 'application/octet-stream', ext: '.rna' };
    throw new Error('Unknown format');
  };
  P.hasMarks = function (docs) { return (docs || [this.doc]).some(function (x) { return (x.features || []).length || (x.primers || []).length; }); };
  P.save = function (mode, which) {
    var d = this.doc, f = this.fileInfo; if (!d) return;
    var fm = which, convert = false, all = false;
    if (mode === 'save') {
      var ext = f.ext;
      fm = d.format === 'genbank' ? 'gb' : d.format === 'fasta' ? 'fasta' : (ext === 'rna' || d.type === 'RNA' ? 'rna' : 'dna');
      if (/^(gb|gbk|gbff|genbank)$/.test(ext)) fm = 'gb';
      // a FASTA file cannot hold features or primers: they go into a GenBank file next to it
      if (fm === 'fasta' && this.hasMarks(f.docs)) { fm = 'gb'; convert = true; }
      all = (fm === 'gb' || fm === 'fasta') && f.docs.length > 1;
    }
    var out; try { out = this.build_data(fm, all); } catch (e) { this.notify(e.message, 'error'); return; }
    var base = f.name.replace(/\.[^.]+$/, '');
    var name = (mode === 'save' ? (convert ? base + out.ext : f.name) : this.fileBase() + out.ext);
    if (mode === 'save' && f.docs.length > 1 && !all) { this.notify('This file has ' + f.docs.length + ' records: only the open one is written. Use Save as to keep the others in another file.', 'warn'); }
    var self = this;
    if (mode === 'save' && f.local && this.opts.onSave && (f.docs.length === 1 || all)) {
      this.opts.onSave({ key: this.key, fmt: fm, name: name, mode: convert ? 'convert' : 'overwrite', b64: SG.u8ToB64(out.bytes) });
      this.notify(convert ? 'FASTA cannot hold features or primers: saving them as ' + name + '...' : 'Saving ' + name + '...');
    } else {
      C.download(name, out.bytes, out.mime);
      if (mode === 'save' || which) { this.notify('Downloaded ' + name + (f.local ? '' : ' (the browser saves it in your Downloads folder).')); }
      if (mode === 'save' || (!this.opts.onSave)) { this.markSaved(this.key); }
    }
  };
  P.markSaved = function (key) { var f = this.files[key]; if (!f) return; f.docs.forEach(function (d) { d._ui.dirty = false; }); if (this.opts.onDirty) this.opts.onDirty(key, false); this.refreshChrome(); this.updateStatus(); };
  P.toMsa = function () {
    var d = this.doc; if (!d || !this.opts.onToMsa) return;
    var f = this.fileInfo; this.opts.onToMsa({ key: this.key, names: f.docs.map(function (x) { return x.name; }), seqs: f.docs.map(function (x) { return x.seq; }) });
  };

  // Send the record on screen (and the selected bases) to the Primer tab: target 'design' or 'snp'
  P.toTool = function (target) {
    var d = this.doc; if (!d || !this.opts.onToTool) return;
    var f = this.fileInfo, k = f.docs.indexOf(d), sel = d._ui && d._ui.sel ? d._ui.sel : { a: 0, b: 0 };
    this.opts.onToTool({ target: target, key: this.key, cur: k < 0 ? 0 : k, names: f.docs.map(function (x) { return x.name; }),
                         seqs: f.docs.map(function (x) { return x.seq; }), type: d.type, circular: d.topology === 'circular',
                         ann: { features: (d.features || []).filter(function (x) { return x.visible !== false; }).map(function (x) { var r = root.SeqViewCore.featureRange(x); return { name: x.name, type: x.type, a: r[0], b: r[1], s: x.dir === 2 ? -1 : (x.dir === 1 ? 1 : 0) }; }),
                                primers: (d.primers || []).map(function (q) { return { name: q.name, seq: q.seq, a: q.start || 0, b: q.end || 0, s: q.strand === -1 ? -1 : 1, probe: !!q.probe }; }) },
                         sel_a: sel.b > sel.a ? sel.a + 1 : 0, sel_b: sel.b > sel.a ? sel.b : 0 });
  };

  root.SeqViewClass = Viewer;
})(typeof window !== 'undefined' ? window : globalThis);
/* SangeRly sequence viewer, part 3: the Map (circular and linear) */
(function (root) {
  'use strict';
  var SG = root.SeqIO, C = root.SeqViewCore, h = C.h, s = C.s, clamp = C.clamp, fmt = C.fmt, esc = C.esc, P = root.SeqViewClass.prototype;
  var LH = 13;                                   // label line height

  function featTip(self, f) {
    var r = C.featureRange(f), note = '', g = function (k) { return SG.qv(f, k); };
    var bits = ['<b>' + esc(f.name) + '</b>', esc(f.type) + (f.dir === 2 ? ' (reverse)' : f.dir === 1 ? ' (forward)' : ''), fmt(r[0]) + '..' + fmt(r[1]) + '  (' + fmt(C.featureLen(f)) + ' bp)'];
    if (f.type === 'CDS') bits.push(Math.floor(C.featureLen(f) / 3) - 1 + ' aa');
    ['product', 'gene', 'note'].forEach(function (k) { var v = g(k); if (v && v !== f.name) bits.push(esc(v.length > 160 ? v.slice(0, 160) + '...' : v)); });
    return bits.join('<br>');
  }
  P.featTip = function (f) { return featTip(this, f); };
  P.regTip = function (key, html) { this._tips = this._tips || {}; this._tips[key] = html; return key; };

  function arcPt(cx, cy, r, t) { return [cx + r * Math.sin(t), cy - r * Math.cos(t)]; }
  function arcShape(cx, cy, r1, r2, t1, t2, arrow, alen) {
    var rm = (r1 + r2) / 2, span = t2 - t1, P_ = arcPt, ta = Math.min(alen / rm, span * 0.6), pts = [];
    var f = function (p) { return p[0].toFixed(2) + ' ' + p[1].toFixed(2); };
    var large = function (a) { return a > Math.PI ? 1 : 0; };
    if (span >= 2 * Math.PI - 1e-6) { t2 = t1 + 2 * Math.PI - 1e-4; span = t2 - t1; }
    if (arrow === 'end') {
      var te = t2 - ta;
      return 'M' + f(P_(cx, cy, r2, t1)) + 'A' + r2 + ' ' + r2 + ' 0 ' + large(te - t1) + ' 1 ' + f(P_(cx, cy, r2, te)) + 'L' + f(P_(cx, cy, rm, t2)) + 'L' + f(P_(cx, cy, r1, te)) +
        'A' + r1 + ' ' + r1 + ' 0 ' + large(te - t1) + ' 0 ' + f(P_(cx, cy, r1, t1)) + 'Z';
    }
    if (arrow === 'start') {
      var ts = t1 + ta;
      return 'M' + f(P_(cx, cy, rm, t1)) + 'L' + f(P_(cx, cy, r2, ts)) + 'A' + r2 + ' ' + r2 + ' 0 ' + large(t2 - ts) + ' 1 ' + f(P_(cx, cy, r2, t2)) + 'L' + f(P_(cx, cy, r1, t2)) +
        'A' + r1 + ' ' + r1 + ' 0 ' + large(t2 - ts) + ' 0 ' + f(P_(cx, cy, r1, ts)) + 'Z';
    }
    return 'M' + f(P_(cx, cy, r2, t1)) + 'A' + r2 + ' ' + r2 + ' 0 ' + large(span) + ' 1 ' + f(P_(cx, cy, r2, t2)) + 'L' + f(P_(cx, cy, r1, t2)) + 'A' + r1 + ' ' + r1 + ' 0 ' + large(span) + ' 0 ' + f(P_(cx, cy, r1, t1)) + 'Z';
  }
  function monotone(f) { for (var i = 1; i < f.segs.length; i++) if (f.segs[i].s < f.segs[i - 1].e) return false; return true; }
  function range0(f, L) { return monotone(f) ? C.featureRange(f) : [1, L]; }

  P.drawMap = function (size) {
    var d = this.doc, box = this.el.mapBox; box.innerHTML = ''; this._tips = {};
    var W = size ? size.W : Math.max(360, box.clientWidth || 800), H = size ? size.H : Math.max(320, box.clientHeight || 560);
    var circ = size && size.mode ? size.mode === 'circular' : (d._mapMode === 'circular' || this.cfg.view === 'split');
    var svg = s('svg', { width: W, height: H, class: 'sgv-svg' });
    box.appendChild(svg); this._svg = svg;
    if (circ) this.mapCircular(svg, W, H); else this.mapLinear(svg, W, H);
  };

  // ---------------------------------------------------------------- circular
  P.mapCircular = function (svg, W, H) {
    var self = this, d = this.doc, L = d.seq.length, cfg = this.cfg, TAU = 2 * Math.PI;
    var narrow = W < 640, colW = narrow ? 120 : 190;
    var R = Math.max(80, Math.min(H / 2 - 36, W / 2 - colW - 20)), cx = W / 2, cy = H / 2;
    var ang = function (pos0) { return TAU * pos0 / L; };            // boundary coordinate (0..L) to angle
    var geom = this._mapGeom = { mode: 'circ', cx: cx, cy: cy, R: R, L: L };
    var gBack = s('g', {}, svg), gSel = s('g', {}, svg), gFeat = s('g', {}, svg), gLab = s('g', {}, svg), labels = [];
    // selection band
    var sel = this._exp ? { a: -1, b: -1 } : d._ui.sel;
    if (sel.b > sel.a) gSel.appendChild(s('path', { d: arcShape(cx, cy, R - 24 - 0, R + 9, ang(sel.a), ang(sel.b), null, 0), fill: 'rgba(60,130,255,.20)', stroke: 'rgba(60,130,255,.6)', 'stroke-width': 1 }));
    else if (sel.a >= 0) { var cp = arcPt(cx, cy, R - 24, ang(sel.a)), cp2 = arcPt(cx, cy, R + 10, ang(sel.a)); s('line', { x1: cp[0], y1: cp[1], x2: cp2[0], y2: cp2[1], stroke: '#2a6df4', 'stroke-width': 1.5 }, gSel); }
    // backbone and ticks
    s('circle', { cx: cx, cy: cy, r: R, fill: 'none', stroke: '#555', 'stroke-width': 2 }, gBack);
    var step = C.niceStep(L, 12);
    for (var p = 0; p < L; p += step) {
      var t = ang(p), a = arcPt(cx, cy, R, t), b = arcPt(cx, cy, R + 5, t), lb = arcPt(cx, cy, R - 12, t);
      s('line', { x1: a[0], y1: a[1], x2: b[0], y2: b[1], stroke: '#555' }, gBack);
      if (p > 0) s('text', { x: lb[0], y: lb[1] + 3, 'text-anchor': 'middle', 'font-size': 9, fill: '#777' }, gBack).textContent = p >= 1000 ? (p / 1000) + 'k' : p;
    }
    s('text', { x: cx, y: cy - R - 8, 'text-anchor': 'middle', 'font-size': 9, fill: '#999' }, gBack).textContent = '';
    // lanes inside the ring: features, primers, ORFs
    var laneW = 15, gap = 4, base = R - 24, lanesUsed = 0;
    var nF0 = 0, nP0 = 0, nO0 = 0;
    if (cfg.features) nF0 = C.assignLanes(this.visibleFeatures().map(function (f) { var r = range0(f, L); return { a: r[0], b: r[1] }; }), 0);
    if (cfg.primers && (d.primers || []).length) nP0 = C.assignLanes(d.primers.filter(function (q) { return q.start; }).map(function (q) { return { a: q.start, b: q.end }; }), 0);
    if (cfg.orfs) nO0 = C.assignLanes(this.orfs().map(function (o) { return { a: o.s, b: o.e }; }), 0);
    var need = nF0 * (laneW + gap) + nP0 * 13 + nO0 * 11, avail = R - 24 - Math.max(34, R * 0.42), sc = (need > avail && need > 0) ? Math.max(0.3, avail / need) : 1;
    laneW *= sc; gap *= sc;
    var addLabel = function (tpos0, text, color, kind, onclick, tipKey) { labels.push({ t: ang(tpos0), text: text, color: color, kind: kind, onclick: onclick, tip: tipKey }); };
    var arrowLen = 14;
    if (cfg.features) {
      var feats = this.visibleFeatures(), items = feats.map(function (f) { var r = range0(f, L); return { f: f, a: r[0], b: r[1] }; });
      var n = C.assignLanes(items, 0);
      items.forEach(function (it) {
        var f = it.f, rc = base - it.lane * (laneW + gap) - laneW / 2, r1 = rc - laneW / 2, r2 = rc + laneW / 2, col = f.color || '#a6acb3';
        var key = self.regTip('f' + feats.indexOf(f), featTip(self, f));
        f.segs.forEach(function (sg, i) {
          var arrow = f.dir === 2 ? (i === 0 ? 'start' : null) : (f.dir === 1 || f.dir === 3 ? (i === f.segs.length - 1 ? 'end' : null) : null);
          if (f.dir === 3 && i === 0) arrow = 'end';
          var pth = s('path', { d: arcShape(cx, cy, r1, r2, ang(sg.s - 1), ang(sg.e), arrow, arrowLen), fill: col, stroke: 'rgba(0,0,0,.45)', 'stroke-width': 0.8, class: 'sgv-hit', 'data-k': key, 'data-f': self.doc.features.indexOf(f) }, gFeat);
        });
        var mid = f.segs[Math.floor(f.segs.length / 2)], m0 = monotone(f) ? (it.a - 1 + it.b) / 2 : (mid.s - 1 + mid.e) / 2;
        addLabel(m0, f.name, '#222', 'feat', function () { self.selectFeature(f); }, key);
        lanesUsed = Math.max(lanesUsed, n);
      });
      base -= lanesUsed * (laneW + gap);
    }
    if (cfg.primers && (d.primers || []).length) {
      var pr = d.primers.filter(function (q) { return q.start; }), pit = pr.map(function (q) { return { q: q, a: q.start, b: q.end }; }), pn = C.assignLanes(pit, 0), pw = 9 * sc;
      pit.forEach(function (it) {
        var q = it.q, rc = base - it.lane * (pw + 4 * sc) - pw / 2, key = self.regTip('p' + d.primers.indexOf(q), '<b>' + esc(q.name) + '</b><br>' + (q.probe ? 'probe ' : 'primer ') + (q.strand === -1 ? '(reverse)' : '(forward)') + '<br>' + fmt(q.start) + '..' + fmt(q.end) + '<br>' + esc(q.seq));
        s('path', { d: arcShape(cx, cy, rc - pw / 2, rc + pw / 2, ang(q.start - 1), ang(q.end), q.strand === -1 ? 'start' : 'end', 9), fill: q.color || '#a020f0', stroke: 'rgba(0,0,0,.4)', 'stroke-width': .6, class: 'sgv-hit', 'data-k': key, 'data-p': d.primers.indexOf(q) }, gFeat);
        addLabel((q.start - 1 + q.end) / 2, q.name, '#7a1fc0', 'primer', function () { self.setSel(q.start - 1, q.end); }, key);
      });
      base -= pn * (pw + 4 * sc);
    }
    if (cfg.orfs) {
      var os = this.orfs(), oit = os.map(function (o) { return { o: o, a: o.s, b: o.e }; }), on = C.assignLanes(oit, 0), ow = 8 * sc;
      oit.forEach(function (it) {
        var o = it.o, rc = base - it.lane * (ow + 3 * sc) - ow / 2, key = self.regTip('o' + o.s + '_' + o.strand, '<b>ORF</b> ' + o.aa + ' aa<br>' + fmt(o.s) + '..' + fmt(o.e) + ' (' + (o.strand === 1 ? 'forward' : 'reverse') + ', frame ' + o.frame + ')');
        s('path', { d: arcShape(cx, cy, rc - ow / 2, rc + ow / 2, ang(o.s - 1), ang(o.e), o.strand === 1 ? 'end' : 'start', 8), fill: '#d9e7f7', stroke: '#6a93c7', 'stroke-width': .7, class: 'sgv-hit', 'data-k': key, 'data-orf': o.s + ',' + o.e }, gFeat);
      });
      base -= on * (ow + 3 * sc);
    }
    // enzymes: cut tick on the ring + label
    var enz = this.enzymeHits();
    enz.forEach(function (e) {
      var t = ang(e.pos), a = arcPt(cx, cy, R - 3, t), b = arcPt(cx, cy, R + 8, t);
      s('line', { x1: a[0], y1: a[1], x2: b[0], y2: b[1], stroke: '#1d5fd6', 'stroke-width': 1 }, gFeat);
      addLabel(e.pos, e.name + ' (' + e.pos + ')', '#1d5fd6', 'enz', function () { self.setSel(e.start, e.start + e.len); self.setSel(e.pos, e.pos); }, self.regTip('e' + e.name + e.pos, '<b>' + esc(e.name) + '</b><br>cuts after base ' + fmt(e.pos) + '<br>' + e.n + ' site' + (e.n === 1 ? '' : 's')));
    });
    // find hits
    (this._exp ? [] : this.findState.hits).forEach(function (hit) { gSel.appendChild(s('path', { d: arcShape(cx, cy, R + 10, R + 16, ang(hit.a), Math.max(ang(hit.b), ang(hit.a) + 0.01), null, 0), fill: '#f5a623' })); });
    // label placement: two columns, sorted by height
    var lx = R + 54, left = [], right = [];
    labels.forEach(function (lb) { lb.ax = Math.sin(lb.t); lb.ay = -Math.cos(lb.t); (lb.ax >= 0 ? right : left).push(lb); });
    var place = function (arr, sign) {
      arr.forEach(function (lb) { lb.y0 = cy + lb.ay * (R + 24); });
      arr.sort(function (a, b) { return a.y0 - b.y0; });
      var top = 14, bot = H - 10, prev = top - LH;
      arr.forEach(function (lb) { lb.y = Math.max(lb.y0, prev + LH); prev = lb.y; });
      for (var i = arr.length - 1, nxt = bot + LH; i >= 0; i--) { arr[i].y = Math.min(arr[i].y, nxt - LH); nxt = arr[i].y; }
      var lim = null; arr.forEach(function (lb, i) { if (i && lb.y < arr[i - 1].y + LH - 0.5) lb.y = arr[i - 1].y + LH; });
      arr.forEach(function (lb) {
        var r0 = R + (lb.kind === 'enz' ? 9 : 0), pa = arcPt(cx, cy, lb.kind === 'enz' ? R + 9 : (R - 24), lb.t), pb = arcPt(cx, cy, R + 24, lb.t);
        var x2 = cx + sign * lx, path = 'M' + pa[0].toFixed(1) + ' ' + pa[1].toFixed(1) + 'L' + pb[0].toFixed(1) + ' ' + pb[1].toFixed(1) + 'L' + (x2 - sign * 6).toFixed(1) + ' ' + (lb.y - 3).toFixed(1);
        s('path', { d: path, fill: 'none', stroke: lb.kind === 'enz' ? '#9db8e8' : '#c4c4c4', 'stroke-width': .8 }, gLab);
        var t = s('text', { x: x2, y: lb.y, 'text-anchor': sign > 0 ? 'start' : 'end', 'font-size': lb.kind === 'enz' ? 10.5 : 11.5, fill: lb.color, 'font-weight': lb.kind === 'feat' ? 600 : 400, class: 'sgv-lab sgv-hit', 'data-k': lb.tip }, gLab);
        t.textContent = lb.text.length > 30 ? lb.text.slice(0, 29) + '…' : lb.text; t.addEventListener('click', function (e) { e.stopPropagation(); lb.onclick(); });
      });
    };
    place(right, 1); place(left, -1);
    // centre
    var inner = Math.max(0, base - 4), avW = inner * 1.75, nm = C.mapLabel(d), fs = 16, ml = { 'data-maplabel': 1, 'pointer-events': 'all', style: 'cursor:pointer' }, fit = function (t, f) { return t.length * f * 0.58; };
    var sub = fmt(L) + (d.type === 'RNA' ? ' nt' : ' bp');
    if (inner >= 30) {
      while (fs > 9 && fit(nm, fs) > avW) fs -= 1;
      if (fit(nm, fs) > avW) nm = nm.slice(0, Math.max(3, Math.floor(avW / (fs * 0.58)) - 1)) + '…';
      s('text', Object.assign({ x: cx, y: cy - 2, 'text-anchor': 'middle', 'font-size': fs, 'font-weight': 700, fill: '#222' }, ml), gBack).textContent = nm;
      s('text', Object.assign({ x: cx, y: cy + fs * 0.95 + 1, 'text-anchor': 'middle', 'font-size': Math.max(9, fs - 3), fill: '#555' }, ml), gBack).textContent = sub;
      if (d.topology !== 'circular' && inner > 62) s('text', { x: cx, y: cy + fs * 0.95 + 15, 'text-anchor': 'middle', 'font-size': 9.5, fill: '#a55' }, gBack).textContent = 'linear sequence shown as a circle';
    } else {                                     // the rings fill the middle: the name goes to the top left corner
      s('text', Object.assign({ x: 12, y: 18, 'font-size': 13, 'font-weight': 700, fill: '#222' }, ml), gBack).textContent = nm.length > 40 ? nm.slice(0, 39) + '…' : nm;
      s('text', { x: 12, y: 33, 'font-size': 11, fill: '#555' }, gBack).textContent = sub + (d.topology !== 'circular' ? '  (linear, drawn as a circle)' : '');
    }
  };

  // ---------------------------------------------------------------- linear
  P.mapLinear = function (svg, W, H) {
    var self = this, d = this.doc, L = d.seq.length, cfg = this.cfg, M = 36, XW = W - 2 * M;
    var X = function (p0) { return M + XW * p0 / L; };
    this._mapGeom = { mode: 'lin', x0: M, x1: W - M, L: L };
    var estW = function (t, fs) { return t.length * fs * 0.64 + 8; };
    var g = s('g', {}, svg), gSel = s('g', {}, svg), gTop = s('g', {}, svg), gFeat = s('g', {}, svg);
    // enzyme rows above
    var enz = this.enzymeHits().map(function (e) { var t = e.name + ' (' + e.pos + ')', w = estW(t, 10.5), x = clamp(X(e.pos), M + w / 2, W - M - w / 2); return { e: e, t: t, w: w, x: x, a: x - w / 2, b: x + w / 2 }; });
    var er = enz.length ? C.assignLanes(enz, 3) : 0, y0 = 20 + er * 13 + 14;
    // backbone
    s('line', { x1: M, y1: y0, x2: W - M, y2: y0, stroke: '#444', 'stroke-width': 2.2 }, g);
    var step = C.niceStep(L, Math.max(4, Math.round(XW / 90)));
    for (var p = 0; p <= L; p += step) { var x = X(p); s('line', { x1: x, y1: y0, x2: x, y2: y0 + 6, stroke: '#444' }, g); s('text', { x: x, y: y0 + 17, 'text-anchor': 'middle', 'font-size': 10, fill: '#666' }, g).textContent = fmt(p); }
    s('text', { x: W - M, y: y0 + 17, 'text-anchor': 'end', 'font-size': 10, fill: '#666' }, g).textContent = '';
    // selection
    var sel = d._ui.sel;
    if (self._exp) { /* image export: no selection */ } else if (sel.b > sel.a) s('rect', { x: X(sel.a), y: y0 - 8, width: Math.max(1.5, X(sel.b) - X(sel.a)), height: 1000, fill: 'rgba(60,130,255,.13)', stroke: 'rgba(60,130,255,.5)' }, gSel);
    else s('line', { x1: X(sel.a), y1: y0 - 8, x2: X(sel.a), y2: y0 + 1000, stroke: '#2a6df4', 'stroke-width': 1.2 }, gSel);
    (this._exp ? [] : this.findState.hits).forEach(function (hit) { s('rect', { x: X(hit.a), y: y0 - 6, width: Math.max(2, X(hit.b) - X(hit.a)), height: 5, fill: '#f5a623' }, gSel); });
    // enzymes
    enz.forEach(function (o) {
      var yy = 18 + o.lane * 13 + 9, cxp = X(o.e.pos);
      s('line', { x1: cxp, y1: yy + 2, x2: cxp, y2: y0, stroke: '#9db8e8', 'stroke-width': .8 }, gTop);
      s('line', { x1: cxp, y1: y0 - 4, x2: cxp, y2: y0 + 4, stroke: '#1d5fd6' }, gTop);
      var t = s('text', { x: o.x, y: yy, 'text-anchor': 'middle', 'font-size': 10.5, fill: '#1d5fd6', class: 'sgv-hit sgv-lab', 'data-k': self.regTip('e' + o.e.name + o.e.pos, '<b>' + esc(o.e.name) + '</b><br>cuts after base ' + fmt(o.e.pos) + '<br>' + o.e.n + ' site' + (o.e.n === 1 ? '' : 's')) }, gTop);
      t.textContent = o.t; t.addEventListener('click', function (e) { e.stopPropagation(); self.setSel(o.e.pos, o.e.pos); });
    });
    var y = y0 + 30;
    // features
    var arrowW = 10;
    var drawBar = function (segs, dir, color, label, key, h0, onclick, dataAttr) {
      var segPx = segs.map(function (sg) { return [X(sg.s - 1), X(sg.e)]; });
      for (var i = 1; i < segs.length; i++) s('line', { x1: segPx[i - 1][1], y1: y + h0 / 2, x2: segPx[i][0], y2: y + h0 / 2, stroke: '#666', 'stroke-width': 1 }, gFeat);
      segs.forEach(function (sg, i) {
        var x1 = segPx[i][0], x2 = Math.max(segPx[i][1], x1 + 1.5), aw = Math.min(arrowW, (x2 - x1) * 0.7), pts;
        var rev = dir === 2 && i === 0, fw = (dir === 1 || dir === 3) && i === segs.length - 1;
        if (fw) pts = [[x1, y], [x2 - aw, y], [x2, y + h0 / 2], [x2 - aw, y + h0], [x1, y + h0]];
        else if (rev) pts = [[x2, y], [x1 + aw, y], [x1, y + h0 / 2], [x1 + aw, y + h0], [x2, y + h0]];
        else pts = [[x1, y], [x2, y], [x2, y + h0], [x1, y + h0]];
        var poly = s('polygon', { points: pts.map(function (q) { return q[0].toFixed(1) + ',' + q[1].toFixed(1); }).join(' '), fill: color, stroke: 'rgba(0,0,0,.45)', 'stroke-width': .8, class: 'sgv-hit', 'data-k': key }, gFeat);
        if (dataAttr) for (var k in dataAttr) poly.setAttribute(k, dataAttr[k]);
      });
    };
    var inside = function (lb, a, b, fs) { return estW(lb, fs) < (b - a); };
    if (cfg.features) {
      var feats = this.visibleFeatures(), items = feats.map(function (f) {
        var r = range0(f, L), x1 = X(r[0] - 1), x2 = X(r[1]), fits = inside(f.name, x1, x2, 11), tw = estW(f.name, 11), left = false;
        // a label that does not fit inside goes to the right of the bar, or to the left when the right edge is too close
        if (!fits && x2 + 4 + tw > W - 6 && x1 - 4 - tw >= 2) left = true;
        var a = fits ? x1 : (left ? x1 - 4 - tw : x1), b = fits ? x2 : (left ? x2 : x2 + 4 + tw);
        return { f: f, a: a, b: b + 4, x1: x1, x2: x2, fits: fits, left: left };
      });
      var nl = C.assignLanes(items, 3), lh = 20;
      items.forEach(function (it) {
        var f = it.f, yy = y + it.lane * (lh + 5), key = self.regTip('f' + feats.indexOf(f), featTip(self, f));
        var save = y; y = yy; drawBar(f.segs, f.dir, f.color || '#a6acb3', f.name, key, lh, null, { 'data-f': self.doc.features.indexOf(f) }); y = save;
        var tcol = C.textColor(f.color), tx = it.fits ? (it.x1 + it.x2) / 2 : (it.left ? it.x1 - 4 : it.x2 + 4), anchor = it.fits ? 'middle' : (it.left ? 'end' : 'start');
        var t = s('text', { x: tx, y: yy + lh / 2 + 4, 'text-anchor': anchor, 'font-size': 11, fill: it.fits ? tcol : '#222', class: 'sgv-lab', 'pointer-events': 'none' }, gFeat);
        t.textContent = f.name;
      });
      y += nl * (lh + 5) + (nl ? 8 : 0);
    }
    if (cfg.primers && (d.primers || []).length) {
      var pr = d.primers.filter(function (q) { return q.start; }), ph = 14, rightEdge = W - 6;
      var pit = pr.map(function (q) {
        var x1 = X(q.start - 1), x2 = Math.max(X(q.end), x1 + 7), tw = estW(q.name, 10), left = q.strand === -1;
        if (!left && x2 + 4 + tw > rightEdge) left = true; else if (left && x1 - 4 - tw < 6) left = false;     // the name goes where there is room
        return { q: q, x1: x1, x2: x2, left: left, lx: left ? x1 - 4 : x2 + 4, a: left ? x1 - 4 - tw : x1, b: left ? x2 + 2 : x2 + 4 + tw + 2 };
      });
      var pn = C.assignLanes(pit, 3);
      pit.forEach(function (it) {
        var q = it.q, yy = y + it.lane * (ph + 6), ym = yy + ph / 2, col = q.color || (q.probe ? '#0f9d8a' : '#a020f0'), rev = q.strand === -1, hd = 7, sh = 2.6, x1 = it.x1, x2 = it.x2, aw = Math.min(9, (x2 - x1) * 0.8);
        var key = self.regTip('p' + d.primers.indexOf(q), '<b>' + esc(q.name) + '</b><br>' + (q.probe ? 'probe ' : 'primer ') + (q.strand === -1 ? '(reverse)' : '(forward)') + '<br>' + fmt(q.start) + '..' + fmt(q.end) + '<br>' + esc(q.seq));
        var pts = rev ? [[x2, ym - sh], [x1 + aw, ym - sh], [x1 + aw, ym - hd], [x1, ym], [x1 + aw, ym + hd], [x1 + aw, ym + sh], [x2, ym + sh]]
                      : [[x1, ym - sh], [x2 - aw, ym - sh], [x2 - aw, ym - hd], [x2, ym], [x2 - aw, ym + hd], [x2 - aw, ym + sh], [x1, ym + sh]];
        s('polygon', { points: pts.map(function (z) { return z[0].toFixed(1) + ',' + z[1].toFixed(1); }).join(' '), fill: col, stroke: 'rgba(0,0,0,.35)', 'stroke-width': .6, class: 'sgv-hit', 'data-k': key, 'data-p': d.primers.indexOf(q) }, gFeat);
        s('text', { x: it.lx, y: ym + 3.5, 'text-anchor': it.left ? 'end' : 'start', 'font-size': 10, fill: col, 'pointer-events': 'none' }, gFeat).textContent = q.name;
      });
      y += pn * (ph + 6) + (pn ? 8 : 0);
    }
    if (cfg.orfs) {
      var os = this.orfs(), oit = os.map(function (o) { return { o: o, a: X(o.s - 1), b: X(o.e) }; }), on = C.assignLanes(oit, 2), oh = 10;
      oit.forEach(function (it) {
        var o = it.o, yy = y + it.lane * (oh + 4), key = self.regTip('o' + o.s + '_' + o.strand, '<b>ORF</b> ' + o.aa + ' aa<br>' + fmt(o.s) + '..' + fmt(o.e) + ' (' + (o.strand === 1 ? 'forward' : 'reverse') + ', frame ' + o.frame + ')');
        var save = y; y = yy; drawBar([{ s: o.s, e: o.e }], o.strand === 1 ? 1 : 2, '#d9e7f7', '', key, oh, null, { 'data-orf': o.s + ',' + o.e }); y = save;
      });
      y += on * (oh + 4) + 6;
    }
    var ml = { 'data-maplabel': 1, 'pointer-events': 'all', style: 'cursor:pointer' };
    s('text', Object.assign({ x: W / 2, y: y + 18, 'text-anchor': 'middle', 'font-size': 14, 'font-weight': 700, fill: '#222' }, ml), g).textContent = C.mapLabel(d);
    s('text', Object.assign({ x: W / 2, y: y + 33, 'text-anchor': 'middle', 'font-size': 11, fill: '#555' }, ml), g).textContent = fmt(L) + (d.type === 'RNA' ? ' nt' : ' bp') + (d.topology === 'circular' ? '  (circular sequence shown as a line)' : '');
    svg.setAttribute('height', Math.max(H, y + 40));
  };

  // ---------------------------------------------------------------- events on the map
  P.selectFeature = function (f) { var r = C.featureRange(f); this.doc._ui.anchor = r[0] - 1; this.setSel(r[0] - 1, r[1]); };
  P.showTip = function (e, html) {
    var t = this.el.tip; if (!html) { t.style.display = 'none'; return; }
    t.innerHTML = html; t.style.display = 'block';
    var hr = this.host.getBoundingClientRect(), x = e.clientX - hr.left + 14, y = e.clientY - hr.top + 14;
    if (x + t.offsetWidth > hr.width - 6) x = e.clientX - hr.left - t.offsetWidth - 10; if (y + t.offsetHeight > hr.height - 6) y = e.clientY - hr.top - t.offsetHeight - 10;
    t.style.left = Math.max(2, x) + 'px'; t.style.top = Math.max(2, y) + 'px';
  };
  P.posFromMap = function (e) {
    var g = this._mapGeom, svg = this._svg; if (!g || !svg) return null;
    var r = svg.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
    if (g.mode === 'circ') { var dx = x - g.cx, dy = y - g.cy; var t = Math.atan2(dx, -dy); if (t < 0) t += 2 * Math.PI; return Math.round(t / (2 * Math.PI) * g.L); }
    return clamp(Math.round((x - g.x0) / (g.x1 - g.x0) * g.L), 0, g.L);
  };
  P.initMapEvents = function () {
    var self = this, box = this.el.mapBox;
    box.addEventListener('mousemove', function (e) { var t = e.target.closest && e.target.closest('[data-k]'); self.showTip(e, t ? (self._tips || {})[t.getAttribute('data-k')] : null); });
    box.addEventListener('mouseleave', function () { self.showTip(null); });
    box.addEventListener('dblclick', function (e) {
      var t = e.target.closest && e.target.closest('[data-f],[data-p],[data-orf]'); if (!t) return;
      var a, b;
      if (t.hasAttribute('data-f')) { var f = self.doc.features[+t.getAttribute('data-f')]; var r = C.featureRange(f); a = r[0] - 1; b = r[1]; }
      else if (t.hasAttribute('data-p')) { var q = self.doc.primers[+t.getAttribute('data-p')]; a = q.start - 1; b = q.end; }
      else { var o = t.getAttribute('data-orf').split(','); a = +o[0] - 1; b = +o[1]; }
      self.setSel(a, b); if (self.cfg.view !== 'split') { self.cfg.view = 'seq'; self.refreshChrome(); } self.invalidate(); setTimeout(function () { self.scrollToPos(a, true); self.el.seqWrap.focus({ preventScroll: true }); }, 30);
    });
    box.addEventListener('mousedown', function (e) {
      if (!self.doc || e.button !== 0) return; self.host.focus({ preventScroll: true });
      var t = e.target.closest && e.target.closest('[data-f],[data-p],[data-orf]');
      var u = self.doc._ui;
      if (t) {
        if (t.hasAttribute('data-f')) { self.selectFeature(self.doc.features[+t.getAttribute('data-f')]); }
        else if (t.hasAttribute('data-p')) { var q = self.doc.primers[+t.getAttribute('data-p')]; u.anchor = q.start - 1; self.setSel(q.start - 1, q.end); }
        else { var o = t.getAttribute('data-orf').split(','); u.anchor = +o[0] - 1; self.setSel(+o[0] - 1, +o[1]); }
        self.invalidate(); return;
      }
      if (e.target.closest && e.target.closest('.sgv-lab')) return;
      var p0 = self.posFromMap(e); if (p0 === null) return;
      var drag = true, startPos = e.shiftKey ? u.anchor : p0; if (!e.shiftKey) u.anchor = p0;
      var upd = function (ev) { var p = self.posFromMap(ev); if (p === null) return; self.setSel(Math.min(startPos, p), Math.max(startPos, p)); u.focus = p; self.invalidate(); };
      upd(e);
      var mv = function (ev) { upd(ev); }, up = function () { document.removeEventListener('mousemove', mv); document.removeEventListener('mouseup', up); };
      document.addEventListener('mousemove', mv); document.addEventListener('mouseup', up);
    });
  };
})(typeof window !== 'undefined' ? window : globalThis);
/* SangeRly sequence viewer, part 4: the Sequence view (canvas, virtual scrolling) */
(function (root) {
  'use strict';
  var SG = root.SeqIO, C = root.SeqViewCore, h = C.h, clamp = C.clamp, fmt = C.fmt, esc = C.esc, P = root.SeqViewClass.prototype;
  var MONO = C.MONO, LEFT = 18, NUMW = 70;
  var H_ENZ = 13, H_RULER = 12, H_TOP = 18, H_TICK = 9, H_BOT = 18, H_TRANS = 14, H_ORF = 13, H_FEAT = 19, H_PRIM = 31, PADB = 14;
  var BASECOL = { A: '#16a34a', C: '#2563eb', G: '#d97706', T: '#dc2626', N: '#94a3b8' };

  P.ctx = function () { var cv = this.el.seqCanvas; return cv.getContext('2d'); };

  // ---------------------------------------------------------------- layout
  P.layoutSeq = function (W) {
    var self = this, d = this.doc, cfg = this.cfg, L = d.seq.length, ctx = this.ctx(), rna = d.type === 'RNA';
    ctx.font = '14px ' + MONO; var cw = ctx.measureText('M').width;
    var bpr = clamp(Math.floor((W - LEFT - NUMW) / (cw * 10)) * 10, 10, 400), nrows = Math.max(1, Math.ceil(L / bpr));
    var rows = new Array(nrows), r;
    for (r = 0; r < nrows; r++) rows[r] = { a: r * bpr, b: Math.min(L, (r + 1) * bpr), enz: [], feat: [], prim: [], pf: [], pr: [], orf: [], trans: {}, y: 0, h: 0 };
    var big = L > 250000, rowOf = function (p0) { return clamp(Math.floor(p0 / bpr), 0, nrows - 1); };
    var spread = function (A, B, fn) { for (var rr = rowOf(A); rr <= rowOf(Math.max(A, B - 1)); rr++) { var rw = rows[rr], a = Math.max(A, rw.a), b = Math.min(B, rw.b); if (b > a) fn(rw, a, b, A < rw.a, B > rw.b); } };
    // features
    if (cfg.features && !big) this.visibleFeatures().forEach(function (f) {
      f.segs.forEach(function (sg, i) {
        spread(sg.s - 1, sg.e, function (rw, a, b, cl, cr) {
          var endFw = (f.dir === 1 || f.dir === 3) && i === f.segs.length - 1 && !cr, endRv = (f.dir === 2 || f.dir === 3) && i === 0 && !cl;
          rw.feat.push({ f: f, a: a, b: b, fw: endFw, rv: endRv, cl: cl, cr: cr });
        });
      });
    });
    if (cfg.primers && !big) (d.primers || []).forEach(function (q) { if (q.start) spread(q.start - 1, q.end, function (rw, a, b, cl, cr) { (q.strand === -1 ? rw.pr : rw.pf).push({ q: q, a: a, b: b, fw: q.strand !== -1 && !cr, rv: q.strand === -1 && !cl, cl: cl, cr: cr }); }); });
    if (cfg.orfs && !big) this.orfs().forEach(function (o) { spread(o.s - 1, o.e, function (rw, a, b, cl, cr) { rw.orf.push({ o: o, a: a, b: b, fw: o.strand === 1 && !cr, rv: o.strand === -1 && !cl }); }); });
    // translations
    var trackNames = [];
    var addCodons = function (tk, color, label, codons) {
      codons.forEach(function (c) { var rw = rows[rowOf(c.mid)]; (rw.trans[tk] = rw.trans[tk] || { color: color, label: label, items: [] }).items.push(c); });
      trackNames.push(tk);
    };
    if (!big && cfg.trans !== 'none') {
      if (cfg.trans === 'cds') {
        this.visibleFeatures().forEach(function (f, fi) {
          if (f.type !== 'CDS' || f.translated === false) return;
          var tr = C.translateFeature(d, f), codons = [];
          for (var i = 0; i * 3 + 2 < tr.pos.length && i < tr.prot.length; i++) { var p3 = tr.pos.slice(i * 3, i * 3 + 3); codons.push({ mid: p3[1], aa: tr.prot.charAt(i), idx: i + 1, p: p3 }); }
          addCodons('f' + fi, f.color || '#993366', f.name, codons);
        });
      } else {
        var nfr = cfg.trans === 'f6' ? 6 : 3;
        for (var k = 0; k < nfr; k++) {
          var rev = k >= 3, fr = k % 3, codons = [], T = d.seq;
          for (var i = fr; i + 2 < L; i += 3) {
            if (!rev) codons.push({ mid: i + 1, aa: SG.translate(T.substr(i, 3), 1, false), p: [i, i + 1, i + 2] });
            else { var pe = L - 1 - i, cod = SG.revcomp(T.substr(L - i - 3, 3)); codons.push({ mid: pe - 1, aa: SG.translate(cod, 1, false), p: [pe, pe - 1, pe - 2] }); }
          }
          addCodons('fr' + k, '#8a8a8a', 'Frame ' + (fr + 1) + (rev ? ' (−)' : ' (+)'), codons);
        }
      }
    }
    // enzymes
    var enzOn = cfg.enzymes !== 'none' && !big; ctx.font = '11px sans-serif';
    if (enzOn) this.enzymeHits().forEach(function (e) {
      var rw = rows[clamp(Math.floor((e.pos - 1) / bpr), 0, nrows - 1)], x = LEFT + (e.pos - rw.a) * cw, w = ctx.measureText(e.name).width + 6;
      rw.enz.push({ e: e, x: x, w: w, a: x - w / 2, b: x + w / 2 });
    });
    // heights
    var y = 6, bottom = cfg.bottom && !rna;
    for (r = 0; r < nrows; r++) {
      var rw = rows[r], o = rw.offs = {};
      rw.nE = rw.enz.length ? C.assignLanes(rw.enz, 3) : 0;
      var toPx = function (it) { return { a: LEFT + (it.a - rw.a) * cw, b: LEFT + (it.b - rw.a) * cw }; };
      [rw.feat, rw.pf, rw.pr, rw.orf].forEach(function (arr) { arr.forEach(function (it) { var q = toPx(it); it.px1 = q.a; it.px2 = q.b; }); });
      rw.nF = rw.feat.length ? C.assignLanes(rw.feat.map(function (it) { var w = { a: it.px1, b: it.px2, it: it }; it._w = w; return w; }), 1) : 0; rw.feat.forEach(function (it) { it.lane = it._w.lane; });
      ctx.font = '10.5px sans-serif';
      var laneP = function (arr) { if (!arr.length) return 0; var nn = C.assignLanes(arr.map(function (it) { var tw = ctx.measureText(it.q.name).width + 10, cxm = (it.px1 + it.px2) / 2, w = { a: Math.min(it.px1, cxm - tw / 2), b: Math.max(it.px2 + 6, cxm + tw / 2), it: it }; it._w = w; return w; }), 2); arr.forEach(function (it) { it.lane = it._w.lane; }); return nn; };
      rw.nPf = laneP(rw.pf); rw.nPr = laneP(rw.pr);
      rw.nO = rw.orf.length ? C.assignLanes(rw.orf.map(function (it) { var w = { a: it.px1, b: it.px2, it: it }; it._w = w; return w; }), 1) : 0; rw.orf.forEach(function (it) { it.lane = it._w.lane; });
      rw.tk = trackNames.filter(function (t) { return rw.trans[t]; });
      var cur = 0;
      o.enz = cur; cur += rw.nE * H_ENZ + (rw.nE ? 3 : 0);
      o.pf = cur; cur += rw.nPf * H_PRIM + (rw.nPf ? 3 : 0);
      o.ruler = cur; cur += H_RULER;
      o.top = cur; cur += H_TOP;
      o.tick = cur; cur += H_TICK;
      o.bot = cur; if (bottom) cur += H_BOT;
      o.trans = cur; cur += rw.tk.length * H_TRANS + (rw.tk.length ? 3 : 0);
      o.orf = cur; cur += rw.nO * H_ORF + (rw.nO ? 3 : 0);
      o.feat = cur; cur += rw.nF * H_FEAT + (rw.nF ? 3 : 0);
      o.prim = cur; cur += rw.nPr * H_PRIM + (rw.nPr ? 3 : 0);
      rw.h = cur + PADB; rw.y = y; y += rw.h;
    }
    return { W: W, cw: cw, bpr: bpr, rows: rows, total: y + 20, bottom: bottom, rna: rna, big: big };
  };

  // ---------------------------------------------------------------- drawing
  function arrowRect(ctx, x1, x2, y, hgt, fw, rv, fill, stroke) {
    var aw = Math.min(8, (x2 - x1) * 0.6);
    ctx.beginPath();
    if (fw) { ctx.moveTo(x1, y); ctx.lineTo(x2 - aw, y); ctx.lineTo(x2, y + hgt / 2); ctx.lineTo(x2 - aw, y + hgt); ctx.lineTo(x1, y + hgt); }
    else if (rv) { ctx.moveTo(x2, y); ctx.lineTo(x1 + aw, y); ctx.lineTo(x1, y + hgt / 2); ctx.lineTo(x1 + aw, y + hgt); ctx.lineTo(x2, y + hgt); }
    else { ctx.moveTo(x1, y); ctx.lineTo(x2, y); ctx.lineTo(x2, y + hgt); ctx.lineTo(x1, y + hgt); }
    ctx.closePath(); ctx.fillStyle = fill; ctx.fill(); ctx.strokeStyle = stroke || 'rgba(0,0,0,.45)'; ctx.lineWidth = 0.8; ctx.stroke();
  }

  P.drawSeq = function (relayout) {
    var d = this.doc, wrap = this.el.seqWrap, cv = this.el.seqCanvas; if (!d) return;
    var W = wrap.clientWidth, Hh = wrap.clientHeight; if (!W || !Hh) return;
    var dpr = window.devicePixelRatio || 1;
    if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(Hh * dpr)) { cv.width = Math.round(W * dpr); cv.height = Math.round(Hh * dpr); cv.style.width = W + 'px'; cv.style.height = Hh + 'px'; }
    var lay = (relayout !== false || !this._seqLayout || this._seqLayout.W !== W) ? (this._seqLayout = this.layoutSeq(W)) : this._seqLayout;
    this._bpr = lay.bpr; this.el.seqSpacer.style.height = lay.total + 'px';
    if (this._pendingScroll !== undefined) { var ps = this._pendingScroll; this._pendingScroll = undefined; this.scrollToPos(ps.p, ps.c); }
    var top = wrap.scrollTop, ctx = cv.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, W, Hh); ctx.fillStyle = '#fff'; ctx.fillRect(0, 0, W, Hh);
    this.drawMini(lay);
    this.paintSeq(ctx, lay, W, Hh, top, {});
  };
  // paints the rows that fall in [top, top+Hh) on any 2D-like context (screen canvas, export canvas, or the SVG writer)
  P.paintSeq = function (ctx, lay, W, Hh, top, opt) {
    var self = this, d = this.doc, cw = lay.cw, L = d.seq.length, sel = opt.clean ? { a: 0, b: 0 } : d._ui.sel, rna = lay.rna;
    if (!L) { ctx.fillStyle = '#888'; ctx.font = '14px sans-serif'; ctx.fillText('The sequence is empty. Click here and type or paste bases.', 20, 30); return; }
    // first visible row
    var rows = lay.rows, lo = 0, hi = rows.length - 1;
    while (lo < hi) { var mid = (lo + hi) >> 1; if (rows[mid].y + rows[mid].h < top) lo = mid + 1; else hi = mid; }
    var hits = opt.clean ? [] : this.findState.hits, hi0 = 0;
    var caretDrawn = false;
    for (var r = lo; r < rows.length; r++) {
      var rw = rows[r], y0 = rw.y - top; if (y0 > Hh) break;
      var o = rw.offs, n = rw.b - rw.a, xE = LEFT + n * cw, yTop = y0 + o.top, strandH = H_TOP + H_TICK + (lay.bottom ? H_BOT : 0);
      // selection
      if (sel.b > sel.a && sel.b > rw.a && sel.a < rw.b) { var s1 = Math.max(sel.a, rw.a), s2 = Math.min(sel.b, rw.b); ctx.fillStyle = 'rgba(70,140,255,.30)'; ctx.fillRect(LEFT + (s1 - rw.a) * cw, y0 + o.ruler + H_RULER - 2, (s2 - s1) * cw, strandH + 2); }
      // find hits
      for (var k = 0; k < hits.length; k++) { var ht = hits[k]; if (ht.b <= rw.a || ht.a >= rw.b) continue; var h1 = Math.max(ht.a, rw.a), h2 = Math.min(ht.b, rw.b); ctx.fillStyle = (k === this.findState.idx) ? 'rgba(255,170,0,.55)' : 'rgba(255,220,60,.5)'; ctx.fillRect(LEFT + (h1 - rw.a) * cw, y0 + o.ruler + H_RULER - 2, (h2 - h1) * cw, strandH + 2); }
      // ruler numbers and ticks
      ctx.font = '9px sans-serif'; ctx.fillStyle = '#7a7a7a'; ctx.textAlign = 'center'; ctx.textBaseline = 'alphabetic';
      for (var q = Math.ceil((rw.a + 1) / 10) * 10; q <= rw.b; q += 10) { var xq = LEFT + (q - rw.a - 0.5) * cw; ctx.fillText(String(q), xq, y0 + o.ruler + 8); }
      // sequence letters
      ctx.font = '14px ' + MONO; ctx.textAlign = 'left'; ctx.textBaseline = 'alphabetic';
      var str = d.seq.slice(rw.a, rw.b), byBase = this.cfg.colorBases;
      for (var i = 0; i < n; i++) { var chh = str.charAt(i); ctx.fillStyle = byBase ? (BASECOL[chh] || '#64748b') : '#1e293b'; ctx.fillText(rna && chh === 'T' ? 'U' : chh, LEFT + i * cw, yTop + 14); }
      // tick line between the strands
      var yt = y0 + o.tick + 3; ctx.strokeStyle = '#8a8a8a'; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(LEFT, yt + 0.5); ctx.lineTo(xE, yt + 0.5); ctx.stroke();
      ctx.beginPath(); for (i = 0; i <= n; i++) { var gi = rw.a + i, xt = LEFT + i * cw; if (gi % 10 === 0 || i === 0 || i === n) { ctx.moveTo(xt, yt - (gi % 10 === 0 ? 3 : 1)); ctx.lineTo(xt, yt + 4); } else { ctx.moveTo(xt, yt); ctx.lineTo(xt, yt + 2); } } ctx.stroke();
      if (lay.bottom) { ctx.fillStyle = '#7d7d7d'; for (i = 0; i < n; i++) ctx.fillText(SG.COMP[str.charAt(i)] || 'N', LEFT + i * cw, y0 + o.bot + 14); }
      // row end number
      ctx.font = '11px sans-serif'; ctx.fillStyle = '#666'; ctx.textAlign = 'left'; ctx.fillText(String(rw.b), xE + 10, yTop + 13);
      // enzymes
      if (rw.enz.length) {
        ctx.font = '11px sans-serif'; ctx.textAlign = 'center';
        rw.enz.forEach(function (it) {
          var yy = y0 + o.enz + it.lane * H_ENZ + 10;
          ctx.fillStyle = '#1d5fd6'; ctx.fillText(it.e.name, it.x, yy);
          ctx.strokeStyle = '#9db8e8'; ctx.beginPath(); ctx.moveTo(it.x + 0.5, yy + 2); ctx.lineTo(it.x + 0.5, y0 + o.top + H_TOP); ctx.stroke();
          ctx.strokeStyle = '#1d5fd6'; ctx.beginPath(); ctx.moveTo(it.x + 0.5, y0 + o.top + 1); ctx.lineTo(it.x + 0.5, y0 + o.top + H_TOP + 2); ctx.stroke();
          if (lay.bottom && it.e.pos2 !== undefined) { var x2 = LEFT + (it.e.pos2 - rw.a) * cw; ctx.beginPath(); ctx.moveTo(x2 + 0.5, y0 + o.bot + 1); ctx.lineTo(x2 + 0.5, y0 + o.bot + H_BOT - 1); ctx.stroke(); }
        });
        ctx.textAlign = 'left';
      }
      // translations
      rw.tk.forEach(function (tk, ti) {
        var t = rw.trans[tk], yy = y0 + o.trans + ti * H_TRANS, col = t.color;
        ctx.font = '10px ' + MONO; ctx.textAlign = 'center';
        t.items.forEach(function (c) {
          var xm = LEFT + (c.mid - rw.a + 0.5) * cw, stop = c.aa === '*';
          ctx.fillStyle = stop ? '#ffd5d5' : C.lighten(col, 0.72); ctx.fillRect(xm - 1.5 * cw + 1, yy, 3 * cw - 2, H_TRANS - 2);
          ctx.fillStyle = stop ? '#b00' : '#222'; ctx.fillText(c.aa, xm, yy + 10);
        });
        ctx.textAlign = 'left';
      });
      // ORFs
      rw.orf.forEach(function (it) { arrowRect(ctx, it.px1, it.px2, y0 + o.orf + it.lane * H_ORF, H_ORF - 3, it.fw, it.rv, '#d9e7f7', '#6a93c7'); });
      // features
      ctx.font = '11px sans-serif';
      rw.feat.forEach(function (it) {
        var f = it.f, yy = y0 + o.feat + it.lane * H_FEAT, col = C.lighten(f.color || '#a6acb3', 0.18);
        arrowRect(ctx, it.px1, it.px2, yy, H_FEAT - 3, it.fw, it.rv, col, 'rgba(15,23,42,.30)');
        var w = it.px2 - it.px1 - 8, name = f.name;
        if (w > 12) { var tw = ctx.measureText(name).width; if (tw > w) { while (name.length > 1 && ctx.measureText(name + '…').width > w) name = name.slice(0, -1); name += '…'; } ctx.fillStyle = C.textColor(col) === '#fff' ? '#fff' : '#1e293b'; ctx.textAlign = 'center'; ctx.fillText(name, (it.px1 + it.px2) / 2, yy + 12); ctx.textAlign = 'left'; }
      });
      // primers: like SnapGene - forward ones above the strand, reverse ones below the features; an outlined box with the bases written in it
      rw.pf.forEach(function (it) { self.paintPrimer(ctx, it, y0 + o.pf + it.lane * H_PRIM, true, rw, lay, d); });
      rw.pr.forEach(function (it) { self.paintPrimer(ctx, it, y0 + o.prim + it.lane * H_PRIM, false, rw, lay, d); });
      // caret
      if (sel.a === sel.b && !caretDrawn && !opt.clean) {
        var ca = sel.a, inRow = ca >= rw.a && (ca < rw.b || (ca === rw.b && r === rows.length - 1));
        if (inRow) { caretDrawn = true; var xc = LEFT + (ca - rw.a) * cw; ctx.fillStyle = '#2a6df4'; ctx.fillRect(xc - 0.5, y0 + o.top, 2, strandH); }
      }
    }
  };
  // one primer or probe in the Sequence view
  P.paintPrimer = function (ctx, it, yy, fwd, rw, lay, d) {
    var q = it.q, col = q.color || '#a020f0', cw = lay.cw, BH = 17, NH = 13, by = fwd ? yy + NH : yy, x1 = it.px1, x2 = it.px2, tip = 5, rna = lay.rna;
    var tipR = fwd && !it.cr, tipL = !fwd && !it.cl;
    ctx.beginPath();
    if (fwd) { ctx.moveTo(x1, by); ctx.lineTo(tipR ? x2 - 1 : x2, by); if (tipR) { ctx.lineTo(x2 + tip, by + BH / 2); ctx.lineTo(x2 - 1, by + BH); } else ctx.lineTo(x2, by + BH); ctx.lineTo(x1, by + BH); }
    else { ctx.moveTo(x2, by); ctx.lineTo(tipL ? x1 + 1 : x1, by); if (tipL) { ctx.lineTo(x1 - tip, by + BH / 2); ctx.lineTo(x1 + 1, by + BH); } else ctx.lineTo(x1, by + BH); ctx.lineTo(x2, by + BH); }
    ctx.closePath(); ctx.fillStyle = '#ffffff'; ctx.fill(); ctx.strokeStyle = col; ctx.lineWidth = 1.4; ctx.stroke();
    var n = q.seq.length, tail = q.tail || 0, ch, k, exp, p;
    ctx.font = '13px ' + MONO; ctx.textAlign = 'center'; ctx.textBaseline = 'alphabetic';
    for (p = it.a; p < it.b; p++) {
      k = fwd ? tail + (p - (q.start - 1)) : n - 1 - (p - (q.start - 1)); ch = q.seq.charAt(k); if (!ch) continue;
      exp = fwd ? d.seq.charAt(p) : (SG.COMP[d.seq.charAt(p)] || 'N');
      ctx.fillStyle = ch === exp ? '#111827' : '#dc2626';
      ctx.fillText(rna && ch === 'T' ? 'U' : ch, LEFT + (p - rw.a + 0.5) * cw, by + BH - 4);
    }
    ctx.font = '10.5px sans-serif'; ctx.fillStyle = col;
    var tw = ctx.measureText(q.name).width, cxm = Math.min(Math.max((x1 + x2) / 2, 4 + tw / 2), lay.W - 4 - tw / 2);
    ctx.fillText(q.name, cxm, fwd ? yy + 10 : by + BH + 11);
    ctx.textAlign = 'left';
  };
  P.paintSel = function () { var v = this.cfg.view; if (v === 'seq') this.drawSeq(false); else if (v === 'split') { this.drawSeq(false); this.drawMap(); } else this.invalidate(); };
  P.scrollToPos = function (p0, center) {
    var wrap = this.el.seqWrap; if (!this.seqOn()) return;
    if (!wrap.clientHeight) { this._pendingScroll = { p: p0, c: center }; return; }
    if (!this._seqLayout) { this._pendingScroll = { p: p0, c: center }; this.invalidate(); return; }
    var lay = this._seqLayout, row = lay.rows[clamp(Math.floor(p0 / lay.bpr), 0, lay.rows.length - 1)];
    if (center || row.y < wrap.scrollTop || row.y + row.h > wrap.scrollTop + wrap.clientHeight) wrap.scrollTop = Math.max(0, row.y - (center ? wrap.clientHeight / 3 : 20));
  };

  // ---------------------------------------------------------------- overview strip (features, primers, GC curve, what is on screen)
  function gcCurve(seq) {
    var L = seq.length, n = Math.min(240, Math.max(1, Math.floor(L / 20))), vals = [], tot = 0, i, j;
    for (i = 0; i < n; i++) {
      var a = Math.floor(i * L / n), b = Math.floor((i + 1) * L / n), g = 0;
      for (j = a; j < b; j++) { var c = seq.charCodeAt(j); if (c === 71 || c === 67) g++; }
      tot += g; vals.push(b > a ? g / (b - a) : 0);
    }
    return { L: L, vals: vals, mean: L ? tot / L : 0 };
  }
  P.drawMini = function (lay) {
    var d = this.doc, cv = this.el.mini, wrap = this.el.seqWrap; if (!d || !cv) return;
    var W = cv.clientWidth, H = cv.clientHeight; if (!W || !H) return;
    var dpr = window.devicePixelRatio || 1;
    if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) { cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); }
    var ctx = cv.getContext('2d'); ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, W, H);
    var L = d.seq.length, PAD = 16, XW = W - 2 * PAD; if (!L || XW < 40) return;
    var X = function (p) { return PAD + XW * p / L; };
    ctx.font = '10px sans-serif'; ctx.textAlign = 'center'; ctx.fillStyle = '#94a3b8'; ctx.strokeStyle = '#cbd5e1'; ctx.lineWidth = 1;
    var step = C.niceStep(L, Math.max(3, Math.round(XW / 110))); ctx.beginPath();
    for (var p = step; p < L; p += step) { var x = Math.round(X(p)) + .5; ctx.moveTo(x, 13); ctx.lineTo(x, 17); ctx.fillText(fmt(p), x, 10); }
    ctx.moveTo(PAD, 17.5); ctx.lineTo(W - PAD, 17.5); ctx.stroke();
    // feature and primer bars (three lanes at most)
    var items = [];
    if (this.cfg.features) this.visibleFeatures().forEach(function (f) { var r = C.featureRange(f); items.push({ a: X(r[0] - 1), b: Math.max(X(r[1]), X(r[0] - 1) + 2), col: f.color || '#a6acb3', al: .9 }); });
    if (this.cfg.primers) (d.primers || []).forEach(function (q) { if (q.start) items.push({ a: X(q.start - 1), b: Math.max(X(q.end), X(q.start - 1) + 2), col: q.color || '#a020f0', al: .75 }); });
    if (items.length) C.assignLanes(items, 1);
    items.forEach(function (it) { if (it.lane > 2) return; ctx.globalAlpha = it.al; ctx.fillStyle = it.col; ctx.fillRect(it.a, 21 + it.lane * 7, it.b - it.a, 5); });
    ctx.globalAlpha = 1;
    // GC curve
    var u = d._ui, gc = (u.gc && u.gc.L === L) ? u.gc : (u.gc = gcCurve(d.seq)), top = 45, gh = H - top - 5, n = gc.vals.length;
    ctx.beginPath(); ctx.moveTo(PAD, top + gh);
    for (var i = 0; i < n; i++) { var v = Math.max(0, Math.min(1, (gc.vals[i] - 0.2) / 0.6)); ctx.lineTo(PAD + XW * (i + .5) / n, top + gh * (1 - v)); }
    ctx.lineTo(W - PAD, top + gh); ctx.closePath(); ctx.fillStyle = 'rgba(34,197,94,.16)'; ctx.fill();
    ctx.beginPath(); for (i = 0; i < n; i++) { var v2 = Math.max(0, Math.min(1, (gc.vals[i] - 0.2) / 0.6)), xx = PAD + XW * (i + .5) / n, yy = top + gh * (1 - v2); if (i) ctx.lineTo(xx, yy); else ctx.moveTo(xx, yy); }
    ctx.strokeStyle = '#22c55e'; ctx.lineWidth = 1.3; ctx.stroke();
    ctx.textAlign = 'left'; ctx.fillStyle = '#16a34a'; ctx.font = '600 10px sans-serif'; ctx.fillText('GC ' + Math.round(gc.mean * 100) + '%', PAD + 3, top + 9);
    // selection and the part of the sequence that is on screen
    var sel = u.sel; ctx.fillStyle = '#f59e0b'; if (sel.b > sel.a) ctx.fillRect(X(sel.a), 17, Math.max(2, X(sel.b) - X(sel.a)), 3); else ctx.fillRect(X(sel.a) - .5, 14, 1.5, 6);
    var rows = lay.rows, topY = wrap.scrollTop, botY = topY + wrap.clientHeight, lo = 0, hi = rows.length - 1;
    while (lo < hi) { var mid = (lo + hi) >> 1; if (rows[mid].y + rows[mid].h < topY) lo = mid + 1; else hi = mid; }
    var hi2 = lo; while (hi2 < rows.length - 1 && rows[hi2 + 1].y < botY) hi2++;
    var x1 = X(rows[lo].a), x2 = Math.max(X(rows[hi2].b), x1 + 5);
    ctx.fillStyle = 'rgba(91,95,224,.13)'; ctx.fillRect(x1, 2, x2 - x1, H - 4); ctx.strokeStyle = '#5b5fe0'; ctx.lineWidth = 1.5; ctx.strokeRect(x1 + .5, 2.5, x2 - x1 - 1, H - 5);
    this._miniMap = { x0: PAD, xw: XW, L: L };
  };

  // ---------------------------------------------------------------- mouse
  P.seqHit = function (e) {
    var lay = this._seqLayout; if (!lay) return null;
    var wrap = this.el.seqWrap, r0 = this.el.seqCanvas.getBoundingClientRect(), x = e.clientX - r0.left, y = e.clientY - r0.top + wrap.scrollTop;
    var rows = lay.rows, lo = 0, hi = rows.length - 1;
    while (lo < hi) { var mid = (lo + hi) >> 1; if (rows[mid].y + rows[mid].h <= y) lo = mid + 1; else hi = mid; }
    var rw = rows[lo], yr = y - rw.y, o = rw.offs, cw = lay.cw;
    var bnd = clamp(Math.round((x - LEFT) / cw), 0, rw.b - rw.a) + rw.a, base = clamp(Math.floor((x - LEFT) / cw), 0, rw.b - rw.a - 1) + rw.a;
    var hit = { row: rw, x: x, bnd: bnd, base: base, zone: 'seq' };
    var inb = function (k, n, hgt) { return yr >= o[k] && yr < o[k] + n * hgt; };
    if (rw.nF && inb('feat', rw.nF, H_FEAT)) { var ln = Math.floor((yr - o.feat) / H_FEAT); rw.feat.forEach(function (it) { if (it.lane === ln && x >= it.px1 && x <= it.px2) { hit.zone = 'feat'; hit.feat = it.f; } }); }
    else if (rw.nPr && inb('prim', rw.nPr, H_PRIM)) { var lp = Math.floor((yr - o.prim) / H_PRIM); rw.pr.forEach(function (it) { if (it.lane === lp && x >= it.px1 - 5 && x <= it.px2 + 5) { hit.zone = 'prim'; hit.primer = it.q; } }); }
    else if (rw.nPf && inb('pf', rw.nPf, H_PRIM)) { var lq = Math.floor((yr - o.pf) / H_PRIM); rw.pf.forEach(function (it) { if (it.lane === lq && x >= it.px1 - 5 && x <= it.px2 + 5) { hit.zone = 'prim'; hit.primer = it.q; } }); }
    else if (rw.nO && inb('orf', rw.nO, H_ORF)) { var lo2 = Math.floor((yr - o.orf) / H_ORF); rw.orf.forEach(function (it) { if (it.lane === lo2 && x >= it.px1 && x <= it.px2) { hit.zone = 'orf'; hit.orf = it.o; } }); }
    else if (rw.nE && yr < o.enz + rw.nE * H_ENZ) { var le = Math.floor(yr / H_ENZ); rw.enz.forEach(function (it) { if (it.lane === le && x >= it.a && x <= it.b) { hit.zone = 'enz'; hit.enz = it.e; } }); }
    else if (rw.tk.length && yr >= o.trans && yr < o.trans + rw.tk.length * H_TRANS) { var lt = Math.floor((yr - o.trans) / H_TRANS), t = rw.trans[rw.tk[lt]]; if (t) t.items.forEach(function (c) { if (Math.abs(c.mid - base) <= 1) { hit.zone = 'aa'; hit.aa = c; hit.label = t.label; } }); }
    return hit;
  };
  P.initSeqEvents = function () {
    var self = this, wrap = this.el.seqWrap, cv = this.el.seqCanvas;
    wrap.addEventListener('scroll', function () { if (self.seqOn()) self.drawSeq(false); });
    this.el.mini.addEventListener('mousedown', function (e) {
      if (!self.doc || e.button !== 0) return;
      var go = function (ev) { var m = self._miniMap; if (!m) return; var r = self.el.mini.getBoundingClientRect(); self.scrollToPos(clamp(Math.round((ev.clientX - r.left - m.x0) / m.xw * m.L), 0, m.L), true); };
      go(e); var up = function () { document.removeEventListener('mousemove', go); document.removeEventListener('mouseup', up); };
      document.addEventListener('mousemove', go); document.addEventListener('mouseup', up); e.preventDefault();
    });
    cv.addEventListener('mousedown', function (e) {
      if (!self.doc || e.button !== 0) return; wrap.focus({ preventScroll: true });
      var hit = self.seqHit(e); if (!hit) return; var u = self.doc._ui;
      if (hit.zone === 'feat') { self.selectFeature(hit.feat); self.paintSel(); return; }
      if (hit.zone === 'prim') { u.anchor = hit.primer.start - 1; self.setSel(hit.primer.start - 1, hit.primer.end); return; }
      if (hit.zone === 'orf') { u.anchor = hit.orf.s - 1; self.setSel(hit.orf.s - 1, hit.orf.e); return; }
      if (hit.zone === 'enz') { self.setSel(hit.enz.start, hit.enz.start + hit.enz.len); return; }
      if (hit.zone === 'aa') { var pp = hit.aa.p, a = Math.min.apply(null, pp), b = Math.max.apply(null, pp) + 1; u.anchor = a; self.setSel(a, b); return; }
      var p0 = hit.bnd, anchor = e.shiftKey ? u.anchor : p0; if (!e.shiftKey) u.anchor = p0;
      self.setSel(Math.min(anchor, p0), Math.max(anchor, p0)); u.focus = p0;
      var mv = function (ev) { var hh = self.seqHit(ev); if (!hh) return; self.setSel(Math.min(anchor, hh.bnd), Math.max(anchor, hh.bnd)); u.focus = hh.bnd; var r = wrap.getBoundingClientRect(); if (ev.clientY < r.top + 20) wrap.scrollTop -= 20; else if (ev.clientY > r.bottom - 20) wrap.scrollTop += 20; };
      var up = function () { document.removeEventListener('mousemove', mv); document.removeEventListener('mouseup', up); };
      document.addEventListener('mousemove', mv); document.addEventListener('mouseup', up);
    });
    cv.addEventListener('mousemove', function (e) {
      if (!self.doc) return; var hit = self.seqHit(e), html = null;
      if (hit && hit.zone === 'feat') html = self.featTip(hit.feat);
      else if (hit && hit.zone === 'prim') { var q = hit.primer; html = '<b>' + esc(q.name) + '</b><br>' + (q.probe ? 'probe' : 'primer') + ' (' + (q.strand === -1 ? 'reverse' : 'forward') + ')<br>' + fmt(q.start) + '..' + fmt(q.end) + '<br>' + esc(q.seq); }
      else if (hit && hit.zone === 'orf') html = '<b>ORF</b> ' + hit.orf.aa + ' aa<br>' + fmt(hit.orf.s) + '..' + fmt(hit.orf.e) + ' (' + (hit.orf.strand === 1 ? '+' : '−') + ', frame ' + hit.orf.frame + ')';
      else if (hit && hit.zone === 'enz') html = '<b>' + esc(hit.enz.name) + '</b><br>cuts after base ' + fmt(hit.enz.pos) + '<br>' + hit.enz.n + ' site' + (hit.enz.n === 1 ? '' : 's');
      else if (hit && hit.zone === 'aa') html = '<b>' + esc(hit.aa.aa === '*' ? 'Stop' : (SG.AA3[hit.aa.aa] || hit.aa.aa)) + '</b>' + (hit.aa.idx ? ' ' + hit.aa.idx : '') + '<br>' + esc(hit.label || '');
      cv.style.cursor = hit && hit.zone !== 'seq' ? 'pointer' : 'text';
      self.showTip(e, html);
    });
    cv.addEventListener('mouseleave', function () { self.showTip(null); });
    cv.addEventListener('contextmenu', function (e) {
      if (!self.doc) return; e.preventDefault(); var hit = self.seqHit(e), u = self.doc._ui, items = [];
      if (hit && hit.zone === 'feat') { self.selectFeature(hit.feat); Array.prototype.push.apply(items, self.featureMenu(hit.feat)); }
      else if (hit && hit.zone === 'prim') items.push(['Edit primer "' + hit.primer.name + '"...', function () { self.editPrimer(hit.primer); }], ['Delete primer', function () { self.deletePrimer(hit.primer); }], '-');
      else if (hit && hit.zone === 'seq' && u.sel.a === u.sel.b) self.setSel(hit.bnd, hit.bnd);
      var has = u.sel.b > u.sel.a;
      if (self.opts.extraMenu) { var xp = hit && hit.zone === 'seq' ? hit.base + 1 : (has ? u.sel.a + 1 : 0);
        var xi = self.opts.extraMenu(xp, xp ? self.doc.seq.charAt(xp - 1) : '', self); if (xi && xi.length) { Array.prototype.push.apply(items, xi); items.push('-'); } }
      items.push(['Copy', function () { self.doCopy(false); }, !has], ['Copy reverse complement', function () { self.doCopy(false, 'rc'); }, !has], ['Cut', function () { self.doCopy(true); }, !has], ['Paste', function () { self.doPaste(); }],
        '-', ['Set as primer (+)   forward', function () { self.primerFromSel(1); }, !has], ['Set as primer (−)   reverse', function () { self.primerFromSel(-1); }, !has], ['Set as probe (+)', function () { self.primerFromSel(1, 'probe'); }, !has], ['Set as probe (−)', function () { self.primerFromSel(-1, 'probe'); }, !has], ['Set as feature...', function () { self.editFeature(null); }, !has],
        '-', ['Reverse complement the selection', function () { var t = self.selText('rc'); if (t) self.replaceRange(u.sel.a, u.sel.b, t.replace(/U/g, 'T')); }, !has], ['Insert sequence...', function () { self.insertDlg(); }], ['Common features...', function () { self.commonDlg(); }], ['Select all', function () { self.setSel(0, self.doc.seq.length); }]);
      var m = self.menu({ getBoundingClientRect: function () { var r = self.host.getBoundingClientRect(); return { left: e.clientX, bottom: e.clientY, top: e.clientY, right: e.clientX, width: 0, height: 0 }; } }, items);
    });
  };
})(typeof window !== 'undefined' ? window : globalThis);
/* SangeRly sequence viewer, part 5: Enzymes / Features / Primers tabs, Info panel, dialogs, mount */
(function (root) {
  'use strict';
  var SG = root.SeqIO, C = root.SeqViewCore, h = C.h, clamp = C.clamp, fmt = C.fmt, esc = C.esc, P = root.SeqViewClass.prototype;

  function table(cols, rows, onrow, sel) {
    var tb = h('tbody', {}, rows.map(function (r, i) {
      return h('tr', { class: 'sgv-row' + (sel === i ? ' on' : ''), onclick: function () { onrow && onrow(i, r); }, ondblclick: function () { onrow && onrow(i, r, true); } },
        r.cells.map(function (c) { return (c && c.nodeType) ? h('td', {}, [c]) : h('td', {}, [String(c === undefined ? '' : c)]); }));
    }));
    return h('table', { class: 'sgv-table' }, [h('thead', {}, [h('tr', {}, cols.map(function (c) { return h('th', {}, [c]); }))]), tb]);
  }
  function field(label, input, hint) { return h('label', { class: 'sgv-field' }, [h('span', {}, [label]), input, hint ? h('small', {}, [hint]) : null]); }

  // ---------------------------------------------------------------- Info panel
  P.buildSide = function () {
    var self = this, d = this.doc, S = this.el.side; S.innerHTML = ''; if (!d) return;
    var m = d.meta, upd = function (fn) { return function () { var v = this.value; self.change(function (dd) { fn(dd, v); }); self.refreshChrome(); }; };
    var typeSel = h('select', { class: 'sgv-sel', onchange: upd(function (dd, v) { dd.type = v; }) }, [['DNA', 'Natural DNA'], ['RNA', 'Natural RNA']].map(function (o) { return h('option', Object.assign({ value: o[0] }, d.type === o[0] ? { selected: '' } : {}), [o[1]]); }));
    var topSel = h('select', { class: 'sgv-sel', onchange: upd(function (dd, v) { dd.topology = v; dd._mapMode = v; }) }, [['linear', 'Linear'], ['circular', 'Circular']].map(function (o) { return h('option', Object.assign({ value: o[0] }, d.topology === o[0] ? { selected: '' } : {}), [o[1]]); }));
    var ta = function (v, fn, rows) { var t = h('textarea', { class: 'sgv-ta', rows: rows || 3, onchange: upd(fn) }); t.value = v || ''; return t; };
    var inp = function (v, fn) { var i = h('input', { type: 'text', class: 'sgv-in', onchange: upd(fn) }); i.value = v || ''; return i; };
    S.appendChild(h('div', { class: 'sgv-side-in' }, [
      field('Name', inp(d.name, function (dd, v) { dd.name = v || 'sequence'; })), field('Type', typeSel), field('Topology', topSel),
      field('Organism', inp(m.organism, function (dd, v) { dd.meta.organism = v; })), field('Description', ta(m.definition, function (dd, v) { dd.meta.definition = v; }, 3)),
      field('Accession', inp(m.accession, function (dd, v) { dd.meta.accession = v; })), field('Version', inp(m.version, function (dd, v) { dd.meta.version = v; })),
      m.created ? h('div', { class: 'sgv-kv' }, ['Created: ' + m.created + (m.modified ? '   Modified: ' + m.modified : '')]) : (m.date ? h('div', { class: 'sgv-kv' }, ['Date: ' + m.date]) : null),
      field('Comments', ta(m.comments, function (dd, v) { dd.meta.comments = v; }, 8)),
      (m.references && m.references.length) ? h('div', { class: 'sgv-refs' }, [h('b', {}, ['References']), h('ol', {}, m.references.map(function (r) { return h('li', {}, [r.replace(/^\d+\s+\(bases[^)]*\)\s*/, '').slice(0, 320)]); }))]) : null
    ]));
  };

  // ---------------------------------------------------------------- Enzymes tab
  P.buildEnzTab = function () {
    var self = this, pane = this.el.panes.enz, d = this.doc, keep = pane.querySelector('.sgv-filter') ? pane.querySelector('.sgv-filter').value : '', fmode = this._enzFilter || 'all';
    pane.innerHTML = '';
    var sites = this.sites().slice(), q = keep.toLowerCase();
    var flt = h('input', { type: 'text', class: 'sgv-in sgv-filter', placeholder: 'Filter by name or site', oninput: function () { self.buildEnzTab(); var f = pane.querySelector('.sgv-filter'); f.focus(); f.setSelectionRange(f.value.length, f.value.length); } }); flt.value = keep;
    var mode = h('select', { class: 'sgv-sel', onchange: function () { self._enzFilter = this.value; self.buildEnzTab(); } }, [['all', 'All enzymes'], ['cut', 'Cutters'], ['unique', 'Unique cutters'], ['dual', 'Dual cutters'], ['non', 'Non-cutters']].map(function (o) { return h('option', Object.assign({ value: o[0] }, fmode === o[0] ? { selected: '' } : {}), [o[1]]); }));
    var nsel = Object.keys(this.customEnz).filter(function (k) { return self.customEnz[k]; }).length;
    var tools = h('div', { class: 'sgv-ptools' }, [flt, mode, this.btn('Show unique 6+', 'Show the unique 6+ cutters on the map and the sequence', function () { self.setEnzymeSet('unique6'); self.notify('Unique 6+ cutters are shown on the map and the sequence.'); }),
      this.btn('Show ticked only', 'Show only the enzymes ticked below', function () { self.setEnzymeSet('custom'); self.notify(nsel + ' enzyme(s) shown.'); }),
      this.btn('Hide enzymes', 'Do not draw any enzyme', function () { self.setEnzymeSet('none'); self.notify('Enzymes are hidden.'); }),
      this.btn('Clear ticks', 'Untick all', function () { self.customEnz = {}; self.buildEnzTab(); })]);
    var rows = sites.filter(function (e) {
      var n = e.hits.length; if (q && (e.name + ' ' + e.site + ' ' + e.alias).toLowerCase().indexOf(q) < 0) return false;
      return fmode === 'all' || (fmode === 'cut' && n > 0) || (fmode === 'unique' && n === 1) || (fmode === 'dual' && n === 2) || (fmode === 'non' && n === 0);
    }).sort(function (a, b) { return (a.hits.length ? 0 : 1) - (b.hits.length ? 0 : 1) || a.hits.length - b.hits.length || a.name.localeCompare(b.name); }).map(function (e) {
      var cb = h('input', Object.assign({ type: 'checkbox', onchange: function () { self.customEnz[e.name] = this.checked; } }, self.customEnz[e.name] ? { checked: '' } : {}));
      var pos = e.hits.slice(0, 12).map(function (x) { return x.pos; }).join(', ') + (e.hits.length > 12 ? ', ...' : '');
      return { e: e, cells: [cb, e.name, e.site, e.hits.length, pos, e.alias] };
    });
    pane.appendChild(tools);
    pane.appendChild(h('div', { class: 'sgv-hint' }, [rows.length + ' enzymes listed. Cut position = the base after which the top strand is cut. Click a row to put the caret at the first cut; tick the enzymes to show with "Show ticked only".']));
    pane.appendChild(h('div', { class: 'sgv-scroll' }, [table(['Show', 'Enzyme', 'Site (5′→3′)', 'Cuts', 'Cut positions', 'Isoschizomers'], rows, function (i, r) { var e = r.e; if (e.hits.length) { self.setSel(e.hits[0].start, e.hits[0].start + e.site.length); } })]));
  };

  // ---------------------------------------------------------------- Features tab
  P.buildFeatTab = function () {
    var self = this, pane = this.el.panes.feat, d = this.doc; pane.innerHTML = '';
    var feats = d.features.map(function (f, i) { return { f: f, i: i, r: C.featureRange(f) }; }).sort(function (a, b) { return a.r[0] - b.r[0] || b.r[1] - a.r[1]; });
    var q = (this._featQ || '').toLowerCase();
    var flt = h('input', { type: 'text', class: 'sgv-in', placeholder: 'Filter features', oninput: function () { self._featQ = this.value; self.buildFeatTab(); var f = pane.querySelector('input'); f.focus(); f.setSelectionRange(f.value.length, f.value.length); } }); flt.value = this._featQ || '';
    pane.appendChild(h('div', { class: 'sgv-ptools' }, [flt, this.btn('+ New feature', 'Add a feature (uses the selection)', function () { self.editFeature(null); })]));
    var rows = feats.filter(function (o) { return !q || (o.f.name + ' ' + o.f.type).toLowerCase().indexOf(q) >= 0; }).map(function (o) {
      var f = o.f, sw = h('span', { class: 'sgv-sw', style: { background: f.color || '#a6acb3' } });
      var vis = h('input', Object.assign({ type: 'checkbox', title: 'Show on the map and sequence', onclick: function (e) { e.stopPropagation(); }, onchange: function () { f.visible = this.checked; self.invalidate(); } }, f.visible !== false ? { checked: '' } : {}));
      var acts = h('span', {}, [self.btn('Edit', 'Edit', function (e) { e.stopPropagation(); self.editFeature(f); }), self.btn('Delete', 'Delete', function (e) { e.stopPropagation(); self.deleteFeature(f); })]);
      return { f: f, cells: [vis, sw, f.name, f.type, o.r[0] + '..' + o.r[1], C.featureLen(f), f.dir === 2 ? '◀ reverse' : f.dir === 1 ? '▶ forward' : f.dir === 3 ? '◀▶ both' : '—', acts] };
    });
    pane.appendChild(h('div', { class: 'sgv-scroll' }, [table(['Show', '', 'Name', 'Type', 'Position', 'Length', 'Direction', ''], rows, function (i, r, dbl) {
      self.selectFeature(r.f); if (dbl) { self.cfg.view = 'seq'; self.refreshChrome(); self.invalidate(); var a = C.featureRange(r.f)[0] - 1; setTimeout(function () { self.scrollToPos(a, true); }, 40); }
    })]));
  };
  var FTYPES = ['CDS', 'gene', 'mRNA', 'exon', 'intron', 'promoter', 'terminator', 'enhancer', 'rep_origin', 'misc_feature', 'regulatory', 'primer_bind', 'protein_bind', "5'UTR", "3'UTR", 'mat_peptide', 'sig_peptide', 'rRNA', 'tRNA', 'ncRNA', 'misc_RNA', 'LTR', 'repeat_region', 'RBS', 'polyA_signal', 'stem_loop', 'variation', 'tag'];
  P.editFeature = function (f) {
    var self = this, d = this.doc, L = d.seq.length, sel = d._ui.sel, isNew = !f;
    if (isNew && sel.a === sel.b) { this.notify('Select the bases of the new feature first (or type a location in the dialog).', 'warn'); }
    var loc0 = f ? (function () { var g = Object.assign({}, f, { segs: f.segs.map(function (x) { return Object.assign({}, x, { c: f.dir === 2 }); }) }); var t = g.segs.map(function (x) { return x.s === x.e ? x.s : x.s + '..' + x.e; }); var j = t.length > 1 ? 'join(' + t.join(',') + ')' : t[0]; return f.dir === 2 ? 'complement(' + j + ')' : j; })() : (sel.b > sel.a ? (sel.a + 1) + '..' + sel.b : '1..' + Math.min(L, 10));
    var name = h('input', { type: 'text', class: 'sgv-in', value: f ? f.name : '' });
    var type = h('input', { type: 'text', class: 'sgv-in', list: 'sgv-ftypes', value: f ? f.type : 'misc_feature' });
    var dl = h('datalist', { id: 'sgv-ftypes' }, FTYPES.map(function (t) { return h('option', { value: t }); }));
    var loc = h('input', { type: 'text', class: 'sgv-in', value: loc0 });
    var dir = h('select', { class: 'sgv-sel' }, [['0', 'None'], ['1', 'Forward ▶'], ['2', 'Reverse ◀'], ['3', 'Both']].map(function (o) { return h('option', Object.assign({ value: o[0] }, String(f ? f.dir : (sel.b > sel.a ? 1 : 0)) === o[0] ? { selected: '' } : {}), [o[1]]); }));
    var col = h('input', { type: 'color', value: (f && /^#[0-9a-f]{6}$/i.test(f.color || '')) ? f.color : '#993366' });
    var tr = h('label', { class: 'sgv-chk' }, [h('input', Object.assign({ type: 'checkbox' }, (f ? f.translated : false) ? { checked: '' } : {})), ' Show the translation (CDS)']);
    var qs = h('textarea', { class: 'sgv-ta', rows: 7, placeholder: 'note=text\nproduct=name\ncodon_start=1' }); qs.value = f ? f.q.map(function (kv) { return kv[1] === true ? kv[0] : kv[0] + '=' + kv[1]; }).join('\n') : '';
    var useSel = this.btn('Use selection', 'Put the selection in the location', function () { var s = d._ui.sel; if (s.b > s.a) loc.value = (s.a + 1) + '..' + s.b; });
    var typeChanged = function () { if (isNew && !col._touched) { var ti = SG.typeInfo(type.value); col.value = /^#[0-9a-f]{6}$/i.test(ti[1]) && ti[1] !== '#ffffff' ? ti[1] : '#a6acb3'; } };
    type.addEventListener('change', typeChanged); col.addEventListener('input', function () { col._touched = true; });
    if (isNew) typeChanged();
    var body = h('div', { class: 'sgv-form' }, [field('Name', name), field('Type', type), dl, field('Location', h('div', { class: 'sgv-inline' }, [loc, useSel]), 'GenBank style: 100..250, complement(100..250) or join(1..50,80..120)'), field('Direction', dir), field('Colour', col), tr, field('Qualifiers (one per line, key=value)', qs)]);
    this.dialog(isNew ? 'New feature' : 'Edit feature', body, [{ label: 'Cancel' }, { label: 'OK', primary: true, fn: function () {
      var segs; try { segs = SG.parseLocation(loc.value); } catch (e) { self.notify('Cannot read the location.', 'error'); return false; }
      if (segs.some(function (x) { return x.s < 1 || x.e > L; })) { self.notify('The location must be inside 1..' + L + '.', 'error'); return false; }
      var q = qs.value.split('\n').map(function (l) { return l.trim(); }).filter(Boolean).map(function (l) { var i = l.indexOf('='); return i < 0 ? [l, true] : [l.slice(0, i).trim(), l.slice(i + 1).trim().replace(/^"|"$/g, '')]; });
      var dv = +dir.value, allC = segs.every(function (x) { return x.c; }); if (allC && dv !== 2 && dv !== 3 && loc.value.indexOf('complement') === 0) dv = 2; if (!allC && dv === 2) dv = 2;
      var ty = type.value.trim() || 'misc_feature';
      var nf = { name: name.value.trim() || SG.typeInfo(ty)[0], type: ty, dir: dv, color: col.value, segs: segs.map(function (x) { return { s: x.s, e: x.e, c: dv === 2 }; }), q: q, visible: true, translated: tr.firstChild.checked || (ty === 'CDS' && !f) };
      self.change(function (dd) { if (f) { var i = dd.features.indexOf(f); if (i >= 0) { nf.snap = f.snap; dd.features[i] = nf; } } else dd.features.push(nf); });
      self.selectFeature(nf); return true; } }], true);
  };
  P.deleteFeature = function (f) { var self = this; this.change(function (d) { d.features = d.features.filter(function (x) { return x !== f; }); }); };

  // ---------------------------------------------------------------- Primers tab
  P.buildPrimerTab = function () {
    var self = this, pane = this.el.panes.primer, d = this.doc; pane.innerHTML = '';
    pane.appendChild(h('div', { class: 'sgv-ptools' }, [this.btn('+ New primer', 'Type or paste a primer', function () { self.editPrimer(null); }),
      this.btn('Forward primer from selection', 'The selected bases become a forward primer', function () { self.primerFromSel(1); }),
      this.btn('Reverse primer from selection', 'The reverse complement of the selection becomes a reverse primer', function () { self.primerFromSel(-1); })]));
    var rows = (d.primers || []).map(function (p, i) {
      var st = C.primerStats(p), bind = p.start ? (p.start + '..' + p.end + (p.strand === -1 ? '  ◀' : '  ▶') + (p.sites > 1 ? '  (' + p.sites + ' sites)' : '')) : 'does not bind';
      var acts = h('span', {}, [self.btn('Edit', 'Edit', function (e) { e.stopPropagation(); self.editPrimer(p); }), self.btn('Delete', 'Delete', function (e) { e.stopPropagation(); self.deletePrimer(p); })]);
      return { p: p, cells: [h('span', { class: 'sgv-sw', style: { background: p.color || '#a020f0' } }), (p.probe ? p.name + '  (probe)' : p.name), h('code', {}, [p.seq]), st.len, st.tm ? st.tm.toFixed(1) : '', st.gc.toFixed(0) + '%', bind, p.tail ? p.tail + ' nt' : '', acts] };
    });
    if (!rows.length) pane.appendChild(h('div', { class: 'sgv-hint' }, ['No primers yet. Select bases in the Sequence view and use "Forward primer from selection", or paste a primer with "New primer". A primer binds where its 3′ end (at least 12 bases) matches the sequence; extra bases at the 5′ end are shown as a tail.']));
    else pane.appendChild(h('div', { class: 'sgv-scroll' }, [table(['', 'Name', 'Sequence 5′→3′', 'Length', 'Tm (°C)', 'GC', 'Binds', '5′ tail', ''], rows, function (i, r, dbl) { if (r.p.start) { self.setSel(r.p.start - 1, r.p.end); if (dbl) { self.cfg.view = 'seq'; self.refreshChrome(); self.invalidate(); setTimeout(function () { self.scrollToPos(r.p.start - 1, true); }, 40); } } })]));
    pane.appendChild(h('div', { class: 'sgv-hint' }, ['Tm: SantaLucia nearest-neighbour, 50 mM Na⁺, 0.5 µM primer. SnapGene may differ by a degree or two.']));
  };

  // ---------------------------------------------------------------- feature menu (like the desktop version) and cloning helpers
  P.copyText = function (t, msg) {
    var self = this, done = function () { self.notify(msg || 'Copied.', 'ok'); };
    var fb = function () { var ta = document.createElement('textarea'); ta.value = t; ta.style.cssText = 'position:fixed;opacity:0'; document.body.appendChild(ta); ta.select(); try { document.execCommand('copy'); done(); } catch (e) { self.notify('Cannot copy.', 'error'); } ta.remove(); };
    if (navigator.clipboard && navigator.clipboard.writeText) navigator.clipboard.writeText(t).then(done, fb); else fb();
  };
  P.featureSeq = function (f) {
    var S = this.doc.seq, t = f.segs.slice().sort(function (a, b) { return a.s - b.s; }).map(function (x) { return S.slice(x.s - 1, x.e); }).join('');
    return f.dir === 2 ? SG.revcomp(t) : t;
  };
  P.duplicateFeature = function (f) {
    var self = this, nf = JSON.parse(JSON.stringify(f)); nf.name = f.name + ' (copy)'; delete nf.snap;
    this.change(function (d) { d.features.push(nf); }); this.selectFeature(nf);
  };
  P.hideFeature = function (f) { this.change(function (d) { var i = d.features.indexOf(f); if (i >= 0) d.features[i].visible = false; }); this.notify('Feature "' + f.name + '" is hidden (right-click > Show hidden features).', 'ok'); };
  P.showHiddenFeatures = function () { this.change(function (d) { d.features.forEach(function (x) { x.visible = true; }); }); };
  P.featureColorDlg = function (f) {
    var self = this, c = /^#[0-9a-f]{6}$/i.test(f.color || '') ? f.color : '#4a90d9', col = h('input', { type: 'color', value: c });
    this.dialog('Feature colour', h('div', { class: 'sgv-form' }, [field('Colour', col)]), [{ label: 'Cancel' }, { label: 'OK', primary: true, fn: function () {
      self.change(function (d) { var i = d.features.indexOf(f); if (i >= 0) d.features[i].color = col.value; }); return true; } }]);
  };
  P.featureMenu = function (f) {
    var self = this, hidden = (this.doc.features || []).filter(function (x) { return x.visible === false; }).length;
    var it = [['Edit feature "' + f.name + '"...', function () { self.editFeature(f); }], ['Duplicate feature...', function () { self.duplicateFeature(f); }], ['Delete feature', function () { self.deleteFeature(f); }],
      '-', ['Feature colour...', function () { self.featureColorDlg(f); }],
      '-', ['Hide feature', function () { self.hideFeature(f); }], ['Copy feature label', function () { self.copyText(f.name, 'Label copied.'); }], ['Copy feature sequence', function () { self.copyText(self.featureSeq(f), 'Feature sequence copied.'); }],
      '-', ['Add to common features...', function () { self.addCommon(f); }]];
    if (hidden) it.splice(7, 0, ['Show hidden features (' + hidden + ')', function () { self.showHiddenFeatures(); }]);
    it.push('-'); return it;
  };
  // common features: saved in this browser, inserted into any sequence (a small parts library for cloning)
  P.commonList = function () { try { return JSON.parse(localStorage.getItem('sangerly_common_features') || '[]'); } catch (e) { return []; } };
  P.commonSave = function (a) { try { localStorage.setItem('sangerly_common_features', JSON.stringify(a)); } catch (e) { this.notify('This browser does not let the list be saved.', 'warn'); } };
  P.addCommon = function (f) {
    var a = this.commonList().filter(function (x) { return x.name !== f.name; });
    a.push({ name: f.name, type: f.type, color: f.color, dir: f.dir === 2 ? 2 : 1, seq: f.dir === 2 ? SG.revcomp(this.featureSeq(f)) : this.featureSeq(f) });
    this.commonSave(a); this.notify('"' + f.name + '" is in the common features (' + a.length + ').', 'ok');
  };
  P.commonDlg = function () {
    var self = this, a = this.commonList();
    var body = h('div', { class: 'sgv-form' }, a.length ? a.map(function (c, i) {
      return h('div', { class: 'sgv-hint', style: 'display:flex;gap:8px;align-items:center' }, [h('span', { style: 'flex:1' }, [c.name + '  (' + c.type + ', ' + c.seq.length + ' bp)']),
        h('button', { type: 'button', class: 'sgv-btn', onclick: function () { document.querySelectorAll('.sgv-modal-back').forEach(function (n) { n.remove(); }); self.insertDlg(i); } }, ['Insert...']),
        h('button', { type: 'button', class: 'sgv-btn', onclick: function (e) { var l = self.commonList(); l.splice(i, 1); self.commonSave(l); e.target.parentNode.remove(); } }, ['Remove'])]);
    }) : [h('div', { class: 'sgv-hint' }, ['No common feature yet. Right-click a feature > "Add to common features...": its sequence is kept in this browser and can be inserted into any sequence.'])]);
    this.dialog('Common features', body, [{ label: 'Close', primary: true }]);
  };
  // Insert a sequence at the cursor, or in place of the selection; optionally marks it as a feature (to build a construct)
  P.insertDlg = function (commonIdx) {
    var self = this, d = this.doc, u = d._ui, L = d.seq.length, com = this.commonList(), c0 = commonIdx != null ? com[commonIdx] : null;
    if (!this.cfg.editable) { this.notify('Editing is switched off (tick "Edit" in the toolbar).', 'warn'); return; }
    var sq = h('textarea', { class: 'sgv-ta', rows: 4, placeholder: 'Type or paste the sequence to insert (plain or FASTA)' }); sq.value = c0 ? c0.seq : '';
    var comSel = h('select', { class: 'sgv-sel' }, [h('option', { value: '' }, ['(none)'])].concat(com.map(function (c, i) { return h('option', Object.assign({ value: String(i) }, commonIdx === i ? { selected: '' } : {}), [c.name + ' (' + c.seq.length + ' bp)']); })));
    comSel.addEventListener('change', function () { var c = com[+comSel.value]; if (c) { sq.value = c.seq; nm.value = c.name; ty.value = c.type; dr.value = String(c.dir); on.checked = true; } info(); });
    var others = (this.fileInfo && this.fileInfo.docs || []).filter(function (x) { return x !== d; });
    var recSel = h('select', { class: 'sgv-sel' }, [h('option', { value: '' }, ['(none)'])].concat(others.map(function (x, i) { return h('option', { value: String(i) }, [x.name + ' (' + x.seq.length + ' bp)']); })));
    recSel.addEventListener('change', function () { var x = others[+recSel.value]; if (x) { sq.value = x.seq; nm.value = x.name; } info(); });
    var mode = h('select', { class: 'sgv-sel' }, [['as', 'As it is'], ['rc', 'Reverse complement']].map(function (o) { return h('option', { value: o[0] }, [o[1]]); }));
    var hasSel = u.sel.b > u.sel.a;
    var at = h('input', { type: 'number', class: 'sgv-in', min: 0, max: L, value: hasSel ? u.sel.a : u.sel.a });
    var rp = h('input', { type: 'checkbox' }); if (hasSel) rp.checked = false;
    var on = h('input', { type: 'checkbox' }); on.checked = !!c0;
    var nm = h('input', { type: 'text', class: 'sgv-in', value: c0 ? c0.name : 'insert' });
    var ty = h('input', { type: 'text', class: 'sgv-in', value: c0 ? c0.type : 'misc_feature' });
    var dr = h('select', { class: 'sgv-sel' }, [['0', 'None'], ['1', 'Forward'], ['2', 'Reverse']].map(function (o) { return h('option', Object.assign({ value: o[0] }, c0 && String(c0.dir) === o[0] ? { selected: '' } : {}), [o[1]]); }));
    var inf = h('div', { class: 'sgv-hint' });
    var info = function () { var t = self.cleanSeq(sq.value); inf.textContent = t.length ? t.length + ' bases will be inserted' + (hasSel && rp.checked ? ', replacing the ' + (u.sel.b - u.sel.a) + ' selected bases' : ' after base ' + at.value) + '.' : ''; };
    [sq, at, rp].forEach(function (e) { e.addEventListener('input', info); e.addEventListener('change', info); }); info();
    var body = h('div', { class: 'sgv-form' }, [field('Sequence', sq), field('Or a saved common feature', comSel), others.length ? field('Or another record of this file', recSel) : null, field('Insert', mode),
      field('After base number (0 = at the very start)', at), hasSel ? h('label', { class: 'sgv-chk' }, [rp, h('span', {}, ['Replace the selected bases (' + (u.sel.a + 1) + '..' + u.sel.b + ') instead'])]) : null,
      h('label', { class: 'sgv-chk' }, [on, h('span', {}, ['Mark the insert as a feature'])]), field('Feature name', nm), field('Feature type', ty), field('Direction', dr), inf]);
    this.dialog('Insert a sequence', body, [{ label: 'Cancel' }, { label: 'Insert', primary: true, fn: function () {
      var t = self.cleanSeq(sq.value); if (!t) { self.notify('There is no sequence to insert.', 'error'); return false; }
      if (mode.value === 'rc') t = SG.revcomp(t);
      var a, b; if (hasSel && rp.checked) { a = u.sel.a; b = u.sel.b; } else { a = Math.max(0, Math.min(L, parseInt(at.value, 10) || 0)); b = a; }
      self.replaceRange(a, b, t); self.setSel(a, a + t.length);
      if (on.checked) self.change(function (dd) { var dv = +dr.value; dd.features.push({ name: nm.value.trim() || 'insert', type: ty.value.trim() || 'misc_feature', dir: dv, color: '#e8a33d', segs: [{ s: a + 1, e: a + t.length, c: dv === 2 }], q: [], visible: true, translated: false }); });
      self.notify(t.length + ' bases inserted. Save as GenBank or SnapGene to keep the construct.', 'ok'); return true; } }], true);
  };
  P.nextPrimerName = function (kind) { var pre = kind === 'probe' ? 'probe-' : 'primer-', n = 1, names = {}; (this.doc.primers || []).forEach(function (p) { names[p.name] = 1; }); while (names[pre + n]) n++; return pre + n; };
  P.editPrimer = function (p) {
    var self = this, isNew = !p;
    var name = h('input', { type: 'text', class: 'sgv-in', value: p ? p.name : this.nextPrimerName() });
    var sq = h('textarea', { class: 'sgv-ta', rows: 3, placeholder: '5′-ACGT...-3′' }); sq.value = p ? p.seq : '';
    var col = h('input', { type: 'color', value: (p && p.color) || '#a020f0' });
    var kindSel = h('select', { class: 'sgv-sel' }, [['primer', 'Primer'], ['probe', 'Probe']].map(function (o) { return h('option', Object.assign({ value: o[0] }, (p && p.probe ? 'probe' : 'primer') === o[0] ? { selected: '' } : {}), [o[1]]); }));
    kindSel.addEventListener('change', function () { if (!col._touched && (!p || p.color === '#a020f0' || p.color === '#0f9d8a')) col.value = kindSel.value === 'probe' ? '#0f9d8a' : '#a020f0'; });
    col.addEventListener('input', function () { col._touched = true; });
    var note = h('input', { type: 'text', class: 'sgv-in', value: p ? (p.note || '') : '' });
    var info = h('div', { class: 'sgv-hint' });
    var show = function () { var t = self.cleanSeq(sq.value); if (t.length < 4) { info.textContent = ''; return; } var st = C.primerStats({ seq: t }); var tmp = C.bindPrimer(self.doc, { seq: t }); info.textContent = t.length + ' nt, GC ' + st.gc.toFixed(0) + '%, Tm ' + st.tm.toFixed(1) + ' °C. ' + (tmp.start ? 'Binds ' + tmp.start + '..' + tmp.end + (tmp.strand === -1 ? ' (reverse)' : ' (forward)') + (tmp.sites > 1 ? ', ' + tmp.sites + ' sites' : '') : 'Does not bind this sequence.'); };
    sq.addEventListener('input', show); show();
    this.dialog(isNew ? 'New primer' : 'Edit primer', h('div', { class: 'sgv-form' }, [field('Name', name), field('Type', kindSel), field('Sequence', sq), info, field('Colour', col), field('Note', note)]), [{ label: 'Cancel' }, { label: 'OK', primary: true, fn: function () {
      var t = self.cleanSeq(sq.value); if (t.length < 10) { self.notify('A primer needs at least 10 bases.', 'error'); return false; }
      self.change(function (d) { var np = C.bindPrimer(d, { name: name.value.trim() || kindSel.value, seq: t, color: col.value, note: note.value.trim(), strand: 1, probe: kindSel.value === 'probe' }); d.primers = d.primers || []; if (p) { var i = d.primers.indexOf(p); if (i >= 0) d.primers[i] = np; } else d.primers.push(np); });
      return true; } }]);
  };
  P.deletePrimer = function (p) { this.change(function (d) { d.primers = d.primers.filter(function (x) { return x !== p; }); }); };
  // kind: 'primer' (default) or 'probe'.  strand +1: the selected bases as they are; -1: their reverse complement
  P.primerFromSel = function (strand, kind) {
    var d = this.doc, s = d._ui.sel, probe = kind === 'probe', word = probe ? 'probe' : 'primer';
    if (s.b - s.a < 10) { this.notify('Select at least 10 bases first.', 'warn'); return; }
    if (s.b - s.a > (probe ? 150 : 120)) { this.notify('That selection is too long for a ' + word + ' (max ' + (probe ? 150 : 120) + ').', 'warn'); return; }
    var t = d.seq.slice(s.a, s.b); if (strand === -1) t = SG.revcomp(t);
    var name = this.nextPrimerName(kind);
    this.change(function (dd) { var np = C.bindPrimer(dd, { name: name, seq: t, color: probe ? '#0f9d8a' : '#a020f0', strand: strand, probe: probe, note: probe ? 'probe' : '' }); np.strand = strand; np.probe = probe; dd.primers = dd.primers || []; dd.primers.push(np); });
    this.notify('Added ' + name + ' (' + (strand === -1 ? '−' : '+') + ').');
  };
  // items for the right-click menus (sequence and map)
  P.oligoItems = function (off) {
    var self = this;
    return [['Set as primer (+)   forward', function () { self.primerFromSel(1); }, off], ['Set as primer (−)   reverse', function () { self.primerFromSel(-1); }, off],
      ['Set as probe (+)', function () { self.primerFromSel(1, 'probe'); }, off], ['Set as probe (−)', function () { self.primerFromSel(-1, 'probe'); }, off],
      ['Set as feature...', function () { self.editFeature(null); }, off]];
  };

  // ---------------------------------------------------------------- mount
  root.SeqView = {
    mount: function (el, opts) { var v = new root.SeqViewClass(el, opts); return v; }
  };
})(typeof window !== 'undefined' ? window : globalThis);
/* SangeRly sequence viewer, part 6: pictures (PNG, JPG, SVG) and the right-click menu of the map */
(function (root) {
  'use strict';
  var C = root.SeqViewCore, P = root.SeqViewClass.prototype, SVGNS = 'http://www.w3.org/2000/svg';

  // a very small 2D-context look-alike that writes SVG: lets the Sequence view be drawn by the same code as on the screen
  function SvgCtx(W, H, measure) {
    this.W = W; this.H = H; this.out = []; this.path = []; this._m = measure; this._font = '10px sans-serif';
    this.fillStyle = '#000'; this.strokeStyle = '#000'; this.lineWidth = 1; this.textAlign = 'left'; this.textBaseline = 'alphabetic'; this.globalAlpha = 1;
  }
  Object.defineProperty(SvgCtx.prototype, 'font', { get: function () { return this._font; }, set: function (v) { this._font = v; this._m.font = v; } });
  function colorAttr(attr, c) {
    var m = /^rgba?\(\s*([\d.]+)\s*,\s*([\d.]+)\s*,\s*([\d.]+)\s*(?:,\s*([\d.]+)\s*)?\)$/.exec(String(c));
    if (m) return attr + '="rgb(' + Math.round(+m[1]) + ',' + Math.round(+m[2]) + ',' + Math.round(+m[3]) + ')"' + (m[4] !== undefined ? ' ' + attr + '-opacity="' + m[4] + '"' : '');
    return attr + '="' + C.esc(c) + '"';
  }
  var f2 = function (x) { return (Math.round(x * 100) / 100); };
  SvgCtx.prototype.setTransform = SvgCtx.prototype.clearRect = SvgCtx.prototype.save = SvgCtx.prototype.restore = function () {};
  SvgCtx.prototype.measureText = function (t) { return this._m.measureText(t); };
  SvgCtx.prototype.fillRect = function (x, y, w, h) { this.out.push('<rect x="' + f2(x) + '" y="' + f2(y) + '" width="' + f2(w) + '" height="' + f2(h) + '" ' + colorAttr('fill', this.fillStyle) + '/>'); };
  SvgCtx.prototype.beginPath = function () { this.path = []; };
  SvgCtx.prototype.moveTo = function (x, y) { this.path.push('M' + f2(x) + ' ' + f2(y)); };
  SvgCtx.prototype.lineTo = function (x, y) { this.path.push('L' + f2(x) + ' ' + f2(y)); };
  SvgCtx.prototype.closePath = function () { this.path.push('Z'); };
  SvgCtx.prototype.fill = function () { if (this.path.length) this.out.push('<path d="' + this.path.join('') + '" ' + colorAttr('fill', this.fillStyle) + '/>'); };
  SvgCtx.prototype.stroke = function () { if (this.path.length) this.out.push('<path d="' + this.path.join('') + '" fill="none" ' + colorAttr('stroke', this.strokeStyle) + ' stroke-width="' + this.lineWidth + '"/>'); };
  SvgCtx.prototype.fillText = function (t, x, y) {
    var m = /(bold|600|700)?\s*(\d+(?:\.\d+)?)px\s+(.+)$/.exec(this._font) || [0, '', '11', 'sans-serif'];
    var anchor = this.textAlign === 'center' ? 'middle' : (this.textAlign === 'right' || this.textAlign === 'end' ? 'end' : 'start');
    this.out.push('<text x="' + f2(x) + '" y="' + f2(y) + '" font-size="' + m[2] + '" font-family="' + C.esc(m[3].replace(/"/g, "'")) + '"' + (m[1] ? ' font-weight="bold"' : '') + ' text-anchor="' + anchor + '" ' + colorAttr('fill', this.fillStyle) + '>' + C.esc(t) + '</text>');
  };
  SvgCtx.prototype.toString = function () {
    return '<svg xmlns="' + SVGNS + '" width="' + this.W + '" height="' + this.H + '" viewBox="0 0 ' + this.W + ' ' + this.H + '"><rect width="100%" height="100%" fill="#ffffff"/>' + this.out.join('') + '</svg>';
  };

  P.imageItems = function () {
    var self = this, v = this.cfg.view, items = ['-'];
    var mk = function (what, label) { [['png', 'PNG image'], ['jpg', 'JPG image'], ['svg', 'SVG (vector)']].forEach(function (k) { items.push([label + ' as ' + k[1], function () { self.exportImage(what, k[0]); }]); }); };
    if (v === 'seq') mk('seq', 'Sequence'); else if (v === 'split') { mk('map', 'Map'); mk('seq', 'Sequence'); } else mk('map', 'Map');
    return items;
  };
  P.saveCanvas = function (cv, kind, base) {
    var self = this, jpg = kind === 'jpg';
    cv.toBlob(function (b) {
      if (!b) { self.notify('The browser could not make the picture (too large?). Try SVG.', 'error'); return; }
      var name = base + (jpg ? '.jpg' : '.png'); C.download(name, b, b.type); self.notify('Saved ' + name + '.');
    }, jpg ? 'image/jpeg' : 'image/png', 0.94);
  };
  P.exportImage = function (what, kind) {
    var d = this.doc, self = this; if (!d) return;
    var base = this.fileBase() + (what === 'seq' ? '_sequence' : '_map');
    try {
      if (what === 'seq') {
        var W = Math.max(760, this.el.seqWrap.clientWidth || 900), lay = this.layoutSeq(W), H = Math.ceil(lay.total);
        if (kind === 'svg') {
          var sv = new SvgCtx(W, H, document.createElement('canvas').getContext('2d'));
          this.paintSeq(sv, lay, W, H, 0, { clean: true });
          C.download(base + '.svg', sv.toString(), 'image/svg+xml'); this.notify('Saved ' + base + '.svg.'); return;
        }
        var sc = Math.min(2, 16000 / H);
        if (sc < 0.5) { this.notify('This sequence is too long for one picture. Use SVG instead.', 'warn'); return; }
        var cv = document.createElement('canvas'); cv.width = Math.round(W * sc); cv.height = Math.round(H * sc);
        var ctx = cv.getContext('2d'); ctx.setTransform(sc, 0, 0, sc, 0, 0); ctx.fillStyle = '#fff'; ctx.fillRect(0, 0, W, H);
        this.paintSeq(ctx, lay, W, H, 0, { clean: true });
        this.saveCanvas(cv, kind, base); return;
      }
      var circ = d._mapMode === 'circular' || this.cfg.view === 'split';
      var size = circ ? { W: 1100, H: 860, mode: 'circular' } : { W: 1500, H: 700, mode: 'linear' };
      this._exp = true; try { this.drawMap(size); } finally { this._exp = false; }
      var svg = this._svg, H2 = Math.ceil(+svg.getAttribute('height') || size.H), clone = svg.cloneNode(true);
      clone.setAttribute('xmlns', SVGNS); clone.setAttribute('width', size.W); clone.setAttribute('height', H2); clone.setAttribute('viewBox', '0 0 ' + size.W + ' ' + H2);
      clone.setAttribute('font-family', 'Segoe UI, Arial, sans-serif');
      var bg = document.createElementNS(SVGNS, 'rect'); bg.setAttribute('width', size.W); bg.setAttribute('height', H2); bg.setAttribute('fill', '#ffffff'); clone.insertBefore(bg, clone.firstChild);
      var str = new XMLSerializer().serializeToString(clone);
      this.invalidate();                                       // the screen goes back to its own size
      if (kind === 'svg') { C.download(base + '.svg', str, 'image/svg+xml'); this.notify('Saved ' + base + '.svg.'); return; }
      var url = URL.createObjectURL(new Blob([str], { type: 'image/svg+xml;charset=utf-8' })), img = new Image();
      img.onload = function () {
        var k = 2, cv2 = document.createElement('canvas'); cv2.width = size.W * k; cv2.height = H2 * k;
        var c2 = cv2.getContext('2d'); c2.fillStyle = '#fff'; c2.fillRect(0, 0, cv2.width, cv2.height); c2.drawImage(img, 0, 0, cv2.width, cv2.height);
        URL.revokeObjectURL(url); self.saveCanvas(cv2, kind, base);
      };
      img.onerror = function () { URL.revokeObjectURL(url); self.notify('The browser could not turn the map into a picture. Try SVG.', 'error'); };
      img.src = url;
    } catch (e) { this._exp = false; this.notify('Could not make the picture: ' + e.message, 'error'); }
  };

  // right click on the map: edit / delete what is under the mouse, copy, and set the selection as primer, probe or feature
  var oldInit = P.initMapEvents;
  P.initMapEvents = function () {
    oldInit.call(this);
    var self = this;
    this.el.mapBox.addEventListener('dblclick', function (e) {
      if (self.doc && e.target.closest && e.target.closest('[data-maplabel]')) { e.preventDefault(); e.stopPropagation(); self.mapLabelDlg(); }
    }, true);
    this.el.mapBox.addEventListener('contextmenu', function (e) {
      if (!self.doc) return; e.preventDefault(); self.host.focus({ preventScroll: true });
      if (e.target.closest && e.target.closest('[data-maplabel]')) {
        return self.menu({ getBoundingClientRect: function () { return { left: e.clientX, bottom: e.clientY, top: e.clientY, right: e.clientX, width: 0, height: 0 }; } },
          [['Edit Map Label and Alias...', function () { self.mapLabelDlg(); }], ['Copy Map Label', function () { var t = C.mapLabel(self.doc);
            if (navigator.clipboard) navigator.clipboard.writeText(t).then(function () { self.notify('Copied: ' + t); }, function () { self.fallbackCopy(t); }); else self.fallbackCopy(t); }]]);
      }
      var u = self.doc._ui, t = e.target.closest && e.target.closest('[data-f],[data-p]'), items = [];
      if (t && t.hasAttribute('data-f')) { var f = self.doc.features[+t.getAttribute('data-f')]; self.selectFeature(f); Array.prototype.push.apply(items, self.featureMenu(f)); }
      else if (t && t.hasAttribute('data-p')) { var q = self.doc.primers[+t.getAttribute('data-p')]; u.anchor = q.start - 1; self.setSel(q.start - 1, q.end); items.push(['Edit "' + q.name + '"...', function () { self.editPrimer(q); }], ['Delete ' + (q.probe ? 'probe' : 'primer'), function () { self.deletePrimer(q); }], '-'); }
      else if (u.sel.a === u.sel.b) { var p0 = self.posFromMap(e); if (p0 !== null) self.setSel(p0, p0); }
      var has = u.sel.b > u.sel.a;
      items.push(['Copy', function () { self.doCopy(false); }, !has], ['Copy reverse complement', function () { self.doCopy(false, 'rc'); }, !has], '-');
      Array.prototype.push.apply(items, self.oligoItems(!has));
      self.menu({ getBoundingClientRect: function () { return { left: e.clientX, bottom: e.clientY, top: e.clientY, right: e.clientX, width: 0, height: 0 }; } }, items);
    });
  };
})(typeof window !== 'undefined' ? window : globalThis);
