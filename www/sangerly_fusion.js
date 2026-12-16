/* SangeRly: fusion-gene annotation of Sanger reads.
 * Two reference transcripts (GenBank / SnapGene, with exon features) + one or more reads (FASTA, .seq, .ab1, GenBank, SnapGene).
 * Each read is aligned (local alignment, both strands) to both references; the two parts, the breakpoint
 * (microhomology or inserted bases), the numbered exons, r./c. positions and the reading frame are written
 * as features of the read, which opens in the SnapGene-like viewer and can be saved as GenBank or SnapGene. */
(function (root) {
  'use strict';
  var SG = root.SeqIO;
  var COL = { g1: '#f7a21b', g2: '#3b6df2', exon: '#a6acb3', intron: '#b9c7e6', bp: '#e02020' };

  // ------------------------------------------------------------ input files
  function abifBases(u8) {                       // base calls of an .ab1 file (PBAS 2, else PBAS 1)
    var dv = new DataView(u8.buffer, u8.byteOffset, u8.byteLength);
    if (String.fromCharCode(u8[0], u8[1], u8[2], u8[3]) !== 'ABIF') return null;
    var n = dv.getInt32(18), off = dv.getInt32(26), best = null;
    for (var i = 0; i < n; i++) {
      var e = off + i * 28, tag = String.fromCharCode(u8[e], u8[e + 1], u8[e + 2], u8[e + 3]), num = dv.getInt32(e + 4);
      if (tag !== 'PBAS') continue;
      var size = dv.getInt32(e + 16), doff = size <= 4 ? e + 20 : dv.getInt32(e + 20);
      var s = String.fromCharCode.apply(null, u8.subarray(doff, doff + size));
      if (num === 2 || !best) best = s;
    }
    return best;
  }
  function readDocs(u8, name) {
    if (false && u8.length > 4 && String.fromCharCode(u8[0], u8[1], u8[2], u8[3]) === 'ABIF') {
      var b = abifBases(u8); if (!b) throw new Error(name + ': no base calls found in this .ab1 file.');
      return SG.parseFasta('>' + name.replace(/\.[^.]+$/, '') + '\n' + b);
    }
    var k = SG.guess(u8, name);
    if (k === 'unknown') {                      // plain .seq / .txt
      var t = new TextDecoder().decode(u8).replace(/[^A-Za-z]/g, '');
      if (!t) throw new Error(name + ': no sequence found.');
      return SG.parseFasta('>' + name.replace(/\.[^.]+$/, '') + '\n' + t);
    }
    var d = SG.parseAny(u8, name);
    if (k !== 'fasta' && d.length === 1) d[0].name = d[0].name || name.replace(/\.[^.]+$/, '');
    return d;
  }
  function qv(f, k) { return SG.qv ? SG.qv(f, k) : ''; }
  function geneName(doc) {
    var g = doc.features.filter(function (f) { return f.type === 'gene' || f.type === 'CDS' || f.type === 'exon'; });
    for (var i = 0; i < g.length; i++) { var v = qv(g[i], 'gene'); if (v) return v; }
    return (doc.name || 'gene').replace(/[_\s].*$/, '');
  }
  // numbered exons of a reference: /number if present, else 1..n in transcript order.
  // A genomic record (NC_ / NG_) has mRNA features but no exon features: the exons are then the segments of the chosen mRNA join(),
  // the introns are the gaps between them (numbered in transcript order), and the breakpoint can be placed in an intron.
  function regionInfo(doc) {
    var M = doc.meta || {}, m = /REGION:\s*(complement\()?(\d+)\.\.(\d+)/i.exec(M.accession || ''), c = /chromosome\s+(\w+)/i.exec(M.definition || ''), a = /(GRCh\d+|T2T-CHM13\w*|hg\d+)/i.exec(M.definition || '');
    return m ? { a: +m[2], b: +m[3], rev: !!m[1], chr: c ? c[1] : '', asm: a ? a[1] : '' } : null;
  }
  function refInfo(doc, txIdx) {
    var ex = doc.features.filter(function (f) { return f.type === 'exon' && f.segs && f.segs.length && !SG.isAutoFeature(f); }).map(function (f) {
      return { s: f.segs[0].s, e: f.segs[f.segs.length - 1].e, c: f.dir === 2, num: parseInt(qv(f, 'number'), 10) || 0, f: f };
    });
    var synth = false, txs = [], tIdx = 0, gname = '';
    if (!ex.length) {
      txs = doc.features.filter(function (f) { return f.type === 'mRNA' && f.segs && f.segs.length; });
      if (txs.length) {
        var bs = -1;
        txs.forEach(function (f, i) { var sc = (/transcript variant 1\b/.test(qv(f, 'product')) ? 2e9 : 0) + (/^NM_/.test(qv(f, 'transcript_id')) ? 1e9 : 0) + f.segs.length * 1e6 + (f.segs[f.segs.length - 1].e - f.segs[0].s); if (sc > bs) { bs = sc; tIdx = i; } });
        if (txIdx !== undefined && txIdx !== null && txs[txIdx]) tIdx = txIdx;
        var tf = txs[tIdx], mn = tf.dir === 2; gname = qv(tf, 'gene');
        ex = tf.segs.map(function (sg) { return { s: Math.min(sg.s, sg.e), e: Math.max(sg.s, sg.e), c: mn, num: 0, f: null }; });
        synth = true;
      }
    }
    var minus = !!(ex.length && ex.every(function (x) { return x.c; }));
    ex.sort(function (a, b) { return minus ? b.s - a.s : a.s - b.s; });
    ex.forEach(function (x, i) { if (!x.num) x.num = i + 1; });
    var introns = [];
    if (synth) for (var i = 0; i + 1 < ex.length; i++) {
      var a = ex[i], b = ex[i + 1], lo = minus ? b.e + 1 : a.e + 1, hi = minus ? a.s - 1 : b.s - 1;
      if (hi >= lo) introns.push({ s: lo, e: hi, num: a.num, prev: a, next: b });
    }
    var cds = synth ? null : doc.features.filter(function (f) { return f.type === 'CDS' && f.segs && f.segs.length; })[0];
    return { doc: doc, name: gname || geneName(doc), seq: doc.seq.toUpperCase(), exons: ex, cds: cds ? cds.segs[0].s : 0, cdsE: cds ? cds.segs[cds.segs.length - 1].e : 0, acc: doc.meta && (doc.meta.version || doc.meta.accession) || doc.name,
      genomic: synth, introns: introns, minus: minus, region: synth ? regionInfo(doc) : null, txIdx: tIdx,
      txs: txs.map(function (f) { return (qv(f, 'transcript_id') || 'mRNA') + (qv(f, 'product') ? ' ' + qv(f, 'product') : '') + ' (' + f.segs.length + ' exons)'; }) };
  }
  function numberRefExons(doc, txIdx) {          // copy of the reference with "GENE exon N" labels and /number (genomic record: exon and intron features are added)
    var r = refInfo(doc, txIdx), g = r.name, d = JSON.parse(JSON.stringify(doc, function (k, v) { return k === '_ui' ? undefined : v; }));
    if (r.genomic) {
      d.features = d.features.filter(function (f) { return !SG.isAutoFeature(f); });          // numbered by the Open viewer: made again here from the chosen transcript
      var mkf = function (type, x, what, col) { return { type: type, name: g + ' ' + what + ' ' + x.num, dir: 1, segs: [{ s: x.s, e: x.e, c: false }], q: [['label', g + ' ' + what + ' ' + x.num], ['gene', g], ['number', String(x.num)]], color: col, visible: true }; };
      r.exons.forEach(function (x) { d.features.push(mkf('exon', x, 'exon', COL.exon)); });
      r.introns.forEach(function (x) { d.features.push(mkf('intron', x, 'intron', COL.intron)); });
      return d;
    }
    var byKey = {}; r.exons.forEach(function (x) { byKey[x.s + '-' + x.e] = x.num; });
    d.features.forEach(function (f) {
      if (f.type !== 'exon' || !f.segs) return; var n = byKey[f.segs[0].s + '-' + f.segs[f.segs.length - 1].e]; if (!n) return;
      f.q = f.q.filter(function (kv) { return kv[0] !== 'label' && kv[0] !== 'number'; });
      f.q.unshift(['label', g + ' exon ' + n]); f.q.push(['number', String(n)]); f.name = g + ' exon ' + n;
    });
    return d;
  }

  // ------------------------------------------------------------ alignment
  function kmerHits(q, r, k) {             // positions of r that share a k-mer with q
    var set = {}, hits = [];
    for (var i = 0; i + k <= q.length; i++) { var w = q.substr(i, k); if (w.indexOf('N') < 0) set[w] = 1; }
    for (var j = 0; j + k <= r.length; j++) if (set[r.substr(j, k)]) hits.push(j);
    return hits;
  }
  function sw(q, r, r0) {                  // Smith-Waterman with affine gaps (Gotoh): a long insertion stays one gap
    var n = q.length, m = r.length, MA = 2, MI = -3, GO = 8, GE = 1, W = m + 1, NEG = -1e9;
    var Hp = new Int32Array(W), Hc = new Int32Array(W), Ep = new Int32Array(W), Ec = new Int32Array(W), Fp = new Int32Array(W), Fc = new Int32Array(W);
    var D = new Uint8Array((n + 1) * W), best = 0, bi = 0, bj = 0;   // bits 0-1: H from 0 stop 1 diag 2 E 3 F; bit 2: E extends; bit 3: F extends
    for (var j0 = 0; j0 <= m; j0++) { Ep[j0] = NEG; Fp[j0] = NEG; }
    for (var i = 1; i <= n; i++) {
      var qc = q.charCodeAt(i - 1); Hc[0] = 0; Ec[0] = NEG; Fc[0] = NEG;
      for (var j = 1; j <= m; j++) {
        var rcd = r.charCodeAt(j - 1), sc = (qc === 78 || rcd === 78) ? 0 : (qc === rcd ? MA : MI), bits = 0;
        var eo = Hc[j - 1] - GO, ee = Ec[j - 1] - GE, e = eo >= ee ? eo : ee; if (ee > eo) bits |= 4;      // gap in the read (ref base skipped)
        var fo = Hp[j] - GO, fe = Fp[j] - GE, f = fo >= fe ? fo : fe; if (fe > fo) bits |= 8;            // gap in the ref (read base inserted)
        var dg = Hp[j - 1] + sc, h = 0, src = 0;
        if (dg > h) { h = dg; src = 1; } if (e > h) { h = e; src = 2; } if (f > h) { h = f; src = 3; }
        Hc[j] = h; Ec[j] = e; Fc[j] = f; D[i * W + j] = bits | src;
        if (h > best) { best = h; bi = i; bj = j; }
      }
      var t = Hp; Hp = Hc; Hc = t; t = Ep; Ep = Ec; Ec = t; t = Fp; Fp = Fc; Fc = t;
    }
    var qp = [], rp = [], i2 = bi, j2 = bj, mm = 0, gaps = 0, cols = 0, st = 0, ins = [];
    while (i2 > 0 && j2 > 0) {
      var dd = D[i2 * W + j2];
      if (st === 0) { var src2 = dd & 3; if (!src2) break; if (src2 === 1) { cols++; qp.push(i2 - 1); rp.push(j2 - 1 + r0); if (q.charCodeAt(i2 - 1) !== r.charCodeAt(j2 - 1)) mm++; i2--; j2--; continue; } st = src2; }
      if (st === 2) { cols++; gaps++; var ext = dd & 4; j2--; if (!ext) st = 0; continue; }
      if (st === 3) { cols++; gaps++; var ext2 = dd & 8; i2--; if (!ext2) st = 0; continue; }
    }
    qp.reverse(); rp.reverse();
    if (!qp.length) return null;
    for (var k = 1; k < qp.length; k++) { var gq = qp[k] - qp[k - 1] - 1, gr = rp[k] - rp[k - 1] - 1;
      if (gq >= 10 && gq > gr) ins.push({ qa: qp[k - 1] + 1, qb: qp[k] - 1, r: rp[k - 1] + 1, n: gq - gr });
      if (gr >= 10 && gr > gq) ins.push({ qa: qp[k - 1], qb: qp[k - 1], r: rp[k - 1] + 1, n: -(gr - gq), rb: rp[k] }); }
    return { score: best, qs: qp[0], qe: qp[qp.length - 1], rs: rp[0], re: rp[rp.length - 1], qp: qp, rp: rp, ident: cols ? 100 * (cols - mm - gaps) / cols : 0, indels: ins };
  }
  function alignTo(q, ref) {               // best local alignment of q on ref (k-mer window first)
    var h = kmerHits(q, ref.seq, 11); if (h.length < 2) return null;
    // densest window of hits (the part of the reference this read comes from)
    h.sort(function (a, b) { return a - b; }); var span = q.length + 60, bi = 0, bc = 0;
    for (var i = 0, j = 0; i < h.length; i++) { while (h[i] - h[j] > span) j++; if (i - j + 1 > bc) { bc = i - j + 1; bi = j; } }
    var a = Math.max(0, h[bi] - 60), b = Math.min(ref.seq.length, h[bi] + span + 60);
    var al = sw(q, ref.seq.slice(a, b), a); if (al) al.hits = bc; return al;
  }

  // A gene can contribute several blocks of one read when exons are skipped (BCR exon 3 followed by exon 13, a deletion ...). The best local alignment
  // finds one block per gene; here the parts of the read that neither gene explains are searched again, and the blocks that continue a gene in the
  // transcript order (reference positions increasing) are joined to that gene's alignment, with the skipped reference stretch as a gap.
  function mergeAls(bl) {
    bl = bl.slice().sort(function (a, b) { return a.qs - b.qs; });
    var qp = [], rp = [], score = 0, wid = 0, tot = 0, ins = [];
    bl.forEach(function (b) { qp = qp.concat(b.qp); rp = rp.concat(b.rp); score += b.score; wid += b.ident * b.qp.length; tot += b.qp.length; });
    for (var k = 1; k < qp.length; k++) { var gq = qp[k] - qp[k - 1] - 1, gr = rp[k] - rp[k - 1] - 1;
      if (gq >= 10 && gq > gr) ins.push({ qa: qp[k - 1] + 1, qb: qp[k] - 1, r: rp[k - 1] + 1, n: gq - gr });
      if (gr >= 10 && gr > gq) ins.push({ qa: qp[k - 1], qb: qp[k - 1], r: rp[k - 1] + 1, n: -(gr - gq), rb: rp[k] }); }
    return { score: score, qs: qp[0], qe: qp[qp.length - 1], rs: rp[0], re: rp[rp.length - 1], qp: qp, rp: rp, ident: tot ? wid / tot : 0, indels: ins, hits: bl[0].hits, blocks: bl.length };
  }
  function extendBlocks(q, A, B, R1, R2) {
    var items = [], found = { A: [], B: [] };
    if (A) items.push({ k: 'A', al: A, ref: R1 }); if (B) items.push({ k: 'B', al: B, ref: R2 });
    if (!items.length) return { A: A, B: B };
    items.sort(function (x, y) { return x.al.qs - y.al.qs; });
    var search = function (ga, gb, cands, depth) {
      if (gb - ga + 1 < 20 || gb - ga + 1 > 4000 || depth > 6 || !cands.length) return;
      var sl = q.slice(ga, gb + 1), best = null;
      cands.forEach(function (c) {
        var al = alignTo(sl, c.ref); if (!al || al.qp.length < 20 || al.score < 40 || al.ident < 90) return;
        if (al.rs <= c.lo || al.re >= c.hi) return;                 // must continue the gene in transcript order
        if (!best || al.score > best.al.score) best = { k: c.k, al: al };
      });
      if (!best) return;
      var al = best.al; al.qp = al.qp.map(function (v) { return v + ga; }); al.qs += ga; al.qe += ga;
      al.indels = (al.indels || []).map(function (d) { var o = {}; for (var kk in d) o[kk] = d[kk]; o.qa += ga; o.qb += ga; return o; });
      found[best.k].push(al);
      var upd = function (side) { return cands.map(function (c) { if (c.k !== best.k) return c; var o = { k: c.k, ref: c.ref, lo: c.lo, hi: c.hi }; if (side === 'L') o.hi = Math.min(o.hi, al.rs); else o.lo = Math.max(o.lo, al.re); return o; }); };
      search(ga, al.qs - 1, upd('L'), depth + 1); search(al.qe + 1, gb, upd('R'), depth + 1);
    };
    var first = items[0], last = items[items.length - 1];
    search(0, first.al.qs - 1, [{ k: first.k, ref: first.ref, lo: -1, hi: first.al.rs }], 0);                                           // before the first part
    if (items.length === 2 && items[1].al.qs > items[0].al.qe + 1)                                                                          // between the two parts
      search(items[0].al.qe + 1, items[1].al.qs - 1, [{ k: items[0].k, ref: items[0].ref, lo: items[0].al.re, hi: Infinity }, { k: items[1].k, ref: items[1].ref, lo: -1, hi: items[1].al.rs }], 0);
    search(last.al.qe + 1, q.length - 1, [{ k: last.k, ref: last.ref, lo: last.al.re, hi: Infinity }], 0);                                  // after the last part
    return { A: found.A.length && A ? mergeAls([A].concat(found.A)) : A, B: found.B.length && B ? mergeAls([B].concat(found.B)) : B };
  }
  function rangeStr(nums) {               // [1,2,3,13] -> "1-3, 13"
    var a = nums.slice().sort(function (x, y) { return x - y; }).filter(function (v, i, o) { return !i || v !== o[i - 1]; }), out = [], i = 0;
    while (i < a.length) { var j = i; while (j + 1 < a.length && a[j + 1] === a[j] + 1) j++; out.push(j > i ? a[i] + '-' + a[j] : String(a[i])); i = j + 1; }
    return out.join(', ');
  }
  function splice(seq, a, b, ranges) {    // seq[a..b] without the (absolute, inclusive) ranges; segs map the new offsets back to reference positions
    var cuts = ranges.filter(function (r) { return r[1] >= a && r[0] <= b; }).sort(function (x, y) { return x[0] - y[0]; }), out = '', segs = [], pos = a;
    cuts.forEach(function (r) { var e = Math.min(r[0] - 1, b); if (e >= pos) { segs.push({ o: out.length, r: pos, n: e - pos + 1 }); out += seq.slice(pos, e + 1); } pos = Math.max(pos, r[1] + 1); });
    if (pos <= b) { segs.push({ o: out.length, r: pos, n: b - pos + 1 }); out += seq.slice(pos, b + 1); }
    return { seq: out, segs: segs };
  }
  function segIdx(sp, refPos) { for (var i = 0; i < sp.segs.length; i++) { var g = sp.segs[i]; if (refPos >= g.r && refPos < g.r + g.n) return g.o + refPos - g.r; } return undefined; }
  function segRef(sp, idx) { for (var i = 0; i < sp.segs.length; i++) { var g = sp.segs[i]; if (idx >= g.o && idx < g.o + g.n) return g.r + idx - g.o; } return undefined; }

  // ------------------------------------------------------------ fusion of one read
  function exonAt(ref, p) { for (var i = 0; i < ref.exons.length; i++) { var x = ref.exons[i]; if (p + 1 >= x.s && p + 1 <= x.e) return x; } return null; }
  function intronAt(ref, p) { if (!ref.introns) return null; for (var i = 0; i < ref.introns.length; i++) { var x = ref.introns[i]; if (p + 1 >= x.s && p + 1 <= x.e) return x; } return null; }
  function fmtN(n) { return Math.round(n).toLocaleString('en-US'); }
  function chrPos(R, p1) { var g = R.region; return g ? (g.rev ? g.b - (p1 - 1) : g.a + p1 - 1) : null; }
  function chrStr(R, p0) { var c = chrPos(R, p0 + 1); return c === null ? '' : 'chr' + (R.region.chr || '?') + ':' + fmtN(c) + (R.region.asm ? ' ' + R.region.asm : ''); }
  function locLabel(R, p, x) {
    if (x) return 'exon ' + x.num;
    if (!R.genomic) return 'intron/UTR';
    var i = p === undefined ? null : intronAt(R, p); return i ? 'intron ' + i.num : 'outside the transcript (flanking region or UTR)';
  }
  // where a position of a genomic reference lies: exon n, or intron n with the distance (nt) from the end of the exon before and to the start of the exon after
  function gdesc(R, p) {
    var q = p + 1, x = exonAt(R, p), o = { p: p, q: q, chr: chrStr(R, p), label: '', a: null, b: null, len: null, num: null, kind: 'out' };
    if (x) { o.kind = 'exon'; o.num = x.num; o.label = 'exon ' + x.num; o.a = R.minus ? x.e - q + 1 : q - x.s + 1; o.len = x.e - x.s + 1; }
    else {
      var i = intronAt(R, p);
      if (i) { o.kind = 'intron'; o.num = i.num; o.label = 'intron ' + i.num; o.a = R.minus ? i.prev.s - q : q - i.prev.e; o.b = R.minus ? q - i.next.e : i.next.s - q; o.len = i.e - i.s + 1; }
      else o.label = 'outside the transcript (flanking region or UTR)';
    }
    o.txt = R.name + ' ' + o.label + ' r.' + fmtN(q) + (o.chr ? ' (' + o.chr + ')' : '') +
      (o.kind === 'intron' ? ', +' + fmtN(o.a) + ' nt after exon ' + o.num + ' and -' + fmtN(o.b) + ' nt before exon ' + (o.num + 1) + ' (intron of ' + fmtN(o.len) + ' nt)' :
        o.kind === 'exon' ? ', nt ' + fmtN(o.a) + ' of ' + fmtN(o.len) + ' of the exon' : '');
    return o;
  }
  function annotate(doc, R1, R2, minScore) {
    var q0 = doc.seq.toUpperCase().replace(/U/g, 'T'), q1 = SG.revcomp(q0), res = { name: doc.name, ok: false, hasChrom: !!doc._chrom };
    var cand = [q0, q1].map(function (q) { return { q: q, a1: alignTo(q, R1), a2: alignTo(q, R2) }; });
    var sc = function (c) { return (c.a1 ? c.a1.score : 0) + (c.a2 ? c.a2.score : 0); };
    var c = sc(cand[1]) > sc(cand[0]) ? cand[1] : cand[0], flipped = c === cand[1], q = c.q;
    res.orient = flipped ? 'reverse complement' : 'as read';
    var A = c.a1 && c.a1.score >= minScore ? c.a1 : null, B = c.a2 && c.a2.score >= minScore ? c.a2 : null;
    if (!A && !B) { res.msg = 'Neither gene was found in this read.'; return res; }
    var ext = extendBlocks(q, A, B, R1, R2); A = ext.A; B = ext.B;
    var out = JSON.parse(JSON.stringify(doc, function (k, v) { return k === '_ui' || k === '_chrom' ? undefined : v; }));
    if (flipped) {                         // the read is written in the sense orientation of the transcripts
      var L = q.length;
      out.features.forEach(function (f) { f.segs = f.segs.map(function (s) { return { s: L - s.e + 1, e: L - s.s + 1, c: !s.c }; }).reverse(); f.dir = f.dir === 1 ? 2 : f.dir === 2 ? 1 : f.dir; });
      out.primers.forEach(function (p) { if (p.start) { var s0 = p.start; p.start = L - p.end + 1; p.end = L - s0 + 1; p.strand = p.strand === -1 ? 1 : -1; } });
    }
    out.seq = q; out.type = 'DNA'; out._ui = undefined;
    var parts = [];
    if (A) parts.push({ al: A, ref: R1, key: 'g1' }); if (B) parts.push({ al: B, ref: R2, key: 'g2' });
    parts.sort(function (x, y) { return x.al.qs - y.al.qs; });
    var j1 = null, j2 = null, mh = '', ins = '';
    if (parts.length === 2) {
      var F = parts[0], S = parts[1], mf = {}, ms = {};
      F.al.qp.forEach(function (p, i) { mf[p] = F.al.rp[i]; }); S.al.qp.forEach(function (p, i) { ms[p] = S.al.rp[i]; });
      if (S.al.qs <= F.al.qe + 1) {      // overlap: the split j (first base of the 3' part) with the fewest mismatches
        var lo = S.al.qs, hi = F.al.qe + 1, costs = [];
        for (var j = lo; j <= hi; j++) {
          var cst = 0;
          for (var p = lo; p < j; p++) cst += (mf[p] === undefined || F.ref.seq.charAt(mf[p]) !== q.charAt(p)) ? 1 : 0;
          for (var p2 = j; p2 < hi; p2++) cst += (ms[p2] === undefined || S.ref.seq.charAt(ms[p2]) !== q.charAt(p2)) ? 1 : 0;
          costs.push(cst);
        }
        var mn = Math.min.apply(null, costs), first = costs.indexOf(mn), last = costs.lastIndexOf(mn);
        j1 = lo + first; j2 = lo + last;  // every split in [j1, j2] fits: q[j1..j2-1] is the microhomology
        mh = q.slice(j1, j2);
      } else { j1 = j2 = F.al.qe + 1; ins = q.slice(F.al.qe + 1, S.al.qs); }
      F.qa = F.al.qs; F.qb = j2 - 1; S.qa = j1; S.qb = S.al.qe;
      if (ins) { F.qb = F.al.qe; S.qa = S.al.qs; }
      F.map = mf; S.map = ms;
    } else { parts[0].qa = parts[0].al.qs; parts[0].qb = parts[0].al.qe; parts[0].map = {}; parts[0].al.qp.forEach(function (p, i) { parts[0].map[p] = parts[0].al.rp[i]; }); }
    // features
    var feats = [], mk = function (type, a, b, label, color, extra) {
      feats.push({ type: type, name: label, dir: 1, segs: [{ s: a + 1, e: b + 1, c: false }], q: [['label', label]].concat(extra || []), color: color, visible: true });
    };
    parts.forEach(function (P) {
      var g = P.ref.name, refPos = function (qpos) { return P.map[qpos]; };
      mk('misc_feature', P.qa, P.qb, g, COL[P.key], [['gene', g], ['note', 'matches ' + P.ref.acc + ' r.' + (refPos(P.qa) + 1) + '-' + (refPos(P.qb) + 1) + ' (' + P.al.ident.toFixed(1) + '% identity)']]);
      // query position of every reference position in this part
      (P.al.indels || []).forEach(function (d) {
        if (d.qa < P.qa || d.qb > P.qb) return;
        if (d.n > 0) mk('misc_feature', d.qa, d.qb, 'Not in ' + g + ' RefSeq (' + d.n + ' nt)', '#c8c8c8', [['note', d.n + ' nt of the read between r.' + d.r + ' and r.' + (d.r + 1) + ' of ' + P.ref.acc + ' are not in the RefSeq transcript (intron retention, alternative exon or clone difference)']]);
        else {
          var gone = P.ref.exons.filter(function (x) { return x.s - 1 >= d.r && x.e - 1 <= d.rb - 1; }).map(function (x) { return x.num; });
          if (gone.length) { P.skipped = (P.skipped || []).concat(gone); }
          mk('misc_feature', d.qa, d.qb, gone.length ? g + ' exon' + (gone.length > 1 ? 's ' : ' ') + rangeStr(gone) + ' skipped (' + (-d.n) + ' nt)' : g + ' r.' + (d.r + 1) + '-' + d.rb + ' missing (' + (-d.n) + ' nt)', '#c8c8c8',
            [['note', (-d.n) + ' nt of ' + P.ref.acc + ' (r.' + (d.r + 1) + '-' + d.rb + ') are missing from the read after this base' + (gone.length ? ': exon' + (gone.length > 1 ? 's ' : ' ') + rangeStr(gone) + ' skipped (alternative splicing or a deletion)' : '')]]);
        }
      });
      var r2q = {}; for (var p = P.qa; p <= P.qb; p++) if (P.map[p] !== undefined) r2q[P.map[p]] = p;
      var rA = refPos(P.qa), rB = refPos(P.qb); P.exs = [];
      P.ref.exons.forEach(function (x) {
        var a = Math.max(x.s - 1, rA), b = Math.min(x.e - 1, rB); if (a > b) return;
        while (a <= b && r2q[a] === undefined) a++; while (b >= a && r2q[b] === undefined) b--; if (a > b) return;
        var part = (a > x.s - 1 || b < x.e - 1) ? ' (part)' : '';
        mk('exon', r2q[a], r2q[b], g + ' exon ' + x.num, COL.exon, [['gene', g], ['number', String(x.num)], ['note', 'r.' + (a + 1) + '-' + (b + 1) + ' of exon ' + x.num + ' (' + x.s + '..' + x.e + ')' + part]]);
        P.exs.push(x.num);
      });
      if (P.ref.genomic) P.ref.introns.forEach(function (x) {
        var a = Math.max(x.s - 1, rA), b = Math.min(x.e - 1, rB); if (a > b) return;
        while (a <= b && r2q[a] === undefined) a++; while (b >= a && r2q[b] === undefined) b--; if (a > b) return;
        var part = (a > x.s - 1 || b < x.e - 1) ? ' (part)' : '';
        mk('intron', r2q[a], r2q[b], g + ' intron ' + x.num, COL.intron, [['gene', g], ['number', String(x.num)], ['note', 'r.' + (a + 1) + '-' + (b + 1) + ' of intron ' + x.num + ' (' + x.s + '..' + x.e + ', ' + (x.e - x.s + 1) + ' nt)' + part]]);
      });
    });
    // breakpoint and frame
    res.g1 = R1.name; res.g2 = R2.name; res.ident = parts.map(function (P) { return P.ref.name + ' ' + P.al.ident.toFixed(1) + '%'; }).join(', ');
    if (parts.length === 2) {
      var F2 = parts[0], S2 = parts[1], jb = j1;
      // The shared bases make several placements of the breakpoint equal. Choose the one that sits on exon boundaries (both sides = 2, one side = 1);
      // when several are equal, the 3'-most one (the HGVS rule for an ambiguous position).
      var placeAt = function (jj) {
        var a = F2.map[jj - 1], b = S2.map[jj], xa = a === undefined ? null : exonAt(F2.ref, a), xb = b === undefined ? null : exonAt(S2.ref, b);
        return { jj: jj, a: a, b: b, xa: xa, xb: xb, endF: !!(xa && a + 1 === xa.e), startS: !!(xb && b + 1 === xb.s) };
      }, bestSc = -1;
      if (!ins) for (var jj = j1; jj <= j2; jj++) { var pl = placeAt(jj), scj = (pl.endF ? 1 : 0) + (pl.startS ? 1 : 0); if (scj >= bestSc) { bestSc = scj; jb = jj; } }
      var lastF = ins ? F2.map[F2.al.qe] : F2.map[jb - 1], firstS = S2.map[ins ? S2.al.qs : jb];
      if (mh) mk('misc_feature', j1, j2 - 1, 'Microhomology ' + mh, COL.bp, [['note', 'microhomology ' + mh + ' (' + mh.length + ' nt): these bases fit both ' + F2.ref.name + ' and ' + S2.ref.name + '. The breakpoint lies somewhere inside them (the exact base cannot be told from the read).']]);
      else if (ins) mk('misc_feature', F2.al.qe + 1, S2.al.qs - 1, 'Insertion ' + ins.length + ' nt', COL.bp, [['note', 'bases that match neither gene: ' + ins]]);
      else mk('misc_feature', j1 - 1, j1, 'Breakpoint ' + F2.ref.name + '|' + S2.ref.name, COL.bp, [['note', 'last base of ' + F2.ref.name + ' and first base of ' + S2.ref.name]]);
      var xF = exonAt(F2.ref, lastF), xS = exonAt(S2.ref, firstS);
      var cpos = function (R, p) { return R.cds && p + 1 >= R.cds ? 'c.' + (p + 1 - R.cds + 1) : (R.cds ? 'c.-' + (R.cds - (p + 1)) : 'r.' + (p + 1)); };
      // the fusion transcript as the read has it: reference stretches that are absent from the read (skipped exons) are left out
      var gaps = function (P, lo, hi) { return (P.al.indels || []).filter(function (d) { return d.n < 0 && d.r >= lo && d.rb - 1 <= hi; }).map(function (d) { return [d.r, d.rb - 1]; }); };
      var missF = lastF !== undefined ? gaps(F2, 0, lastF) : [], missS = firstS !== undefined ? gaps(S2, firstS, S2.ref.seq.length) : [];
      var fp = lastF !== undefined ? splice(F2.ref.seq, 0, lastF, missF) : { seq: '', segs: [] }, sp = firstS !== undefined ? splice(S2.ref.seq, firstS, S2.ref.seq.length - 1, missS) : { seq: '', segs: [] };
      var cdF = F2.ref.cds ? F2.ref.cds - 1 - missF.filter(function (r) { return r[1] < F2.ref.cds - 1; }).reduce(function (a, r) { return a + r[1] - r[0] + 1; }, 0) : 0;
      var frame = '';
      if (F2.ref.cds && S2.ref.cds && lastF !== undefined && firstS !== undefined) {
        var ph1 = ((fp.seq.length - cdF + ins.length) % 3 + 3) % 3, ph2 = ((firstS + 1 - S2.ref.cds) % 3 + 3) % 3;
        frame = ph1 === ph2 ? 'in frame' : 'out of frame';
      }
      var endF = !!(xF && lastF + 1 === xF.e), startS = !!(xS && firstS + 1 === xS.s), atB = endF && startS;
      // the range of equal placements (only when bases are shared)
      var rangeTxt = '';
      if (!ins && mh) {
        var d1 = placeAt(j1), d2 = placeAt(j2), ds = function (d) { return F2.ref.name + ' ' + (d.xa ? 'exon ' + d.xa.num : 'UTR') + ' r.' + (d.a + 1) + ' :: ' + S2.ref.name + ' ' + (d.xb ? 'exon ' + d.xb.num : 'UTR') + ' r.' + (d.b + 1); };
        rangeTxt = 'from ' + ds(d1) + ' to ' + ds(d2);
      }
      res.ok = true; res.fusion = F2.ref.name + '::' + S2.ref.name;
      res.ex5 = locLabel(F2.ref, lastF, xF); res.ex3 = locLabel(S2.ref, firstS, xS);
      // exons that only touch the shared (microhomology) bases: they fit the bases but are not part of the fusion
      var nbF = [], nbS = [];
      for (var pp = j1; pp < j2; pp++) {
        var ea = exonAt(F2.ref, F2.map[pp]), eb = exonAt(S2.ref, S2.map[pp]);
        if (ea && (!xF || ea.num !== xF.num) && nbF.indexOf(ea.num) < 0) nbF.push(ea.num);
        if (eb && (!xS || eb.num !== xS.num) && nbS.indexOf(eb.num) < 0) nbS.push(eb.num);
      }
      var touch = nbF.map(function (n) { return F2.ref.name + ' exon ' + n; }).concat(nbS.map(function (n) { return S2.ref.name + ' exon ' + n; }));
      res.exon5p = F2.ref.name + ' ' + res.ex5; res.exon3p = S2.ref.name + ' ' + res.ex3; res.shared = mh; res.touch = touch.join(', ');
      var touchNames = [];
      feats.forEach(function (f) {
        if (f.type !== 'exon' || !mh) return;
        var g = qv(f, 'gene'), nm = qv(f, 'number'), sg = f.segs[0];
        if (!((g === F2.ref.name && nbF.indexOf(+nm) >= 0) || (g === S2.ref.name && nbS.indexOf(+nm) >= 0))) return;
        if (sg.s - 1 < j1 || sg.e - 1 > j2 - 1) return;
        var nl = g + ' exon ' + nm + ' (' + (sg.e - sg.s + 1) + ' nt, shared bases only)'; touchNames.push(g + ' exon ' + nm);
        f.name = nl; f.color = '#d5d9de'; f.q = f.q.map(function (kv) { return kv[0] === 'label' ? ['label', nl] : kv; });
        f.q.push(['note', 'Only the shared bases ' + mh + ' fit this exon. It is not part of the fusion: the fusion joins ' + res.exon5p + ' to ' + res.exon3p + '.']);
      });
      touch = touchNames; res.touch = touchNames.join(', ');     // only exons that lie wholly inside the shared bases (an exon that is also present elsewhere in the read is not listed)
      res.jpos = 'after base ' + (ins ? F2.al.qe + 1 : jb) + ' of the read';
      res.junction = mh ? 'microhomology ' + mh : (ins ? 'insertion ' + ins : 'clean (no shared base)');
      res.pos5 = F2.ref.genomic ? gdesc(F2.ref, lastF).txt : F2.ref.name + ' r.' + (lastF + 1) + ' (' + cpos(F2.ref, lastF) + ')';
      res.pos3 = S2.ref.genomic ? gdesc(S2.ref, firstS).txt : S2.ref.name + ' r.' + (firstS + 1) + ' (' + cpos(S2.ref, firstS) + ')';
      res.frame = frame; res.boundary = atB ? 'exon-exon junction' : (startS ? 'at the start of the 3\' exon' : (endF ? 'at the end of the 5\' exon' : 'inside an exon')); res.range = rangeTxt;
      res.gtext = ''; res.gpos5 = ''; res.gpos3 = ''; res.gint5 = ''; res.gint3 = ''; res.gm = null;
      if (F2.ref.genomic && S2.ref.genomic && lastF !== undefined && firstS !== undefined) {
        var gF = gdesc(F2.ref, lastF), gS = gdesc(S2.ref, firstS), gShort = function (g) { return g.kind === 'intron' ? g.label + ' (+' + fmtN(g.a) + ' / -' + fmtN(g.b) + ' nt)' : g.label; };
        res.gm = { F: { ref: F2.ref, p: lastF, key: F2.key, d: gF, x: xF }, S: { ref: S2.ref, p: firstS, key: S2.key, d: gS, x: xS } };
        res.gpos5 = gF.chr; res.gpos3 = gS.chr; res.gint5 = gShort(gF); res.gint3 = gShort(gS);
        if (!xF || !xS) {
          res.boundary = (!xF && !xS) ? 'intron-intron (genomic breakpoint)' : (!xF ? "intron of the 5' gene, exon of the 3' gene" : "exon of the 5' gene, intron of the 3' gene");
          res.gtext = F2.ref.name + ' ' + gF.label + ' is joined to ' + S2.ref.name + ' ' + gS.label + ' (genomic breakpoint: ' + gF.txt + ' :: ' + gS.txt + ').';
        }
      }
      var exNums = function (g) { var n = []; feats.forEach(function (f) { if (f.type === 'exon' && qv(f, 'gene') === g && !/shared bases only/.test(f.name)) n.push(+qv(f, 'number')); }); return n; };
      res.path5 = F2.ref.name + ' exons ' + rangeStr(exNums(F2.ref.name)); res.path3 = S2.ref.name + ' exons ' + rangeStr(exNums(S2.ref.name));
      res.skipped = [F2, S2].filter(function (P) { return P.skipped && P.skipped.length; }).map(function (P) { return P.ref.name + ' exon' + (P.skipped.length > 1 ? 's ' : ' ') + rangeStr(P.skipped); }).join('; ');
      res.sm = smBuild(F2, S2, q, jb, ins); res.sm.mh = (!ins && mh) ? mh : ''; res.sm.mhPre = (!ins && mh) ? jb - j1 : 0; res.isoform = res.sm.iso; res.amplicon = q.length; res.bases5 = res.sm.n5; res.bases3 = res.sm.n3; res.exons_absent = res.sm.absent; res.primer_cover = '';
      res.desc = res.fusion + ' ' + F2.ref.name + ' ' + res.ex5 + ' / ' + S2.ref.name + ' ' + res.ex3 + '; ' + res.pos5 + ' :: ' + res.pos3 + '; ' + res.junction + (frame ? '; ' + frame : '');
      res.explain = res.exon5p + ' is joined to ' + res.exon3p + (atB ? ' (exon-exon junction)' : (startS ? ' (at the start of ' + S2.ref.name + ' ' + res.ex3 + ')' : (endF ? ' (at the end of ' + F2.ref.name + ' ' + res.ex5 + ')' : ' (the junction lies inside an exon)'))) + '.' +
        ' Exons present in the read: ' + res.path5 + ' :: ' + res.path3 + '.' +
        (res.skipped ? ' Absent from the read (exon skipping or a deletion): ' + res.skipped + '.' : '') +
        (mh ? ' The shared bases ' + mh + ' fit both genes, so the breakpoint can be placed ' + (rangeTxt ? rangeTxt : (mh.length > 1 ? 'a few bases earlier or later' : 'one base earlier or later')) + ' without changing the read. The reported position is ' + (bestSc >= 1 ? 'the one on an exon boundary (3\'-most if several)' : 'the 3\'-most one') + '.' : '') +
        (res.touch ? ' ' + res.touch + (touch.length > 1 ? ' only touch' : ' only touches') + ' the shared bases and ' + (touch.length > 1 ? 'are' : 'is') + ' not part of the fusion (grey piece' + (touch.length > 1 ? 's' : '') + ' in the map).' : '');
      if (res.gtext) res.explain = res.explain.replace(/^.*?\)\./, res.gtext);
      // ---- fusion transcript and protein: 5' reference up to the last 5' base + inserted bases + 3' reference from the first 3' base
      res.prot = ''; res.prot_len = ''; res.prot_text = ''; res.ftx = ''; res.aaJ = 0; res.aaMix = false; res.rS = 1; res.sMixed = false; res.stopSres = 0; res._F = F2.ref; res._S = S2.ref;
      if (F2.ref.cds && lastF !== undefined && firstS !== undefined) {
        var cd = cdF, insS = ins || '', cutS = fp.seq.length + insS.length;
        var ftx = fp.seq + insS + sp.seq;
        var allP = SG.translate(ftx.slice(cd), 1, false), st = allP.indexOf('*'), prot = st < 0 ? allP : allP.slice(0, st);
        var nF = Math.max(0, Math.floor((fp.seq.length - cd) / 3)), mixed = (fp.seq.length - cd) % 3 !== 0;
        var nat = S2.ref.cds && S2.ref.cdsE ? Math.round((S2.ref.cdsE - S2.ref.cds + 1) / 3) - 1 : 0;
        var txt = 'Fusion protein: ' + prot.length + ' aa. 5\' part ' + F2.ref.name + ' residues 1-' + nF +
          (mixed ? '; residue ' + (nF + 1) + ' is made of bases of both genes' : '') + '. ';
        if (S2.ref.cds && firstS >= S2.ref.cds - 1) {
          var rS = Math.floor((firstS - (S2.ref.cds - 1)) / 3) + 1; res.rS = rS; res.sMixed = (firstS - (S2.ref.cds - 1)) % 3 !== 0;
          txt += '3\' part ' + S2.ref.name + ' from residue ' + rS + (nat ? ' (of ' + nat + ')' : '') + '. ';
        } else txt += '3\' part ' + S2.ref.name + ' starts in its 5\' UTR. ';
        if (st < 0) txt += 'No stop codon before the end of the transcript.';
        else {
          var stIdx = cd + st * 3;
          if (stIdx < cutS) txt += 'A stop codon lies in the 5\' part: the protein ends before the junction.';
          else {
            var sRef = segRef(sp, stIdx - cutS), sx = sRef === undefined ? null : exonAt(S2.ref, sRef), cdEnd = S2.ref.cdsE; if (sRef === undefined) sRef = firstS + (stIdx - cutS);
            if (S2.ref.cds && sRef >= S2.ref.cds - 1 && !(cdEnd && sRef === cdEnd - 3)) res.stopSres = Math.floor((sRef - (S2.ref.cds - 1)) / 3) + 1;
            if (cdEnd && sRef === cdEnd - 3) txt += 'It ends at the native stop codon of ' + S2.ref.name + ' (in frame, ' + S2.ref.name + ' is complete downstream of the junction).';
            else if (cdEnd && sRef < cdEnd - 3) txt += 'Premature stop codon at residue ' + (prot.length + 1) + (sx ? ' (' + S2.ref.name + ' exon ' + sx.num + ')' : '') + ': the frame is shifted, the protein is truncated.';
            else txt += 'The stop codon lies after the native stop of ' + S2.ref.name + '.';
          }
        }
        res._F = F2.ref; res._S = S2.ref; res.prot = prot; res.prot_len = prot.length; res.prot_text = txt; res.ftx = ftx; res.aaJ = nF; res.aaMix = mixed; res.cutS = cutS;
        // CDS feature on the read: the reading frame of the 5' gene followed through the junction, translated from the bases of the read
        var tOf = function (qp) {
          if (!ins && qp >= jb) { var rp = S2.map[qp], ix = rp === undefined ? undefined : segIdx(sp, rp); return ix === undefined ? undefined : cutS + ix; }
          if (ins && qp >= S2.al.qs) { var rp2 = S2.map[qp], ix2 = rp2 === undefined ? undefined : segIdx(sp, rp2); return ix2 === undefined ? undefined : cutS + ix2; }
          if (ins && qp > F2.al.qe) return fp.seq.length + (qp - F2.al.qe - 1);
          var rf = F2.map[qp]; return rf === undefined ? undefined : segIdx(fp, rf);
        };
        var q0 = -1;
        for (var qq = F2.qa; qq <= S2.al.qe; qq++) { var tt = tOf(qq); if (tt !== undefined && tt >= cd && (tt - cd) % 3 === 0) { q0 = qq; break; } }
        if (q0 >= 0) {
          var rdP = SG.translate(q.slice(q0), 1, false), si = rdP.indexOf('*'), qE = si < 0 ? q0 + rdP.length * 3 - 1 : q0 + (si + 1) * 3 - 1;
          if (qE > q0 + 2) {
            mk('CDS', q0, qE, 'Fusion ORF ' + res.fusion, '#8e44ad', [['product', res.fusion + ' fusion protein (the part covered by the read)'], ['codon_start', '1'], ['transl_table', '1'],
              ['note', txt]]);
            feats[feats.length - 1].translated = true;
          }
        }
      }
    } else {
      res.ok = true; res.fusion = parts[0].ref.name + ' only'; res.desc = 'Only ' + parts[0].ref.name + ' found (exons ' + parts[0].exs.join(', ') + '): no fusion in this read.';
      res.ex5 = res.ex3 = res.junction = res.pos5 = res.pos3 = res.frame = res.boundary = res.exon5p = res.exon3p = res.shared = res.touch = res.explain = res.path5 = res.path3 = res.skipped = res.range = res.prot = res.prot_len = res.prot_text = res.ftx = '';
    }
    out.features = out.features.filter(function (f) { return !/^(SangeRly fusion)/.test(qv(f, 'note')); }).concat(feats.map(function (f) { f.q.push(['note', 'SangeRly fusion annotation']); return f; }));
    out.meta = out.meta || {}; out.meta.definition = res.desc; out.meta.comments = 'Annotated by SangeRly (fusion gene).\n' + res.desc + (res.prot_text ? '\n' + res.prot_text : '') + '\nReferences: ' + R1.acc + ' (' + R1.name + '), ' + R2.acc + ' (' + R2.name + ').';
    out.name = (doc.name || 'read').replace(/\s+/g, '_');
    if (doc._chrom && parts.length === 2) {
      try {
        var thr = Math.max(0.05, Math.min(0.9, (parseFloat((typeof document !== 'undefined' && document.getElementById('fu-sec') || {}).value) || 30) / 100));
        var cx = chromInfo(doc._chrom, q, flipped, parts, j1, j2, !!ins, thr);
        res.cx = cx; res.chk_verdict = cx.verdict; res.chk_quality = cx.q_best; res.chk_quality_detail = cx.q_detail; res.chk_double_peaks = cx.dbl; res.chk_fr = cx.fr; res.chk_note = cx.note;
      } catch (e) { res.chk_note = 'chromatogram check failed: ' + e.message; }
    }
    if (parts.length === 2) { try { res.evidence = scoreEvidence(res, parts, res.cx || null, !!doc._chrom); res.ev_level = res.evidence.label; res.ev_text = res.evidence.reasons.map(function (x) { return (x.k === 'ok' ? '[ok] ' : x.k === 'warn' ? '[!] ' : '[x] ') + x.t; }).join(' '); }
      catch (e) { res.ev_level = ''; res.ev_text = 'evidence could not be scored: ' + e.message; } }
    res.doc = out; return res;
  }

  // ------------------------------------------------------------ chromatograms (reads sent from Assembly)
  // Assembly sends, per sample, the consensus and the trimmed traces of its reads (forward / reverse), written in the
  // orientation of the consensus. Each read is aligned to the consensus here, so the trace of every consensus base is known.
  var CH = ['A', 'C', 'G', 'T'], CHCOL = { A: '#1a9850', C: '#2166ac', G: '#222222', T: '#d73027' }, COMPL = { A: 'T', C: 'G', G: 'C', T: 'A' };
  function arr(x) { return x == null ? [] : [].concat(x); }
  function normRead(r) {
    var seq = String(r.seq || '').toUpperCase(), qual = arr(r.qual), ploc = arr(r.ploc).map(function (v) { return v - 1; }), tr = {};
    CH.forEach(function (c) { tr[c] = arr(r.tr && r.tr[c]); });
    if (!seq.length || qual.length !== seq.length || ploc.length !== seq.length || !tr.A.length) return null;
    return { label: r.label || '', dir: r.dir === 'R' ? 'R' : 'F', seq: seq, qual: qual, ploc: ploc, tr: tr };
  }
  function rcRead(r) {                         // reverse complement of a read with its trace
    var T = r.tr.A.length, rev = function (a) { return a.slice().reverse(); }, tr = {};
    CH.forEach(function (c) { tr[COMPL[c]] = rev(r.tr[c]); });
    return { label: r.label, dir: r.dir, seq: SG.revcomp(r.seq), qual: rev(r.qual), ploc: rev(r.ploc).map(function (p) { return T - 1 - p; }), tr: tr };
  }
  function placeRead(r, q) {                   // align a read to the consensus: cmap[consensus position] = base number of the read
    var a = sw(r.seq, q, 0), a2 = sw(SG.revcomp(r.seq), q, 0), rr = r;
    if (a2 && (!a || a2.score > a.score)) { rr = rcRead(r); a = a2; }
    if (!a || a.qp.length < 20 || a.ident < 80) return null;
    var cmap = {}; a.qp.forEach(function (i, k) { cmap[a.rp[k]] = i; });
    return { r: rr, cmap: cmap, ident: a.ident, dir: r.dir, label: r.label };
  }
  function peakAt(r, i) {                      // main and second peak at base i (height at the peak position +-1 sample)
    var c = r.ploc[i], best = { A: 0, C: 0, G: 0, T: 0 };
    for (var s = c - 1; s <= c + 1; s++) CH.forEach(function (ch) { var v = r.tr[ch][s]; if (v > best[ch]) best[ch] = v; });
    var o = CH.slice().sort(function (x, y) { return best[y] - best[x]; });
    return { top: o[0], sec: o[1], ratio: best[o[0]] > 0 ? best[o[1]] / best[o[0]] : 0 };
  }
  function spanOf(r, i) {                      // trace samples that belong to base i: from the middle to the previous peak to the middle to the next
    var c = r.ploc[i], n = r.ploc.length, pv = i > 0 ? r.ploc[i - 1] : null, nx = i < n - 1 ? r.ploc[i + 1] : null;
    var lo = pv !== null ? (c + pv) / 2 : c - (nx !== null ? (nx - c) / 2 : 5), hi = nx !== null ? (c + nx) / 2 : c + (pv !== null ? (c - pv) / 2 : 5);
    return [lo, hi];
  }
  // checks at the breakpoint: quality, double peaks, agreement of the reads; q = consensus in the orientation of the annotation
  function chromInfo(chrom, q, flipped, parts, j1, j2, ins, thr) {
    var F = parts[0], S2 = parts[1], L = q.length, placed = [];
    chrom.reads.forEach(function (r0) { var p = placeRead(flipped ? rcRead(r0) : r0, q); if (p) placed.push(p); });
    var bpA = -1, bpB = -1;
    if (ins) { bpA = F.al.qe + 1; bpB = S2.al.qs - 1; } else if (j2 > j1) { bpA = j1; bpB = j2 - 1; }
    var L0 = bpA >= 0 ? bpA : j1, R0 = bpA >= 0 ? bpB + 1 : j1;       // first column of the junction zone / first column right of it
    var eA = Math.max(0, L0 - 5), eB = Math.min(L - 1, (bpA >= 0 ? bpB : j1) + 4), nwin = eB - eA + 1;
    placed.forEach(function (P) {
      var Qs = [], mm = 0, dbl = [], cov = 0, left = 0, right = 0, calls = {};
      for (var p = eA; p <= eB; p++) {
        var i = P.cmap[p]; if (i === undefined) continue;
        cov++; if (p < L0) left++; if (p >= R0) right++;
        Qs.push(P.r.qual[i]); calls[p] = P.r.seq.charAt(i); if (calls[p] !== q.charAt(p)) mm++;
        var pk = peakAt(P.r, i); if (pk.ratio >= thr) dbl.push((p + 1) + ' ' + pk.top + '/' + pk.sec);
      }
      var mean = Qs.length ? Qs.reduce(function (a, b) { return a + b; }, 0) / Qs.length : 0, mn = Qs.length ? Math.min.apply(null, Qs) : 0;
      var cls = cov < 0.6 * nwin ? 'not covered' : (mean >= 30 && mn >= 20 ? 'good' : (mean >= 20 ? 'fair' : 'low'));
      P.st = { cov: cov, min: mn, mean: mean, mm: mm, dbl: dbl, span: cov >= 0.6 * nwin && left >= 3 && right >= 3, calls: calls, cls: cls };
    });
    var cx = { q: q, L: L, placed: placed, bpA: bpA, bpB: bpB, j1: j1, kind: ins ? 'insertion' : (bpA >= 0 ? 'microhomology' : 'breakpoint'), zoneSeq: bpA >= 0 ? q.slice(bpA, bpB + 1) : '', zoneA: L0, zoneB: bpA >= 0 ? bpB : j1, lines: bpA >= 0 ? [bpA, bpB + 1] : [j1],
               F: { name: F.ref.name, ref: F.ref, map: F.map, qa: F.qa, qb: F.qb }, S: { name: S2.ref.name, ref: S2.ref, map: S2.map, qa: S2.qa, qb: S2.qb }, thr: thr, eA: eA, eB: eB };
    var rank = { good: 3, fair: 2, low: 1, 'not covered': 0 }, sp = placed.filter(function (P) { return P.st.span; });
    var pool = sp.length ? sp : placed;
    cx.q_best = pool.length ? pool.reduce(function (b, P) { return rank[P.st.cls] > rank[b] ? P.st.cls : b; }, 'not covered') : 'no trace';
    cx.q_detail = placed.map(function (P) { return P.dir + ' ' + P.label + ': ' + P.st.cls + ' (min Q' + P.st.min + ', mean Q' + P.st.mean.toFixed(0) + (P.st.span ? '' : ', does not span the breakpoint') + ')'; }).join('; ') || 'no read matches this consensus';
    var dl = placed.filter(function (P) { return P.st.dbl.length; });
    cx.dbl = dl.length ? dl.map(function (P) { return P.dir + ' ' + P.label + ': ' + P.st.dbl.join(', '); }).join('; ') : 'none';
    var diffs = [];
    for (var p2 = eA; p2 <= eB; p2++) { var seen = {}, nb = 0; sp.forEach(function (P) { var c = P.st.calls[p2]; if (c) { nb++; seen[c] = 1; } }); if (nb > 1 && Object.keys(seen).length > 1) diffs.push(p2 + 1); }
    var dirs = {}; sp.forEach(function (P) { dirs[P.dir] = 1; });
    var both = dirs.F && dirs.R;
    if (sp.length >= 2) cx.fr = diffs.length ? (both ? 'F and R differ' : 'reads differ') + ' at ' + diffs.length + ' position(s): ' + diffs.join(', ') : (both ? 'F and R agree' : 'reads agree');
    else if (sp.length === 1) cx.fr = 'only ' + sp[0].dir + ' read spans the breakpoint';
    else cx.fr = placed.length ? 'no read spans the breakpoint' : 'no trace';
    var notes = [];
    if (!placed.length) notes.push('no trace matches this consensus');
    else {
      if (cx.q_best === 'low' || cx.q_best === 'not covered') notes.push('low quality at the breakpoint: check the trace by eye');
      if (cx.dbl !== 'none') notes.push('double peaks near the breakpoint (mixed fusion and wild type, noise or contamination: needs review)');
      if (diffs.length) notes.push('forward and reverse disagree near the breakpoint');
      if (sp.length < 2) notes.push('breakpoint seen by ' + sp.length + ' read(s) only');
    }
    cx.verdict = !placed.length ? 'no trace' : (cx.q_best === 'good' && cx.dbl === 'none' && !diffs.length && sp.length >= 1 ? 'OK' : 'review');
    cx.note = notes.length ? notes.join('; ') : 'breakpoint supported by good quality trace, no double peaks';
    return cx;
  }
  // zoom of the chromatogram: CW = pixels per base (the trace keeps its height); S.zoom is changed by the - / + / Fit buttons and Ctrl + wheel
  var CHZ = { cw: 15, min: 4, max: 40 };
  function chromWin() { return Math.max(10, Math.min(100, parseInt(($('fu-win') || {}).value, 10) || 40)); }
  // builds the chromatogram as two pieces with the same row heights: the labels (gene names, Consensus, read names; they stay in place
  // when the trace is scrolled) and the data (the whole window, bases a..b). The same builder is used for the screen and for the saved files.
  function chromBuild(cx, CW, H) {
    var q = cx.q, a = Math.max(0, cx.zoneA - H), b = Math.min(cx.L - 1, cx.zoneB + H), n = b - a + 1, X = function (p) { return (p - a) * CW; };
    var TH = 70, RH = 122, top0 = 80, Ht = top0 + cx.placed.length * RH + 6, W = n * CW + 12, o = [], labs = [];
    var fs = Math.max(6, Math.min(12, Math.round(CW * 0.8))), showQ = CW >= 12, step = CW >= 12 ? 10 : (CW >= 7 ? 20 : 50);
    var tx = function (x, y, t, fill, f, anchor, bold) { return '<text x="' + x + '" y="' + y + '" font-size="' + (f || 11) + '" text-anchor="' + (anchor || 'middle') + '" fill="' + (fill || '#111') + '"' + (bold ? ' font-weight="bold"' : '') + '>' + esc(t) + '</text>'; };
    var lab = function (y, t, fill, f, bold) { labs.push({ y: y, t: String(t), fill: fill, f: f, bold: bold }); };
    if (cx.bpA >= 0) o.push('<rect x="' + X(cx.bpA) + '" y="14" width="' + (cx.bpB - cx.bpA + 1) * CW + '" height="' + (Ht - 14) + '" fill="#ffe3e3"/>');
    for (var p = a; p <= b; p++) {
      var dist = (step - (p + 1) % step) % step;
      if (((p + 1) % step === 0 || (p === a && dist * CW >= 30)) && Math.abs(p - cx.zoneA) > Math.ceil(36 / CW)) o.push(tx(X(p) + CW / 2, 10, p + 1, '#888', 9));
    }
    var geneRow = function (G, yy, col, label) {
      lab(yy + 13, label, col, 11, true);
      for (var p = a; p <= b; p++) if (p >= G.qa && p <= G.qb && G.map[p] !== undefined) {
        var rb = G.ref.seq.charAt(G.map[p]), mis = rb !== q.charAt(p);
        o.push('<g><title>' + esc(G.name + ' r.' + (G.map[p] + 1)) + '</title><rect x="' + X(p) + '" y="' + yy + '" width="' + Math.max(1, CW - 1) + '" height="16" fill="' + col + '" fill-opacity=".3"/>' + tx(X(p) + CW / 2, yy + 12.5, rb, mis ? '#d00000' : '#111', fs, 'middle', mis) + '</g>');
      }
    };
    geneRow(cx.F, 16, COL.g1, cx.F.name + " (5')"); geneRow(cx.S, 36, COL.g2, cx.S.name + " (3')");
    lab(69, 'Consensus', '#111', 11, true);
    for (p = a; p <= b; p++) { var inz = cx.bpA >= 0 && p >= cx.bpA && p <= cx.bpB; o.push(tx(X(p) + CW / 2, 69, q.charAt(p), inz ? '#d00000' : '#111', fs, 'middle', inz)); }
    cx.placed.forEach(function (P, t) {
      var top = top0 + t * RH, ty = top + 16, base = ty + TH, r0 = P.r, vals = [];
      lab(top + 11, P.dir + ' ' + P.label, '#333', 11, true); lab(top + 25, P.dir === 'R' ? 'reverse complemented' : 'forward', '#888', 9, false);
      for (var p = a; p <= b; p++) { var i = P.cmap[p]; if (i === undefined) continue; var rg = spanOf(r0, i);
        for (var s = Math.ceil(rg[0]); s <= Math.floor(rg[1]); s++) CH.forEach(function (ch) { vals.push(r0.tr[ch][s] || 0); }); }
      vals.sort(function (x, y) { return x - y; }); var sc = (vals[Math.floor(vals.length * 0.98)] || 1) * 1.1, paths = {}; CH.forEach(function (ch) { paths[ch] = ''; });
      var prev = false;
      for (p = a; p <= b; p++) {
        i = P.cmap[p];
        if (i === undefined) { prev = false; o.push('<rect x="' + X(p) + '" y="' + ty + '" width="' + CW + '" height="' + TH + '" fill="#f3f3f3"/>'); continue; }
        var pk = peakAt(r0, i), dbl = pk.ratio >= cx.thr;
        if (dbl) o.push('<rect x="' + X(p) + '" y="' + ty + '" width="' + CW + '" height="' + TH + '" fill="#fff0a8"/>' + (CW >= 9 ? tx(X(p) + CW / 2, ty + 9, pk.sec, '#7a6a00', 9) : ''));
        rg = spanOf(r0, i);
        for (s = Math.ceil(rg[0]); s <= Math.floor(rg[1]); s++) CH.forEach(function (ch) {
          var v = Math.min(1, (r0.tr[ch][s] || 0) / sc), x = X(p) + (s - rg[0]) / Math.max(1e-6, rg[1] - rg[0]) * CW;
          paths[ch] += (prev || paths[ch].length && s > Math.ceil(rg[0]) ? 'L' : 'M') + x.toFixed(1) + ' ' + (base - v * TH).toFixed(1);
        });
        prev = true;
        var bc = r0.seq.charAt(i), mis2 = bc !== q.charAt(p), qq = r0.qual[i];
        o.push((mis2 ? '<rect x="' + (X(p) + 1) + '" y="' + (top + 1) + '" width="' + Math.max(1, CW - 2) + '" height="14" fill="none" stroke="#d00000"/>' : '') + tx(X(p) + CW / 2, top + 12, bc, CHCOL[bc] || '#555', fs, 'middle', true) +
          (showQ ? tx(X(p) + CW / 2, base + 12, qq, qq >= 30 ? '#2d7d32' : (qq >= 20 ? '#e69500' : '#d32f2f'), 9) : ''));
      }
      CH.forEach(function (ch) { if (paths[ch]) o.push('<path d="' + paths[ch] + '" fill="none" stroke="' + CHCOL[ch] + '" stroke-width="1.1"/>'); });
      o.push('<line x1="0" y1="' + base + '" x2="' + (n * CW) + '" y2="' + base + '" stroke="#ccc"/>');
    });
    cx.lines.forEach(function (l) { o.push('<line x1="' + X(l) + '" y1="14" x2="' + X(l) + '" y2="' + Ht + '" stroke="#e02020" stroke-width="1.5" stroke-dasharray="4 3"/>'); });
    // the stretch between the two dashed lines is the microhomology (bases that fit both genes) or the inserted bases; only a clean junction is a single breakpoint
    var zl = cx.kind === 'microhomology' ? 'microhomology ' + (cx.zoneSeq.length <= 12 ? cx.zoneSeq : cx.zoneSeq.length + ' nt') : (cx.kind === 'insertion' ? 'inserted ' + cx.zoneSeq.length + ' nt' : 'breakpoint');
    o.push(tx(cx.lines.length > 1 ? (X(cx.lines[0]) + X(cx.lines[1])) / 2 : X(cx.lines[0]), 10, '▼ ' + zl, '#e02020', 9, 'middle', true));
    // the label column is as wide as its longest label (monospace, 6.6 px per character), so nothing runs into the trace
    var MAXC = 44, wid = 0;
    labs.forEach(function (L) { if (L.t.length > MAXC) { L.full = L.t; L.t = L.t.slice(0, MAXC - 1) + '…'; } wid = Math.max(wid, L.t.length * (L.f >= 11 ? 6.7 : 5.5)); });
    var LM = Math.ceil(Math.max(120, wid + 22));
    var lab_svg = labs.map(function (L) { return '<text x="6" y="' + L.y + '" font-size="' + L.f + '" fill="' + L.fill + '"' + (L.bold ? ' font-weight="bold"' : '') + '>' + (L.full ? '<title>' + esc(L.full) + '</title>' : '') + esc(L.t) + '</text>'; }).join('');
    return { lab: lab_svg, dat: o.join(''), LM: LM, W: W, Ht: Ht, a: a, b: b, n: n };
  }
  function renderChrom(k, keep) {
    var host = $('fu-chrom'); if (!host) return;
    var r = S.results[k], cx = r && r.cx;
    if (!cx) { host.innerHTML = '<div class="small text-muted">' + (r && r.hasChrom ? 'No breakpoint in this read (only one gene found), so there is no breakpoint trace.' :
      'This read has no chromatogram. Use the button "Send to Fusion annotation" in Assembly to see the trace at the breakpoint here.') + '</div>' + evidHtml(r); return; }
    var old = host.__v, oldSc = $('fu-chrom-sc'), centre = null;
    if (keep && old && oldSc) centre = old.a + (oldSc.scrollLeft + oldSc.clientWidth / 2) / old.cw;      // the base in the middle stays in the middle when zooming
    var CW = CHZ.cw, V = chromBuild(cx, CW, chromWin());
    var badge = function (t, c) { return '<span class="badge ' + c + ' me-1">' + esc(t) + '</span>'; };
    var vc = cx.verdict === 'OK' ? 'bg-success' : (cx.verdict === 'review' ? 'bg-warning text-dark' : 'bg-secondary');
    var sum = evidHtml(r) + '<div class="small mb-2"><b>Quality:</b> ' + esc(cx.q_detail) + '<br><b>Double peaks (second peak ≥ ' + Math.round(cx.thr * 100) + '% of the main peak):</b> ' + esc(cx.dbl) + '<br><b>Forward / reverse:</b> ' + esc(cx.fr) +
      '<br><span class="text-muted">Pink = the microhomology (bases that fit both genes) or the inserted bases: the breakpoint can lie anywhere in this stretch. Yellow = second peak. Red box = base call differs from the consensus. Numbers under the trace: Phred. ' +
      '<span style="color:' + CHCOL.A + '">A</span> <span style="color:' + CHCOL.C + '">C</span> <span style="color:' + CHCOL.G + '">G</span> <span style="color:' + CHCOL.T + '">T</span></span></div>';
    host.innerHTML = sum + '<div style="display:flex;align-items:flex-start;border:1px solid #e3e8ee;border-radius:6px;background:#fff">' +
      '<div style="flex:none;border-right:1px solid #cfd8e3;background:#fff"><svg xmlns="http://www.w3.org/2000/svg" width="' + V.LM + '" height="' + V.Ht + '" font-family="monospace">' + V.lab + '</svg></div>' +
      '<div id="fu-chrom-sc" style="overflow-x:auto;flex:1;min-width:0"><svg xmlns="http://www.w3.org/2000/svg" width="' + V.W + '" height="' + V.Ht + '" font-family="monospace">' + V.dat + '</svg></div></div>';
    host.__v = { a: V.a, n: V.n, cw: CW };
    var zv = $('fu-zoom-val'); if (zv) zv.textContent = Math.round(CW / 15 * 100) + '%';
    var sc2 = $('fu-chrom-sc'); if (!sc2) return;
    sc2.scrollLeft = Math.max(0, centre !== null ? (centre - V.a) * CW - sc2.clientWidth / 2 : (cx.zoneA - V.a) * CW - sc2.clientWidth / 2);
    sc2.addEventListener('wheel', function (e) { if (!(e.ctrlKey || e.metaKey)) return; e.preventDefault(); setZoom(CHZ.cw * (e.deltaY < 0 ? 1.15 : 1 / 1.15)); }, { passive: false });
  }
  function setZoom(z) {
    z = Math.max(CHZ.min, Math.min(CHZ.max, Math.round(z)));
    if (z === CHZ.cw) return; CHZ.cw = z; if (S.sel !== null) renderChrom(S.sel, true);
  }
  function fitZoom() {
    var host = $('fu-chrom'), v = host && host.__v, sc = $('fu-chrom-sc'); if (!v || !sc) return;
    var z = Math.floor((sc.clientWidth - 12) / v.n); CHZ.cw = Math.max(CHZ.min, Math.min(CHZ.max, z)); renderChrom(S.sel, false);
  }
  // save the chromatogram of the selected read (with a text header: read, fusion, checks) as SVG or PNG. It is built again from the data, so the
  // file always holds the whole window (all bases from the left to the right end, not only what is visible), whatever the scroll position.
  function chromExport() {
    var r = S.sel !== null ? S.results[S.sel] : null, cx = r && r.cx;
    if (!cx) return null;
    var V = chromBuild(cx, Math.max(CHZ.cw, 12), chromWin());
    var w = Math.max(V.LM + V.W, 1000), h = V.Ht;
    var raw = [r.name + '   ' + (r.fusion || '') + '   ' + (r.ex5 || '') + ' / ' + (r.ex3 || '') + '   ' + (r.junction || ''),
      'Breakpoint check: ' + cx.verdict + ' - ' + cx.note, 'Quality: ' + cx.q_detail, 'Double peaks (2nd peak >= ' + Math.round(cx.thr * 100) + '% of main): ' + cx.dbl, 'Forward / reverse: ' + cx.fr,
      'Bases ' + (V.a + 1) + ' to ' + (V.b + 1) + ' of the consensus'];
    var per = Math.floor((w - 20) / 6.6), lines = [];
    raw.forEach(function (t) { while (t.length > per) { var c = t.lastIndexOf(' ', per); if (c < 20) c = per; lines.push(t.slice(0, c)); t = '  ' + t.slice(c).trim(); } lines.push(t); });
    var HH = 12 + lines.length * 15 + 8, o = '<svg xmlns="http://www.w3.org/2000/svg" width="' + w + '" height="' + (h + HH) + '" viewBox="0 0 ' + w + ' ' + (h + HH) + '" font-family="monospace">' +
      '<rect width="100%" height="100%" fill="#ffffff"/>';
    lines.forEach(function (t, i) { o += '<text x="8" y="' + (18 + i * 15) + '" font-size="11"' + (i === 0 ? ' font-weight="bold"' : '') + ' fill="#111">' + esc(t) + '</text>'; });
    o += '<g transform="translate(0,' + HH + ')">' + V.lab + '<g transform="translate(' + V.LM + ',0)">' + V.dat + '</g></g></svg>';
    return { svg: o, w: w, h: h + HH, name: (r.name || 'read').replace(/[^\w.-]+/g, '_') + '_breakpoint_chromatogram' };
  }
  function saveChrom(fmt) {
    var e = chromExport(); if (!e) return msg('Open a read that has a chromatogram first (send the consensus from Assembly).', 'warning');
    if (fmt === 'svg') return dl(e.name + '.svg', e.svg, 'image/svg+xml');
    var img = new Image(), sc = e.w * 2 > 16000 ? 1 : 2;
    img.onload = function () {
      var c = document.createElement('canvas'); c.width = e.w * sc; c.height = e.h * sc;
      var g = c.getContext('2d'); g.fillStyle = '#fff'; g.fillRect(0, 0, c.width, c.height); g.drawImage(img, 0, 0, c.width, c.height);
      c.toBlob(function (b) { if (b) dl(e.name + '.png', b, 'image/png'); else msg('The image is too large for PNG: save it as SVG instead.', 'warning'); }, 'image/png');
    };
    img.onerror = function () { msg('PNG could not be made: save it as SVG instead.', 'warning'); };
    img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(e.svg);
  }
  function asmInfo() {
    var h = $('fu-asm'); if (!h) return;
    if (!S.asm.length) { h.innerHTML = ''; return; }
    h.innerHTML = '<div class="alert alert-success py-2 mb-0">' + S.asm.length + ' consensus sequence(s) from Assembly, with chromatograms: <b>' + esc(S.asm.map(function (a) { return a.name; }).join(', ')) + '</b> <button type="button" class="btn btn-link btn-sm p-0 ms-2" id="fu-asm-clear">Clear</button></div>';
    $('fu-asm-clear').onclick = function () { S.asm = []; asmInfo(); };
  }
  function receive(m) {                        // message 'fusion_load' from the Assembly tool
    S.asm = [];
    arr(m && m.samples).forEach(function (sm) {
      var reads = arr(sm.reads).map(normRead).filter(Boolean);
      arr(sm.contigs).forEach(function (c) { if (c && c.seq) S.asm.push({ name: c.name || sm.sample, seq: c.seq, reads: reads }); });
    });
    asmInfo();
    if (document.documentElement.classList.contains('sg-embed')) console.info('SGQT:open:fusion');     // Qt window: open (and select) the Fusion document tab
    else if (window.Shiny && Shiny.setInputValue) Shiny.setInputValue('go_tab', 'fusion', { priority: 'event' });
    setTimeout(function () {
      if (S.refs[0] && S.refs[1]) run();
      else msg('Consensus received from Assembly. Load the two reference transcripts (step 1) and click Annotate.', 'info');
    }, 250);
  }

  // ------------------------------------------------------------ summary of all reads (fusion type, size, exons) and exon map
  // One row per read, grouped by fusion gene: the size of the sequence, the exons the read holds on each side of the junction, the bases of
  // each gene, the shared bases, the exons that are absent, and which exons the primers lie in. A row whose size differs from the most
  // common size of its group is marked, with the reason (exons absent, another junction). The exon map draws every read with its exons to scale.
  function locAt(ref, r) {                  // exon n / intron n / other (UTR, flank) at the reference position r (0-based)
    var x = exonAt(ref, r); if (x) return { t: 'e', n: x.num };
    var i = ref.genomic ? intronAt(ref, r) : null; return i ? { t: 'i', n: i.num } : { t: 'u', n: 0 };
  }
  function locTxt(L, long) { return !L ? '?' : (L.t === 'e' ? (long ? 'exon ' : 'e') + L.n : (L.t === 'i' ? (long ? 'intron ' : 'i') + L.n : 'UTR')); }
  function smSegs(P, lo, hi) {              // the stretch lo..hi of the read as [{t, n, len}] in the order of the read
    var out = [];
    for (var p = lo; p <= hi; p++) {
      var r = P.map[p]; if (r === undefined) continue;
      var L = locAt(P.ref, r), last = out[out.length - 1];
      if (last && last.t === L.t && last.n === L.n) last.len++; else out.push({ t: L.t, n: L.n, len: 1 });
    }
    return out;
  }
  function skipNt(P) { return (P.skipped || []).reduce(function (a, n) { var x = P.ref.exons.filter(function (e) { return e.num === n; })[0]; return a + (x ? x.e - x.s + 1 : 0); }, 0); }
  function smBuild(F2, S2, q, jb, ins) {
    var e5 = ins ? F2.al.qe : jb - 1, s3 = ins ? S2.al.qs : jb;
    var seg5 = smSegs(F2, F2.al.qs, e5), seg3 = smSegs(S2, s3, S2.al.qe), sum = function (a) { return a.reduce(function (t, s) { return t + s.len; }, 0); };
    var j5 = seg5[seg5.length - 1] || null, j3 = seg3[0] || null, l5 = j5 ? { t: j5.t, n: j5.n } : null, l3 = j3 ? { t: j3.t, n: j3.n } : null;
    var gl = (S2.ref.name || 'x').charAt(0).toLowerCase();
    var sk5 = (F2.skipped || []).length ? F2.ref.name + ' exon' + (F2.skipped.length > 1 ? 's ' : ' ') + rangeStr(F2.skipped) + ' (' + skipNt(F2) + ' nt)' : '';
    var sk3 = (S2.skipped || []).length ? S2.ref.name + ' exon' + (S2.skipped.length > 1 ? 's ' : ' ') + rangeStr(S2.skipped) + ' (' + skipNt(S2) + ' nt)' : '';
    return { q: q, len: q.length, F: F2, S: S2, e5: e5, s3: s3, seg5: seg5, seg3: seg3, n5: sum(seg5), n3: sum(seg3), l5: l5, l3: l3,
             iso: 'e' + (l5 ? (l5.t === 'e' ? l5.n : locTxt(l5)) : '?') + gl + (l3 ? (l3.t === 'e' ? l3.n : locTxt(l3)) : '?'),
             absent: [sk5, sk3].filter(Boolean).join('; '), absentNt: skipNt(F2) + skipNt(S2) };
  }
  function findPrimer(q, pr) {              // where a primer lies on the read: {a, b} (0-based, inclusive) or null; either strand, a few mismatches allowed
    pr = String(pr || '').toUpperCase().replace(/[^ACGT]/g, ''); if (pr.length < 12) return null;
    var best = null;
    [pr, SG.revcomp(pr)].forEach(function (s) {
      var a = sw(s, q, 0); if (!a || a.qp.length < 0.8 * s.length || a.ident < 85) return;
      if (!best || a.score > best.score) best = { score: a.score, a: Math.min.apply(null, a.rp), b: Math.max.apply(null, a.rp) };
    });
    return best;
  }
  function coverTxt(sm, hit) {              // "BCR e1": the gene and exon(s) that a primer lies in
    if (!hit) return '?';
    var seen = [], add = function (k) { if (seen.indexOf(k) < 0) seen.push(k); };
    for (var p = hit.a; p <= hit.b; p++) {
      if (p <= sm.e5 && sm.F.map[p] !== undefined) add(sm.F.ref.name + ' ' + locTxt(locAt(sm.F.ref, sm.F.map[p])));
      else if (p >= sm.s3 && sm.S.map[p] !== undefined) add(sm.S.ref.name + ' ' + locTxt(locAt(sm.S.ref, sm.S.map[p])));
    }
    return seen.join(' + ') || '?';
  }
  function smRows() {
    var rows = [];
    S.results.forEach(function (r, k) {
      if (!r.ok || !r.sm || (r.fusion || '').indexOf('::') < 0) return;
      var sm = r.sm, P = S.sumP[r.fusion] || {}, cf = '', cr = '';
      if (P.f || P.r) { cf = coverTxt(sm, findPrimer(sm.q, P.f)); cr = coverTxt(sm, findPrimer(sm.q, P.r)); }
      r.primer_cover = (P.f || P.r) ? '(' + cf + '; ' + cr + ')' : '';
      rows.push({ k: k, r: r, sm: sm, g: r.fusion, name: r.name, len: sm.len, iso: sm.iso, cover: r.primer_cover });
    });
    var groups = {}, order = [];
    rows.forEach(function (w) { if (!groups[w.g]) { groups[w.g] = []; order.push(w.g); } groups[w.g].push(w); });
    return order.map(function (g) {
      var rs = groups[g], cnt = {}; rs.forEach(function (w) { cnt[w.len] = (cnt[w.len] || 0) + 1; });
      var lens = Object.keys(cnt).map(Number).sort(function (a, b) { return cnt[b] - cnt[a] || a - b; }), typ = lens[0];
      var ci = {}; rs.filter(function (w) { return w.len === typ; }).forEach(function (w) { ci[w.iso] = (ci[w.iso] || 0) + 1; });
      var typIso = Object.keys(ci).sort(function (a, b) { return ci[b] - ci[a]; })[0];
      rs.forEach(function (w) {
        w.typ = typ; w.diff = w.len - typ;
        w.why = w.len === typ ? '' : (w.sm.absent ? 'absent from the read: ' + w.sm.absent : (w.iso !== typIso ? 'another junction (' + w.iso + ' instead of ' + typIso + ')' : 'another length of the read (check the ends of the sequence)'));
      });
      rs.sort(function (a, b) { return (a.len === typ ? 0 : 1) - (b.len === typ ? 0 : 1) || a.len - b.len || (a.name < b.name ? -1 : 1); });
      var dist = lens.slice().sort(function (a, b) { return a - b; }).map(function (n) { return n + (cnt[n] > 1 ? ' x' + cnt[n] : ''); }).join(', ');
      return { g: g, rows: rs, typ: typ, typIso: typIso, dist: dist, nsizes: lens.length, n: rs.length };
    });
  }
  function renderSummary() {
    var host = $('fu-sum'); if (!host) return;
    var G = smRows(), only = $('fu-sum-only') && $('fu-sum-only').checked;
    if (!G.length) { host.innerHTML = '<div class="small text-muted">Annotate reads that carry a fusion: the summary then lists them here, grouped by fusion gene.</div>'; renderMap(G); return; }
    var h = '<table class="table table-sm align-middle" style="font-size:12.5px"><thead><tr><th>Read</th><th>Isoform</th><th>Size (nt)</th><th>vs most common</th><th>Primer cover</th><th>5\' gene</th><th>exon</th><th>bases</th><th>3\' gene</th><th>exon</th><th>bases</th><th>Microhomology / inserted</th><th>Absent exons</th><th>Evidence</th></tr></thead><tbody>';
    G.forEach(function (g) {
      var P = S.sumP[g.g] || {}, rs = only ? g.rows.filter(function (w) { return w.diff !== 0; }) : g.rows;
      h += '<tr class="table-light"><td colspan="14"><b>' + esc(g.g) + '</b> &nbsp; ' + g.n + ' sequence' + (g.n > 1 ? 's' : '') + '; ' + (g.nsizes > 1 ? '<span class="text-danger"><b>' + g.nsizes + ' different sizes</b></span>' : 'one size') + ': ' + esc(g.dist) + ' nt' +
           ' &nbsp; <span class="text-muted">Primer F</span> <input class="fu-sp form-control form-control-sm d-inline-block" style="width:190px" data-g="' + esc(g.g) + '" data-k="f" value="' + esc(P.f || '') + '" placeholder="sequence">' +
           ' <span class="text-muted">R</span> <input class="fu-sp form-control form-control-sm d-inline-block" style="width:190px" data-g="' + esc(g.g) + '" data-k="r" value="' + esc(P.r || '') + '" placeholder="sequence">' +
           ' <span class="text-muted">Reference</span> <input class="fu-sp form-control form-control-sm d-inline-block" style="width:130px" data-g="' + esc(g.g) + '" data-k="ref" value="' + esc(P.ref || '') + '" placeholder="e.g. author, year"></td></tr>';
      rs.forEach(function (w) {
        var sm = w.sm, r = w.r, bad = w.diff !== 0;
        h += '<tr class="fu-sum-row" data-k="' + w.k + '" style="cursor:pointer' + (bad ? ';background:#fff4f2' : '') + '"><td>' + esc(w.name) + '</td><td><b>' + esc(w.iso) + '</b></td><td>' + w.len + '</td>' +
             '<td>' + (bad ? '<span class="text-danger"><b>' + (w.diff > 0 ? '+' : '') + w.diff + '</b></span><br><small class="text-muted">' + esc(w.why) + '</small>' : '<span class="text-success">same</span>') + '</td>' +
             '<td>' + esc(w.cover) + '</td><td>' + esc(sm.F.ref.name) + '</td><td>' + esc(locTxt(sm.l5, true)) + '</td><td>' + sm.n5 + '</td><td>' + esc(sm.S.ref.name) + '</td><td>' + esc(locTxt(sm.l3, true)) + '</td><td>' + sm.n3 + '</td>' +
             '<td>' + esc(r.shared || (r.junction && /insertion/.test(r.junction) ? r.junction.replace(/^insertion /, 'ins ') : '')) + '</td><td>' + esc(sm.absent) + '</td><td>' + esc(r.ev_level || '') + '</td></tr>';
      });
    });
    host.innerHTML = h + '</tbody></table>';
    host.querySelectorAll('.fu-sp').forEach(function (el) { el.addEventListener('change', function () { var g = el.getAttribute('data-g'); (S.sumP[g] = S.sumP[g] || {})[el.getAttribute('data-k')] = el.value.trim(); renderSummary(); }); });
    host.querySelectorAll('.fu-sum-row').forEach(function (tr) { tr.addEventListener('click', function (e) { if (e.target.tagName !== 'INPUT') show(+tr.getAttribute('data-k')); }); });
    renderMap(G);
  }
  function sumCsv() {
    var G = smRows(), q = function (v) { v = String(v == null ? '' : v); return /[",\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; };
    var head = ['Fusion gene', 'Isoform', 'Read', 'Primer F', 'Primer R', 'Reference', 'Sequences in the group', 'Size (nt)', 'Most common size (nt)', 'Difference (nt)', 'Why it differs', 'Primer cover',
                "5' gene", "5' exon at the junction", "5' bases", "3' gene", "3' exon at the junction", "3' bases", 'Microhomology', 'Inserted bases', 'Absent exons', 'Absent (nt)', 'Evidence level'];
    var out = [head.map(q).join(',')];
    G.forEach(function (g) { var P = S.sumP[g.g] || {}; g.rows.forEach(function (w) { var sm = w.sm, r = w.r;
      out.push([g.g, w.iso, w.name, P.f || '', P.r || '', P.ref || '', g.n, w.len, g.typ, w.diff, w.why, w.cover, sm.F.ref.name, locTxt(sm.l5, true), sm.n5, sm.S.ref.name, locTxt(sm.l3, true), sm.n3,
        r.shared || '', /insertion/.test(r.junction || '') ? String(r.junction).replace(/^insertion /, '') : '', sm.absent, sm.absentNt, r.ev_level || ''].map(q).join(',')); }); });
    return '\ufeff' + out.join('\r\n');
  }
  // exon map: every read drawn to scale (nt), the exons of the 5' gene in green, of the 3' gene in blue, numbered; a red tick marks exons that are absent
  function mapSvg(G) {
    var rows = []; G.forEach(function (g) { rows.push({ head: g }); g.rows.forEach(function (w) { rows.push({ w: w }); }); });
    if (!rows.length) return null;
    var maxL = 1; G.forEach(function (g) { g.rows.forEach(function (w) { maxL = Math.max(maxL, w.sm.n5 + w.sm.n3 + (w.r.junction && /insertion/.test(w.r.junction) ? 0 : 0)); }); });
    var LM = 250, W = 1100, RH = 24, sc = (W - LM - 30) / maxL, y = 8, o = [], esc2 = esc;
    var T = function (x, yy, t, size, fill, anchor, bold) { return '<text x="' + x + '" y="' + yy + '" font-size="' + (size || 11) + '" fill="' + (fill || '#222') + '"' + (anchor ? ' text-anchor="' + anchor + '"' : '') + (bold ? ' font-weight="bold"' : '') + '>' + esc2(t) + '</text>'; };
    var drawSegs = function (segs, x, col, yy, ref) {
      var prev = null;
      segs.forEach(function (s) {
        var wpx = Math.max(1.5, s.len * sc), fill = s.t === 'e' ? col : '#e5e7eb';
        if (prev && prev.t === 'e' && s.t === 'e' && Math.abs(s.n - prev.n) > 1) o.push('<line x1="' + x.toFixed(1) + '" y1="' + (yy - 2) + '" x2="' + x.toFixed(1) + '" y2="' + (yy + RH - 8) + '" stroke="#e02020" stroke-width="2"/>');
        o.push('<rect x="' + x.toFixed(1) + '" y="' + yy + '" width="' + wpx.toFixed(1) + '" height="' + (RH - 8) + '" fill="' + fill + '" stroke="#555" stroke-width="0.6"><title>' + esc2(ref + ' ' + locTxt(s, true) + ', ' + s.len + ' nt') + '</title></rect>');
        if (wpx >= 14) o.push(T((x + wpx / 2).toFixed(1), yy + 11, s.t === 'e' ? s.n : (s.t === 'i' ? 'i' + s.n : ''), 9.5, '#111', 'middle'));
        x += wpx; prev = s;
      });
      return x;
    };
    rows.forEach(function (rw) {
      if (rw.head) { y += 6; o.push(T(8, y + 14, rw.head.g + '   (' + rw.head.n + ' sequence' + (rw.head.n > 1 ? 's' : '') + ')', 13, '#111', null, true)); y += 24; return; }
      var w = rw.w, sm = w.sm, bad = w.diff !== 0;
      o.push(T(8, y + 13, w.iso + '  ' + w.name, 11, bad ? '#c0392b' : '#222', null, bad));
      o.push(T(LM - 8, y + 13, w.len + ' nt', 10, '#666', 'end'));
      var x = LM; x = drawSegs(sm.seg5, x, '#bfe3d0', y, sm.F.ref.name); drawSegs(sm.seg3, x, '#b9d3f2', y, sm.S.ref.name);
      // microhomology: the bases that fit both genes are boxed (red dashed); the exons that only touch them (and are not in the fusion) are named under the bar,
      // so this map says the same as the SnapGene map ("ETV6 exon 6 (1 nt, shared bases only)")
      var extra = 0;
      if (sm.mh) {
        var mw = Math.max(5, sm.mh.length * sc), mx = x - Math.max(0, sm.mhPre) * sc - (mw - sm.mh.length * sc) / 2;
        o.push('<rect x="' + mx.toFixed(1) + '" y="' + (y - 2) + '" width="' + mw.toFixed(1) + '" height="' + (RH - 4) + '" fill="none" stroke="#e02020" stroke-width="1.4" stroke-dasharray="3,2"><title>' + esc2('microhomology ' + sm.mh + ': these bases fit both genes') + '</title></rect>');
        var tt = 'microhomology ' + sm.mh + (w.r.touch ? ' (also fits ' + w.r.touch.replace(/ exon /g, ' e') + ': shared bases only, not in the fusion)' : '');
        o.push(T(mx.toFixed(1), y + RH + 4, tt, 8.5, '#c0392b', null)); extra = 11;
      }
      if (sm.absent) o.push(T((x + 4).toFixed(1), y + 24 - 1 + extra, 'absent: ' + sm.absent, 8.5, '#c0392b', null));
      y += RH + (sm.absent ? 8 : 0) + extra;
    });
    y += 10;
    var step = [10, 20, 50, 100, 200, 500, 1000, 2000].filter(function (s) { return maxL / s <= 12; })[0] || 2000;
    o.push('<line x1="' + LM + '" y1="' + y + '" x2="' + (LM + maxL * sc).toFixed(1) + '" y2="' + y + '" stroke="#333"/>');
    for (var t = 0; t <= maxL; t += step) o.push('<line x1="' + (LM + t * sc).toFixed(1) + '" y1="' + y + '" x2="' + (LM + t * sc).toFixed(1) + '" y2="' + (y + 5) + '" stroke="#333"/>' + T((LM + t * sc).toFixed(1), y + 17, t, 9, '#444', 'middle'));
    o.push(T(LM + maxL * sc / 2, y + 31, 'nt of the read (gene 1 in green, gene 2 in blue; grey = intron / UTR; a red tick = exons absent in between; red dashed box = microhomology, the bases that fit both genes)', 10, '#555', 'middle'));
    var H = y + 40;
    return { svg: '<svg xmlns="http://www.w3.org/2000/svg" width="' + W + '" height="' + H + '" viewBox="0 0 ' + W + ' ' + H + '" font-family="Arial, Helvetica, sans-serif"><rect width="100%" height="100%" fill="#fff"/>' + o.join('') + '</svg>', w: W, h: H };
  }
  function renderMap(G) {
    var host = $('fu-sum-map'); if (!host) return;
    var m = mapSvg(G); host.innerHTML = m ? m.svg : '';
  }
  function saveSvgFile(m, name, fmt) {      // an SVG string as .svg or .png
    if (!m) return msg('Nothing to save yet: annotate the reads first.', 'warning');
    if (fmt === 'svg') return dl(name + '.svg', m.svg, 'image/svg+xml');
    var img = new Image(), sc = 2;
    img.onload = function () {
      var c = document.createElement('canvas'); c.width = m.w * sc; c.height = m.h * sc;
      var g = c.getContext('2d'); g.fillStyle = '#fff'; g.fillRect(0, 0, c.width, c.height); g.drawImage(img, 0, 0, c.width, c.height);
      c.toBlob(function (b) { if (b) dl(name + '.png', b, 'image/png'); else msg('The image is too large for PNG: save it as SVG instead.', 'warning'); }, 'image/png');
    };
    img.onerror = function () { msg('PNG could not be made: save it as SVG instead.', 'warning'); };
    img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(m.svg);
  }

  // ------------------------------------------------------------ page
  function $(id) { return document.getElementById(id); }
  function esc(s) { return String(s == null ? '' : s).replace(/[&<>"]/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]; }); }
  function readFile(f) { return new Promise(function (ok, no) { var r = new FileReader(); r.onload = function () { ok(new Uint8Array(r.result)); }; r.onerror = no; r.readAsArrayBuffer(f); }); }
  function dl(name, data, mime) { var b = data instanceof Blob ? data : new Blob([data], { type: mime || 'text/plain' }), a = document.createElement('a'); a.href = URL.createObjectURL(b); a.download = name; document.body.appendChild(a); a.click(); setTimeout(function () { URL.revokeObjectURL(a.href); a.remove(); }, 1000); }
  var S = { refs: [null, null], doms: [null, null], results: [], view: null, n: 0, asm: [], sel: null, sumP: {} };   // sumP: primers and reference text per fusion gene, as typed in the summary


  // ------------------------------------------------------------ genomic map: exons, introns and the breakpoint of both genes (SVG)
  function niceStep(L) { var c = [500, 1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000]; for (var i = 0; i < c.length; i++) if (L / c[i] <= 8) return c[i]; return 1000000; }
  function gmapSvg(r) {
    if (!r || !r.gm) return null;
    var W = 1100, X0 = 60, X1 = 1040, y = 8, o = '', F = 'font-family="Arial, Helvetica, sans-serif"';
    var T = function (x, yy, t, size, fill, anchor, bold) { return '<text x="' + x + '" y="' + yy + '" font-size="' + (size || 12) + '" fill="' + (fill || '#222') + '"' + (anchor ? ' text-anchor="' + anchor + '"' : '') + (bold ? ' font-weight="bold"' : '') + '>' + esc(t) + '</text>'; };
    var BP = function (x, y1, y2) { return '<line x1="' + x + '" y1="' + y1 + '" x2="' + x + '" y2="' + y2 + '" stroke="#e02020" stroke-width="2" stroke-dasharray="4,3"/>'; };
    o += T(X0 - 50, y + 14, r.name + '   ' + r.fusion + '   ' + r.exon5p + '  ::  ' + r.exon3p, 14, '#111', null, true); y += 30;
    [['F', "5' gene"], ['S', "3' gene"]].forEach(function (kk) {
      var G = r.gm[kk[0]], R = G.ref, d = G.d, col = COL[G.key] || '#555', L = R.seq.length, sx = function (p) { return X0 + (p / L) * (X1 - X0); };
      var reg = R.region ? ' | chr' + R.region.chr + ':' + fmtN(R.region.a) + '-' + fmtN(R.region.b) + (R.region.rev ? ' (minus strand, shown in the sense direction)' : '') + (R.region.asm ? ' ' + R.region.asm : '') : '';
      o += '<rect x="' + (X0 - 50) + '" y="' + y + '" width="' + (W - 2 * (X0 - 50)) + '" height="20" fill="' + col + '" opacity="0.18"/>';
      o += T(X0 - 44, y + 14, kk[1] + ' ' + R.name + '  (' + R.acc + (R.txs[R.txIdx] ? ', ' + R.txs[R.txIdx].split(' ')[0] : '') + ')' + reg, 12, '#111', null, true); y += 40;
      // overview with ruler
      var step = niceStep(L), ty = y + 16;
      o += '<line x1="' + X0 + '" y1="' + ty + '" x2="' + X1 + '" y2="' + ty + '" stroke="#555" stroke-width="2"/>';
      R.exons.forEach(function (x) { var a = sx(x.s - 1), b = sx(x.e); o += '<rect x="' + a.toFixed(1) + '" y="' + (ty - 8) + '" width="' + Math.max(2, b - a).toFixed(1) + '" height="16" fill="' + col + '" stroke="#333" stroke-width="0.5"/>'; });
      var lab = function (x, t) { return x.num; };
      var lastLab = -99; R.exons.slice().sort(function (u, v) { return u.s - v.s; }).forEach(function (x) { var a = sx(x.s - 1), b = sx(x.e), mid = (a + b) / 2; if (mid - lastLab >= 11) { o += T(mid.toFixed(1), ty - 12, x.num, 9, '#333', 'middle'); lastLab = mid; } });
      for (var t = 0; t <= L; t += step) { o += '<line x1="' + sx(t) + '" y1="' + (ty + 12) + '" x2="' + sx(t) + '" y2="' + (ty + 17) + '" stroke="#777"/>' + T(sx(t).toFixed(1), ty + 29, (t / 1000) + (t === 0 ? ' kb' : ''), 9, '#666', 'middle'); }
      var bx = sx(G.p); o += BP(bx.toFixed(1), ty - 22, ty + 20) + T(Math.min(Math.max(bx, X0 + 40), X1 - 40).toFixed(1), ty - 26, 'breakpoint ' + (d.kind === 'intron' ? d.label : d.kind === 'exon' ? d.label : ''), 11, '#e02020', 'middle', true);
      y += 78;
      // zoom: the intron with its flanking exons (only the intron line is to scale; exon boxes have a fixed width)
      var zy = y + 14, ex0 = X0 + 70, ex1 = X1 - 70, EW = 90;
      if (d.kind === 'intron') {
        var it = R.introns.filter(function (x) { return x.num === d.num; })[0], i0 = ex0 + EW, i1 = ex1 - EW, bx2 = i0 + (d.a / d.len) * (i1 - i0);
        o += '<line x1="' + i0 + '" y1="' + zy + '" x2="' + i1 + '" y2="' + zy + '" stroke="#555" stroke-width="2"/>';
        o += '<rect x="' + ex0 + '" y="' + (zy - 12) + '" width="' + EW + '" height="24" fill="' + col + '" stroke="#333"/>' + T(ex0 + EW / 2, zy + 4, 'exon ' + d.num, 12, '#111', 'middle');
        o += '<rect x="' + i1 + '" y="' + (zy - 12) + '" width="' + EW + '" height="24" fill="' + col + '" stroke="#333"/>' + T(i1 + EW / 2, zy + 4, 'exon ' + (d.num + 1), 12, '#111', 'middle');
        o += T(ex0 + EW / 2, zy + 26, fmtN(it.prev.e - it.prev.s + 1) + ' nt', 10, '#666', 'middle') + T(i1 + EW / 2, zy + 26, fmtN(it.next.e - it.next.s + 1) + ' nt', 10, '#666', 'middle');
        o += T((i0 + i1) / 2, zy + 26, 'intron ' + d.num + ' (' + fmtN(d.len) + ' nt)', 11, '#333', 'middle');
        o += BP(bx2.toFixed(1), zy - 22, zy + 14) + T(bx2.toFixed(1), zy - 27, 'r.' + fmtN(d.q) + (d.chr ? '   ' + d.chr : ''), 11, '#e02020', 'middle', true);
        o += T(i0, zy + 44, '+' + fmtN(d.a) + ' nt after exon ' + d.num, 10, '#e02020', 'start') + T(i1, zy + 44, '-' + fmtN(d.b) + ' nt before exon ' + (d.num + 1), 10, '#e02020', 'end');
        y += 78;
      } else if (d.kind === 'exon') {
        var xx = R.exons.filter(function (x) { return x.num === d.num; })[0], bw = 360, bx0 = (W - bw) / 2, bx3 = bx0 + ((d.a - 0.5) / d.len) * bw;
        o += '<line x1="' + (bx0 - 120) + '" y1="' + zy + '" x2="' + (bx0 + bw + 120) + '" y2="' + zy + '" stroke="#555" stroke-width="2"/>';
        o += '<rect x="' + bx0 + '" y="' + (zy - 12) + '" width="' + bw + '" height="24" fill="' + col + '" stroke="#333"/>' + T(bx0 + bw / 2, zy + 4, 'exon ' + d.num + ' (' + fmtN(d.len) + ' nt)', 12, '#111', 'middle');
        o += BP(bx3.toFixed(1), zy - 22, zy + 14) + T(bx3.toFixed(1), zy - 27, 'r.' + fmtN(d.q) + (d.chr ? '   ' + d.chr : '') + ', nt ' + fmtN(d.a) + ' of the exon', 11, '#e02020', 'middle', true);
        y += 64;
      } else { o += T(X0, zy + 4, 'The breakpoint lies outside the exons and introns of the chosen transcript (flanking region or UTR): choose another transcript in the list under the reference file.', 11, '#b36b00'); y += 40; }
      y += 14;
    });
    // derivative chromosome: exons kept on each side of the breakpoint
    var F1 = r.gm.F, S1 = r.gm.S, nF = F1.d.kind === 'out' ? 0 : F1.d.num, s0 = S1.d.kind === 'out' ? 1 : (S1.d.kind === 'intron' ? S1.d.num + 1 : S1.d.num), nS = S1.ref.exons.length;
    var fs0 = Math.max(1, nF - 5), eS = Math.min(nS, s0 + 5), BW = 46, GP = 8, cy = y + 50, x = 60;
    o += T(X0 - 50, y + 8, 'Fusion: ' + F1.ref.name + ' exons ' + (nF ? '1-' + nF : 'none') + (F1.d.kind === 'exon' ? ' (exon ' + nF + ' only in part)' : '') + '  ::  ' + S1.ref.name + ' exons ' + s0 + '-' + nS + (S1.d.kind === 'exon' ? ' (exon ' + s0 + ' only in part)' : '') + '   (' + (r.junction || '') + ')', 12, '#111', null, true);
    if (fs0 > 1) { o += T(x, cy + 4, '...', 14, '#666', 'start'); x += 30; }
    for (var n = fs0; n <= nF; n++) { var part = n === nF && F1.d.kind === 'exon'; o += '<rect x="' + x + '" y="' + (cy - 11) + '" width="' + BW + '" height="22" fill="' + COL.g1 + '" stroke="#333"' + (part ? ' opacity="0.6"' : '') + '/>' + T(x + BW / 2, cy + 4, n, 11, '#111', 'middle'); if (n < nF) o += '<line x1="' + (x + BW) + '" y1="' + cy + '" x2="' + (x + BW + GP) + '" y2="' + cy + '" stroke="#555"/>'; x += BW + GP; }
    var jx = x + 10; o += '<line x1="' + (x - GP + BW * 0) + '" y1="' + cy + '" x2="' + (jx + 20) + '" y2="' + cy + '" stroke="#e02020" stroke-width="2" stroke-dasharray="4,3"/>' + T(jx + 10, cy - 18, 'genomic breakpoint', 11, '#e02020', 'middle', true); x = jx + 30;
    for (var m = s0; m <= eS; m++) { var part2 = m === s0 && S1.d.kind === 'exon'; o += '<rect x="' + x + '" y="' + (cy - 11) + '" width="' + BW + '" height="22" fill="' + COL.g2 + '" stroke="#333"' + (part2 ? ' opacity="0.6"' : '') + '/>' + T(x + BW / 2, cy + 4, m, 11, '#fff', 'middle'); if (m < eS) o += '<line x1="' + (x + BW) + '" y1="' + cy + '" x2="' + (x + BW + GP) + '" y2="' + cy + '" stroke="#555"/>'; x += BW + GP; }
    if (eS < nS) o += T(x + 6, cy + 4, '... ' + nS, 12, '#666', 'start');
    y = cy + 40;
    var svg = '<svg xmlns="http://www.w3.org/2000/svg" width="' + W + '" height="' + y + '" viewBox="0 0 ' + W + ' ' + y + '" ' + F + '><rect width="100%" height="100%" fill="#ffffff"/>' + o + '</svg>';
    return { svg: svg, w: W, h: y, name: (r.name || 'read').replace(/[^\w.-]+/g, '_') + '_genomic_map' };
  }
  function renderGMap(k) {
    var host = $('fu-gmap'); if (!host) return; var r = S.results[k], e = r && gmapSvg(r);
    if (!e) { host.innerHTML = '<span class="text-muted">' + (r && r.ok && r.fusion && r.fusion.indexOf('::') > 0 ? 'No genomic map: load genomic references (GenBank NC_ / NG_ records with mRNA features, with introns) for both genes.' : 'This read has no fusion.') + '</span>'; return; }
    host.innerHTML = e.svg; var sv = host.firstChild; sv.style.maxWidth = '100%'; sv.style.height = 'auto';
  }
  function saveGmap(fmt) {
    var r = S.sel !== null ? S.results[S.sel] : null, e = r && gmapSvg(r); if (!e) return msg('Open a read with a genomic fusion first (genomic references loaded).', 'warning');
    if (fmt === 'svg') return dl(e.name + '.svg', e.svg, 'image/svg+xml');
    var img = new Image(), sc = 2;
    img.onload = function () { var c = document.createElement('canvas'); c.width = e.w * sc; c.height = e.h * sc; var g = c.getContext('2d'); g.fillStyle = '#fff'; g.fillRect(0, 0, c.width, c.height); g.drawImage(img, 0, 0, c.width, c.height);
      c.toBlob(function (b) { if (b) dl(e.name + '.png', b, 'image/png'); else msg('PNG could not be made: save it as SVG instead.', 'warning'); }, 'image/png'); };
    img.onerror = function () { msg('PNG could not be made: save it as SVG instead.', 'warning'); };
    img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(e.svg);
  }

  function msg(t, kind) { var m = $('fu-msg'); if (m) m.innerHTML = t ? '<div class="alert alert-' + (kind || 'info') + ' py-2 mb-2">' + t + '</div>' : ''; }
  function refInfoHtml(i) {
    var r = S.refs[i]; if (!r) return '';
    var h = '<b>' + esc(r.name) + '</b> ' + esc(r.acc) + ', ' + r.seq.length + ' nt, ' + r.exons.length + ' exons' + (r.genomic ? ', ' + r.introns.length + ' introns (genomic record: numbered from the mRNA chosen below)' : '') + (r.cds ? ', CDS from ' + r.cds : '') +
      (r.exons.length ? '' : ' <span class="text-danger">(no exon features and no mRNA: exon numbers cannot be given)</span>');
    if (r.genomic && r.txs.length > 1) h += '<br><label class="small me-1">Transcript for the exon / intron numbers</label><select id="fu-tx' + (i + 1) + '" class="form-select form-select-sm d-inline-block" style="width:auto;max-width:100%">' +
      r.txs.map(function (t, j) { return '<option value="' + j + '"' + (j === r.txIdx ? ' selected' : '') + '>' + esc(t) + '</option>'; }).join('') + '</select>';
    return h;
  }
  function loadRef(i, file) {
    return readFile(file).then(function (u8) {
      var d = readDocs(u8, file.name)[0]; var r = refInfo(d); r.domains = S.doms[i] || []; S.refs[i] = r;
      $('fu-ref' + (i + 1) + '-info').innerHTML = refInfoHtml(i); rebind(i, d);
    }).catch(function (e) { S.refs[i] = null; $('fu-ref' + (i + 1) + '-info').innerHTML = '<span class="text-danger">' + esc(e.message) + '</span>'; });
  }
  function rebind(i, d) {
    var sel = $('fu-tx' + (i + 1)); if (!sel) return;
    sel.addEventListener('change', function () { var r2 = refInfo(d, +sel.value); r2.domains = S.doms[i] || []; S.refs[i] = r2; $('fu-ref' + (i + 1) + '-info').innerHTML = refInfoHtml(i); msg('Transcript changed: click Annotate again to renumber the exons and introns.', 'info'); rebind(i, d); });
  }
  function show(k) {
    var r = S.results[k]; if (!r || !r.doc) return;
    S.sel = k; renderChrom(k); renderProt(k); renderGMap(k);
    if (!S.view) S.view = root.SeqView.mount($('fu-sv'), {});
    var key = 'fu' + (++S.n), bytes = new TextEncoder().encode(SG.toGenBank(r.doc));
    S.view.openBytes(key, r.doc.name + '.gb', bytes, { local: false }); if (S.lastKey) S.view.close(S.lastKey); S.lastKey = key; S.view.select(key);
    [].forEach.call(document.querySelectorAll('#fu-tbl tr[data-k]'), function (tr) { tr.classList.toggle('table-primary', tr.getAttribute('data-k') == k); });
  }
  // ---- fusion protein panel: residues of the 5' gene in one colour, those of the 3' gene in another, the junction residue marked
  function fasta(name, seq) { var o = ['>' + name]; for (var i = 0; i < seq.length; i += 60) o.push(seq.slice(i, i + 60)); return o.join('\n') + '\n'; }
  function renderProt(k) {
    var host = $('fu-prot'); if (!host) return;
    var r = S.results[k];
    if (!r || !r.ok || !r.prot) { host.innerHTML = '<div class="small text-muted">' + (r && r.ok && r.fusion && r.fusion.indexOf('::') > 0 ? 'No protein: the 5\' reference has no CDS feature, so the reading frame is unknown.' : 'No fusion in this read, so there is no fusion protein.') + '</div>'; return; }
    var P = r.prot, nF = r.aaJ, g1 = r.fusion.split('::')[0], g2 = r.fusion.split('::')[1], o = [];
    var col = function (i) { return i < nF ? COL.g1 : (i === nF && r.aaMix ? '#8e44ad' : COL.g2); };
    for (var a = 0; a < P.length; a += 50) {
      var line = '<span style="color:#888">' + ('     ' + (a + 1)).slice(-5) + '</span>  ';
      for (var b = a; b < Math.min(P.length, a + 50); b += 10) {
        var blk = '', cur = null;
        for (var i = b; i < Math.min(P.length, b + 10); i++) { var c = col(i); if (c !== cur) { if (cur !== null) blk += '</span>'; blk += '<span style="color:' + c + (i === nF && r.aaMix ? ';font-weight:bold;text-decoration:underline' : '') + '">'; cur = c; } blk += P.charAt(i); }
        line += blk + '</span> ';
      }
      o.push(line);
    }
    host.innerHTML = '<div class="small mb-2">' + esc(r.prot_text) + '</div>' +
      '<div class="small mb-1"><span style="color:' + COL.g1 + ';font-weight:bold">' + esc(g1) + '</span> &nbsp; <span style="color:' + COL.g2 + ';font-weight:bold">' + esc(g2) + '</span>' + (r.aaMix ? ' &nbsp; <span style="color:#8e44ad;font-weight:bold;text-decoration:underline">junction residue</span>' : '') + '</div>' +
      '<pre style="font-size:12px;line-height:1.5;margin:0;overflow-x:auto;background:#fafbfc;border:1px solid #e3e8ee;border-radius:6px;padding:8px">' + o.join('\n') + '</pre>' + domHtml(r);
  }
  function domHtml(r) {
    var ds = domainStatus(r);
    if (!ds.length) return '<div class="small text-muted mt-2">Domains: load a domain file for each gene (card 1, optional: NCBI GenPept or UniProt GFF) to see which domains stay in the fusion protein.</div>';
    return '<table class="table table-sm mt-2 mb-0" style="font-size:13px"><thead><tr><th>Gene</th><th>Domain</th><th>Residues</th><th>In the fusion protein</th></tr></thead><tbody>' + ds.map(function (d) {
      return '<tr><td>' + esc(d.gene) + '</td><td>' + esc(d.name) + '</td><td>' + d.a + '-' + d.b + '</td><td><span class="badge ' + DOMCOL[d.status] + '">' + esc(d.status) + '</span> <small class="text-muted">' + esc(d.note) + '</small></td></tr>'; }).join('') + '</tbody></table>';
  }
  // ------------------------------------------------------------ domains of the proteins (optional files: NCBI GenPept, UniProt GFF / flat file, or a plain list)
  function parseDomains(text) {
    var out = [], seen = {}, add = function (name, a, b) {
      a = parseInt(a, 10); b = parseInt(b, 10); name = String(name || '').replace(/\s+/g, ' ').trim();
      if (!name || !(a >= 1) || !(b >= a)) return; var k = name + '|' + a + '|' + b; if (seen[k]) return; seen[k] = 1; out.push({ name: name, a: a, b: b });
    };
    text = String(text);
    var lines = text.replace(/\r/g, '').split('\n'), dec = function (v) { try { return decodeURIComponent(v); } catch (e) { return v; } };
    var GFFOK = /^(domain|dna binding|zinc finger|motif|repeat|coiled coil|region)$/i;
    if (/^FEATURES\s+Location/m.test(text) && /^ORIGIN/m.test(text)) {                      // GenPept (protein GenBank): Region features of the CDD
      var cur = null, flush = function () { if (cur && /^(Region|Domain)$/.test(cur.key)) add(cur.name || cur.note, cur.a, cur.b); cur = null; }, inF = false;
      lines.forEach(function (ln) {
        if (/^FEATURES/.test(ln)) { inF = true; return; } if (/^ORIGIN/.test(ln)) { flush(); inF = false; return; } if (!inF) return;
        var m = /^ {5}(\S+)\s+<?(\d+)\.\.>?(\d+)/.exec(ln);
        if (m) { flush(); cur = { key: m[1], a: m[2], b: m[3], name: '', note: '' }; return; }
        if (!cur) return;
        var q = /\/(region_name|note)="?([^"]*)"?/.exec(ln); if (q) { if (q[1] === 'region_name') cur.name = q[2]; else if (!cur.note) cur.note = q[2]; }
      }); flush();
    } else if (/^FT {3}\S/m.test(text)) {                                                    // UniProt flat file
      var ft = null; lines.forEach(function (ln) {
        var m = /^FT {3}(\w+)\s+(\d+)\.\.(\d+)/.exec(ln);
        if (m) { ft = /^(DOMAIN|DNA_BIND|ZN_FING|MOTIF|REPEAT|COILED|REGION)$/.test(m[1]) ? { a: m[2], b: m[3] } : null; return; }
        var q = /^FT {19}\/note="(.*?)"?$/.exec(ln); if (q && ft) { if (!/^Disordered/i.test(q[1])) add(q[1], ft.a, ft.b); ft = null; }
      });
    } else if (lines.some(function (l) { return l.split('\t').length >= 8 && GFFOK.test(l.split('\t')[2] || ''); })) {   // UniProt GFF
      lines.forEach(function (ln) {
        var c = ln.split('\t'); if (c.length < 8 || !GFFOK.test(c[2])) return;
        var nm = /(?:^|;)Note=([^;]*)/.exec(c[8] || ''); var name = nm ? dec(nm[1]) : c[2]; if (/^Disordered/i.test(name)) return; add(name, c[3], c[4]);
      });
    } else {                                                                                    // plain list: name, start, end (tab, comma, space; - or ..)
      lines.forEach(function (ln) { var m = /^\s*(.+?)[\s,;:\t]+(\d+)\s*(?:-|\.\.|–|,|\s)\s*(\d+)\s*$/.exec(ln); if (m && !/^#/.test(ln)) add(m[1], m[2], m[3]); });
    }
    return out.sort(function (x, y) { return x.a - y.a; });
  }
  // what happens to each domain in the fusion protein (numbers are the residues of the native proteins)
  function domainStatus(r) {
    var out = []; if (!r || !r.ok || !r._F || !r._S) return out;
    var nF = r.aaJ || 0, inFrame = r.frame === 'in frame', rS = r.rS || 1, full = r.sMixed ? rS + 1 : rS, endS = r.stopSres ? r.stopSres - 1 : Infinity;
    var put = function (ref, d, kept) {
      var len = d.b - d.a + 1, st = kept >= len ? 'retained' : (kept <= 0 ? 'lost' : 'truncated');
      out.push({ gene: ref.name, name: d.name, a: d.a, b: d.b, status: st, note: st === 'truncated' ? kept + ' of ' + len + ' residues kept' : '' });
    };
    (r._F.domains || []).forEach(function (d) { put(r._F, d, Math.min(d.b, nF) - d.a + 1); });
    (r._S.domains || []).forEach(function (d) {
      if (d.b < rS) return put(r._S, d, 0);
      if (!inFrame) return out.push({ gene: r._S.name, name: d.name, a: d.a, b: d.b, status: 'frame shifted', note: 'not translated in its native frame' });
      put(r._S, d, Math.min(d.b, endS) - Math.max(d.a, full) + 1);
    });
    return out;
  }
  function domainText(r) {
    return domainStatus(r).map(function (d) { return d.gene + ' ' + d.name + ' (' + d.a + '-' + d.b + '): ' + d.status + (d.note ? ' (' + d.note + ')' : ''); }).join('; ');
  }
  var DOMCOL = { retained: 'bg-success', truncated: 'bg-warning text-dark', lost: 'bg-secondary', 'frame shifted': 'bg-danger' };

  // ------------------------------------------------------------ evidence for the fusion: high confidence / review / low confidence, with the reasons
  var EVC = { high: ['High confidence', 'bg-success'], review: ['Review', 'bg-warning text-dark'], low: ['Low confidence', 'bg-danger'] };
  function scoreEvidence(res, parts, cx, hasChrom) {
    var R = [], add = function (k, t) { R.push({ k: k, t: t }); }, rank = { good: 3, fair: 2, low: 1, 'not covered': 0 };
    var minId = Math.min.apply(null, parts.map(function (P) { return P.al.ident; })), idm = parts.map(function (P) { return P.ref.name + ' ' + P.al.ident.toFixed(1) + '%'; }).join(', ');
    add(minId >= 95 ? 'ok' : (minId >= 85 ? 'warn' : 'bad'), 'Identity of the read to the references: ' + idm + (minId >= 95 ? '.' : ' (below 95%: a clone difference, SNP or a poor read).'));
    if (/^intron-intron/.test(res.boundary)) add('ok', 'The breakpoint lies in an intron of both genes (' + res.exon5p + ' :: ' + res.exon3p + '): a genomic breakpoint, as expected for a DNA junction.');
    else if (res.gtext && /^(intron of|exon of)/.test(res.boundary)) add('warn', 'The breakpoint lies in an intron on one side and in an exon on the other (' + res.exon5p + ' :: ' + res.exon3p + ').');
    else add(res.boundary === 'exon-exon junction' ? 'ok' : 'warn', res.boundary === 'exon-exon junction' ? 'The junction lies on an exon-exon boundary of both references.' :
      (/^at the/.test(res.boundary) ? 'The junction lies on an exon boundary on one side only (' + res.boundary + '): the shared bases leave the exact position open.' : 'The junction lies inside an exon: look for an alternative transcript or a genomic breakpoint.'));
    if (res.skipped) add('warn', 'The read also joins exons inside a gene (absent: ' + res.skipped + '). That second junction is not checked against the trace here; look at it in the chromatogram.');
    if (!hasChrom || !cx) add('warn', hasChrom ? 'The chromatogram could not be checked.' : 'No chromatogram was sent from Assembly: the breakpoint rests on the consensus only.');
    else {
      var placed = cx.placed, sp = placed.filter(function (P) { return P.st.span; }), dirs = {}; sp.forEach(function (P) { dirs[P.dir] = 1; });
      if (!placed.length) add('bad', 'No chromatogram matches this consensus.');
      else if (!sp.length) add('bad', 'No read spans the breakpoint (at least 3 bases on each side are needed).');
      else if (dirs.F && dirs.R) add('ok', 'Forward and reverse reads both span the breakpoint.');
      else add('warn', 'Only the ' + (dirs.F ? 'forward' : 'reverse') + ' read spans the breakpoint: there is no independent confirmation.');
      if (sp.length) {
        var worst = sp.reduce(function (w, P) { return rank[P.st.cls] < rank[w] ? P.st.cls : w; }, 'good');
        add(worst === 'good' ? 'ok' : (worst === 'fair' ? 'warn' : 'bad'), 'Trace quality at the breakpoint: ' + cx.q_detail + '.');
        var dl2 = [];
        sp.forEach(function (P) { P.st.dbl.forEach(function (s) {
          var m = /^(\d+) (\w)\/(\w)/.exec(s); if (!m) return; var p0 = +m[1] - 1, d = p0 < cx.zoneA ? cx.zoneA - p0 : (p0 > cx.zoneB ? p0 - cx.zoneB : 0);
          dl2.push(P.dir + ' read, base ' + m[1] + ' (' + m[2] + '/' + m[3] + '), ' + (d ? d + ' base' + (d > 1 ? 's' : '') + ' from the breakpoint' : 'inside the shared bases'));
        }); });
        add(dl2.length ? 'warn' : 'ok', dl2.length ? 'Double peak (second peak >= ' + Math.round(cx.thr * 100) + '% of the main peak): ' + dl2.join('; ') + '. This can be a mixed template (fusion + wild type), noise or contamination.' :
          'No double peaks near the breakpoint (second peak < ' + Math.round(cx.thr * 100) + '% of the main peak).');
        if (/differ/.test(cx.fr)) add('bad', 'Forward and reverse disagree: ' + cx.fr + '.'); else if (dirs.F && dirs.R) add('ok', 'Forward and reverse agree at every base near the breakpoint.');
        var mm = []; sp.forEach(function (P) { if (P.st.mm) mm.push(P.dir + ' read ' + P.st.mm); });
        add(mm.length ? 'warn' : 'ok', mm.length ? 'Base calls differ from the consensus near the breakpoint (' + mm.join(', ') + ' position(s)).' : 'Base calls agree with the consensus near the breakpoint.');
      }
    }
    var bad = R.filter(function (x) { return x.k === 'bad'; }).length, warn = R.filter(function (x) { return x.k === 'warn'; }).length, ok = R.length - bad - warn;
    var level = bad ? 'low' : (warn ? 'review' : 'high');
    return { level: level, label: EVC[level][0], reasons: R, ok: ok, total: R.length, text: ok + ' of ' + R.length + ' checks passed' };
  }
  function evidHtml(r) {
    var e = r && r.evidence; if (!e) return '';
    var ico = { ok: '<span style="color:#2d7d32;font-weight:bold">✓</span>', warn: '<span style="color:#e69500;font-weight:bold">!</span>', bad: '<span style="color:#d32f2f;font-weight:bold">✕</span>' };
    return '<div class="mb-2"><span class="badge ' + EVC[e.level][1] + ' me-2" style="font-size:13px">' + esc(e.label) + '</span><span class="small text-muted">' + esc(e.text) + '</span>' +
      '<ul class="small mb-1 mt-1" style="list-style:none;padding-left:0">' + e.reasons.map(function (x) { return '<li style="margin-bottom:2px">' + ico[x.k] + ' ' + esc(x.t) + '</li>'; }).join('') + '</ul></div>';
  }

  // ------------------------------------------------------------ PDF report (written here, no library: text in the standard fonts, the chromatogram as a JPEG)
  function pdfClean(t) {
    return String(t == null ? '' : t).replace(/≥/g, '>=').replace(/≤/g, '<=').replace(/[–—−]/g, '-').replace(/[‘’′]/g, "'").replace(/[“”]/g, '"')
      .replace(/…/g, '...').replace(/±/g, '+/-').replace(/×/g, 'x').replace(/→/g, '->').replace(/✓/g, 'ok').replace(/✕/g, 'x').replace(/[^\x20-\x7e\n]/g, '?');
  }
  function pdfEsc(t) { return pdfClean(t).replace(/\\/g, '\\\\').replace(/\(/g, '\\(').replace(/\)/g, '\\)'); }
  function PDF(measure) {
    var W = 595, H = 842, M = 40, pages = [], cur = null, imgs = [], P = {};
    var mw = measure || function (t, f, sz) {
      if (f === 'F3') return t.length * 0.6 * sz;
      var c = PDF._c || (PDF._c = document.createElement('canvas').getContext('2d')); c.font = (f === 'F2' ? 'bold ' : '') + sz + 'px Helvetica, Arial, sans-serif'; return c.measureText(t).width;
    };
    var rgb = function (c) { return (c || [0, 0, 0]).map(function (v) { return v.toFixed(3); }).join(' '); };
    P.newPage = function () { cur = { ops: [], y: M, im: [] }; pages.push(cur); };
    P.ensure = function (h) { if (!cur || cur.y + h > H - M - 14) P.newPage(); };
    P.gap = function (n) { if (cur) cur.y += n; };
    P.text = function (t, o) {
      o = o || {}; var f = o.font || 'F1', sz = o.size || 10, lead = o.lead || sz * 1.35, x0 = M + (o.indent || 0), maxw = o.width || (W - M - x0), lines = [];
      pdfClean(t).split('\n').forEach(function (para) {
        var words = para.split(' '), line = '';
        words.forEach(function (w) {
          while (mw(w, f, sz) > maxw && w.length > 1) { var k = w.length; while (k > 1 && mw(w.slice(0, k), f, sz) > maxw) k--; if (line) { lines.push(line); line = ''; } lines.push(w.slice(0, k)); w = w.slice(k); }
          var tl = line ? line + ' ' + w : w; if (mw(tl, f, sz) <= maxw || !line) line = tl; else { lines.push(line); line = w; }
        });
        lines.push(line);
      });
      lines.forEach(function (ln) { P.ensure(lead); cur.ops.push('BT /' + f + ' ' + sz + ' Tf ' + rgb(o.color) + ' rg ' + x0.toFixed(1) + ' ' + (H - cur.y - sz).toFixed(1) + ' Td (' + pdfEsc(ln) + ') Tj ET'); cur.y += lead; });
    };
    P.kv = function (k, v) {
      P.ensure(14); cur.ops.push('BT /F2 9.5 Tf 0.25 0.25 0.25 rg ' + M + ' ' + (H - cur.y - 9.5).toFixed(1) + ' Td (' + pdfEsc(k) + ') Tj ET');
      P.text(v === '' || v == null ? '-' : v, { size: 9.5, indent: 150 });
    };
    P.rect = function (x, y, w, h, c) { cur.ops.push(rgb(c) + ' rg ' + x.toFixed(1) + ' ' + (H - y - h).toFixed(1) + ' ' + w.toFixed(1) + ' ' + h.toFixed(1) + ' re f'); };
    P.badge = function (t, c) {
      var w = mw(pdfClean(t), 'F2', 10) + 14; P.ensure(18); P.rect(M, cur.y, w, 16, c);
      cur.ops.push('BT /F2 10 Tf 1 1 1 rg ' + (M + 7) + ' ' + (H - cur.y - 12).toFixed(1) + ' Td (' + pdfEsc(t) + ') Tj ET'); return w;
    };
    P.hr = function () { P.ensure(8); P.rect(M, cur.y + 2, W - 2 * M, 0.6, [0.8, 0.82, 0.85]); cur.y += 8; };
    P.image = function (img, wmax) {
      var w = Math.min(wmax || W - 2 * M, W - 2 * M), h = w * img.h / img.w; if (h > H - 2 * M - 30) { h = H - 2 * M - 30; w = h * img.w / img.h; }
      P.ensure(h + 4); var idx = imgs.indexOf(img); if (idx < 0) { imgs.push(img); idx = imgs.length - 1; }
      cur.im.push(idx); cur.ops.push('q ' + w.toFixed(1) + ' 0 0 ' + h.toFixed(1) + ' ' + M + ' ' + (H - cur.y - h).toFixed(1) + ' cm /Im' + (idx + 1) + ' Do Q'); cur.y += h + 6;
    };
    P.pages = function () { return pages.length; };
    P.build = function (footer) {
      pages.forEach(function (pg, i) { pg.ops.push('BT /F1 8 Tf 0.5 0.5 0.5 rg ' + M + ' 24 Td (' + pdfEsc((footer || '') + '   page ' + (i + 1) + ' of ' + pages.length) + ') Tj ET'); });
      var chunks = [], off = 0, offs = [], put = function (x) {
        var u = x; if (typeof x === 'string') { u = new Uint8Array(x.length); for (var i = 0; i < x.length; i++) u[i] = x.charCodeAt(i) & 255; } chunks.push(u); off += u.length; };
      var nI = imgs.length, first = 6 + nI, nObj = 5 + nI + pages.length * 2, kids = pages.map(function (_, i) { return (first + 2 * i) + ' 0 R'; }).join(' ');
      put('%PDF-1.4\n%âãÏÓ\n');
      var o = function (n, body) { offs[n] = off; put(n + ' 0 obj\n' + body + '\nendobj\n'); };
      o(1, '<< /Type /Catalog /Pages 2 0 R >>'); o(2, '<< /Type /Pages /Kids [' + kids + '] /Count ' + pages.length + ' >>');
      o(3, '<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>'); o(4, '<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>'); o(5, '<< /Type /Font /Subtype /Type1 /BaseFont /Courier /Encoding /WinAnsiEncoding >>');
      imgs.forEach(function (im, i) {
        offs[6 + i] = off; put((6 + i) + ' 0 obj\n<< /Type /XObject /Subtype /Image /Width ' + im.w + ' /Height ' + im.h + ' /ColorSpace /DeviceRGB /BitsPerComponent 8 /Filter /DCTDecode /Length ' + im.bytes.length + ' >>\nstream\n');
        put(im.bytes); put('\nendstream\nendobj\n');
      });
      var xo = imgs.map(function (_, i) { return '/Im' + (i + 1) + ' ' + (6 + i) + ' 0 R'; }).join(' ');
      pages.forEach(function (pg, i) {
        var pn = first + 2 * i, cn = pn + 1, stream = pg.ops.join('\n');
        o(pn, '<< /Type /Page /Parent 2 0 R /MediaBox [0 0 ' + W + ' ' + H + '] /Resources << /Font << /F1 3 0 R /F2 4 0 R /F3 5 0 R >> /XObject << ' + xo + ' >> >> /Contents ' + cn + ' 0 R >>');
        o(cn, '<< /Length ' + stream.length + ' >>\nstream\n' + stream + '\nendstream');
      });
      var xr = off; put('xref\n0 ' + (nObj + 1) + '\n0000000000 65535 f \n');
      for (var n = 1; n <= nObj; n++) put(('0000000000' + offs[n]).slice(-10) + ' 00000 n \n');
      put('trailer\n<< /Size ' + (nObj + 1) + ' /Root 1 0 R >>\nstartxref\n' + xr + '\n%%EOF\n');
      var tot = 0; chunks.forEach(function (c) { tot += c.length; }); var out = new Uint8Array(tot), p = 0; chunks.forEach(function (c) { out.set(c, p); p += c.length; }); return out;
    };
    return P;
  }
  function chromFigure(r) {                 // the chromatogram around the breakpoint as a JPEG (window +-18 bases)
    if (!r.cx) return Promise.resolve(null);
    var V = chromBuild(r.cx, 15, 18), w = V.LM + V.W, h = V.Ht;
    var svg = '<svg xmlns="http://www.w3.org/2000/svg" width="' + w + '" height="' + h + '" viewBox="0 0 ' + w + ' ' + h + '" font-family="monospace"><rect width="100%" height="100%" fill="#fff"/>' + V.lab + '<g transform="translate(' + V.LM + ',0)">' + V.dat + '</g></svg>';
    return new Promise(function (ok) {
      var img = new Image(); img.onload = function () {
        var c = document.createElement('canvas'), sc = 2; c.width = w * sc; c.height = h * sc; var g = c.getContext('2d'); g.fillStyle = '#fff'; g.fillRect(0, 0, c.width, c.height); g.drawImage(img, 0, 0, c.width, c.height);
        var b64 = c.toDataURL('image/jpeg', 0.92).split(',')[1], bin = atob(b64), u = new Uint8Array(bin.length); for (var i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i);
        ok({ bytes: u, w: c.width, h: c.height });
      };
      img.onerror = function () { ok(null); }; img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(svg);
    });
  }
  var LVC = { high: [0.13, 0.55, 0.25], review: [0.85, 0.55, 0], low: [0.78, 0.17, 0.17] }, STC = { retained: [0.13, 0.55, 0.25], truncated: [0.85, 0.55, 0], lost: [0.4, 0.4, 0.4], 'frame shifted': [0.78, 0.17, 0.17] };
  function reportPage(p, r, fig, i, n) {
    p.newPage();
    p.text('SangeRly - fusion gene report', { font: 'F2', size: 16, color: [0.04, 0.16, 0.36] });
    p.text('Read ' + r.name + '   |   ' + (i + 1) + ' of ' + n + '   |   ' + new Date().toISOString().slice(0, 10), { size: 9, color: [0.4, 0.4, 0.4] });
    p.gap(4); p.hr();
    p.text(r.fusion + (r.exon5p ? '   (' + r.exon5p + ' :: ' + r.exon3p + ')' : ''), { font: 'F2', size: 13 }); p.gap(2);
    if (r.evidence) {
      p.badge(r.evidence.label, LVC[r.evidence.level]); p.text(r.evidence.text, { size: 9, color: [0.4, 0.4, 0.4], indent: 130, lead: 0 }); p.gap(20);
      r.evidence.reasons.forEach(function (x) {
        p.text((x.k === 'ok' ? '[ok]  ' : x.k === 'warn' ? '[!]   ' : '[x]   ') + x.t, { size: 9, indent: 4, color: x.k === 'ok' ? [0.1, 0.1, 0.1] : (x.k === 'warn' ? LVC.review : LVC.low) });
      });
      p.gap(6);
    }
    p.text('Breakpoint', { font: 'F2', size: 11, color: [0.04, 0.16, 0.36] });
    p.kv('Orientation of the read', r.orient); p.kv("5' gene: exon kept", r.exon5p); p.kv("3' gene: exon kept", r.exon3p);
    p.kv('Junction', (r.boundary || '') + (r.junction ? '; ' + r.junction : '')); p.kv('Microhomology', r.shared || 'none'); if (r.range) p.kv('Equivalent positions', r.range);
    p.kv('Exons present in the read', (r.path5 || '') + ' :: ' + (r.path3 || '')); if (r.skipped) p.kv('Exons absent (skipped)', r.skipped);
    if (r.touch) p.kv('Touched by shared bases only', r.touch + ' (not part of the fusion)');
    p.kv('Breakpoint in the read', r.jpos); p.kv("5' position", r.pos5); p.kv("3' position", r.pos3); p.kv('Reading frame', r.frame || 'unknown'); p.kv('Identity', r.ident);
    p.kv('References', (r._F ? r._F.name + ' ' + r._F.acc : '') + ' ; ' + (r._S ? r._S.name + ' ' + r._S.acc : ''));
    if (r.explain) { p.gap(3); p.text(r.explain, { size: 9.5 }); }
    p.gap(8);
    p.text('Fusion protein', { font: 'F2', size: 11, color: [0.04, 0.16, 0.36] });
    p.text(r.prot_text || "No protein could be predicted (the 5' reference has no CDS feature).", { size: 9.5 });
    var ds = domainStatus(r);
    if (ds.length) {
      p.gap(4); p.text('Protein domains (residue numbers of the native proteins)', { font: 'F2', size: 9.5 });
      ds.forEach(function (d) { p.text(d.gene + '  ' + d.name + '  (' + d.a + '-' + d.b + ')  ' + d.status.toUpperCase() + (d.note ? '  - ' + d.note : ''), { size: 9, indent: 4, color: STC[d.status] || [0, 0, 0] }); });
    }
    if (r.prot) {
      p.gap(6); p.text("Sequence (5' gene up to residue " + r.aaJ + (r.aaMix ? ', residue ' + (r.aaJ + 1) + ' made of both genes' : '') + ", then the 3' gene)", { size: 8.5, color: [0.4, 0.4, 0.4] });
      for (var a = 0; a < r.prot.length; a += 70) p.text(('     ' + (a + 1)).slice(-5) + '  ' + r.prot.slice(a, a + 70).replace(/(.{10})/g, '$1 '), { font: 'F3', size: 7.5, lead: 10 });
    }
    if (fig) { p.ensure(40 + (515 * fig.h / fig.w)); p.gap(8); p.text('Chromatogram at the breakpoint (window +-18 bases; top to bottom: gene 1, gene 2, consensus, reads with Phred)', { font: 'F2', size: 9.5, color: [0.04, 0.16, 0.36] }); p.gap(2); p.image(fig); }
    if (r.cx) { p.text('Quality: ' + r.cx.q_detail, { size: 8.5, color: [0.35, 0.35, 0.35] }); p.text('Double peaks: ' + r.cx.dbl + '.   Forward / reverse: ' + r.cx.fr + '.', { size: 8.5, color: [0.35, 0.35, 0.35] }); }
    p.gap(6);
    p.text('Exon numbers follow the order of the exon features in the reference files (or their /number). The shared bases fit both genes, so the breakpoint can be placed a few bases earlier or later without changing the read.', { size: 8, color: [0.5, 0.5, 0.5] });
  }
  function makePdf() {
    var list = S.results.filter(function (r) { return r.ok && r.fusion && r.fusion.indexOf('::') > 0; });
    if (!list.length) return msg('No fusion to report yet: click Annotate first.', 'warning');
    msg('Making the PDF ...', 'info'); var p = PDF(), chain = Promise.resolve();
    list.forEach(function (r, i) { chain = chain.then(function () { return chromFigure(r); }).then(function (fig) { reportPage(p, r, fig, i, list.length); }); });
    chain.then(function () { dl('SangeRly_fusion_report.pdf', new Blob([p.build('SangeRly fusion report')], { type: 'application/pdf' })); msg(''); })
      .catch(function (e) { msg('The PDF could not be made: ' + esc(e.message), 'danger'); });
  }
  function chkCell(r) {
    if (r.evidence) {
      var e = r.evidence, bad = e.reasons.filter(function (x) { return x.k !== 'ok'; })[0];
      return '<td><span class="badge ' + EVC[e.level][1] + '">' + esc(e.label) + '</span><br><small class="text-muted">' + esc(e.text) + (bad ? '<br>' + esc(bad.t.length > 70 ? bad.t.slice(0, 68) + '...' : bad.t) : '') + '</small></td>';
    }
    if (!r.hasChrom) return '<td><small class="text-muted">-</small></td>';
    return '<td><small class="text-muted">' + esc(r.chk_note || 'no breakpoint') + '</small></td>';
  }
  function table() {
    var h = '<table class="table table-sm table-hover mb-0" id="fu-tbl"><thead><tr><th>Read</th><th>Fusion</th><th>5\' gene</th><th>3\' gene</th><th>Junction</th><th>5\' position</th><th>3\' position</th><th>Frame</th><th>Identity</th><th>Evidence</th><th>Save</th></tr></thead><tbody>';
    S.results.forEach(function (r, k) {
      h += '<tr data-k="' + k + '" style="cursor:pointer"><td>' + esc(r.name) + (r.orient === 'reverse complement' ? ' <span class="badge bg-secondary">rc</span>' : '') + '</td>' +
        (r.ok ? '<td><b>' + esc(r.fusion) + '</b></td><td>' + esc(r.g1 && r.fusion.indexOf('::') > 0 ? r.fusion.split('::')[0] + ' ' + r.ex5 : r.ex5) + '</td><td>' + esc(r.fusion.indexOf('::') > 0 ? r.fusion.split('::')[1] + ' ' + r.ex3 : r.ex3) + '</td><td>' + esc(r.junction) + (r.boundary ? '<br><small class="text-muted">' + esc(r.boundary) + '</small>' : '') + (r.skipped ? '<br><small class="text-muted">exons absent: ' + esc(r.skipped) + '</small>' : '') + (r.touch ? '<br><small class="text-muted">also touches ' + esc(r.touch) + ' (shared bases only, not in the fusion)</small>' : '') + '</td><td>' + esc(r.pos5) + '</td><td>' + esc(r.pos3) + '</td><td>' + esc(r.frame) + (r.prot_len ? '<br><small class="text-muted">' + r.prot_len + ' aa</small>' : '') + '</td><td><small>' + esc(r.ident) + '</small></td>' + chkCell(r) +
          '<td><button class="btn btn-outline-secondary btn-sm" data-save="gb" data-k="' + k + '">GB</button> <button class="btn btn-outline-secondary btn-sm" data-save="dna" data-k="' + k + '">DNA</button></td>'
          : '<td colspan="10" class="text-danger">' + esc(r.msg || 'failed') + '</td>') + '</tr>';
    });
    $('fu-res').innerHTML = h + '</tbody></table>';
  }
  function pick(accept, multiple, done) {   // a file chooser that Shiny does not bind
    var i = document.createElement('input'); i.type = 'file'; i.accept = accept; i.multiple = !!multiple;
    i.addEventListener('change', function () { done([].slice.call(i.files)); }); i.click();
  }
  function run() {
    if (!S.refs[0] || !S.refs[1]) return msg('Load both reference transcripts first (GenBank or SnapGene with exon features).', 'warning');
    var files = S.reads || [], txt = $('fu-paste').value.trim(), jobs = [];
    files.forEach(function (f) { jobs.push(readFile(f).then(function (u8) {
      var t = new TextDecoder().decode(u8.subarray(0, 200)).trim(); if (!/^>/.test(t)) throw new Error('not a FASTA file (use the consensus FASTA from Assembly)'); return readDocs(u8, f.name); }).catch(function (e) { return [{ name: f.name, err: f.name + ': ' + e.message }]; })); });
    if (txt) jobs.push(Promise.resolve(/^>/.test(txt) ? SG.parseFasta(txt) : SG.parseFasta('>read\n' + txt)));
    (S.asm || []).forEach(function (a) { var d = SG.parseFasta('>' + a.name + '\n' + a.seq)[0]; d._chrom = { reads: a.reads }; jobs.push(Promise.resolve([d])); });
    if (!jobs.length) return msg('Add one or more reads (files or pasted FASTA).', 'warning');
    var minScore = Math.max(10, 2 * (parseInt($('fu-min').value, 10) || 25));
    msg('Annotating ...'); $('fu-go').disabled = true;
    Promise.all(jobs).then(function (lists) {
      var docs = [].concat.apply([], lists); S.results = [];
      var step = function (i) {
        if (i >= docs.length) { $('fu-go').disabled = false; table(); renderSummary(); msg(S.results.filter(function (r) { return r.ok && r.fusion.indexOf('::') > 0; }).length + ' of ' + docs.length + ' read(s) show the fusion. Click a row to open it below.', 'success'); var k = S.results.findIndex(function (r) { return r.doc; }); if (k >= 0) { var sec = $('fu-sec-in'); if (sec) sec.open = false; show(k); } return; }
        var d = docs[i];
        try { S.results.push(d.err ? { name: d.name, ok: false, msg: d.err } : annotate(d, S.refs[0], S.refs[1], minScore)); }
        catch (e) { S.results.push({ name: d.name, ok: false, msg: e.message }); }
        msg('Annotating ' + (i + 1) + ' / ' + docs.length + ' ...'); setTimeout(function () { step(i + 1); }, 0);
      };
      step(0);
    });
  }
  function saveOne(k, fmt) {
    var r = S.results[k]; if (!r || !r.doc) return;
    if (fmt === 'gb') dl(r.doc.name + '_fusion.gb', SG.toGenBank(r.doc)); else dl(r.doc.name + '_fusion.dna', new Blob([SG.toSnapGene(r.doc, false)], { type: 'application/octet-stream' }));
  }
  function init() {
    if (!$('fu-root') || $('fu-root').__init) return; $('fu-root').__init = true;
    var REF = '.gb,.gbk,.gbff,.genbank,.dna,.rna';
    [0, 1].forEach(function (i) { $('fu-ref' + (i + 1)).addEventListener('click', function () { pick(REF, false, function (f) {
      if (!f.length) return; $('fu-ref' + (i + 1) + '-name').textContent = f[0].name; loadRef(i, f[0]); }); }); });
    $('fu-reads').addEventListener('click', function () { pick('.fasta,.fa,.fas,.fna,.fsa,.txt', true, function (f) {
      S.reads = f; $('fu-reads-name').textContent = f.length ? f.map(function (x) { return x.name; }).join(', ') : 'No file chosen'; }); });
    $('fu-go').addEventListener('click', run);
    [0, 1].forEach(function (i) { $('fu-dom' + (i + 1)).addEventListener('click', function () { pick('.gp,.gb,.gbk,.gff,.gff3,.txt,.tsv,.csv,.dat', false, function (f) {
      if (!f.length) return; readFile(f[0]).then(function (u8) {
        var d = parseDomains(new TextDecoder().decode(u8)); S.doms[i] = d; if (S.refs[i]) S.refs[i].domains = d;
        $('fu-dom' + (i + 1) + '-info').innerHTML = d.length ? d.length + ' domain(s): ' + d.slice(0, 6).map(function (x) { return esc(x.name) + ' ' + x.a + '-' + x.b; }).join('; ') + (d.length > 6 ? ' ...' : '') : '<span class="text-danger">No domains found in this file.</span>';
        if (S.sel !== null) renderProt(S.sel); table();
      }); }); }); });
    $('fu-pdf').addEventListener('click', makePdf);
    $('fu-prot-fa').addEventListener('click', function () { var r = S.sel !== null ? S.results[S.sel] : null; if (!r || !r.prot) return msg('Click a result row that has a fusion protein first.', 'warning');
      dl((r.name || 'read').replace(/[^\w.-]+/g, '_') + '_fusion_protein.fasta', fasta(r.name + ' ' + r.fusion + ' fusion protein (' + r.prot_len + ' aa)', r.prot)); });
    $('fu-tx-fa').addEventListener('click', function () { var r = S.sel !== null ? S.results[S.sel] : null; if (!r || !r.ftx) return msg('Click a result row that has a fusion first.', 'warning');
      dl((r.name || 'read').replace(/[^\w.-]+/g, '_') + '_fusion_transcript.fasta', fasta(r.name + ' ' + r.fusion + ' fusion transcript (references joined at the breakpoint of the read)', r.ftx)); });
    $('fu-gmap-png').addEventListener('click', function () { saveGmap('png'); });
    $('fu-gmap-svg').addEventListener('click', function () { saveGmap('svg'); });
    $('fu-sum-only').addEventListener('change', renderSummary);
    $('fu-sum-csv').addEventListener('click', function () { var G = smRows(); if (!G.length) return msg('Annotate reads that carry a fusion first.', 'warning'); dl('fusion_summary.csv', sumCsv(), 'text/csv;charset=utf-8'); });
    $('fu-sum-copy').addEventListener('click', function () { var G = smRows(); if (!G.length) return; var t = sumCsv().replace(/^\ufeff/, '').split('\r\n').map(function (l) { return l.replace(/("([^"]|"")*"|[^,]*)(,|$)/g, function (m, a, b, c) { return a.replace(/^"|"$/g, '').replace(/""/g, '"') + (c ? '\t' : ''); }); }).join('\n'); (navigator.clipboard ? navigator.clipboard.writeText(t) : Promise.reject()).then(function () { msg('Summary copied: paste it into Excel.', 'success'); }, function () { msg('Copy is not possible here: use Save table (CSV).', 'warning'); }); });
    $('fu-sum-map-png').addEventListener('click', function () { saveSvgFile(mapSvg(smRows()), 'fusion_exon_map', 'png'); });
    $('fu-sum-map-svg').addEventListener('click', function () { saveSvgFile(mapSvg(smRows()), 'fusion_exon_map', 'svg'); });
    $('fu-chrom-png').addEventListener('click', function () { saveChrom('png'); });
    $('fu-chrom-svg').addEventListener('click', function () { saveChrom('svg'); });
    $('fu-win').addEventListener('change', function () { if (S.sel !== null) renderChrom(S.sel); });
    $('fu-zoom-in').addEventListener('click', function () { setZoom(CHZ.cw * 1.25 + 1); });
    $('fu-zoom-out').addEventListener('click', function () { setZoom(CHZ.cw / 1.25 - 1); });
    $('fu-zoom-fit').addEventListener('click', fitZoom);
    $('fu-zoom-100').addEventListener('click', function () { CHZ.cw = 15; if (S.sel !== null) renderChrom(S.sel, true); });
    $('fu-res').addEventListener('click', function (e) {
      var b = e.target.closest('[data-save]'); if (b) { e.stopPropagation(); return saveOne(+b.getAttribute('data-k'), b.getAttribute('data-save')); }
      var tr = e.target.closest('tr[data-k]'); if (tr) show(+tr.getAttribute('data-k'));
    });
    $('fu-all-gb').addEventListener('click', function () { var d = S.results.filter(function (r) { return r.doc; }); if (!d.length) return; dl('fusion_annotated.gb', d.map(function (r) { return SG.toGenBank(r.doc); }).join('')); });
    $('fu-all-dna').addEventListener('click', function () { S.results.forEach(function (r, k) { if (r.doc) setTimeout(function () { saveOne(k, 'dna'); }, 400 * k); }); });
    $('fu-csv').addEventListener('click', function () {
      var cols = [['name', 'Read'], ['orient', 'Orientation of the read'], ['fusion', 'Fusion (5\' gene::3\' gene)'], ['exon5p', "5' gene: exon kept at the junction"], ['exon3p', "3' gene: exon kept at the junction"],
        ['boundary', 'Junction type'], ['junction', 'Junction detail'], ['shared', 'Microhomology (bases that fit both genes)'], ['range', 'Equivalent breakpoint positions'], ['touch', 'Exons touched by the shared bases only (NOT in the fusion)'], ['path5', "Exons present in the read, 5' gene"], ['path3', "Exons present in the read, 3' gene"], ['skipped', 'Exons absent from the read (skipped)'], ['jpos', 'Breakpoint in the read'],
        ['pos5', "5' position"], ['pos3', "3' position"], ['gpos5', "5' genomic position (chromosome)"], ['gpos3', "3' genomic position (chromosome)"], ['gint5', "5' intron: nt after previous exon / before next exon"], ['gint3', "3' intron: nt after previous exon / before next exon"], ['frame', 'Reading frame'], ['prot_len', 'Fusion protein length (aa)'], ['prot_text', 'Fusion protein in words'], ['prot', 'Fusion protein sequence'], ['ident', 'Identity to the references'], ['explain', 'In words'],
        ['ev_level', 'Evidence level'], ['ev_text', 'Evidence: checks and reasons'], ['dom_text', 'Protein domains'], ['isoform', 'Isoform (e5\'-exon, letter of the 3\' gene, 3\'-exon)'], ['amplicon', 'Size of the sequence (nt)'], ['bases5', "Bases of the 5' gene"], ['bases3', "Bases of the 3' gene"], ['exons_absent', 'Absent exons'], ['primer_cover', 'Primer cover'], ['chk_verdict', 'Breakpoint check (trace)'], ['chk_quality', 'Trace quality'], ['chk_quality_detail', 'Trace quality per read'], ['chk_double_peaks', 'Double peaks'], ['chk_fr', 'Forward / reverse'], ['chk_note', 'Check note'], ['msg', 'Message']];
      var q = function (v) { v = String(v == null ? '' : v); return /[",\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; };
      S.results.forEach(function (r) { r.dom_text = r.ok ? domainText(r) : ''; });
      dl('fusion_report.csv', '\ufeff' + [cols.map(function (c) { return q(c[1]); }).join(',')].concat(S.results.map(function (r) { return cols.map(function (c) { return q(r[c[0]]); }).join(','); })).join('\r\n'), 'text/csv');
    });
    $('fu-refs-num').addEventListener('click', function () {
      S.refs.forEach(function (r, i) { if (r) setTimeout(function () { dl(r.name + '_' + r.acc + '_numbered_exons.gb', SG.toGenBank(numberRefExons(r.doc, r.txIdx))); }, 400 * i); });
    });
  }
  var regMsg = function () { if (root.Shiny && root.Shiny.addCustomMessageHandler) root.Shiny.addCustomMessageHandler('fusion_load', receive); else setTimeout(regMsg, 100); };
  if (typeof document !== 'undefined') regMsg();
  root.SangerlyFusion = { _mapFor: function (results) { S.results = results; return mapSvg(smRows()); }, _reportPage: reportPage, _pdf: PDF, _parseDomains: parseDomains, _domainStatus: domainStatus, annotate: annotate, gmapSvg: gmapSvg, refInfo: refInfo, readDocs: readDocs, numberRefExons: numberRefExons, init: init };
  if (typeof document !== 'undefined') {
    var tryInit = function () { if (root.SeqIO && root.SeqView && document.getElementById('fu-root')) init(); else setTimeout(tryInit, 150); };
    if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', tryInit); else tryInit();
  }
})(typeof window !== 'undefined' ? window : globalThis);
