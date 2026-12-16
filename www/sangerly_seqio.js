/* SangeRly - sequence file input / output for the Open tab's SnapGene-like viewer.
 *   read : GenBank (.gb .gbk .gbff, many records), SnapGene (.dna .rna), FASTA
 *   write: GenBank, SnapGene (.dna / .rna), FASTA
 * No dependencies. Everything is 1-based and inclusive for features / primers (same as GenBank and SnapGene).
 * A "doc" is   { name, type:'DNA'|'RNA', topology:'linear'|'circular', seq:'ACGT..' (upper case, T also for RNA),
 *                features:[{name,type,dir,color,segs:[{s,e,c}],q:[[key,value]],visible,translated}], primers:[...], meta:{...} }
 */
(function (root) {
  'use strict';
  var SeqIO = {};

  // ---------------------------------------------------------------- basic sequence helpers
  var COMP = { A: 'T', C: 'G', G: 'C', T: 'A', U: 'A', R: 'Y', Y: 'R', K: 'M', M: 'K', S: 'S', W: 'W', B: 'V', V: 'B', D: 'H', H: 'D', N: 'N', '-': '-', '.': '.', '*': '*' };
  SeqIO.COMP = COMP;
  SeqIO.revcomp = function (s) {
    var o = new Array(s.length), n = s.length;
    for (var i = 0; i < n; i++) { var c = s.charAt(n - 1 - i), u = c.toUpperCase(), r = COMP[u] || 'N'; o[i] = (c === u) ? r : r.toLowerCase(); }
    return o.join('');
  };
  SeqIO.IUPAC = { A: 'A', C: 'C', G: 'G', T: 'T', R: 'AG', Y: 'CT', K: 'GT', M: 'AC', S: 'CG', W: 'AT', B: 'CGT', D: 'AGT', H: 'ACT', V: 'ACG', N: 'ACGT' };

  var BASES = 'TCAG';
  var AA_STD = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
  var AA_VMT = 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG';
  var AA_YEAST = 'FFLLSSSSYY**CC*WTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
  var AA_INV = 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG';
  SeqIO.TABLES = { 1: ['Standard', AA_STD], 2: ['Vertebrate mitochondrial', AA_VMT], 3: ['Yeast mitochondrial', AA_YEAST], 4: ['Mold / protozoan mitochondrial', AA_STD.replace('**CC*W', '**CCWW')],
    5: ['Invertebrate mitochondrial', AA_INV], 11: ['Bacterial / plastid', AA_STD] };
  var codonIdx = function (c) {
    var a = BASES.indexOf(c.charAt(0)), b = BASES.indexOf(c.charAt(1)), d = BASES.indexOf(c.charAt(2));
    return (a < 0 || b < 0 || d < 0) ? -1 : a * 16 + b * 4 + d;
  };
  SeqIO.translate = function (s, table, toStop) {
    var aa = (SeqIO.TABLES[table || 1] || SeqIO.TABLES[1])[1], out = [];
    s = s.toUpperCase().replace(/U/g, 'T');
    for (var i = 0; i + 2 < s.length; i += 3) {
      var k = codonIdx(s.substr(i, 3)), ch = k < 0 ? 'X' : aa.charAt(k);
      if (toStop && ch === '*') break;
      out.push(ch);
    }
    return out.join('');
  };
  SeqIO.AA3 = { A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly', H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser', T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', '*': 'Stop', X: 'Xaa' };

  // ---------------------------------------------------------------- feature types: default name, colour, arrow
  SeqIO.FEATURE_TYPES = {
    'misc_feature': ['miscellaneous', '#a6acb3', 0], 'regulatory': ['regulatory region', '#ffffff', 0], "5'UTR": ["5' UTR", '#a6acb3', 0], "3'UTR": ["3' UTR", '#a6acb3', 0],
    'primer_bind': ['primer binding site', '#a020f0', 1], 'gene': ['gene', '#a6acb3', 1], 'CDS': ['CDS', '#993366', 1], 'mat_peptide': ['mature peptide', '#cc99b2', 0],
    'sig_peptide': ['signal peptide', '#cc99b2', 0], 'promoter': ['promoter', '#00ff00', 1], 'terminator': ['terminator', '#f51d30', 0], 'rep_origin': ['origin of replication', '#ffff00', 1],
    'protein_bind': ['protein binding site', '#a6acb3', 0], 'enhancer': ['enhancer', '#009999', 0], 'polyA_signal': ['polyA signal', '#f51d30', 1], 'RBS': ['ribosome binding site', '#6bb7ff', 1],
    'mRNA': ['mRNA', '#ff9900', 1], 'exon': ['exon', '#ffcc66', 1], 'intron': ['intron', '#c0c0c0', 1], 'tRNA': ['tRNA', '#ff6666', 1], 'rRNA': ['rRNA', '#ff6666', 1],
    'ncRNA': ['ncRNA', '#ff9999', 1], 'misc_RNA': ['RNA', '#ff9999', 1], 'LTR': ['LTR', '#0000ff', 1], 'repeat_region': ['repeat region', '#a6acb3', 1], 'stem_loop': ['stem loop', '#a6acb3', 0],
    'misc_binding': ['binding site', '#a6acb3', 0], 'misc_recomb': ['recombination site', '#a6acb3', 0], 'misc_structure': ['structure', '#a6acb3', 0], 'variation': ['variation', '#ff0000', 0],
    'oriT': ['origin of transfer', '#ffff00', 1], 'rep_origin2': ['origin', '#ffff00', 1], 'tag': ['tag', '#ffc800', 1], 'source': ['source', '#ffffff', 0], 'sig_peptide2': ['signal peptide', '#cc99b2', 0],
    'mobile_element': ['mobile element', '#a6acb3', 1], 'assembly_gap': ['gap', '#cccccc', 0], 'gap': ['gap', '#cccccc', 0], 'proprotein': ['proprotein', '#cc99b2', 0],
    'transit_peptide': ['transit peptide', '#cc99b2', 0], 'regulatory2': ['regulatory', '#ffffff', 0], 'unsure': ['unsure', '#a6acb3', 0], 'D-loop': ['D-loop', '#a6acb3', 0]
  };
  SeqIO.typeInfo = function (t) { return SeqIO.FEATURE_TYPES[t] || [t, '#a6acb3', 0]; };
  var QUOTE_FREE = { codon_start: 1, transl_table: 1, number: 1, estimated_length: 1, rpt_unit_range: 0 };
  var NAME_KEYS = ['label', 'gene', 'standard_name', 'product', 'name', 'locus_tag', 'bound_moiety', 'rpt_family', 'organism', 'mobile_element_type'];

  // ---------------------------------------------------------------- GenBank location text <-> segments
  function parseLoc(str) {
    str = str.replace(/\s+/g, '');
    var pos = 0;
    function parse(comp) {                                        // returns array of {s,e,c,p5,p3}
      var m;
      if (str.substr(pos, 11) === 'complement(') { pos += 11; var a = parse(!comp); pos++; return a; }
      m = /^(join|order|bond)\(/.exec(str.substr(pos));
      if (m) {
        pos += m[0].length; var out = [];
        while (pos < str.length && str.charAt(pos) !== ')') { out = out.concat(parse(comp)); if (str.charAt(pos) === ',') pos++; }
        pos++; return comp && m[1] !== 'x' ? out.reverse() : out;
      }
      m = /^(?:[A-Za-z0-9_.]+:)?([<>]?)(\d+)(?:(\.\.|\^|\.)([<>]?)(\d+))?/.exec(str.substr(pos));
      if (!m) throw new Error('Cannot read the location: ' + str);
      pos += m[0].length;
      var s = +m[2], e = m[5] ? +m[5] : s;
      if (m[3] === '^') e = s;
      return [{ s: Math.min(s, e), e: Math.max(s, e), c: !!comp, p5: m[1] === '<', p3: m[4] === '>' }];
    }
    var segs = parse(false);
    return segs;
  }
  SeqIO.parseLocation = parseLoc;

  function locText(f) {
    var segs = f.segs, allC = segs.length > 0 && segs.every(function (x) { return x.c; });
    var one = function (x, comp) {
      var t = (x.p5 ? '<' : '') + x.s + (x.e !== x.s || x.p3 ? '..' + (x.p3 ? '>' : '') + x.e : '');
      return comp ? 'complement(' + t + ')' : t;
    };
    var parts = allC ? segs.slice().reverse().map(function (x) { return one(x, false); }) : segs.map(function (x) { return one(x, x.c); });
    var t = parts.length > 1 ? 'join(' + parts.join(',') + ')' : parts[0];
    return allC ? 'complement(' + t + ')' : t;
  }

  // ---------------------------------------------------------------- GenBank reader
  function featureName(type, q) {
    var get = function (k) { for (var i = 0; i < q.length; i++) if (q[i][0] === k) return q[i][1]; return ''; };
    var skip = { mat_peptide: 0, sig_peptide: 0 };
    for (var i = 0; i < NAME_KEYS.length; i++) {
      var k = NAME_KEYS[i]; if (k === 'organism' && type !== 'source') continue; if (k === 'regulatory_class' && type !== 'regulatory') continue;
      var v = get(k); if (v && typeof v === 'string') return v.replace(/\s+/g, ' ').slice(0, 60);
    }
    var n = get('note'); if (n && n.length < 25) return n;
    return SeqIO.typeInfo(type)[0];
  }

  function stripKey(line, w) { return line.length > w ? line.slice(w) : ''; }

  function parseGBRecord(lines) {
    var doc = { name: 'sequence', type: 'DNA', topology: 'linear', seq: '', features: [], primers: [], meta: { sections: [], mol: 'DNA', division: '', date: '', comments: '', definition: '', accession: '', version: '', organism: '', references: [] }, format: 'genbank' };
    var i = 0, n = lines.length, m;
    // LOCUS
    var loc = lines[0] || '';
    m = /^LOCUS\s+(\S+)\s+(\d+)\s*(bp|aa)\s*(?:(\S*[DR]NA\S*|\S*NA\S*)\s+)?(linear|circular)?\s*(\S+)?\s*(\d{1,2}-[A-Za-z]{3}-\d{4})?/i.exec(loc);
    if (m) {
      doc.name = m[1]; doc.meta.mol = m[4] || 'DNA'; doc.topology = (m[5] || 'linear').toLowerCase(); doc.meta.division = m[6] && !/^\d/.test(m[6]) ? m[6] : ''; doc.meta.date = m[7] || '';
      if (/RNA/i.test(doc.meta.mol) && !/DNA/i.test(doc.meta.mol)) doc.type = 'RNA';
    } else { var t = loc.split(/\s+/); doc.name = t[1] || 'sequence'; if (/circular/i.test(loc)) doc.topology = 'circular'; }
    // header sections up to FEATURES / ORIGIN
    var cur = null;
    for (i = 1; i < n; i++) {
      var ln = lines[i];
      if (/^(FEATURES|ORIGIN|CONTIG|BASE COUNT)/.test(ln)) break;
      m = /^([A-Z]+)(?:\s+(.*))?$/.exec(ln);
      if (m && !/^\s/.test(ln)) { cur = { key: m[1], lines: [m[2] || ''] }; doc.meta.sections.push(cur); }
      else if (cur) cur.lines.push(ln);
    }
    var sec = function (k) { for (var j = 0; j < doc.meta.sections.length; j++) if (doc.meta.sections[j].key === k) return doc.meta.sections[j]; return null; };
    var joinS = function (s) { return s ? s.lines.map(function (x) { return x.trim(); }).join(' ').replace(/\s+/g, ' ').trim() : ''; };
    doc.meta.definition = joinS(sec('DEFINITION')).replace(/\.$/, '') + (/\.$/.test(joinS(sec('DEFINITION'))) ? '.' : '');
    doc.meta.accession = joinS(sec('ACCESSION')); doc.meta.version = joinS(sec('VERSION'));
    var src = sec('SOURCE'); if (src) { doc.meta.sourceName = joinS({ lines: [src.lines[0]] }); }
    for (var j = 0; j < doc.meta.sections.length; j++) if (doc.meta.sections[j].key === 'SOURCE') {
      var s0 = doc.meta.sections[j].lines; for (var q = 1; q < s0.length; q++) { m = /^\s*ORGANISM\s+(.*)$/.exec(s0[q]); if (m) { doc.meta.organism = m[1].trim(); break; } }
    }
    var cm = sec('COMMENT'); doc.meta.comments = cm ? cm.lines.map(function (x, k) { return k ? x.replace(/^ {1,12}/, '').replace(/\s+$/, '') : x.replace(/\s+$/, ''); }).join('\n').replace(/\n{3,}/g, '\n\n').trim() : '';
    // keep a readable list of references
    doc.meta.references = []; doc.meta.sections.forEach(function (s) { if (s.key === 'REFERENCE') doc.meta.references.push(s.lines.join(' ').replace(/\s+/g, ' ')); });
    // FEATURES
    var fi = -1, oi = -1;
    for (i = 1; i < n; i++) { if (fi < 0 && /^FEATURES/.test(lines[i])) fi = i; if (/^(ORIGIN|CONTIG)/.test(lines[i])) { oi = i; break; } }
    if (fi >= 0) {
      var end = oi >= 0 ? oi : n, f = null, state = 0;
      var flush = function () {
        if (!f) return;
        try { f.segs = parseLoc(f.loc); } catch (e) { f.segs = null; }
        if (f.segs && f.segs.length) {
          var c = f.segs.filter(function (x) { return x.c; }).length;
          f.dir = c === f.segs.length ? 2 : (SeqIO.typeInfo(f.type)[2] ? 1 : 0);
          if (f.dir !== 2 && c) f.mixed = true;
          f.q = f.q.map(function (kv) { return kv; });
          f.name = featureName(f.type, f.q); f.color = SeqIO.typeInfo(f.type)[1];
          f.visible = f.type !== 'source';
          if (f.type === 'CDS') f.translated = true;
          delete f.loc; doc.features.push(f);
        }
        f = null;
      };
      var rawq = null;
      var closeQ = function () {
        if (!rawq || !f) { rawq = null; return; }
        var key = rawq.key, ls = rawq.lines, v;
        if (ls[0] === undefined) v = true;
        else if (/^"/.test(ls[0])) {
          var body = ls.join('\n').slice(1), j2 = body.length;
          if (/"$/.test(body) && !/(^|[^"])("")*"$/.test(body.slice(0, -1) + 'x') ) body = body.slice(0, -1); else if (/"$/.test(body)) body = body.slice(0, -1);
          body = body.replace(/""/g, '"');
          v = key === 'translation' ? body.replace(/\s+/g, '') : body.split('\n').map(function (x) { return x.trim(); }).join(' ').replace(/ +/g, ' ');
        } else v = ls.join(' ').trim();
        f.q.push([key, v]); rawq = null;
      };
      for (i = fi + 1; i < end; i++) {
        ln = lines[i];
        if (/^ {5}\S/.test(ln)) { closeQ(); flush(); f = { type: ln.substr(5, 15).trim(), loc: ln.substr(21).trim(), q: [] }; state = 0; }
        else if (f && /^ {21}\//.test(ln) && !(rawq && rawq.open)) {
          closeQ(); state = 1;
          m = /^ {21}\/([^=\s]+)(?:=(.*))?$/.exec(ln);
          if (!m) continue;
          var val = m[2];
          rawq = { key: m[1], lines: val === undefined ? [] : [val], open: false };
          if (val !== undefined && /^"/.test(val)) rawq.open = !(/^".*"$/.test(val) && (val.slice(1, -1).replace(/""/g, '').indexOf('"') < 0) && val.length > 1);
          if (val === undefined) rawq.lines = [undefined];
        }
        else if (f && /^ {21}/.test(ln)) {
          var cont = ln.slice(21);
          if (state === 0) f.loc += cont.trim();
          else if (rawq) { rawq.lines.push(cont.replace(/\s+$/, '')); if (rawq.open && /"\s*$/.test(cont) && (cont.replace(/\s+$/, '').match(/"+$/)[0].length % 2 === 1)) rawq.open = false; }
        }
      }
      closeQ(); flush();
    }
    // ORIGIN
    if (oi >= 0) {
      var parts = [];
      for (i = oi + 1; i < n; i++) parts.push(lines[i].replace(/[^A-Za-z]/g, ''));
      doc.seq = parts.join('').toUpperCase();
    }
    if (doc.type === 'RNA' || /U/.test(doc.seq.slice(0, 2000)) && !/T/.test(doc.seq.slice(0, 2000))) { doc.type = doc.type === 'RNA' || !/T/.test(doc.seq) ? 'RNA' : doc.type; }
    doc.seq = doc.seq.replace(/U/g, doc.type === 'RNA' ? 'T' : 'U').replace(/U/g, 'T');
    markRedundantGenes(doc);
    return doc;
  }

  // a "gene" feature is hidden when another feature (CDS, mRNA ...) has the same gene name and position (SnapGene does the same)
  function markRedundantGenes(doc) {
    var key = function (f) { return f.segs[0].s + '-' + f.segs[f.segs.length - 1].e; };
    var tax = {};
    doc.features.forEach(function (f) { if (f.type !== 'gene') tax[key(f) + '|' + qv(f, 'gene')] = 1; });
    doc.features.forEach(function (f) { if (f.type === 'gene') { var fe = f.segs; var k = fe[0].s + '-' + fe[fe.length - 1].e; if (tax[k + '|' + qv(f, 'gene')] || doc.features.some(function (o) { return o !== f && o.type === 'CDS' && qv(o, 'gene') === qv(f, 'gene') && o.segs[0].s === fe[0].s; })) f.visible = false; } });
  }
  function qv(f, k) { for (var i = 0; i < f.q.length; i++) if (f.q[i][0] === k) return String(f.q[i][1]); return ''; }
  SeqIO.qv = qv;

  SeqIO.parseGenBank = function (text) {
    var lines = text.replace(/\r\n?/g, '\n').split('\n'), docs = [], cur = null;
    lines.forEach(function (ln) {
      if (/^LOCUS\s/.test(ln)) { cur = [ln]; }
      else if (/^\/\/\s*$/.test(ln)) { if (cur) { docs.push(parseGBRecord(cur)); cur = null; } }
      else if (cur) cur.push(ln);
    });
    if (cur && cur.length > 1) docs.push(parseGBRecord(cur));
    if (!docs.length) throw new Error('No GenBank record (LOCUS line) found in this file.');
    return docs;
  };

  // ---------------------------------------------------------------- GenBank writer
  function wrapWords(text, firstPre, restPre, width) {
    var words = String(text).split(/ +/), out = [], line = firstPre, empty = true;
    words.forEach(function (w) {
      while ((empty ? line.length : line.length + 1) + w.length > width) {
        if (!empty) { out.push(line); line = restPre; empty = true; continue; }
        var room = width - line.length; out.push(line + w.slice(0, room)); w = w.slice(room); line = restPre;
      }
      line += (empty ? '' : ' ') + w; empty = false;
    });
    out.push(line); return out;
  }
  function qualLines(k, v) {
    var ind = '                     ';
    if (v === true || v === '' || v === undefined) return [ind + '/' + k];
    v = String(v);
    if (QUOTE_FREE[k] && /^-?\d+$/.test(v)) return [ind + '/' + k + '=' + v];
    if (k === 'translation') {
      var s = '"' + v + '"', out = [ind + '/translation=' + s.slice(0, 79 - ind.length - 13)]; s = s.slice(79 - ind.length - 13);
      while (s.length) { out.push(ind + s.slice(0, 58)); s = s.slice(58); }
      return out;
    }
    var text = ('"' + v.replace(/"/g, '""') + '"').replace(/\s*\n\s*/g, ' ');
    return wrapWords(text, ind + '/' + k + '=', ind, 79);
  }
  function dateGB() { var d = new Date(), m = ['JAN', 'FEB', 'MAR', 'APR', 'MAY', 'JUN', 'JUL', 'AUG', 'SEP', 'OCT', 'NOV', 'DEC']; return ('0' + d.getDate()).slice(-2) + '-' + m[d.getMonth()] + '-' + d.getFullYear(); }
  var pad = function (s, n) { s = String(s); return s.length >= n ? s : s + ' '.repeat(n - s.length); };

  SeqIO.toGenBank = function (doc) {
    var L = doc.seq.length, isRNA = doc.type === 'RNA', M = doc.meta;
    var mol = M.mol && (/RNA/i.test(M.mol) === isRNA) ? M.mol : (isRNA ? 'RNA' : 'DNA');
    var name = (doc.name || 'sequence').replace(/\s+/g, '_');
    var hasPre = /^(ss|ds|ms)-/.test(mol);
    var out = ['LOCUS       ' + pad(name, 16) + ' ' + (' '.repeat(Math.max(0, 11 - String(L).length)) + L) + ' bp ' + pad(hasPre ? mol : '   ' + mol, 11) + pad(doc.topology, 8) + ' ' + pad(M.division || 'UNK', 3) + ' ' + (M.date || dateGB())];
    var secs = (M.sections || []).map(function (s) { return { key: s.key, lines: s.lines.slice() }; });
    var find = function (k) { return secs.filter(function (s) { return s.key === k; })[0]; };
    var setWrapped = function (k, text, keepNL) {
      var s = find(k);
      if (!text && !s) return;
      if (!s) { s = { key: k, lines: [] }; secs.push(s); }
      var rows = [];
      (keepNL ? String(text).split('\n') : [String(text)]).forEach(function (para, pi) { wrapWords(para, '', '', 67).forEach(function (r) { rows.push(r); }); });
      s.lines = rows.length ? rows : ['.']; s.regen = true;
    };
    setWrapped('DEFINITION', M.definition || '.'); setWrapped('ACCESSION', M.accession); setWrapped('VERSION', M.version);
    if (!find('KEYWORDS')) secs.push({ key: 'KEYWORDS', lines: ['.'] });
    setWrapped('COMMENT', M.comments, true);
    var order = ['DEFINITION', 'ACCESSION', 'VERSION', 'DBLINK', 'KEYWORDS', 'SOURCE', 'REFERENCE', 'COMMENT'];
    var rank = function (s) { var r = order.indexOf(s.key); return r < 0 ? 98 : r; };
    secs.map(function (s, i) { return { s: s, i: i }; }).sort(function (a, b) { return rank(a.s) - rank(b.s) || a.i - b.i; }).forEach(function (x) {
      var s = x.s; if (s.key === 'COMMENT' && !s.lines.some(function (l) { return l.trim(); })) return;
      s.lines.forEach(function (ln, i) { out.push(i === 0 ? pad(s.key, 12) + ln : (s.regen ? '            ' + ln : ln)); });
    });
    out.push('FEATURES             Location/Qualifiers');
    var feats = doc.features.slice();
    (doc.primers || []).forEach(function (p) {
      if (!p.start) return;
      var rev = p.strand === -1;
      feats.push({ type: 'primer_bind', name: p.name, dir: rev ? 2 : 1, segs: [{ s: p.start, e: p.end, c: rev }], q: [['label', p.name], ['note', 'sequence: ' + p.seq.toLowerCase()]].concat(p.note ? [['note', p.note]] : []) });
    });
    if (!feats.some(function (f) { return f.type === 'source'; }))
      feats.unshift({ type: 'source', dir: 0, segs: [{ s: 1, e: L, c: false }], q: [['organism', M.organism || 'unspecified'], ['mol_type', isRNA ? 'genomic RNA' : 'other DNA']] });
    feats.map(function (f, i) { return { f: f, i: i }; }).sort(function (a, b) { return (b.f.type === 'source' ? 1 : 0) - (a.f.type === 'source' ? 1 : 0) || a.f.segs[0].s - b.f.segs[0].s || a.i - b.i; }).forEach(function (x) {
      var f = x.f;
      var g = f.mixed ? f : Object.assign({}, f, { segs: f.segs.map(function (sg) { return Object.assign({}, sg, { c: f.dir === 2 }); }) });
      var lt = locText(g), head = '     ' + pad(f.type, 16), q = f.q.slice();
      var named = q.some(function (kv) { return kv[0] === 'label' || kv[0] === 'gene' || kv[0] === 'product'; });
      if (!named && f.type !== 'source' && f.name && f.name !== SeqIO.typeInfo(f.type)[0]) q.unshift(['label', f.name]);
      if (f.color && f.type !== 'source' && f.color.toLowerCase() !== SeqIO.typeInfo(f.type)[1] && !q.some(function (kv) { return /^ApEinfo_fwdcolor$/.test(kv[0]); })) q.push(['ApEinfo_fwdcolor', f.color]);
      var first = true;
      while (lt.length) { var room = first ? 79 - head.length : 58; out.push((first ? head : '                     ') + lt.slice(0, room)); lt = lt.slice(room); first = false; }
      q.forEach(function (kv) { qualLines(kv[0], kv[1]).forEach(function (l) { out.push(l); }); });
    });
    out.push('ORIGIN      ');
    var s = doc.seq.toLowerCase();
    for (var p = 0; p < s.length; p += 60) {
      var chunk = s.slice(p, p + 60), grp = [];
      for (var k = 0; k < chunk.length; k += 10) grp.push(chunk.slice(k, k + 10));
      var num = String(p + 1); out.push(' '.repeat(9 - num.length) + num + ' ' + grp.join(' '));
    }
    out.push('//');
    return out.join('\n') + '\n';
  };

  // ---------------------------------------------------------------- FASTA
  SeqIO.parseFasta = function (text) {
    var lines = text.replace(/\r\n?/g, '\n').split('\n'), docs = [], cur = null;
    lines.forEach(function (ln) {
      if (/^>/.test(ln)) { cur = { name: ln.slice(1).trim().split(/\s+/)[0] || 'sequence', desc: ln.slice(1).trim().replace(/^\S+\s*/, ''), s: [] }; docs.push(cur); }
      else if (cur) cur.s.push(ln.replace(/[^A-Za-z*-]/g, ''));
    });
    return docs.map(function (d) {
      var seq = d.s.join('').toUpperCase(), isRNA = /U/.test(seq) && !/T/.test(seq);
      return { name: d.name, type: isRNA ? 'RNA' : 'DNA', topology: 'linear', seq: seq.replace(/U/g, 'T'), features: [], primers: [], meta: { sections: [], mol: isRNA ? 'RNA' : 'DNA', definition: d.desc, comments: '', references: [], accession: '', version: '', organism: '' }, format: 'fasta' };
    });
  };
  SeqIO.toFasta = function (doc) {
    var s = doc.type === 'RNA' ? doc.seq.replace(/T/g, 'U') : doc.seq, out = ['>' + doc.name + (doc.meta.definition ? ' ' + doc.meta.definition : '')];
    for (var i = 0; i < s.length; i += 70) out.push(s.slice(i, i + 70));
    return out.join('\n') + '\n';
  };

  // ---------------------------------------------------------------- SnapGene reader / writer
  var td = typeof TextDecoder !== 'undefined' ? new TextDecoder('utf-8') : null;
  var te = typeof TextEncoder !== 'undefined' ? new TextEncoder() : null;
  var u8str = function (u8) { return td.decode(u8); };
  function stripHtml(s) {
    return s.replace(/<br\s*\/?>/gi, '\n').replace(/<\/?(html|body|p|b|i|u|font)[^>]*>/gi, '').replace(/&lt;/g, '<').replace(/&gt;/g, '>').replace(/&amp;/g, '&').replace(/^\s*\n/, '').trim();
  }
  var xmlParse = function (s) { return new DOMParser().parseFromString(s, 'text/xml'); };
  var xe = function (s) { return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;'); };

  SeqIO.isSnapGene = function (u8) {
    return u8.length > 20 && u8[0] === 9 && String.fromCharCode.apply(null, u8.slice(5, 13)) === 'SnapGene';
  };

  SeqIO.parseSnapGene = function (u8, fname) {
    if (!SeqIO.isSnapGene(u8)) throw new Error('This is not a SnapGene file.');
    var dv = new DataView(u8.buffer, u8.byteOffset, u8.byteLength), i = 0, blocks = [];
    while (i + 5 <= u8.length) {
      var t = u8[i], l = dv.getUint32(i + 1, false);
      if (i + 5 + l > u8.length) break;
      blocks.push({ t: t, d: u8.subarray(i + 5, i + 5 + l) }); i += 5 + l;
    }
    var doc = { name: (fname || 'sequence').replace(/\.[^.]+$/, ''), type: 'DNA', topology: 'linear', seq: '', features: [], primers: [], meta: { sections: [], mol: 'DNA', definition: '', comments: '', references: [], accession: '', version: '', organism: '', seqClass: '', created: '', modified: '', uuid: '', ssType: 'Natural' }, format: 'snapgene' };
    var hdr = blocks.filter(function (b) { return b.t === 9; })[0];
    var dvh = hdr ? new DataView(hdr.d.buffer, hdr.d.byteOffset, hdr.d.byteLength) : null;
    var kind = dvh ? dvh.getUint16(8, false) : 1;
    doc.snap = { kind: kind, exp: dvh ? dvh.getUint16(10, false) : 15, imp: dvh ? dvh.getUint16(12, false) : 19, flags: 0, extra: [] };
    if (kind === 2) throw new Error('This SnapGene file holds a protein sequence, which this viewer does not open.');
    if (kind === 7) doc.type = 'RNA';
    blocks.forEach(function (b) {
      if (b.t === 0 || b.t === 32) {
        doc.snap.seqBlock = b.t; doc.snap.flags = b.d[0];
        doc.topology = (b.d[0] & 1) ? 'circular' : 'linear';
        doc.seq = u8str(b.d.subarray(1)).toUpperCase().replace(/U/g, 'T');
      }
    });
    if (!doc.seq) throw new Error('No sequence block found in this SnapGene file.');
    blocks.forEach(function (b) {
      if (b.t === 10) {
        var x = xmlParse(u8str(b.d)), fs = x.getElementsByTagName('Feature');
        for (var k = 0; k < fs.length; k++) {
          var fe = fs[k], ty = fe.getAttribute('type') || 'misc_feature', ds = fe.getAttribute('directionality');
          var f = { type: ty, name: fe.getAttribute('name') || SeqIO.typeInfo(ty)[0], dir: ds === '2' ? 2 : (ds === '1' ? 1 : (ds === '3' ? 3 : 0)), color: '#a6acb3', segs: [], q: [], visible: fe.getAttribute('visible') !== '0', translated: false };
          f.snap = { allowSegmentOverlaps: fe.getAttribute('allowSegmentOverlaps'), hits: fe.getAttribute('hitsStopCodon') };
          var sg = fe.getElementsByTagName('Segment');
          for (var j = 0; j < sg.length; j++) {
            var r = (sg[j].getAttribute('range') || '').split('-'); if (r.length < 2) continue;
            var a = +r[0], e = +r[1];
            f.segs.push({ s: Math.min(a, e), e: Math.max(a, e), c: f.dir === 2, gap: sg[j].getAttribute('type') === 'gap' });
            if (j === 0) f.color = sg[j].getAttribute('color') || f.color;
            if (sg[j].getAttribute('translated') === '1') f.translated = true;
          }
          var qs = fe.getElementsByTagName('Q');
          for (j = 0; j < qs.length; j++) {
            var qn = qs[j].getAttribute('name'), vs = qs[j].getElementsByTagName('V'), val = '';
            for (var v = 0; v < vs.length; v++) {
              var tx = vs[v].getAttribute('text'), pd = vs[v].getAttribute('predef'), it = vs[v].getAttribute('int');
              var one = tx !== null ? stripHtml(tx) : (it !== null ? it : (pd !== null ? pd : ''));
              if (tx !== null && pd !== null && qn === 'db_xref') one = pd + ':' + one;
              val += (v ? ', ' : '') + one;
            }
            f.q.push([qn, val]);
          }
          if (f.segs.length) doc.features.push(f);
        }
      } else if (b.t === 5) {
        var px = xmlParse(u8str(b.d)), ps = px.getElementsByTagName('Primer');
        for (var pi = 0; pi < ps.length; pi++) {
          var pe = ps[pi], bs = pe.getElementsByTagName('BindingSite')[0], p = { name: pe.getAttribute('name') || ('primer ' + (pi + 1)), seq: (pe.getAttribute('sequence') || '').toUpperCase().replace(/U/g, 'T'), note: stripHtml(pe.getAttribute('description') || ''), strand: 1, color: '#a020f0' };
          if (bs) { var rr = (bs.getAttribute('location') || '').split('-'); if (rr.length === 2) { var x1 = +rr[0], x2 = +rr[1]; p.start = Math.min(x1, x2); p.end = Math.max(x1, x2); p.strand = (bs.getAttribute('boundStrand') === '1' || x1 > x2) ? -1 : 1; } }
          doc.primers.push(p);
        }
      } else if (b.t === 6) {
        var nx = xmlParse(u8str(b.d)), g = function (tag) { var e = nx.getElementsByTagName(tag)[0]; return e ? e.textContent : ''; };
        doc.meta.definition = g('Description'); doc.meta.accession = g('AccessionNumber'); doc.meta.organism = g('Organism'); doc.meta.seqClass = g('SequenceClass');
        doc.meta.uuid = g('UUID'); doc.meta.ssType = g('Type') || 'Natural'; doc.meta.created = g('Created'); doc.meta.modified = g('LastModified');
        var cEl = nx.getElementsByTagName('Comments')[0]; doc.meta.comments = cEl ? stripHtml(cEl.textContent) : '';
        var rf = nx.getElementsByTagName('Reference');
        for (var ri = 0; ri < rf.length; ri++) doc.meta.references.push([rf[ri].getAttribute('authors'), rf[ri].getAttribute('title'), rf[ri].getAttribute('journal')].filter(Boolean).join('. '));
        doc.meta.notesXml = u8str(b.d);
      }
    });
    if (!doc.meta.sections.length) doc.meta.sections = [];
    return [doc];
  };

  function u32(n) { return [(n >>> 24) & 255, (n >>> 16) & 255, (n >>> 8) & 255, n & 255]; }
  function blk(t, bytes) { var o = new Uint8Array(5 + bytes.length); o[0] = t; o.set(u32(bytes.length), 1); o.set(bytes, 5); return o; }
  function snapDate(d) { return d.getUTCFullYear() + '.' + (d.getUTCMonth() + 1) + '.' + d.getUTCDate(); }
  function guid() { var h = '0123456789abcdef', s = ''; for (var i = 0; i < 36; i++) s += (i === 8 || i === 13 || i === 18 || i === 23) ? '-' : h.charAt(Math.floor(Math.random() * 16)); return s; }
  var htmlQ = { note: 1, gene: 1, product: 1, organism: 1, label: 1, standard_name: 1, function: 1, experiment: 1, bound_moiety: 1, mol_type: 0 };
  function vXml(k, v) {
    v = String(v);
    var m;
    if (k === 'db_xref' && (m = /^([^:]+):(.*)$/.exec(v))) return '<V text="' + xe(m[2]) + '" predef="' + xe(m[1]) + '"/>';
    if (/^(codon_start|transl_table|number)$/.test(k) && /^-?\d+$/.test(v)) return '<V int="' + v + '"/>';
    if (htmlQ[k]) return '<V text="' + xe('<html><body>' + v.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/\n/g, '<br>') + '</body></html>') + '"/>';
    return '<V text="' + xe(v) + '"/>';
  }

  SeqIO.toSnapGene = function (doc, asRNA) {
    var isRNA = asRNA === undefined ? doc.type === 'RNA' : asRNA, L = doc.seq.length, snap = doc.snap || {};
    var enc = function (s) { return te.encode(s); };
    var parts = [];
    var head = new Uint8Array(14); head.set(enc('SnapGene'), 0);
    var kind = isRNA ? 7 : 1;
    head[8] = 0; head[9] = kind; head[10] = 0; head[11] = snap.exp || 15; head[12] = 0; head[13] = snap.imp || 19;
    parts.push(blk(9, head));
    // sequence block: flags + ascii (RNA files keep T; they are shown with U)
    var flags = isRNA ? ((doc.topology === 'circular' ? 1 : 0)) : (2 | (doc.topology === 'circular' ? 1 : 0));
    var sb = new Uint8Array(1 + L); sb[0] = flags; sb.set(enc(doc.seq.toLowerCase()), 1);
    parts.push(blk(isRNA ? 32 : 0, sb));
    parts.push(blk(8, enc('<AdditionalSequenceProperties><UpstreamStickiness>0</UpstreamStickiness><DownstreamStickiness>0</DownstreamStickiness><UpstreamModification>Unmodified</UpstreamModification><DownstreamModification>Unmodified</DownstreamModification></AdditionalSequenceProperties>')));
    // features
    var fx = '<?xml version="1.0"?><Features nextValidID="' + doc.features.length + '">';
    var feats = doc.features.slice();
    if (!feats.some(function (f) { return f.type === 'source'; }) && doc.meta.organism) feats.unshift({ type: 'source', name: doc.meta.organism, dir: 0, color: '#ffffff', visible: false, segs: [{ s: 1, e: L, c: false }], q: [['organism', doc.meta.organism]] });
    feats.forEach(function (f, i) {
      var dirAttr = f.dir ? ' directionality="' + f.dir + '"' : '';
      fx += '<Feature recentID="' + i + '" name="' + xe(f.name || f.type) + '"' + dirAttr + ' type="' + xe(f.type) + '" allowSegmentOverlaps="0" consecutiveTranslationNumbering="1"' + (f.visible === false ? ' visible="0"' : '') + '>';
      f.segs.forEach(function (sg) { fx += '<Segment range="' + sg.s + '-' + sg.e + '" color="' + xe(f.color || '#a6acb3') + '" type="standard"' + (f.translated && f.type === 'CDS' ? ' translated="1"' : '') + '/>'; });
      f.q.forEach(function (kv) { if (kv[1] === true) kv = [kv[0], '']; fx += '<Q name="' + xe(kv[0]) + '">' + vXml(kv[0], kv[1]) + '</Q>'; });
      fx += '</Feature>';
    });
    fx += '</Features>';
    parts.push(blk(10, enc(fx)));
    // primers
    var px = '<?xml version="1.0"?><Primers nextValidID="' + (doc.primers || []).length + '"><HybridizationParams minContinuousMatchLen="10" allowMismatch="1" minMeltingTemperature="40" showAdditionalFivePrimeMatches="1" minimumFivePrimeAnnealing="15"/>';
    (doc.primers || []).forEach(function (p, i) {
      px += '<Primer recentID="' + i + '" name="' + xe(p.name) + '" sequence="' + xe(p.seq.toLowerCase()) + '"' + (p.note ? ' description="' + xe(p.note) + '"' : '') + '>';
      if (p.start) {
        var loc = p.strand === -1 ? p.end + '-' + p.start : p.start + '-' + p.end, len = p.end - p.start + 1, bound = p.strand === -1 ? SeqIO.revcomp(doc.seq.slice(p.start - 1, p.end)) : doc.seq.slice(p.start - 1, p.end);
        px += '<BindingSite location="' + loc + '" boundStart="' + (p.strand === -1 ? 0 : 0) + '" boundEnd="' + len + '" meltingTemperature="' + Math.round(SeqIO.tm(bound.toUpperCase())) + '" annealedBases="' + xe(bound.toLowerCase()) + '" simplified="1"><Component hybridizedRange="' + loc + '" bases="' + xe(bound.toLowerCase()) + '"/></BindingSite>';
      }
      px += '</Primer>';
    });
    px += '</Primers>';
    parts.push(blk(5, enc(px)));
    // notes
    var now = new Date(), M = doc.meta;
    var refs = (M.references || []).map(function (r) { return '<Reference journalName="' + xe(r) + '" title="' + xe(r) + '" type="Journal Article"/>'; }).join('\n');
    var nx = '<Notes>\n<UUID>' + (M.uuid || guid()) + '</UUID>\n<Type>' + xe(M.ssType || 'Natural') + '</Type>\n<Description>' + xe(M.definition || '') + '</Description>\n' +
      '<Created UTC="' + now.getUTCHours() + ':' + now.getUTCMinutes() + ':' + now.getUTCSeconds() + '">' + (M.created && /^\d+\.\d+\.\d+$/.test(M.created) ? M.created : snapDate(now)) + '</Created>\n' +
      '<LastModified UTC="' + now.getUTCHours() + ':' + now.getUTCMinutes() + ':' + now.getUTCSeconds() + '">' + snapDate(now) + '</LastModified>\n' +
      (M.accession ? '<AccessionNumber>' + xe(M.accession) + '</AccessionNumber>\n' : '') + (M.organism ? '<Organism>' + xe(M.organism) + '</Organism>\n' : '') +
      (M.seqClass ? '<SequenceClass>' + xe(M.seqClass) + '</SequenceClass>\n' : '') + '<TransformedInto>unspecified</TransformedInto>\n' +
      (refs ? '<References>\n' + refs + '\n</References>\n' : '') + (M.comments ? '<Comments>' + xe(M.comments.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/\n/g, '<br>')).replace(/&amp;lt;/g, '&lt;') + '</Comments>\n' : '') + '</Notes>\n';
    parts.push(blk(6, enc(nx)));
    var tot = 0; parts.forEach(function (p) { tot += p.length; });
    var out = new Uint8Array(tot), o = 0; parts.forEach(function (p) { out.set(p, o); o += p.length; });
    return out;
  };

  // ---------------------------------------------------------------- melting temperature (SantaLucia 1998, 50 mM Na+, 0.5 uM oligo)
  var NN = { AA: [-7.9, -22.2], TT: [-7.9, -22.2], AT: [-7.2, -20.4], TA: [-7.2, -21.3], CA: [-8.5, -22.7], TG: [-8.5, -22.7], GT: [-8.4, -22.4], AC: [-8.4, -22.4], CT: [-7.8, -21.0], AG: [-7.8, -21.0], GA: [-8.2, -22.2], TC: [-8.2, -22.2], CG: [-10.6, -27.2], GC: [-9.8, -24.4], GG: [-8.0, -19.9], CC: [-8.0, -19.9] };
  SeqIO.tm = function (s, naMM, oligoUM) {
    s = s.toUpperCase().replace(/[^ACGT]/g, ''); if (s.length < 2) return 0;
    var dH = 0.2, dS = -5.7; // initiation with terminal G-C / A-T
    var term = function (c) { if (c === 'G' || c === 'C') { dH += 0.1; dS += -2.8; } else { dH += 2.3; dS += 4.1; } };
    term(s.charAt(0)); term(s.charAt(s.length - 1));
    dH = 0; dS = 0; term(s.charAt(0)); term(s.charAt(s.length - 1)); dH += 0; dS += 0;
    for (var i = 0; i < s.length - 1; i++) { var v = NN[s.substr(i, 2)]; dH += v[0]; dS += v[1]; }
    var na = (naMM || 50) / 1000, c = (oligoUM || 0.5) * 1e-6;
    dS += 0.368 * (s.length - 1) * Math.log(na);
    return (dH * 1000) / (dS + 1.987 * Math.log(c / 4)) - 273.15;
  };
  SeqIO.gc = function (s) { s = s.toUpperCase(); var n = 0, t = 0; for (var i = 0; i < s.length; i++) { var c = s.charAt(i); if (c === 'G' || c === 'C' || c === 'S') n++; if (c !== 'N') t++; } return t ? 100 * n / t : 0; };

  SeqIO.guess = function (u8, name) {
    if (SeqIO.isSnapGene(u8)) return 'snapgene';
    var head = u8str(u8.subarray(0, 2048)).replace(/^﻿/, '').trimStart();
    if (/^LOCUS/.test(head)) return 'genbank'; if (/^>/.test(head)) return 'fasta';
    return 'unknown';
  };
  SeqIO.parseAny = function (u8, name) {
    var k = SeqIO.guess(u8, name);
    if (k === 'snapgene') return SeqIO.parseSnapGene(u8, name);
    if (k === 'genbank') return SeqIO.parseGenBank(u8str(u8));
    if (k === 'fasta') return SeqIO.parseFasta(u8str(u8));
    throw new Error('Format not recognised (GenBank, SnapGene .dna / .rna or FASTA expected).');
  };
  SeqIO.b64ToU8 = function (b64) { var bin = atob(b64), u = new Uint8Array(bin.length); for (var i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i); return u; };
  SeqIO.u8ToB64 = function (u8) { var s = '', ch = 0x8000; for (var i = 0; i < u8.length; i += ch) s += String.fromCharCode.apply(null, u8.subarray(i, i + ch)); return btoa(s); };

  // exon features get their number in the name ("AFF1 exon 3"): /number when the file has it, else 1, 2, 3 ... in transcript order
  // per gene. Only the shown name changes (a label written in the file is kept); GenBank files are written unchanged.
  SeqIO.numberExons = function (doc) {
    var groups = {};
    (doc.features || []).forEach(function (f) { if (f.type === 'exon' && f.segs && f.segs.length) { var g = qv(f, 'gene') || qv(f, 'locus_tag') || ''; (groups[g] = groups[g] || []).push(f); } });
    Object.keys(groups).forEach(function (g) {
      var ex = groups[g], minus = ex.every(function (f) { return f.dir === 2; });
      ex.sort(function (a, b) { return minus ? b.segs[0].s - a.segs[0].s : a.segs[0].s - b.segs[0].s; });
      ex.forEach(function (f, i) {
        var lab = qv(f, 'label'), n = parseInt(qv(f, 'number'), 10) || (i + 1);
        if (lab && lab !== g && !/^exon$/i.test(lab)) return;          // a real label of its own: keep it
        f.name = (g ? g + ' ' : '') + 'exon ' + n; f.exonNumber = n;
      });
    });
    return doc;
  };
  // A genomic record (NCBI NC_ / NG_ region) has gene / mRNA / CDS features but no exon or intron features. The exons are the segments of
  // the mRNA join(), the introns the gaps between them, both numbered in transcript order (a gene on the minus strand is numbered from the
  // high end), per gene. The features made here carry the note AUTO_NOTE; a file that has exon / intron features of its own is not touched.
  var AUTO_NOTE = 'numbered by SangeRly from the mRNA';
  SeqIO.AUTO_NOTE = AUTO_NOTE;
  SeqIO.isAutoFeature = function (f) { return !!f && (f.type === 'exon' || f.type === 'intron') && qv(f, 'note').indexOf(AUTO_NOTE) >= 0; };
  function txScore(f) { return (/transcript variant 1\b/.test(qv(f, 'product')) ? 2e9 : 0) + (/^NM_/.test(qv(f, 'transcript_id')) ? 1e9 : 0) + f.segs.length * 1e6 + (f.segs[f.segs.length - 1].e - f.segs[0].s); }
  // {gene: [{f, label, best}]}: the mRNA features of each gene, with a label for a list
  SeqIO.genomicTranscripts = function (doc) {
    var by = {};
    (doc.features || []).forEach(function (f) { if (f.type === 'mRNA' && f.segs && f.segs.length) { var g = qv(f, 'gene') || qv(f, 'locus_tag') || ''; (by[g] = by[g] || []).push({ f: f }); } });
    Object.keys(by).forEach(function (g) {
      var bi = 0, bs = -1;
      by[g].forEach(function (t, i) { var sc = txScore(t.f); if (sc > bs) { bs = sc; bi = i; } t.label = (qv(t.f, 'transcript_id') || 'mRNA') + (qv(t.f, 'product') ? ' ' + qv(t.f, 'product') : '') + ' (' + t.f.segs.length + ' exons)'; });
      by[g].best = bi;
    });
    return by;
  };
  // choice: {gene: index of the transcript}; the default is the best one (NM_, transcript variant 1, most exons). Returns true when features were made.
  SeqIO.genomicExons = function (doc, choice) {
    var feats = doc.features || [];
    if (feats.some(function (f) { return (f.type === 'exon' || f.type === 'intron') && !SeqIO.isAutoFeature(f); })) return false;     // the file has its own
    var by = SeqIO.genomicTranscripts(doc), genes = Object.keys(by);
    if (!genes.length) return false;
    doc.features = feats = feats.filter(function (f) { return !SeqIO.isAutoFeature(f); });
    var chosen = {};
    genes.forEach(function (g) {
      var i = choice && choice[g] !== undefined && by[g][choice[g]] ? choice[g] : by[g].best, tf = by[g][i].f, minus = tf.dir === 2; chosen[g] = i;
      var segs = tf.segs.map(function (sg) { return { s: Math.min(sg.s, sg.e), e: Math.max(sg.s, sg.e) }; }).sort(function (a, b) { return minus ? b.s - a.s : a.s - b.s; });
      var tid = qv(tf, 'transcript_id') || 'mRNA', pre = g ? g + ' ' : '';
      var mk = function (type, x, n) {
        return { type: type, name: pre + type + ' ' + n, dir: minus ? 2 : 1, segs: [{ s: x.s, e: x.e, c: minus }], visible: true,
                 q: [['label', pre + type + ' ' + n], ['gene', g], ['number', String(n)], ['note', type + ' ' + n + ' of ' + tid + ' (' + AUTO_NOTE + ')']] };
      };
      segs.forEach(function (x, k) {
        feats.push(mk('exon', x, k + 1));
        if (k + 1 < segs.length) { var nx = segs[k + 1], lo = minus ? nx.e + 1 : x.e + 1, hi = minus ? x.s - 1 : nx.s - 1; if (hi >= lo) feats.push(mk('intron', { s: lo, e: hi }, k + 1)); }
      });
    });
    doc.genomic = { by: by, chosen: chosen };
    return true;
  };
  // map label and alias (SnapGene "Edit Map Label and Alias"): kept as two lines of the comments so GenBank and SnapGene files both keep them
  SeqIO.readLabel = function (d) {
    var c = (d.meta && d.meta.comments) || '', a = /^Map label: (.+)$/m.exec(c), b = /^Alias: (.+)$/m.exec(c);
    d.meta.mapLabel = a ? a[1].trim() : ''; d.meta.alias = b ? b[1].trim() : ''; return d;
  };
  SeqIO.writeLabel = function (d) {
    var c = ((d.meta && d.meta.comments) || '').split('\n').filter(function (l) { return !/^(Map label|Alias): /.test(l); }).join('\n').trim();
    var add = (d.meta.mapLabel ? 'Map label: ' + d.meta.mapLabel + '\n' : '') + (d.meta.alias ? 'Alias: ' + d.meta.alias + '\n' : '');
    d.meta.comments = (add + c).trim(); return d;
  };
  SeqIO.mapLabel = function (d) { return (d.meta && d.meta.mapLabel) || d.name || 'sequence'; };
  ['parseGenBank', 'parseSnapGene'].forEach(function (k) {
    var orig = SeqIO[k];
    SeqIO[k] = function () { var r = orig.apply(SeqIO, arguments); (Array.isArray(r) ? r : [r]).forEach(function (d) { try { SeqIO.numberExons(d); SeqIO.readLabel(d); } catch (e) {} }); return r; };
  });
  root.SeqIO = SeqIO;
})(typeof window !== 'undefined' ? window : globalThis);
