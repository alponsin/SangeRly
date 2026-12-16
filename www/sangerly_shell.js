/* SangeRly - app layout of the browser version: a side bar with the workflow (all menus) and an Explorer of what the session holds,
   a slim top bar, and a status bar with a log. It only changes the layout: no tool is changed. Not active inside the Qt window (?embed=1)
   or with ?classic=1 (the old top menu). The "Classic menu" button at the bottom of the side bar switches it off and on.
   The Explorer data comes from the server message 'sg_nav' (the same one the Qt window uses). */
(function () {
  var q = new URLSearchParams(location.search);
  if (q.get('embed') === '1') return;
  var LS = {
    get: function (k, d) { try { var v = localStorage.getItem(k); return v === null ? d : v; } catch (e) { return d; } },
    set: function (k, v) { try { localStorage.setItem(k, v); } catch (e) {} }
  };
  if (q.get('classic') === '1') LS.set('sg_shell', '0');
  if (q.get('classic') === '0') LS.set('sg_shell', '1');
  var root = document.documentElement;
  var built = false, nav = null, closed = {}, lastTab = '';
  var T = function (en, id) { return LS.get('sg_lang', 'en') === 'id' ? id : en; };
  var esc = function (s) { return String(s == null ? '' : s).replace(/[&<>"]/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]; }); };

  // ---- log -------------------------------------------------------------------------------------------------------------
  var logEl, lastEl;
  function log(msg, lvl) {
    msg = String(msg || '').replace(/\s+/g, ' ').trim(); if (!msg) return;
    if (!logEl) { (window.__sgq = window.__sgq || []).push([msg, lvl]); return; }
    var d = new Date(), t = ('0' + d.getHours()).slice(-2) + ':' + ('0' + d.getMinutes()).slice(-2) + ':' + ('0' + d.getSeconds()).slice(-2);
    var row = document.createElement('div');
    row.innerHTML = '<span class="t">' + t + '</span><span class="' + (lvl === 'error' ? 'e' : lvl === 'warning' ? 'w' : '') + '">' + esc(msg) + '</span>';
    logEl.appendChild(row); logEl.scrollTop = logEl.scrollHeight;
    while (logEl.childNodes.length > 400) logEl.removeChild(logEl.firstChild);
    if (lastEl) lastEl.textContent = msg;
  }
  window.sgLog = log;

  // ---- reading the old menu --------------------------------------------------------------------------------------------
  function menuItems() {
    var out = [];
    document.querySelectorAll('.navbar a[data-value]').forEach(function (a) {
      if (a.classList.contains('dropdown-toggle')) return;
      var v = a.getAttribute('data-value');
      var sp = a.querySelector('span[title]');
      var label = (sp && sp.getAttribute('title')) || (a.querySelector('.sg-sr') || {}).textContent || a.textContent;
      label = (label || '').replace(/✓/g, '').replace(/\s+/g, ' ').trim() || v;
      var img = a.querySelector('img'), ic = a.querySelector('i');
      out.push({ v: v, label: label, a: a, img: img ? img.getAttribute('src') : '', icon: ic ? ic.className : '',
                 more: !!a.closest('.dropdown-menu') });
    });
    return out;
  }

  function item(cls, ico, label, extra) {
    return '<div class="sg-item ' + cls + '"' + (extra || '') + '>' + ico + '<span class="lab">' + esc(label) + '</span><span class="tick">✓</span></div>';
  }

  // ---- build -----------------------------------------------------------------------------------------------------------
  function build() {
    if (built) return;
    var nb = document.querySelector('.navbar'); if (!nb) return;
    var items = menuItems(); if (!items.length) return;
    built = true;
    var side = document.createElement('div'); side.id = 'sg_side';
    side.innerHTML = '<div class="sg-brand" title="Home"><i class="fa fa-dna"></i><span>SangeRly</span></div>' +
      '<div class="sg-scroll"><div id="sg_wf"></div><div id="sg_exp"></div></div>' +
      '<div class="sg-scroll" style="flex:none;padding-top:0;border-top:1px solid rgba(255,255,255,.08)">' +
      '<div class="sg-item" id="sg_classic" title="Classic top menu"><span class="ico"><i class="fa fa-table-list"></i></span><span class="lab">' + T('Classic menu', 'Menu klasik') + '</span></div></div>';
    document.body.appendChild(side);
    var st = document.createElement('div'); st.id = 'sg_status';
    st.innerHTML = '<span id="sg_busy"></span><span id="sg_last">' + T('Ready', 'Siap') + '</span><button type="button" id="sg_logbtn"><i class="fa fa-terminal"></i> Log</button>';
    document.body.appendChild(st);
    var lg = document.createElement('div'); lg.id = 'sg_log'; document.body.appendChild(lg);
    logEl = lg; lastEl = document.getElementById('sg_last');
    (window.__sgq || []).forEach(function (m) { log(m[0], m[1]); }); window.__sgq = [];
    // top bar
    var host = nb.querySelector('.container-fluid') || nb;
    var tb = document.createElement('div'); tb.id = 'sg_topbar';
    tb.innerHTML = '<button type="button" class="sg-tb-btn" id="sg_toggle" title="Side bar"><i class="fa fa-bars"></i></button><span id="sg_crumb"></span><span id="sg_busy2"></span>';
    host.insertBefore(tb, host.firstChild);
    renderWf(items);
    renderExp();
    sync();
    // events
    side.addEventListener('click', function (e) {
      var el = e.target.closest('.sg-item, .sg-ghead, .sg-brand'); if (!el) return;
      if (el.classList.contains('sg-brand')) return goto('home');
      if (el.id === 'sg_classic') { LS.set('sg_shell', '0'); apply(); return; }
      if (el.classList.contains('sg-ghead')) {
        var g = el.parentNode, k = g.getAttribute('data-k'); g.classList.toggle('closed'); closed[k] = g.classList.contains('closed'); return;
      }
      var go = el.getAttribute('data-go');
      if (go) goto(go, el.getAttribute('data-sub'), el.getAttribute('data-pick'));
      if (window.innerWidth <= 900) root.classList.remove('sg-sb-open');
    });
    document.getElementById('sg_toggle').addEventListener('click', function () {
      if (window.innerWidth <= 900) root.classList.toggle('sg-sb-open');
      else { root.classList.toggle('sg-sb-min'); LS.set('sg_sb', root.classList.contains('sg-sb-min') ? 'min' : 'full'); window.dispatchEvent(new Event('resize')); }
    });
    document.getElementById('sg_logbtn').addEventListener('click', function () { lg.classList.toggle('open'); });
    // keep the active item, the green ticks and the title in step with the (hidden) menu
    new MutationObserver(sync).observe(nb, { subtree: true, attributes: true, attributeFilter: ['class'] });
    // notifications and busy state go to the log
    var np = document.getElementById('shiny-notification-panel');
    if (np) new MutationObserver(function (ms) {
      ms.forEach(function (m) { m.addedNodes.forEach(function (n) {
        if (n.nodeType !== 1) return;
        var c = n.querySelector('.shiny-notification-content') || n;
        log(c.textContent, /error/.test(n.className) ? 'error' : /warning/.test(n.className) ? 'warning' : '');
      }); });
    }).observe(np, { childList: true });
    if (window.jQuery) {
      jQuery(document).on('shiny:busy', function () { var b = document.getElementById('sg_busy'); if (b) b.classList.add('on'); })
        .on('shiny:idle', function () { var b = document.getElementById('sg_busy'); if (b) b.classList.remove('on'); })
        .on('shiny:error', function (e) { var m = e.error && e.error.message; if (m) log((e.name ? e.name + ': ' : '') + m, 'error'); });
    }
    log(T('SangeRly ready.', 'SangeRly siap.'));
  }

  function renderWf(items) {
    var h = '<div class="sg-sec">' + T('Workflow', 'Alur kerja') + '</div>', more = false;
    items.forEach(function (it) {
      if (it.more && !more) { more = true; h += '<div class="sg-sec">' + T('More', 'Lainnya') + '</div>'; }
      var ico = it.img ? '<img src="' + esc(it.img) + '" alt="" onerror="this.outerHTML=\'<span class=ico><i class=\\\'fa fa-circle\\\'></i></span>\'">'
                       : '<span class="ico"><i class="' + esc(it.icon || 'fa fa-circle') + '"></i></span>';
      h += item('sg-nav', ico, it.label, ' data-go="' + esc(it.v) + '" data-v="' + esc(it.v) + '" title="' + esc(it.label) + '"');
    });
    document.getElementById('sg_wf').innerHTML = h;
  }

  function renderExp() {
    var el = document.getElementById('sg_exp'); if (!el) return;
    var h = '<div class="sg-sec">Explorer</div>';
    var gs = (nav && nav.groups) || [];
    gs.forEach(function (g) {
      var kids = (g.items || []).map(function (it) {
        var ico = '<span class="ico"><i class="fa ' + (it.kind === 'file' ? 'fa-file-lines' : it.kind === 'sample' ? 'fa-dna' : 'fa-circle-dot') + '" style="font-size:11px"></i></span>';
        return '<div class="sg-item" data-go="' + esc(it.go) + '"' + (it.sub ? ' data-sub="' + esc(it.sub) + '"' : '') + (it.pick ? ' data-pick="' + esc(it.pick) + '"' : '') +
          ' title="' + esc(it.name) + '">' + ico + '<span class="lab">' + esc(it.name) + '</span>' + (it.info ? '<span class="info">' + esc(it.info) + '</span>' : '') + '</div>';
      }).join('');
      h += '<div class="sg-grp' + (closed[g.key] ? ' closed' : '') + '" data-k="' + esc(g.key) + '"><div class="sg-ghead"><span class="car">▼</span>' + esc(g.title) + '</div>' +
        '<div class="sg-kids">' + (kids || '<div class="sg-empty">' + T('empty', 'kosong') + '</div>') + '</div></div>';
    });
    el.innerHTML = h;
  }

  function sync() {
    var cur = '', lab = '';
    document.querySelectorAll('.navbar a[data-value]').forEach(function (a) {
      var v = a.getAttribute('data-value'), on = a.classList.contains('active'), done = a.classList.contains('sg-done');
      var s = document.querySelector('#sg_wf .sg-nav[data-v="' + v + '"]');
      if (s) { s.classList.toggle('active', on); s.classList.toggle('done', done); if (on) lab = (s.querySelector('.lab') || {}).textContent; }
      if (on) cur = v;
    });
    var c = document.getElementById('sg_crumb'); if (c && lab) c.innerHTML = esc(lab);
    if (cur && cur !== lastTab) { lastTab = cur; log(T('Opened: ', 'Dibuka: ') + lab); }
  }

  // open a tab of the program (the same message the Home cards send), then a sub tab or a file of the Open tab
  function goto(tab, sub, pick) {
    var a = document.querySelector('.navbar a[data-value="' + tab + '"]');
    if (a) a.click(); else if (window.Shiny) Shiny.setInputValue('go_tab', tab, { priority: 'event' });
    if (pick && window.Shiny) setTimeout(function () { Shiny.setInputValue('open-pick_file', parseInt(pick, 10), { priority: 'event' }); }, 150);
    if (sub) subTab(sub, 0);
  }
  function subTab(title, n) {
    var pane = document.querySelector('.tab-content > .tab-pane.active'); var hit = null;
    if (pane) pane.querySelectorAll('.nav-tabs a, .nav-pills a, .nav a[data-bs-toggle="tab"], .nav a[data-toggle="tab"]').forEach(function (a) {
      if (!hit && a.textContent.replace(/\s+/g, ' ').trim() === title) hit = a; });
    if (hit) { hit.click(); return; }
    if (n < 20) setTimeout(function () { subTab(title, n + 1); }, 250);
  }

  function apply() {
    var on = LS.get('sg_shell', '1') !== '0';
    root.classList.toggle('sg-shell', on);
    if (on) { root.classList.toggle('sg-sb-min', LS.get('sg_sb', 'full') === 'min'); build(); }
    var cl = document.getElementById('sg_classic_back');
    if (!on && !cl) {                       // a small button in the classic menu to come back
      var nb = document.querySelector('.navbar .container-fluid') || document.querySelector('.navbar');
      if (nb) { var b = document.createElement('button'); b.id = 'sg_classic_back'; b.type = 'button'; b.className = 'btn btn-sm btn-outline-primary';
        b.style.marginLeft = '12px'; b.innerHTML = '<i class="fa fa-table-columns"></i> ' + T('App layout', 'Tampilan aplikasi');
        b.onclick = function () { LS.set('sg_shell', '1'); b.remove(); apply(); }; nb.appendChild(b); }
    }
    if (on && cl) cl.remove();
  }

  function start() {
    apply();
    (function wait() {
      if (!(window.Shiny && Shiny.addCustomMessageHandler)) return setTimeout(wait, 40);
      Shiny.addCustomMessageHandler('sg_nav', function (m) { nav = m; renderExp(); });
    })();
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', function () { setTimeout(start, 0); });
  else setTimeout(start, 0);
})();
