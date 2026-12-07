/* Retention-time model viewer (lipidomics QC-only report).
 * Pure JS, no template literals with backslashes. Payload = base64(JSON) in
 * <script type="text/plain" id="rtm-payload">. Needs window.Plotly.
 *
 * Payload:
 *   key, title, file, params {tol, k, min_fit}
 *   groups: [{label, status, idx:[feature index], lines:[{db, x:[..], y:[..]}]}]
 *   f: {name, c, d, rt, fit, dev, flag, pol, src, g}  (column arrays)
 *   data: {cols:[..], rows:{col:[..]}} or null  (source table for the filtered download)
 */
(function () {
  var root = document.getElementById('rtm-root');
  var pl = document.getElementById('rtm-payload');
  if (!root || !pl) return;

  var P;
  try {
    var bin = atob(pl.textContent.replace(/[^A-Za-z0-9+/=]/g, ''));
    var bytes = new Uint8Array(bin.length);
    for (var i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    P = JSON.parse(new TextDecoder('utf-8').decode(bytes));
  } catch (e) {
    root.innerHTML = '<p>Could not read the RT-model data: ' + e.message + '</p>';
    return;
  }

  var F = P.f, G = P.groups, N = F.name.length;
  var NL = String.fromCharCode(10), CR = String.fromCharCode(13);
  var PAL = ['#1f77b4', '#ff7f0e', '#2ca02c', '#9467bd', '#8c564b', '#17becf',
             '#bcbd22', '#e377c2', '#7f7f7f', '#393b79', '#843c39', '#637939'];

  // ---- state --------------------------------------------------------------
  var auto = F.flag.map(function (x) { return !!x; });
  var marked = auto.slice();
  var st = { g: 0, view: 'db', sort: 'dev', sel: -1, labels: null, full: false, fewer: false };
  var LSKEY = 'rtm:' + P.key;
  try {
    var saved = JSON.parse(localStorage.getItem(LSKEY) || 'null');
    if (saved && saved.n === N) saved.t.forEach(function (i) { marked[i] = !auto[i]; });
  } catch (e) { /* storage unavailable: start from the automatic flags */ }
  function persist() {
    try {
      var t = [];
      for (var i = 0; i < N; i++) if (marked[i] !== auto[i]) t.push(i);
      localStorage.setItem(LSKEY, JSON.stringify({ n: N, t: t }));
    } catch (e) { /* ignore */ }
  }

  // ---- layout -------------------------------------------------------------
  root.innerHTML =
    '<div class="rtm-bar">' +
      '<label>Lipid family <select id="rtm-group"></select></label>' +
      '<span class="rtm-sep"></span>' +
      '<label><input type="radio" name="rtm-view" value="db" checked> lines per double-bond count</label>' +
      '<label><input type="radio" name="rtm-view" value="c"> lines per carbon count</label>' +
      '<span class="rtm-sep"></span>' +
      '<label><input type="checkbox" id="rtm-labels"> point labels (C:DB)</label>' +
      '<label><input type="checkbox" id="rtm-full"> show full RT range</label>' +
      '<label title="Only the line (and lipids) of the lipid selected in the table"><input type="checkbox" id="rtm-fewer"> show fewer lipids</label>' +
    '</div>' +
    '<div id="rtm-note" class="rtm-note"></div><div id="rtm-range" class="rtm-note"></div>' +
    '<div id="rtm-plot" style="width:100%;max-width:880px;height:780px;margin:0 auto;"></div>' +
    '<div class="rtm-bar">' +
      '<button type="button" id="rtm-markflag">Mark all flagged (this family)</button>' +
      '<button type="button" id="rtm-clear">Unmark all (this family)</button>' +
      '<button type="button" id="rtm-reset">Reset all to automatic</button>' +
      '<span class="rtm-sep"></span>' +
      '<span id="rtm-sort">Sort: <a href="#" data-s="dev">|deviation|</a> | <a href="#" data-s="rt">RT</a> | <a href="#" data-s="name">name</a></span>' +
    '</div>' +
    '<div class="rtm-tablewrap" tabindex="0" title="Click a row, then use the up/down arrow keys"><table id="rtm-table" class="rtm-table"></table></div>' +
    '<div class="rtm-bar rtm-export">' +
      '<span id="rtm-summary"></span><span class="rtm-sep"></span>' +
      '<button type="button" id="rtm-dl-data" class="rtm-primary">Download data without marked lipids (.csv)</button>' +
      '<button type="button" id="rtm-dl-list">Download list of marked lipids (.tsv)</button>' +
    '</div>';

  var $ = function (id) { return document.getElementById(id); };
  var selG = $('rtm-group');

  function esc(s) {
    return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
  }
  function fnum(x, d) { return (x === null || x === undefined || isNaN(x)) ? '' : Number(x).toFixed(d); }

  // ---- counts / dropdown ---------------------------------------------------
  function gCounts(gi) {
    var idx = G[gi].idx, fl = 0, mk = 0;
    for (var k = 0; k < idx.length; k++) { if (auto[idx[k]]) fl++; if (marked[idx[k]]) mk++; }
    return { n: idx.length, flagged: fl, marked: mk };
  }
  function buildSelect() {
    var html = '';
    for (var gi = 0; gi < G.length; gi++) {
      var c = gCounts(gi);
      html += '<option value="' + gi + '"' + (gi === st.g ? ' selected' : '') + '>' +
        esc(G[gi].label) + ' - ' + c.n + ' lipids, ' + c.flagged + ' flagged, ' + c.marked + ' marked' +
        (G[gi].status === 'too few' ? ' (not modelled)' : '') + '</option>';
    }
    selG.innerHTML = html;
  }
  function updateSummary() {
    var m = 0, fam = {};
    for (var i = 0; i < N; i++) if (marked[i]) { m++; fam[F.g[i]] = 1; }
    $('rtm-summary').innerHTML = '<b>' + m + '</b> of ' + N + ' lipids marked for removal (' +
      Object.keys(fam).length + ' families)';
  }

  // ---- plot ----------------------------------------------------------------
  function hoverText(i) {
    return esc(F.name[i]) + '<br>RT ' + fnum(F.rt[i], 2) + ' min' +
      (F.fit[i] !== null ? '<br>expected ' + fnum(F.fit[i], 2) + ' (dev ' + (F.dev[i] > 0 ? '+' : '') + fnum(F.dev[i], 2) + ')' : '') +
      (F.pol[i] ? '<br>polarity ' + esc(F.pol[i]) : '');
  }
  function renderPlot() {
    if (!window.Plotly) return;
    var g = G[st.g], idx = g.idx, traces = [];
    var showLab = st.labels === null ? true : st.labels;
    $('rtm-labels').checked = showLab;
    // "show fewer lipids": only the line (and its lipids) of the lipid selected in the table
    if (st.fewer && (st.sel < 0 || F.g[st.sel] !== st.g)) { var si = sortedIdx(); if (si.length) st.sel = si[0]; }
    var fewer = st.fewer && st.sel >= 0 && F.g[st.sel] === st.g;
    var vis = function (j) {
      return !fewer || (st.view === 'db' ? F.d[j] === F.d[st.sel] : F.c[j] === F.c[st.sel]);
    };
    // x range: the lipids that are not flagged define the view, extreme outliers stay in the table
    var rng = null, outside = 0;
    if (!st.full && !fewer) {
      var core = idx.filter(function (j) { return !auto[j] && F.rt[j] !== null; });
      if (core.length >= 3) {
        var lo = Math.min.apply(null, core.map(function (j) { return F.rt[j]; }));
        var hi = Math.max.apply(null, core.map(function (j) { return F.rt[j]; }));
        // flagged lipids that are not extreme stay in view: only those further than
        // max(span of the unflagged lipids, 3 min) from the unflagged range are left out
        var lim = Math.max(hi - lo, 3);
        var near = idx.filter(function (j) { return F.rt[j] !== null && F.rt[j] >= lo - lim && F.rt[j] <= hi + lim; });
        var lo2 = Math.min.apply(null, near.map(function (j) { return F.rt[j]; }));
        var hi2 = Math.max.apply(null, near.map(function (j) { return F.rt[j]; }));
        var pad = Math.max(0.08 * (hi2 - lo2), 0.6);
        rng = [lo2 - pad, hi2 + pad];
        outside = idx.filter(function (j) { return F.rt[j] !== null && (F.rt[j] < rng[0] || F.rt[j] > rng[1]); }).length;
      }
    }
    $('rtm-range').textContent = fewer ?
      'Showing only the ' + idx.filter(vis).length + ' lipids on the ' +
        (st.view === 'db' ? F.d[st.sel] + ' d.b. line' : F.c[st.sel] + '-carbon line') +
        ' of the selected lipid (' + F.name[st.sel] + '). Select another row to see its line.' :
      outside ?
      outside + ' extreme lipid(s) lie far outside the plotted RT range (see the table, or tick "show full RT range").' : '';
    var dbs = [], i, k;
    idx.forEach(function (j) { if (dbs.indexOf(F.d[j]) < 0) dbs.push(F.d[j]); });
    dbs.sort(function (a, b) { return a - b; });
    var col = function (db) { return PAL[dbs.indexOf(db) % PAL.length]; };
    var ycoord = function (j) { return st.view === 'db' ? F.c[j] + F.d[j] : F.d[j]; };

    // fitted lines
    if (st.view === 'db') {
      (g.lines || []).forEach(function (ln) {
        if (fewer && ln.db !== F.d[st.sel]) return;
        traces.push({ x: ln.x, y: ln.y, mode: 'lines', type: 'scatter', hoverinfo: 'skip',
                      line: { color: col(ln.db), width: 4 }, opacity: 0.55, showlegend: false });
      });
    } else {
      var byC = {};
      idx.forEach(function (j) { if (F.fit[j] !== null) (byC[F.c[j]] = byC[F.c[j]] || []).push(j); });
      Object.keys(byC).forEach(function (c) {
        if (fewer && String(c) !== String(F.c[st.sel])) return;
        var arr = byC[c].slice().sort(function (a, b) { return F.d[a] - F.d[b]; });
        var seen = {}, xs = [], ys = [];
        arr.forEach(function (j) { if (!seen[F.d[j]]) { seen[F.d[j]] = 1; xs.push(F.fit[j]); ys.push(F.d[j]); } });
        if (xs.length > 1)
          traces.push({ x: xs, y: ys, mode: 'lines', type: 'scatter', hoverinfo: 'skip',
                        line: { color: '#999999', width: 1 }, showlegend: false });
      });
    }
    // marker size / label font follow the number of lipids in the family
    var n = idx.length;
    var msize = n <= 30 ? 30 : (n <= 70 ? 24 : 18), fsize = n <= 30 ? 11 : (n <= 70 ? 9 : 8);
    var lab = function (js) { return js.map(function (j) { return F.c[j] + ':' + F.d[j]; }); };
    var tfont = { size: fsize, color: '#111111' };
    // points per double-bond level (not marked): translucent circles with the C:DB label inside
    dbs.forEach(function (db) {
      var js = idx.filter(function (j) { return F.d[j] === db && !marked[j] && vis(j); });
      if (!js.length) return;
      traces.push({
        x: js.map(function (j) { return F.rt[j]; }), y: js.map(ycoord),
        mode: showLab ? 'markers+text' : 'markers', type: 'scatter', name: db + ' d.b.',
        text: lab(js), textposition: 'middle center', textfont: tfont,
        customdata: js, hovertext: js.map(hoverText), hoverinfo: 'text',
        marker: { color: col(db), opacity: 0.55, size: msize, line: { color: col(db), width: 1 } }
      });
    });
    // flagged automatically but kept by the user: orange ring
    var kept = idx.filter(function (j) { return auto[j] && !marked[j] && vis(j); });
    if (kept.length) traces.push({
      x: kept.map(function (j) { return F.rt[j]; }), y: kept.map(ycoord), mode: 'markers', type: 'scatter',
      name: 'flagged, kept', customdata: kept, hovertext: kept.map(hoverText), hoverinfo: 'text',
      marker: { symbol: 'circle-open', size: msize + 8, color: '#ff7f0e', line: { width: 3 } } });
    // marked for removal: red circle with the label inside
    var mk = idx.filter(function (j) { return marked[j] && vis(j); });
    if (mk.length) traces.push({
      x: mk.map(function (j) { return F.rt[j]; }), y: mk.map(ycoord),
      mode: showLab ? 'markers+text' : 'markers', type: 'scatter',
      name: 'marked for removal', text: lab(mk), textposition: 'middle center', textfont: tfont,
      customdata: mk, hovertext: mk.map(hoverText), hoverinfo: 'text',
      marker: { symbol: 'circle', size: msize, color: 'rgba(214,39,40,0.45)', line: { width: 3, color: '#d62728' } } });
    // selected lipid
    if (st.sel >= 0 && F.g[st.sel] === st.g) traces.push({
      x: [F.rt[st.sel]], y: [ycoord(st.sel)], mode: 'markers', type: 'scatter', hoverinfo: 'skip',
      showlegend: false, marker: { symbol: 'circle-open', size: msize + 14, color: '#000000', line: { width: 3 } } });

    var layout = {
      margin: { l: 70, r: 20, t: 20, b: 100 }, hovermode: 'closest',
      xaxis: { title: 'Retention time (min)', zeroline: false, range: rng || undefined },
      yaxis: { title: st.view === 'db' ? 'fatty acyl carbons + double bonds' : 'double bonds', zeroline: false },
      legend: { orientation: 'h', y: -0.15 }, paper_bgcolor: 'rgba(0,0,0,0)', plot_bgcolor: 'rgba(0,0,0,0)'
    };
    Plotly.react('rtm-plot', traces, layout, { responsive: true, displaylogo: false });
    var gd = $('rtm-plot');
    if (!gd.__rtmBound && gd.on) {
      gd.__rtmBound = true;
      gd.on('plotly_click', function (ev) {
        var p = ev.points && ev.points[0];
        if (p && p.customdata !== undefined) select(p.customdata, true);
      });
    }
  }


  // ---- table ---------------------------------------------------------------
  function sortedIdx() {
    var idx = G[st.g].idx.slice();
    idx.sort(function (a, b) {
      if (st.sort === 'rt') return F.rt[a] - F.rt[b];
      if (st.sort === 'name') return F.name[a] < F.name[b] ? -1 : F.name[a] > F.name[b] ? 1 : 0;
      var da = F.dev[a] === null ? -1 : Math.abs(F.dev[a]), db = F.dev[b] === null ? -1 : Math.abs(F.dev[b]);
      return db - da;
    });
    return idx;
  }
  function renderTable() {
    var g = G[st.g], idx = sortedIdx();
    var html = '<thead><tr><th>Remove</th><th>Lipid</th><th>C:DB</th><th>Pol.</th><th>RT (min)</th>' +
      '<th>Expected</th><th>Deviation</th><th>Automatic</th></tr></thead><tbody>';
    idx.forEach(function (j) {
      var cls = (marked[j] ? 'rtm-marked ' : '') + (st.sel === j ? 'rtm-sel' : '');
      html += '<tr data-i="' + j + '" class="' + cls + '">' +
        '<td><input type="checkbox" data-i="' + j + '"' + (marked[j] ? ' checked' : '') + '></td>' +
        '<td>' + esc(F.name[j]) + '</td><td>' + F.c[j] + ':' + F.d[j] + '</td><td>' + esc(F.pol[j] || '') + '</td>' +
        '<td>' + fnum(F.rt[j], 2) + '</td><td>' + fnum(F.fit[j], 2) + '</td>' +
        '<td>' + (F.dev[j] === null ? '' : (F.dev[j] > 0 ? '+' : '') + fnum(F.dev[j], 2)) + '</td>' +
        '<td>' + (auto[j] ? '<span class="rtm-badge">flagged</span>' : '') + '</td></tr>';
    });
    $('rtm-table').innerHTML = html + '</tbody>';
  }

  function note() {
    var g = G[st.g], el = $('rtm-note');
    if (g.status === 'too few')
      el.textContent = 'Fewer than ' + P.params.min_fit + ' lipids with a retention time in this family: no model is fitted, nothing is flagged automatically. You can still mark lipids manually.';
    else if (g.status.indexOf('low') === 0)
      el.textContent = 'Small family (fewer than 8 lipids): the fit is less reliable, check flagged lipids by eye.';
    else
      el.textContent = 'Lipids more than ' + P.params.tol + ' min (and ' + P.params.k + ' robust SD) from the line of their family are flagged. Marked lipids are removed from the downloaded data.';
  }

  function select(j, scroll) {
    st.sel = j;
    if (F.g[j] !== st.g) { st.g = F.g[j]; selG.value = st.g; note(); }
    renderPlot(); renderTable();
    if (scroll) {
      var tr = root.querySelector('tr[data-i="' + j + '"]');
      if (tr && tr.scrollIntoView) tr.scrollIntoView({ block: 'nearest' });
    }
  }
  function refreshAll() { buildSelect(); renderPlot(); renderTable(); updateSummary(); note(); persist(); }
  function toggle(j, v) { marked[j] = v; refreshAll(); }

  // ---- events ----------------------------------------------------------------
  selG.addEventListener('change', function () { st.g = parseInt(selG.value, 10); st.sel = -1; st.labels = null; refreshAll(); });
  Array.prototype.forEach.call(root.querySelectorAll('input[name=rtm-view]'), function (r) {
    r.addEventListener('change', function () { st.view = r.value; renderPlot(); });
  });
  $('rtm-fewer').addEventListener('change', function () { st.fewer = $('rtm-fewer').checked; renderPlot(); renderTable(); });
  root.querySelector('.rtm-tablewrap').addEventListener('keydown', function (e) {
    if (e.key !== 'ArrowDown' && e.key !== 'ArrowUp') return;
    var si = sortedIdx(); if (!si.length) return;
    var pos = si.indexOf(st.sel), nxt = e.key === 'ArrowDown' ? Math.min(pos + 1, si.length - 1) : Math.max(pos - 1, 0);
    if (pos < 0) nxt = 0;
    e.preventDefault(); select(si[nxt], true);
    root.querySelector('.rtm-tablewrap').focus();
  });
  $('rtm-labels').addEventListener('change', function () { st.labels = $('rtm-labels').checked; renderPlot(); });
  $('rtm-full').addEventListener('change', function () { st.full = $('rtm-full').checked; renderPlot(); });
  $('rtm-table').addEventListener('change', function (e) {
    var t = e.target; if (t && t.type === 'checkbox') toggle(parseInt(t.getAttribute('data-i'), 10), t.checked);
  });
  $('rtm-table').addEventListener('click', function (e) {
    if (e.target && e.target.type === 'checkbox') return;
    var tr = e.target; while (tr && tr.tagName !== 'TR') tr = tr.parentNode;
    if (tr && tr.getAttribute('data-i') !== null) select(parseInt(tr.getAttribute('data-i'), 10), false);
  });
  $('rtm-sort').addEventListener('click', function (e) {
    var s = e.target && e.target.getAttribute && e.target.getAttribute('data-s');
    if (s) { e.preventDefault(); st.sort = s; renderTable(); }
  });
  $('rtm-markflag').addEventListener('click', function () {
    G[st.g].idx.forEach(function (j) { if (auto[j]) marked[j] = true; }); refreshAll();
  });
  $('rtm-clear').addEventListener('click', function () {
    G[st.g].idx.forEach(function (j) { marked[j] = false; }); refreshAll();
  });
  $('rtm-reset').addEventListener('click', function () { marked = auto.slice(); refreshAll(); });

  // ---- export ------------------------------------------------------------------
  function download(name, text, mime) {
    var blob = new Blob([text], { type: mime });
    var a = document.createElement('a');
    a.href = URL.createObjectURL(blob); a.download = name;
    document.body.appendChild(a); a.click();
    setTimeout(function () { URL.revokeObjectURL(a.href); document.body.removeChild(a); }, 500);
  }
  function csvCell(v) {
    if (v === null || v === undefined) return '';
    var s = String(v);
    if (s.indexOf(',') >= 0 || s.indexOf('"') >= 0 || s.indexOf(NL) >= 0 || s.indexOf(CR) >= 0)
      return '"' + s.split('"').join('""') + '"';
    return s;
  }
  $('rtm-dl-data').addEventListener('click', function () {
    if (!P.data) { alert('The filtered data file can only be written for the translated-CSV input format. Use the list of marked lipids instead.'); return; }
    var drop = {};
    for (var i = 0; i < N; i++) if (marked[i] && F.src[i] !== null) drop[F.src[i]] = 1;
    var cols = P.data.cols, nr = P.data.rows[cols[0]].length, out = [cols.map(csvCell).join(',')], kept = 0;
    for (var r = 0; r < nr; r++) {
      if (drop[r + 1]) continue;
      out.push(cols.map(function (c) { return csvCell(P.data.rows[c][r]); }).join(',')); kept++;
    }
    download(P.file + '_RT_filtered.csv', String.fromCharCode(0xFEFF) + out.join(NL) + NL, 'text/csv;charset=utf-8');
  });
  $('rtm-dl-list').addEventListener('click', function () {
    var out = ['lipid' + String.fromCharCode(9) + 'family' + String.fromCharCode(9) + 'polarity' + String.fromCharCode(9) +
               'RT_min' + String.fromCharCode(9) + 'expected_RT' + String.fromCharCode(9) + 'deviation' + String.fromCharCode(9) + 'decision'];
    for (var i = 0; i < N; i++) if (marked[i] || auto[i]) {
      out.push([F.name[i], G[F.g[i]].label, F.pol[i] || '', fnum(F.rt[i], 3), fnum(F.fit[i], 3), fnum(F.dev[i], 3),
                marked[i] ? (auto[i] ? 'removed (automatic flag)' : 'removed (manual)') : 'kept (flagged automatically)'
               ].join(String.fromCharCode(9)));
    }
    download(P.file + '_RT_marked.tsv', out.join(NL) + NL, 'text/tab-separated-values;charset=utf-8');
  });

  // ---- start (wait for Plotly) -----------------------------------------------------
  buildSelect(); renderTable(); updateSummary(); note();
  var tries = 0;
  (function wait() {
    if (window.Plotly) { renderPlot(); return; }
    if (++tries > 100) { $('rtm-plot').innerHTML = '<p>Plotly did not load; the table below still works.</p>'; return; }
    setTimeout(wait, 150);
  })();
})();
