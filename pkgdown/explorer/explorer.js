/* IMFNow explorer: the headline nowcast (v1).
 *
 * Everything shown is computed in advance by pkgdown/explorer/compute_explorer.R
 * with the released package on the bundled example data, and embedded in the
 * page as JSON (<script id="imfnow-explorer-data">). This script only reads
 * that JSON and draws it with plotly.js: nothing is estimated in the browser.
 */
(function () {
  "use strict";

  var COLORS = {                         // categorical slots, fixed per series
    Anchored_Ensemble: "#257de0",        // 1 blue
    best:              "#f47230",        // 2 orange (the selected model)
    Ensemble:          "#00b894",        // 3 aqua
    AR1:               "#f2a600"         // 4 yellow (the AR(1) benchmark)
  };
  var INK = "#191919", INK2 = "#666666", GRID = "#e6e6e6";

  function el(id) { return document.getElementById(id); }
  function fmt(x, d) { return (x === null || x === undefined || !isFinite(x)) ? "–" : Number(x).toFixed(d === undefined ? 2 : d); }
  function pct(l) { return Math.round(l * 100) + "%"; }
  function rgba(hex, a) {
    var n = parseInt(hex.slice(1), 16);
    return "rgba(" + ((n >> 16) & 255) + "," + ((n >> 8) & 255) + "," + (n & 255) + "," + a + ")";
  }
  function colorOf(panel, key) { return COLORS[key === panel.best_model ? "best" : key] || INK2; }
  function quarter(d) {
    var y = d.slice(0, 4), m = parseInt(d.slice(5, 7), 10);
    return y + "Q" + (Math.floor((m - 1) / 3) + 1);
  }

  var DATA = JSON.parse(el("imfnow-explorer-data").textContent);
  var state = { panel: DATA.panels[0].id, level: "0.9", rule: "anchored_ensemble", shown: null };

  function panel() { return DATA.panels.filter(function (p) { return p.id === state.panel; })[0]; }

  function buildControls() {
    var sel = el("ex-panel");
    DATA.panels.forEach(function (p) {
      var o = document.createElement("option"); o.value = p.id; o.textContent = p.label; sel.appendChild(o);
    });
    var lv = el("ex-level");
    DATA.meta.levels.forEach(function (l) {
      var o = document.createElement("option"); o.value = String(l); o.textContent = pct(l); lv.appendChild(o);
    });
    lv.value = state.level;
    sel.addEventListener("change", function () { state.panel = sel.value; state.shown = null; render(); });
    lv.addEventListener("change", function () { state.level = lv.value; render(); });
    el("ex-rule").addEventListener("change", function (e) { state.rule = e.target.value; render(); });
  }

  function buildSeriesToggles(p) {
    var box = el("ex-series");
    box.innerHTML = "";
    if (!state.shown) {
      state.shown = {};
      p.series.forEach(function (s) { state.shown[s.key] = !!s.default_on; });
    }
    p.series.forEach(function (s) {
      var lab = document.createElement("label");
      lab.className = "ex-toggle";
      var cb = document.createElement("input");
      cb.type = "checkbox"; cb.checked = state.shown[s.key];
      cb.addEventListener("change", function () { state.shown[s.key] = cb.checked; drawChart(p); drawScores(p); });
      var sw = document.createElement("span");
      sw.className = "ex-swatch"; sw.style.background = colorOf(p, s.key);
      lab.appendChild(cb); lab.appendChild(sw);
      lab.appendChild(document.createTextNode(" " + s.label));
      box.appendChild(lab);
    });
  }

  function drawHeadline(p) {
    var h = p.headline[state.rule][state.level];
    var box = el("ex-headline");
    if (!h || h.pred === null) { box.innerHTML = "<p>No finite headline at this level.</p>"; return; }
    var band = (h.lower !== null && h.upper !== null)
      ? pct(Number(state.level)) + " band " + fmt(h.lower) + " to " + fmt(h.upper)
      : "no finite band at this level";
    box.innerHTML =
      '<div class="ex-hero"><span class="ex-hero-num">' + fmt(h.pred, 1) + '%</span>' +
      '<span class="ex-hero-lab">' + p.target_label + ", " + quarter(h.date) + "</span></div>" +
      '<p class="ex-hero-sub">' + band + ". Series: <strong>" + h.label + "</strong>" +
      (h.w_ar !== null ? " (AR weight " + fmt(h.w_ar, 1) + ", band calibrated on " + h.n_scores + " out-of-sample errors)" : "") +
      ".</p>";
  }

  function drawChart(p) {
    var traces = [];
    var start = p.start;
    var a = p.actual, ad = [], av = [];
    a.date.forEach(function (d, i) { if (d >= start) { ad.push(d); av.push(a.value[i]); } });
    // Nowcast points of the series shown sit a few weeks apart, so their
    // bands do not hide each other (the hover names the quarter).
    var nk = 0;
    p.series.forEach(function (s) {
      if (!state.shown[s.key]) return;
      var r = s.record[state.level], c = colorOf(p, s.key);
      if (r && r.date.length) {
        traces.push({ x: r.date, y: r.lower, type: "scatter", mode: "lines", line: { width: 0 },
                      hoverinfo: "skip", showlegend: false, legendgroup: s.key });
        traces.push({ x: r.date, y: r.upper, type: "scatter", mode: "lines", line: { width: 0 },
                      fill: "tonexty", fillcolor: rgba(c, 0.14), hoverinfo: "skip", showlegend: false,
                      legendgroup: s.key });
        traces.push({ x: r.date, y: r.pred, type: "scatter", mode: "lines", name: s.label, legendgroup: s.key,
                      line: { color: c, width: 2 },
                      customdata: r.date.map(function (d, i) { return [quarter(d), r.lower[i], r.upper[i]]; }),
                      hovertemplate: "%{customdata[0]}  " + s.label + ": %{y:.2f} (band %{customdata[1]:.2f} to %{customdata[2]:.2f})<extra></extra>" });
      }
      var n = s.nowcast[state.level];
      if (n && n.date.length) {
        var shift = 24 * (nk++);
        var nx = n.date.map(function (d) {
          var t = new Date(d + "T00:00:00Z"); t.setUTCDate(t.getUTCDate() + shift);
          return t.toISOString().slice(0, 10);
        });
        traces.push({ x: nx, y: n.pred, type: "scatter", mode: "markers", legendgroup: s.key, showlegend: false,
                      marker: { color: c, size: 10, line: { color: "#ffffff", width: 2 } },
                      error_y: { type: "data", symmetric: false, color: c, thickness: 2, width: 6,
                                 array: n.upper.map(function (u, i) { return u - n.pred[i]; }),
                                 arrayminus: n.lower.map(function (l, i) { return n.pred[i] - l; }) },
                      customdata: n.date.map(function (d, i) { return [quarter(d), n.lower[i], n.upper[i]]; }),
                      hovertemplate: "%{customdata[0]} nowcast, " + s.label + ": %{y:.2f} (band %{customdata[1]:.2f} to %{customdata[2]:.2f})<extra></extra>" });
      }
    });
    traces.push({ x: ad, y: av, type: "scatter", mode: "lines+markers", name: "Observed",
                  line: { color: INK, width: 1.5 }, marker: { color: INK, size: 5 },
                  customdata: ad.map(quarter),
                  hovertemplate: "%{customdata}  observed: %{y:.2f}<extra></extra>" });
    var layout = {
      margin: { l: 56, r: 16, t: 8, b: 40 }, height: 420,
      paper_bgcolor: "#ffffff", plot_bgcolor: "#ffffff",
      font: { family: "inherit", color: INK, size: 13 },
      xaxis: { gridcolor: GRID, linecolor: GRID, tickformat: "%Y" },
      yaxis: { gridcolor: GRID, zerolinecolor: "#bdbdbd", title: { text: p.target_unit, font: { color: INK2, size: 12 } } },
      legend: { orientation: "h", y: -0.12, font: { color: INK } },
      hovermode: "closest"
    };
    Plotly.react("ex-chart", traces, layout, { displaylogo: false, responsive: true,
      modeBarButtonsToRemove: ["select2d", "lasso2d", "autoScale2d"] });
  }

  function drawScores(p) {
    var rows = p.scores.slice().sort(function (x, y) { return x.rmse - y.rmse; });
    var html = "<table class='table table-sm ex-scores'><thead><tr><th>Series</th><th>Kind</th>" +
      "<th class='num'>RMSE</th><th class='num'>MAE</th><th class='num'>Mean error</th>" +
      "<th class='num'>RMSE / naive</th><th class='num'>Quarters</th></tr></thead><tbody>";
    rows.forEach(function (r) {
      var on = r.series_key && state.shown[r.series_key];
      html += "<tr" + (on ? " class='ex-on'" : "") + "><td>" +
        (r.series_key ? "<span class='ex-swatch' style='background:" + colorOf(p, r.series_key) + "'></span> " : "") +
        r.label + "</td><td>" + r.kind + "</td><td class='num'>" + fmt(r.rmse) + "</td><td class='num'>" + fmt(r.mae) +
        "</td><td class='num'>" + fmt(r.me) + "</td><td class='num'>" + fmt(r.rel_rmse) + "</td><td class='num'>" + r.n + "</td></tr>";
    });
    el("ex-scores").innerHTML = html + "</tbody></table>";
  }

  function render() {
    var p = panel();
    el("ex-panel").value = p.id;
    el("ex-best").textContent = p.best_label;
    buildSeriesToggles(p);
    drawHeadline(p);
    drawChart(p);
    drawScores(p);
  }

  buildControls();
  render();
})();
