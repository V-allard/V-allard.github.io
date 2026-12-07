/* Température critique T_cq et vitesse critique V_cq^(0) des superfluides de neutrons et de protons
   dans le cœur, en fonction de la densité baryonique (de n_cc à 1.3 n0), pour BSk24 et BSk31.
   Les valeurs viennent de _data/pairing_core.json, produit par scripts/pairing_core.py avec le code
   superfluid-NScore de V. Allard ; ce script ne fait qu'interpoler et tracer. */
(function () {
  'use strict';
  var appRoot = document.getElementById('core-app');
  if (!appRoot) return;
  var DATA = {};
  try { DATA = JSON.parse(document.getElementById('pairing-core-data').textContent); } catch (err) { return; }
  var N0 = 0.16, MEV_TO_K = 1.160451812e10;
  var fnIn = appRoot.querySelectorAll('input[name="core-fn"]'), scaleIn = appRoot.querySelectorAll('input[name="core-scale"]'),
      unitIn = appRoot.querySelectorAll('input[name="core-vunit"]'), readout = appRoot.querySelector('.readout');
  function checked(list, def) { for (var i = 0; i < list.length; i++) if (list[i].checked) return list[i].value; return def; }

  function niceTicks(min, max, n) {
    var span = max - min, step = Math.pow(10, Math.floor(Math.log10(span / n)));
    [1, 2, 2.5, 5, 10].some(function (m) { if (span / (step * m) <= n) { step *= m; return true; } });
    var t = [], v = Math.ceil(min / step - 1e-9) * step;
    for (; v <= max + 1e-9; v += step) t.push(+v.toFixed(10));
    return t;
  }
  function minorTicks(major, lo, hi) {
    if (major.length < 2) return [];
    var step = major[1] - major[0], m = step / Math.pow(10, Math.floor(Math.log10(step) + 1e-9));
    var sub = Math.abs(m - 2) < 1e-6 ? 4 : 5, d = step / sub, out = [];
    for (var v = major[0] - step; v <= hi + 1e-9; v += d) {
      var w = +v.toFixed(10);
      if (w < lo - 1e-9 || w > hi + 1e-9) continue;
      if (major.some(function (t) { return Math.abs(t - w) < d * 1e-3; })) continue;
      out.push(w);
    }
    return out;
  }
  function fmt(t) { return Math.abs(t) < 1e-12 ? '0' : (+t.toPrecision(4)).toString(); }
  function fmtLog(e) { return e === 0 ? '1' : e === 1 ? '10' : e === -1 ? '0.1' : e === -2 ? '0.01' : '10' + toSup(e); }
  function toSup(e) { var m = { '-': '⁻', '0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴', '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹' }; return String(e).split('').map(function (c) { return m[c]; }).join(''); }
  function el(name, attrs, text) {
    var e = document.createElementNS('http://www.w3.org/2000/svg', name);
    for (var k in attrs) e.setAttribute(k, attrs[k]);
    if (text != null) e.textContent = text;
    return e;
  }
  function label(x, y, parts, cls, anchor) {
    var t = el('text', { x: x, y: y, class: cls, 'text-anchor': anchor || 'start' });
    parts.forEach(function (p) {
      var a = {};
      if (p[1] === 'sub') { a['baseline-shift'] = 'sub'; a['font-size'] = '0.72em'; }
      if (p[1] === 'sup') { a['baseline-shift'] = 'super'; a['font-size'] = '0.72em'; }
      t.appendChild(el('tspan', a, p[0]));
    });
    return t;
  }
  function sci(v, unit) {   // nombre lisible pour la bulle et la ligne de lecture
    if (v === 0) return '0';
    var e = Math.floor(Math.log10(Math.abs(v)));
    if (e >= -3 && e <= 3) return (+v.toPrecision(3)).toString() + (unit ? ' ' + unit : '');
    return (v / Math.pow(10, e)).toFixed(2) + ' × 10' + toSup(e) + (unit ? ' ' + unit : '');
  }

  /* Une figure : un panneau, deux courbes (neutrons, protons) en fonction de n_b */
  function makeFigure(svg, tip) {
    var fig = { svg: svg, tip: tip, cur: null, state: null };
    fig.draw = function (spec) {
      var W = Math.max(280, Math.round(svg.getBoundingClientRect().width || 640)), small = W < 520;
      var M = { l: 70, r: 14, t: 20, b: 46 }, h = small ? 230 : 290, H = M.t + h + M.b;
      var xr = [spec.n[0], spec.n[spec.n.length - 1]], log = spec.log;
      var sx = function (x) { return M.l + (x - xr[0]) / (xr[1] - xr[0]) * (W - M.l - M.r); };
      var all = [].concat.apply([], spec.series.map(function (s) { return s.y; })), ymax = Math.max.apply(null, all), yr, sy, yt, ylab;
      if (log) {
        var pos = all.filter(function (v) { return v > 0; });
        var e1 = Math.ceil(Math.log10(ymax) - 1e-9), e0 = Math.max(Math.floor(Math.log10(Math.min.apply(null, pos))), e1 - 4);
        yr = [e0, e1];
        sy = function (v) { var lv = v > 0 ? Math.max(Math.log10(v), yr[0] - 0.2) : yr[0] - 0.2; return M.t + h - (lv - yr[0]) / (yr[1] - yr[0]) * h; };
        yt = []; for (var e = e0; e <= e1; e++) yt.push(e);
      } else {
        var want = Math.max(3, Math.floor(h / 42)); yt = niceTicks(0, ymax * 1.06, want);
        var top = Math.max(ymax * 1.06, yt[yt.length - 1]);
        yr = [0, top]; sy = function (v) { return M.t + h - v / yr[1] * h; };
      }
      svg.setAttribute('viewBox', '0 0 ' + W + ' ' + H); svg.setAttribute('width', W); svg.setAttribute('height', H);
      while (svg.firstChild) svg.removeChild(svg.firstChild);
      var defs = el('defs', {}), cp = el('clipPath', { id: svg.id + '-clip' });
      cp.appendChild(el('rect', { x: M.l, y: M.t - 2, width: W - M.l - M.r, height: h + 2 })); defs.appendChild(cp); svg.appendChild(defs);

      var xt = niceTicks(xr[0], xr[1], small ? 4 : 7);
      xt.forEach(function (t) { svg.appendChild(el('line', { x1: sx(t), x2: sx(t), y1: M.t, y2: M.t + h, class: 'grid' })); });
      if (log) {
        yt.forEach(function (e) {
          var y = sy(Math.pow(10, e));
          svg.appendChild(el('line', { x1: M.l, x2: W - M.r, y1: y, y2: y, class: 'grid' }));
          svg.appendChild(el('line', { x1: M.l - 5, x2: M.l, y1: y, y2: y, class: 'axis' }));
          svg.appendChild(el('text', { x: M.l - 8, y: y + 4, class: 'tick', 'text-anchor': 'end' }, fmtLog(e)));
          if (e < yr[1]) for (var k = 2; k <= 9; k++) { var ym = sy(k * Math.pow(10, e)); svg.appendChild(el('line', { x1: M.l - 3, x2: M.l, y1: ym, y2: ym, class: 'axis minor' })); }
        });
      } else {
        minorTicks(yt, yr[0], yr[1]).forEach(function (t) { svg.appendChild(el('line', { x1: M.l - 3, x2: M.l, y1: sy(t), y2: sy(t), class: 'axis minor' })); });
        yt.forEach(function (t) {
          svg.appendChild(el('line', { x1: M.l, x2: W - M.r, y1: sy(t), y2: sy(t), class: Math.abs(t) < 1e-15 ? 'zero' : 'grid' }));
          svg.appendChild(el('line', { x1: M.l - 5, x2: M.l, y1: sy(t), y2: sy(t), class: 'axis' }));
          svg.appendChild(el('text', { x: M.l - 8, y: sy(t) + 4, class: 'tick', 'text-anchor': 'end' }, fmt(t)));
        });
      }
      svg.appendChild(el('line', { x1: M.l, x2: M.l, y1: M.t, y2: M.t + h, class: 'axis' }));
      svg.appendChild(el('line', { x1: M.l, x2: W - M.r, y1: M.t + h, y2: M.t + h, class: 'axis' }));
      var cy = M.t + h / 2, yl = label(18, cy, small && spec.ylabShort ? spec.ylabShort : spec.ylab, 'label', 'middle');
      yl.setAttribute('transform', 'rotate(-90 18 ' + cy + ')'); svg.appendChild(yl);
      // repère n0
      var x0 = sx(N0);
      svg.appendChild(el('line', { x1: x0, x2: x0, y1: M.t - 4, y2: M.t + h, class: 'mark' }));
      svg.appendChild(label(x0 + 4, M.t - 8, [['n', ''], ['0', 'sub']], 'mark-label', 'start'));
      // courbes (coupées au bord inférieur en échelle logarithmique)
      var g = el('g', { 'clip-path': 'url(#' + svg.id + '-clip)' });
      spec.series.forEach(function (s) {
        var d = '', pen = false;
        for (var i = 0; i < spec.n.length; i++) {
          var v = s.y[i];
          if (log && !(v > 0)) {   // fin de la superfluidité : la courbe plonge vers le bas
            if (pen) { d += 'L' + sx(s.end || spec.n[i]).toFixed(1) + ' ' + (M.t + h + 4); pen = false; }
            continue;
          }
          if (!log && v === 0 && s.end && pen && spec.n[i - 1] < s.end) d += 'L' + sx(s.end).toFixed(1) + ' ' + sy(0).toFixed(1);
          d += (pen ? 'L' : 'M') + sx(spec.n[i]).toFixed(1) + ' ' + sy(v).toFixed(1); pen = true;
        }
        g.appendChild(el('path', { d: d, class: 'curve ' + s.cls + (s.dash ? ' landau' : '') }));
      });
      svg.appendChild(g);
      minorTicks(xt, xr[0], xr[1]).forEach(function (t) { svg.appendChild(el('line', { x1: sx(t), x2: sx(t), y1: M.t + h, y2: M.t + h + 3, class: 'axis minor' })); });
      xt.forEach(function (t) {
        svg.appendChild(el('line', { x1: sx(t), x2: sx(t), y1: M.t + h, y2: M.t + h + 5, class: 'axis' }));
        svg.appendChild(el('text', { x: sx(t), y: M.t + h + 19, class: 'tick', 'text-anchor': 'middle' }, fmt(t)));
      });
      if (sx(xt[0]) - sx(xr[0]) > 34) {
        svg.appendChild(el('line', { x1: sx(xr[0]), x2: sx(xr[0]), y1: M.t + h, y2: M.t + h + 5, class: 'axis' }));
        svg.appendChild(el('text', { x: sx(xr[0]), y: M.t + h + 19, class: 'tick tick-cc', 'text-anchor': 'middle' }, fmt(+xr[0].toPrecision(3))));
      }
      svg.appendChild(label((M.l + W - M.r) / 2, H - 8, [['baryon density n', ''], ['b', 'sub'], [' (fm⁻³)', '']], 'label', 'middle'));
      // légende en haut à droite
      var leg = spec.legend || spec.series.map(function (s) { return { cls: s.cls, text: [[s.name, '']] }; });
      var lw = small ? 92 : 104; leg.forEach(function (e) { if (e.w) lw = Math.max(lw, small ? e.w - 8 : e.w); });
      var lx = W - M.r - lw, ly = M.t + 16;
      svg.appendChild(el('rect', { x: lx - 6, y: ly - 14, width: lw + 4, height: leg.length * 18 + 6, rx: 3, class: 'legend-bg' }));
      leg.forEach(function (e, i) {
        svg.appendChild(el('line', { x1: lx, x2: lx + 22, y1: ly + i * 18 - 4, y2: ly + i * 18 - 4, class: 'curve ' + e.cls + (e.dash ? ' landau' : '') }));
        svg.appendChild(label(lx + 28, ly + i * 18, e.text, 'tick', 'start'));
      });
      // curseur de lecture
      var cur = el('g', { class: 'cursor', visibility: 'hidden' });
      cur.appendChild(el('line', { x1: 0, x2: 0, y1: M.t, y2: M.t + h, class: 'cursor-line' }));
      var dots = spec.series.map(function (s) { var c = el('circle', { r: 4, class: 'dot ' + s.cls }); cur.appendChild(c); return c; });
      svg.appendChild(cur);
      svg.appendChild(el('rect', { x: M.l, y: M.t, width: W - M.l - M.r, height: h, class: 'hit' }));
      fig.state = { spec: spec, sx: sx, sy: sy, xr: xr, M: M, W: W, h: h, cur: cur, dots: dots };
      tip.hidden = true;
    };
    function interp(arr, n, x) {
      var t = (x - n[0]) / (n[n.length - 1] - n[0]) * (n.length - 1), i = Math.max(0, Math.min(n.length - 2, Math.floor(t))), w = t - i;
      return arr[i] * (1 - w) + arr[i + 1] * w;
    }
    function show(evt) {
      var c = fig.state; if (!c) return;
      var r = svg.getBoundingClientRect(), px = (evt.clientX - r.left) * c.W / r.width;
      px = Math.min(Math.max(px, c.sx(c.xr[0])), c.sx(c.xr[1]));
      var x = c.xr[0] + (px - c.sx(c.xr[0])) / (c.sx(c.xr[1]) - c.sx(c.xr[0])) * (c.xr[1] - c.xr[0]);
      c.cur.setAttribute('visibility', 'visible');
      c.cur.firstChild.setAttribute('x1', px); c.cur.firstChild.setAttribute('x2', px);
      var rows = '';
      c.spec.series.forEach(function (s, i) {
        var v = (s.end && x >= s.end) ? 0 : Math.max(0, interp(s.y, c.spec.n, x));
        c.dots[i].setAttribute('cx', px); c.dots[i].setAttribute('cy', c.sy(v));
        c.dots[i].setAttribute('visibility', v > 0 || !c.spec.log ? 'visible' : 'hidden');
        rows += '<tr><td><i class="sw ' + s.cls + '"></i>' + s.name + '</td><td>' + (v > 0 ? c.spec.fmtv(v) : 'not superfluid') + '</td></tr>';
      });
      tip.innerHTML = '<b>n<sub>b</sub> = ' + x.toFixed(4) + ' fm⁻³</b> (' + (x / N0).toFixed(2) + ' n<sub>0</sub>)<table>' + rows + '</table>';
      tip.hidden = false;
      var scale = r.width / c.W, left = px * scale + 14, tw = tip.offsetWidth;
      if (left + tw > r.width) left = px * scale - tw - 14;
      tip.style.left = Math.max(0, left) + 'px'; tip.style.top = (c.M.t * scale + 6) + 'px';
    }
    function hide() { if (fig.state) { fig.state.cur.setAttribute('visibility', 'hidden'); tip.hidden = true; } }
    svg.addEventListener('pointermove', show);
    svg.addEventListener('pointerdown', show);
    svg.addEventListener('pointerleave', function (e) { if (e.pointerType === 'mouse') hide(); });
    document.addEventListener('pointerdown', function (e) { if (e.pointerType !== 'mouse' && !svg.contains(e.target)) hide(); });
    return fig;
  }

  var figTc = makeFigure(appRoot.querySelector('svg.figure-tc'), appRoot.querySelector('.tip-tc'));
  var figVc = makeFigure(appRoot.querySelector('svg.figure-vc'), appRoot.querySelector('.tip-vc'));

  function draw() {
    var name = checked(fnIn, 'BSk24'), d = DATA[name], log = checked(scaleIn, 'linear') === 'log', vunit = checked(unitIn, 'c');
    var n = d.n.Tc.map(function (_, i) { return d.ncc + d.dn * i; });
    var series = function (key, scale, suffix, dash) {
      return [{ name: 'neutrons' + (suffix || ''), cls: 'c-nn', dash: dash, end: d.n.n_end, y: d.n[key].map(function (v, i) { return scale(v, i, 'n'); }) },
              { name: 'protons' + (suffix || ''), cls: 'c-pp', dash: dash, end: d.p.n_end, y: d.p[key].map(function (v, i) { return scale(v, i, 'p'); }) }];
    };
    figTc.draw({ n: n, log: log, series: series('Tc', function (v) { return v; }),
      ylab: [['critical temperature T', ''], ['cq', 'sub'], [' (MeV)', '']], ylabShort: [['T', ''], ['cq', 'sub'], [' (MeV)', '']],
      fmtv: function (v) { return sci(v, 'MeV') + ' (' + sci(v * MEV_TO_K, 'K') + ')'; } });
    var vscale = vunit === 'c' ? function (v) { return v * 1e3; } : function (v, i, q) { var vf = d[q].VF[i]; return vf > 0 ? v / vf : 0; };
    var vc = series('Vc', vscale, ', V<sub>cq</sub><sup>(0)</sup>').concat(series('VL', vscale, ', V<sub>Lq</sub>', true));
    figVc.draw({ n: n, log: log, series: vc,
      legend: [{ cls: 'c-nn', text: [['neutrons', '']] }, { cls: 'c-pp', text: [['protons', '']] },
               { cls: 'key', text: [['critical V', ''], ['cq', 'sub'], ['(0)', 'sup']], w: 132 }, { cls: 'key', dash: true, text: [['Landau V', ''], ['Lq', 'sub']], w: 132 }],
      ylab: vunit === 'c' ? [['velocity V (10⁻³ c)', '']] : [['velocity V / V', ''], ['Fq', 'sub']],
      ylabShort: vunit === 'c' ? [['V (10⁻³ c)', '']] : [['V / V', ''], ['Fq', 'sub']],
      fmtv: vunit === 'c' ? function (v) { return sci(v, '× 10⁻³ c') + ' (' + sci(v * 1e-3 * 299792.458, 'km/s') + ')'; } : function (v) { return sci(v); } });

    // ligne de lecture
    var nEnd = function (q) { return d[q].n_end; };
    var part = function (q, word) {
      return nEnd(q) ? word + ' stop being superfluid at n<sub>b</sub> ≈ ' + nEnd(q).toFixed(3) + ' fm⁻³ (' + (nEnd(q) / N0).toFixed(2) + ' n<sub>0</sub>)'
                     : word + ' remain superfluid over the whole range';
    };
    readout.innerHTML = 'With ' + name + ', the core begins at n<sub>cc</sub> ' + (d.ncc_est ? '≈ ' + d.ncc.toFixed(4) + ' fm⁻³ (estimated)' : '= ' + d.ncc.toFixed(4) + ' fm⁻³') +
      '. There, T<sub>cn</sub> = ' + sci(d.n.Tc[0], 'MeV') + ' (' + sci(d.n.Tc[0] * MEV_TO_K, 'K') + ') and T<sub>cp</sub> = ' + sci(d.p.Tc[0], 'MeV') +
      '. ' + part('n', 'Neutrons') + '; ' + part('p', 'protons').replace(/^p/, 'p') + '.';
  }

  [fnIn, scaleIn, unitIn].forEach(function (list) { Array.prototype.forEach.call(list, function (i) { i.addEventListener('change', draw); }); });
  var lastW = 0;
  if (window.ResizeObserver) new ResizeObserver(function () { var w = Math.round(appRoot.getBoundingClientRect().width); if (w !== lastW) { lastW = w; draw(); } }).observe(appRoot);
  draw();
})();
