/* Matrice d'entraînement neutron–proton dans le cœur des étoiles à neutrons.
   Eqs. (42)–(44) de Chamel & Allard, Phys. Rev. C 100, 065801 (2019), arXiv:2102.02474 :
     rho_nn = rho(1+eta)/2 - rho(1-eta^2)(1-Ups)/4
     rho_pp = rho(1-eta)/2 - rho(1-eta^2)(1-Ups)/4
     rho_np = rho_pn = rho(1-eta^2)(1-Ups)/4
   Composition à l'équilibre bêta (fractions d'électrons et de muons), Eq. (9) et Table 6 de
   Potekhin et al., A&A 560, A48 (2013), arXiv:1310.0049 :
     Y = (q1 + q2 n + q3 n^4) / (1 + q4 n^1.5 + q5 n^4) * exp(-q6 n^5),  n = n_b / fm^-3
   (valeurs négatives remplacées par zéro). Neutralité : Y_p = Y_e + Y_mu ; eta = 1 - 2 Y_p.
   Ajustement valable dans le cœur seulement (n > n_cc, Table 7).                          */
(function () {
  var mp = 938.272046, mn = 939.565379;            // MeV
  var mnuc = 2 / (1 / mn + 1 / mp);                // MeV
  var n0 = 0.16;                                   // fm^-3
  var MEVFM3_TO_GCM3 = 1.78266192e12;              // 1 MeV c^-2 fm^-3 en g cm^-3

  var FUNCTIONALS = {
    BSk19: { ncc: 0.0885, e: [-0.0157, 0.9063, 0, 26.97, 106.5, 4.82],     mu: [-0.0315, 0.25, 0, 12.42, 72.4, 19.5] },
    BSk20: { ncc: 0.0854, e: [-0.0078, 0.745, 0.508, 22.888, 0.449, 0.00323], mu: [-0.0364, 0.2748, 0.2603, 12.99, 0.0767, 0.00413] },
    BSk21: { ncc: 0.0809, e: [0.00575, 0.4983, 9.673, 16.31, 38.364, 0],    mu: [-0.0365, 0.247, 11.49, 24.55, 48.544, 0] }
  };
  function fracFit(q, n) {
    var y = (q[0] + q[1] * n + q[2] * Math.pow(n, 4)) / (1 + q[3] * Math.pow(n, 1.5) + q[4] * Math.pow(n, 4)) * Math.exp(-q[5] * Math.pow(n, 5));
    return Math.max(0, y);
  }
  function eta(f, n) { return 1 - 2 * (fracFit(f.e, n) + fracFit(f.mu, n)); }

  var root = document.getElementById('entrainment-app');
  if (!root) return;
  var upsIn = root.querySelector('#ups'), upsOut = root.querySelector('#ups-val');
  var funIn = root.querySelectorAll('input[name="functional"]');
  var unitIn = root.querySelectorAll('input[name="unit"]');
  var svg = root.querySelector('svg.plot'), svgEta = root.querySelector('svg.plot-eta');
  var readout = root.querySelector('.readout');

  function checked(list, dflt) { for (var i = 0; i < list.length; i++) if (list[i].checked) return list[i].value; return dflt; }
  function conv(rhoMeV) { return checked(unitIn, 'cgs') === 'cgs' ? rhoMeV * MEVFM3_TO_GCM3 / 1e14 : rhoMeV; }
  function unitLabel() { return checked(unitIn, 'cgs') === 'cgs' ? '10¹⁴ g cm⁻³' : 'MeV c⁻² fm⁻³'; }
  function niceTicks(min, max, n) {
    var span = max - min, step = Math.pow(10, Math.floor(Math.log10(span / n)));
    [1, 2, 2.5, 5, 10].some(function (m) { if (span / (step * m) <= n) { step *= m; return true; } });
    var t = [], v = Math.ceil(min / step - 1e-9) * step;
    for (; v <= max + 1e-9; v += step) t.push(+v.toFixed(10));
    return t;
  }
  function fmt(t) { return Math.abs(t) < 1e-12 ? '0' : (+t.toPrecision(4)).toString(); }
  function el(name, attrs, text) {
    var e = document.createElementNS('http://www.w3.org/2000/svg', name);
    for (var k in attrs) e.setAttribute(k, attrs[k]);
    if (text != null) e.textContent = text;
    return e;
  }

  /* Trace générique : axes, grille, courbes échantillonnées */
  function plot(target, W, H, M, xr, yr, series, xlabel, ylabel, crustX) {
    while (target.firstChild) target.removeChild(target.firstChild);
    var sx = function (x) { return M.l + (x - xr[0]) / (xr[1] - xr[0]) * (W - M.l - M.r); };
    var sy = function (y) { return H - M.b - (y - yr[0]) / (yr[1] - yr[0]) * (H - M.t - M.b); };
    niceTicks(yr[0], yr[1], 5).forEach(function (t) {
      target.appendChild(el('line', { x1: M.l, x2: W - M.r, y1: sy(t), y2: sy(t), class: Math.abs(t) < 1e-12 ? 'zero' : 'grid' }));
      target.appendChild(el('text', { x: M.l - 10, y: sy(t) + 4, class: 'tick', 'text-anchor': 'end' }, fmt(t)));
    });
    niceTicks(xr[0], xr[1], 6).forEach(function (t) {
      target.appendChild(el('line', { x1: sx(t), x2: sx(t), y1: H - M.b, y2: H - M.b + 5, class: 'axis' }));
      target.appendChild(el('text', { x: sx(t), y: H - M.b + 20, class: 'tick', 'text-anchor': 'middle' }, fmt(t)));
    });
    target.appendChild(el('line', { x1: M.l, x2: W - M.r, y1: H - M.b, y2: H - M.b, class: 'axis' }));
    target.appendChild(el('line', { x1: M.l, x2: M.l, y1: M.t, y2: H - M.b, class: 'axis' }));
    target.appendChild(el('text', { x: (M.l + W - M.r) / 2, y: H - 12, class: 'label', 'text-anchor': 'middle' }, xlabel));
    var cy = (M.t + H - M.b) / 2;
    target.appendChild(el('text', { x: 16, y: cy, class: 'label', 'text-anchor': 'middle', transform: 'rotate(-90 16 ' + cy + ')' }, ylabel));
    series.forEach(function (s) {
      var d = s.pts.map(function (p, i) { return (i ? 'L' : 'M') + sx(p[0]).toFixed(1) + ' ' + sy(p[1]).toFixed(1); }).join(' ');
      target.appendChild(el('path', { d: d, class: 'curve ' + s.cls, fill: 'none' }));
      if (s.label) {
        var last = s.pts[s.pts.length - 1];
        var lab = el('text', { x: sx(last[0]) - (s.below ? 34 : 6), y: sy(last[1]) + (s.below ? 19 : -9), class: 'clabel ' + s.cls, 'text-anchor': 'end' }, s.label[0]);
        if (s.label[1]) lab.appendChild(el('tspan', { 'baseline-shift': 'sub', 'font-size': '11px' }, s.label[1]));
        target.appendChild(lab);
      }
    });
  }

  function draw() {
    var ups = +upsIn.value; upsOut.textContent = ups.toFixed(2);
    var name = checked(funIn, 'BSk21'), f = FUNCTIONALS[name];
    var nMin = 0.5 * n0, nMax = 3 * n0, N = 160;
    var nn = [], pp = [], np = [], et = [];
    for (var i = 0; i <= N; i++) {
      var n = f.ncc + (nMax - f.ncc) * i / N, e = eta(f, n), rho = conv(mnuc * n);
      var a = 0.25 * rho * (1 - e * e) * (1 - ups);
      nn.push([rho, 0.5 * rho * (1 + e) - a]); pp.push([rho, 0.5 * rho * (1 - e) - a]); np.push([rho, a]);
      et.push([rho, e]);
    }
    var xr = [conv(mnuc * nMin), conv(mnuc * nMax)], crustX = conv(mnuc * f.ncc);
    var all = [].concat(nn, pp, np).map(function (p) { return p[1]; }).concat([0]);
    var y0 = Math.min.apply(null, all), y1 = Math.max.apply(null, all), pad = (y1 - y0) * 0.08;
    plot(svg, 640, 380, { l: 70, r: 20, t: 20, b: 56 }, xr, [y0 < 0 ? y0 - pad : 0, y1 + pad],
      [{ pts: nn, cls: 'c-nn', label: ['ρ', 'nn'] }, { pts: pp, cls: 'c-pp', label: ['ρ', 'pp'] }, { pts: np, cls: 'c-np', label: ['ρ', 'np'], below: true }],
      'baryon mass density ρ (' + unitLabel() + ')', 'entrainment matrix (' + unitLabel() + ')', crustX);
    var ev = et.map(function (p) { return p[1]; });
    var e0 = Math.min.apply(null, ev), e1 = Math.max.apply(null, ev), ep = Math.max((e1 - e0) * 0.15, 0.01);
    plot(svgEta, 640, 200, { l: 70, r: 20, t: 14, b: 50 }, xr, [Math.max(0, e0 - ep), Math.min(1, e1 + ep)],
      [{ pts: et, cls: 'c-eta', label: ['η', ''] }],
      'baryon mass density ρ (' + unitLabel() + ')', 'η', crustX);

    var es = eta(f, n0), yp = (1 - es) / 2, rat = 0.25 * (1 - es * es) * (1 - ups) / yp;
    readout.innerHTML = 'At saturation density (n = n<sub>0</sub>), ' + name + ' gives a proton fraction Y<sub>p</sub> = ' + yp.toFixed(3) +
      ' (η = ' + es.toFixed(3) + '). With the protons at rest, a neutron superflow <i>V</i><sub>n</sub> then drives a proton mass current ' +
      'ρ<sub>pn</sub><i>V</i><sub>n</sub> = <strong>' + rat.toFixed(3) + '</strong> × ρ<sub>p</sub><i>V</i><sub>n</sub> (negative: the protons flow backwards).';
  }
  upsIn.addEventListener('input', draw);
  Array.prototype.forEach.call(funIn, function (i) { i.addEventListener('change', draw); });
  Array.prototype.forEach.call(unitIn, function (i) { i.addEventListener('change', draw); });
  draw();
})();
