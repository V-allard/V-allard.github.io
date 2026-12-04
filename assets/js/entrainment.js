/* Matrice d'entraînement neutron–proton dans le cœur des étoiles à neutrons.
   Eqs. (42)–(44) de Chamel & Allard, Phys. Rev. C 100, 065801 (2019), arXiv:2102.02474 :
     rho_nn = rho(1+eta)/2 - rho(1-eta^2)(1-Ups)/4
     rho_pp = rho(1-eta)/2 - rho(1-eta^2)(1-Ups)/4
     rho_np = rho_pn = rho(1-eta^2)(1-Ups)/4
   Composition à l'équilibre bêta, Y_p = Y_e + Y_mu (neutralité), eta = 1 - 2 Y_p, n = n_b / fm^-3 :
   - BSk19/20/21 : Eq. (9) et Table 6 de Potekhin et al., A&A 560, A48 (2013), arXiv:1310.0049
       Y = (q1 + q2 n + q3 n^4) / (1 + q4 n^1.5 + q5 n^4) * exp(-q6 n^5)  (pour e et mu ; négatif -> 0)
   - BSk22/24/25/26 : Eq. (C17) et Table C7 de Pearson et al., MNRAS 481, 2994 (2018)
       Y_e = (p1 + p2 n + p6 n^1.5 + p3 n^p7) / (1 + p4 n^1.5 + p5 n^p7)
     et muons par l'égalité des potentiels chimiques (Eqs. C14-C16) :
       x_e = (hbar/m_e c)(3 pi^2 n_e)^(1/3),
       n_mu = (m_e c/hbar)^3 [1 + x_e^2 - (m_mu/m_e)^2]^(3/2) / (3 pi^2)  si positif, 0 sinon.
     Contrôles : seuils Urca direct 0.333 / 0.453 / 0.469 / 1.458 fm^-3 (Table 19) retrouvés.
   Upsilon = m/m_v (inverse de la masse effective isovectorielle), calculé à partir des paramètres de Skyrme :
     m/m_q = 1 + (2 rho/hbar^2)(dE/dX0 - dE/dX1) + (4 rho_q/hbar^2) dE/dX1,  rho = m n,
     dE/dX0 = 3/16 t1 + 1/4 t2 (5/4 + x2) + 3/16 t4 n^beta + 1/4 t5 (5/4 + x5) n^gamma,
     dE/dX1 = -1/8 t1 (1/2 + x1) + 1/8 t2 (1/2 + x2) - 1/8 t4 (1/2 + x4) n^beta + 1/8 t5 (1/2 + x5) n^gamma,
     m/m_v = (m/m_n - (n_n/n_p) m/m_p)(1 - n_n/n_p)^-1 = 1 + (2 rho/hbar^2)(dE/dX0 - dE/dX1).
   Contrôle : masse effective isoscalaire M*_s / M = 0.80 à n0 pour les sept fonctionnelles.
   Densité de transition croûte-cœur n_cc : Table 7 de Potekhin 2013, Table 14 de Pearson 2018.  */
(function () {
  var mp = 938.272046, mn = 939.565379;            // MeV
  var mnuc = 2 / (1 / mn + 1 / mp);                // MeV
  var n0 = 0.16;                                   // fm^-3
  var MEVFM3_TO_GCM3 = 1.78266192e12;              // 1 MeV c^-2 fm^-3 en g cm^-3

  var HBARC = 197.3269804, ME = 0.51099895, MMU = 105.6584;   // MeV fm, MeV, MeV

  // sk : paramètres de Skyrme [t1 (MeV fm^5), t2 (MeV fm^5), x1, x2, t4 (MeV fm^(5+3beta)), x4, beta, t5 (MeV fm^(5+3gamma)), x5, gamma]
  var FUNCTIONALS = {
    BSk19: { ncc: 0.0885, e: [-0.0157, 0.9063, 0, 26.97, 106.5, 4.82],     mu: [-0.0315, 0.25, 0, 12.42, 72.4, 19.5],
             sk: [403.07239936, 1e-5, -0.1379595540920126, -0.1055554759767225e9, -60, -6, 1 / 3, -90, -13, 1 / 12] },
    BSk20: { ncc: 0.0854, e: [-0.0078, 0.745, 0.508, 22.888, 0.449, 0.00323], mu: [-0.0364, 0.2748, 0.2603, 12.99, 0.0767, 0.00413],
             sk: [438.219, 1e-5, -0.392047, -1.14764e8, -100, -3, 1 / 6, -120, -11, 1 / 12] },
    BSk21: { ncc: 0.0809, e: [0.00575, 0.4983, 9.673, 16.31, 38.364, 0],    mu: [-0.0365, 0.247, 11.49, 24.55, 48.544, 0],
             sk: [396.131, 1e-5, 0.0648452, -1.39038e8, -100, 2, 0.5, -150, -11, 1 / 12] },
    //                  p1       p2     p3      p4     p5     p6     p7
    BSk22: { ncc: 0.0716068, p: [-0.0024, 0.456, 12.349, 16.15, 48.72, 0.311, 3.674],
             sk: [404.4614514273661, 1e-5, 0.06275404447299680, -0.1396132231836673e9, -100, 2, 0.5, -150, -11, 1 / 12] },
    BSk24: { ncc: 0.0807555, p: [0.0021, 0.581, 9.874, 16.20, 39.20, -0.148, 4],
             sk: [395.7662092819614, 1e-5, 0.05635350781437905, -0.1389610800227620e9, -100, 2, 0.5, -150, -11, 1 / 12] },
    BSk25: { ncc: 0.0855534, p: [0.0164, 0.410, 4.471, 3.89, 17.64, -0.517, 4],
             sk: [431.0926664779080, 1e-5, 0.1113660804132826, -0.1387470051512829e9, -200, 2, 0.5, -150, -11, 1 / 12] },
    BSk26: { ncc: 0.0849477, p: [-0.0064, 0.690, 0.6074, 28.11, 2.455, 0.344, 4.6],
             sk: [439.5362910276484, 1e-5, -0.4049611465827575, -0.1147700505024855e9, -100, -3, 1 / 6, -120, -11, 1 / 12] }
  };
  var SRC = {
    potekhin: '<a href="https://arxiv.org/abs/1310.0049">Potekhin et al., A&amp;A 560, A48 (2013)</a>',
    pearson: '<a href="https://doi.org/10.1093/mnras/sty2413">Pearson et al., MNRAS 481, 2994 (2018)</a>',
    gcp10: '<a href="https://doi.org/10.1103/PhysRevC.82.035804">Goriely et al., PRC 82, 035804 (2010)</a>',
    gcp13: '<a href="https://doi.org/10.1103/PhysRevC.88.024308">Goriely et al., PRC 88, 024308 (2013)</a>'
  };
  function fracFit(q, n) {
    var y = (q[0] + q[1] * n + q[2] * Math.pow(n, 4)) / (1 + q[3] * Math.pow(n, 1.5) + q[4] * Math.pow(n, 4)) * Math.exp(-q[5] * Math.pow(n, 5));
    return Math.max(0, y);
  }
  function yeFit(p, n) {
    var a = Math.pow(n, 1.5), b = Math.pow(n, p[6]);
    return (p[0] + p[1] * n + p[5] * a + p[2] * b) / (1 + p[3] * a + p[4] * b);
  }
  function ymuExact(ye, n) {
    var xe = HBARC / ME * Math.cbrt(3 * Math.PI * Math.PI * ye * n);
    var d = 1 + xe * xe - (MMU / ME) * (MMU / ME);
    return d > 0 ? Math.pow(ME / HBARC, 3) * Math.pow(d, 1.5) / (3 * Math.PI * Math.PI) / n : 0;
  }
  function muonFraction(f, n) {
    return f.p ? ymuExact(yeFit(f.p, n), n) : fracFit(f.mu, n);
  }
  function muonOnset(f) {                          // n_mu : premier n où Y_mu > 0 (bissection)
    var a = f.ncc, b = 0.4;
    if (muonFraction(f, a) > 0) return a;
    for (var i = 0; i < 60; i++) { var c = 0.5 * (a + b); if (muonFraction(f, c) > 0) b = c; else a = c; }
    return b;
  }
  function protonFraction(f, n) {
    if (f.p) { var ye = yeFit(f.p, n); return ye + ymuExact(ye, n); }
    return fracFit(f.e, n) + fracFit(f.mu, n);
  }
  function eta(f, n) { return 1 - 2 * protonFraction(f, n); }
  var H2M = HBARC * HBARC / mnuc;                  // hbar^2/m en MeV fm^2
  function upsilon(f, n) {
    var k = f.sk, nb = Math.pow(n, k[6]), ng = Math.pow(n, k[9]);
    var d0 = 3 / 16 * k[0] + 0.25 * k[1] * (1.25 + k[3]) + 3 / 16 * k[4] * nb + 0.25 * k[7] * (1.25 + k[8]) * ng;
    var d1 = -k[0] * (0.5 + k[2]) / 8 + k[1] * (0.5 + k[3]) / 8 - k[4] * (0.5 + k[5]) * nb / 8 + k[7] * (0.5 + k[8]) * ng / 8;
    return 1 + 2 * n * (d0 - d1) / H2M;
  }

  var root = document.getElementById('entrainment-app');
  if (!root) return;
  var funIn = root.querySelectorAll('input[name="functional"]');
  var unitIn = root.querySelectorAll('input[name="unit"]');
  var svg = root.querySelector('svg.plot'), svgEta = root.querySelector('svg.plot-eta'), svgUps = root.querySelector('svg.plot-ups');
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
  function plot(target, W, H, M, xr, yr, series, xlabel, ylabel, markX) {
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
    (markX || []).forEach(function (m) {
      if (m.x < xr[0] || m.x > xr[1]) return;
      target.appendChild(el('line', { x1: sx(m.x), x2: sx(m.x), y1: M.t, y2: H - M.b, class: 'mark' }));
      var ml = el('text', { x: sx(m.x) + (m.left ? -5 : 5), y: M.t + 12, class: 'mark-label', 'text-anchor': m.left ? 'end' : 'start' }, 'n');
      ml.appendChild(el('tspan', { 'baseline-shift': 'sub', 'font-size': '9px' }, m.sub));
      target.appendChild(ml);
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
    var name = checked(funIn, 'BSk21'), f = FUNCTIONALS[name];
    var nMax = 4 * n0, N = 200;
    var nn = [], pp = [], np = [], et = [], up = [];
    for (var i = 0; i <= N; i++) {
      var n = f.ncc + (nMax - f.ncc) * i / N, e = eta(f, n), ups = upsilon(f, n), rho = conv(mnuc * n);
      var a = 0.25 * rho * (1 - e * e) * (1 - ups);
      nn.push([rho, 0.5 * rho * (1 + e) - a]); pp.push([rho, 0.5 * rho * (1 - e) - a]); np.push([rho, a]);
      et.push([rho, e]); up.push([rho, ups]);
    }
    var xr = [conv(mnuc * f.ncc), conv(mnuc * nMax)], nmu = muonOnset(f),
        markX = [{ x: conv(mnuc * nmu), sub: 'μ', left: true }, { x: conv(mnuc * n0), sub: '0' }];
    var all = [].concat(nn, pp, np).map(function (p) { return p[1]; }).concat([0]);
    var y0 = Math.min.apply(null, all), y1 = Math.max.apply(null, all), pad = (y1 - y0) * 0.08;
    plot(svg, 640, 380, { l: 70, r: 20, t: 20, b: 56 }, xr, [y0 < 0 ? y0 - 2.6 * pad : 0, y1 + pad],
      [{ pts: nn, cls: 'c-nn', label: ['ρ', 'nn'] }, { pts: pp, cls: 'c-pp', label: ['ρ', 'pp'] }, { pts: np, cls: 'c-np', label: ['ρ', 'np'], below: true }],
      'baryon mass density ρ (' + unitLabel() + ')', 'entrainment matrix (' + unitLabel() + ')', markX);
    var ev = et.map(function (p) { return p[1]; });
    var e0 = Math.min.apply(null, ev), e1 = Math.max.apply(null, ev), ep = Math.max((e1 - e0) * 0.15, 0.01);
    plot(svgEta, 640, 200, { l: 70, r: 20, t: 14, b: 50 }, xr, [Math.max(0, e0 - ep), Math.min(1, e1 + ep)],
      [{ pts: et, cls: 'c-eta', label: ['η', ''] }],
      'baryon mass density ρ (' + unitLabel() + ')', 'η', markX);

    var uv = up.map(function (p) { return p[1]; });
    var u1 = Math.max.apply(null, uv);
    plot(svgUps, 640, 200, { l: 70, r: 20, t: 14, b: 50 }, xr, [1, u1 + Math.max((u1 - 1) * 0.12, 0.05)],
      [{ pts: up, cls: 'c-eta', label: ['Υ', ''] }],
      'baryon mass density ρ (' + unitLabel() + ')', 'Υ = m / m*ᵥ', markX);

    var es = eta(f, n0), u0 = upsilon(f, n0), yp = (1 - es) / 2, rat = 0.25 * (1 - es * es) * (1 - u0) / yp;
    readout.innerHTML = 'With ' + name + ', the core begins at n<sub>cc</sub> = ' + f.ncc.toFixed(4) + ' fm⁻³ (ρ<sub>cc</sub> ≈ ' +
      fmt(+conv(mnuc * f.ncc).toPrecision(3)) + (checked(unitIn, 'cgs') === 'cgs' ? ' × ' : ' ') + unitLabel() + '), and muons appear at n<sub>μ</sub> = ' + nmu.toFixed(3) + ' fm⁻³ (dotted lines mark n<sub>μ</sub> and n<sub>0</sub>). At saturation density n<sub>0</sub>, the proton fraction is Y<sub>p</sub> = ' +
      yp.toFixed(3) + ' (η = ' + es.toFixed(3) + ') and Υ = ' + u0.toFixed(3) + ' (isovector effective mass m*<sub>v</sub>/m = ' + (1 / u0).toFixed(2) + '). With the protons at rest, a neutron superflow <i>V</i><sub>n</sub> then drives a proton mass current ' +
      'ρ<sub>pn</sub><i>V</i><sub>n</sub> = <strong>' + rat.toFixed(3) + '</strong> × ρ<sub>p</sub><i>V</i><sub>n</sub> (negative: the protons flow backwards).';
    readout.innerHTML += '<br><span class="src">Proton fraction and n<sub>cc</sub> from ' + (f.p ? SRC.pearson : SRC.potekhin) +
      '; Skyrme parameters for Υ from ' + (f.p ? SRC.gcp13 : SRC.gcp10) + '.</span>';
  }
  Array.prototype.forEach.call(funIn, function (i) { i.addEventListener('change', draw); });
  Array.prototype.forEach.call(unitIn, function (i) { i.addEventListener('change', draw); });
  draw();
})();
