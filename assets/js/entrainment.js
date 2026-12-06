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
   - SLy4, LNS : pas d'ajustement publié ; Y_e, Y_mu tabulés par scripts/beta_equilibrium.py (équilibre bêta npe(mu)
     avec la fonctionnelle de Skyrme, électrons et muons relativistes avec échange), interpolés linéairement.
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
             sk: [439.5362910276484, 1e-5, -0.4049611465827575, -0.1147700505024855e9, -100, -3, 1 / 6, -120, -11, 1 / 12] },
    // Sans ajustement publié de Y_p : composition calculée par scripts/beta_equilibrium.py (_data/beta_eq.json) ;
    // n_cc lu dans la même table. sk = [t1, t2, x1, x2, t4, x4, beta, t5, x5, gamma]
    'BSk27*': { tab: 'BSk27*', src: 'gcp13b', sk: [376.1855572206445, -60.30802735033030, -0.3858531133024580, 1.259817672899405, 0, 0, 1, 0, 0, 1] },
    BSk30:  { tab: 'BSk30', src: 'gcp16', sk: [760.6156656599435, 1e-5, 2.675188070519013, -0.4205132296022516e8, -500, 5, 0.08333, -40, -12, 0.25] },
    BSk31:  { tab: 'BSk31', src: 'gcp16', sk: [762.9858221780253, 1e-5, 2.658108764280795, -0.4222908469908129e8, -500, 5, 0.08333, -40, -12, 0.25] },
    BSk32:  { tab: 'BSk32', src: 'gcp16', sk: [768.8020980849032, 1e-5, 2.608576811741320, -0.4264941982541864e8, -500, 5, 0.08333, -40, -12, 0.25] },
    SLy4:   { tab: 'SLy4', src: 'sly4', sk: [486.82, -546.39, -0.344, -1.0, 0, 0, 1, 0, 0, 1] },
    LNS:    { tab: 'LNS', src: 'lns', sk: [266.735, -337.135, 0.65845, -0.95382, 0, 0, 1, 0, 0, 1] },
    UNEDF0: { tab: 'UNEDF0', src: 'unedf0', sk: [277.50021224, 608.430905590, -1.77784395, -1.67699035, 0, 0, 1, 0, 0, 1] },
    'Skχm*': { tab: 'Skχm*', src: 'skchim', sk: [433.189, 274.553, -1.088968, -1.822404, 0, 0, 1, 0, 0, 1] },
    UNEDF1: { tab: 'UNEDF1', src: 'unedf1', sk: [239.40081204, 1575.11954190, -5.07723238, -1.36650561, 0, 0, 1, 0, 0, 1] }
  };
  var BETA = {};
  try { BETA = JSON.parse(document.getElementById('beta-eq').textContent); } catch (err) { BETA = {}; }
  Object.keys(FUNCTIONALS).forEach(function (k) { var f = FUNCTIONALS[k]; if (f.tab && BETA[f.tab]) f.ncc = BETA[f.tab].ncc; });
  function tabFrac(f, key, n) {                    // interpolation linéaire dans la table d'équilibre bêta
    var t = BETA[f.tab], arr = t[key], x = (n - t.ncc) / t.dn, i = Math.max(0, Math.min(arr.length - 2, Math.floor(x))), w = x - i;
    return arr[i] * (1 - w) + arr[i + 1] * w;
  }
  var SRC = {
    potekhin: '<a href="https://arxiv.org/abs/1310.0049">Potekhin et al., A&amp;A 560, A48 (2013)</a>',
    pearson: '<a href="https://doi.org/10.1093/mnras/sty2413">Pearson et al., MNRAS 481, 2994 (2018)</a>',
    gcp10: '<a href="https://doi.org/10.1103/PhysRevC.82.035804">Goriely et al., PRC 82, 035804 (2010)</a>',
    gcp13: '<a href="https://doi.org/10.1103/PhysRevC.88.024308">Goriely et al., PRC 88, 024308 (2013)</a>',
    sly4: '<a href="https://doi.org/10.1016/S0375-9474(98)00180-8">Chabanat et al., Nucl. Phys. A 635, 231 (1998)</a>',
    lns: '<a href="https://doi.org/10.1103/PhysRevC.73.014313">Cao et al., PRC 73, 014313 (2006)</a>',
    unedf0: '<a href="https://doi.org/10.1103/PhysRevC.82.024313">Kortelainen et al., PRC 82, 024313 (2010)</a>',
    unedf1: '<a href="https://doi.org/10.1103/PhysRevC.85.024304">Kortelainen et al., PRC 85, 024304 (2012)</a>',
    gcp13b: '<a href="https://doi.org/10.1103/PhysRevC.88.061302">Goriely et al., PRC 88, 061302(R) (2013)</a>',
    gcp16: '<a href="https://doi.org/10.1103/PhysRevC.93.034337">Goriely et al., PRC 93, 034337 (2016)</a>',
    skchim: '<a href="https://doi.org/10.1016/j.physletb.2017.12.012">Zhang et al., Phys. Lett. B 777, 73 (2018)</a>'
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
    if (f.tab) return tabFrac(f, 'ymu', n);
    return f.p ? ymuExact(yeFit(f.p, n), n) : fracFit(f.mu, n);
  }
  function muonOnset(f) {                          // n_mu : premier n où Y_mu > 0 (bissection)
    if (f.tab) return BETA[f.tab].nmu;
    var a = f.ncc, b = 0.4;
    if (muonFraction(f, a) > 0) return a;
    for (var i = 0; i < 60; i++) { var c = 0.5 * (a + b); if (muonFraction(f, c) > 0) b = c; else a = c; }
    return b;
  }
  function protonFraction(f, n) {
    if (f.tab) return tabFrac(f, 'ye', n) + tabFrac(f, 'ymu', n);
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
  var svg = root.querySelector('svg.figure'), tip = root.querySelector('.tip');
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
  /* Sous-graduations : 5 intervalles (pas 1, 2.5, 5) ou 4 (pas 2) entre deux graduations principales */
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
  function el(name, attrs, text) {
    var e = document.createElementNS('http://www.w3.org/2000/svg', name);
    for (var k in attrs) e.setAttribute(k, attrs[k]);
    if (text != null) e.textContent = text;
    return e;
  }

  function isCgs() { return checked(unitIn, 'cgs') === 'cgs'; }
  function toMeV(x) { return isCgs() ? x * 1e14 / MEVFM3_TO_GCM3 : x; }
  /* Grandeurs physiques à la densité n (fm^-3) */
  function state(f, n) {
    var e = eta(f, n), u = upsilon(f, n), rho = conv(mnuc * n), a = 0.25 * rho * (1 - e * e) * (1 - u);
    return { n: n, rho: rho, nn: 0.5 * rho * (1 + e) - a, pp: 0.5 * rho * (1 - e) - a, np: a, eta: e, ups: u, yp: (1 - e) / 2 };
  }
  function addLabel(g, x, y, base, sub, cls, anchor) {
    var t = el('text', { x: x, y: y, class: cls, 'text-anchor': anchor || 'end' });
    t.appendChild(el('tspan', {}, base));
    if (sub) t.appendChild(el('tspan', { 'baseline-shift': 'sub', 'font-size': '0.75em' }, sub));
    g.appendChild(t); return t;
  }

  var current = null;   // dernière figure tracée (pour le curseur)

  /* Figure unique : trois panneaux empilés qui partagent l'axe des densités */
  function draw() {
    var name = checked(funIn, 'BSk24'), f = FUNCTIONALS[name];
    var W = Math.max(280, Math.round(svg.getBoundingClientRect().width || 640)), small = W < 520;
    var M = { l: 64, r: 14, t: 20, b: 46 }, gap = 14;
    var nMax = 4 * n0, N = 220, S = [];
    for (var i = 0; i <= N; i++) S.push(state(f, f.ncc + (nMax - f.ncc) * i / N));
    var xr = [S[0].rho, S[N].rho], nmu = muonOnset(f);
    var sx = function (x) { return M.l + (x - xr[0]) / (xr[1] - xr[0]) * (W - M.l - M.r); };
    function col(k) { return S.map(function (s) { return s[k]; }); }
    function mn(a) { return Math.min.apply(null, a); } function mx(a) { return Math.max.apply(null, a); }
    var allM = [].concat(col('nn'), col('pp'), col('np'), [0]);
    var m0 = mn(allM), m1 = mx(allM), mp = (m1 - m0) * 0.06;
    var ev = col('eta'), e0 = mn(ev), e1 = mx(ev), ep = Math.max((e1 - e0) * 0.12, 0.01);
    var uv = col('ups'), u1 = mx(uv);
    var panels = [
      { h: small ? 220 : 280, yr: [m0 < 0 ? m0 - (m1 + mp - m0) * 30 / ((small ? 220 : 280) - 30) : 0, m1 + mp], ylab: ['ρ', 'ij', ' (' + unitLabel() + ')'],
        series: [{ k: 'nn', cls: 'c-nn', lab: ['ρ', 'nn'] }, { k: 'pp', cls: 'c-pp', lab: ['ρ', 'pp'] }, { k: 'np', cls: 'c-np', lab: ['ρ', 'np'], below: true }] },
      { h: small ? 100 : 120, yr: [Math.max(0, e0 - ep), Math.min(1, e1 + ep)], ylab: ['η', '', ''], series: [{ k: 'eta', cls: 'c-eta' }] },
      { h: small ? 100 : 120, yr: [1, u1 + Math.max((u1 - 1) * 0.1, 0.05)], ylab: ['m/m*', 'v', ''], series: [{ k: 'ups', cls: 'c-ups' }] }
    ];
    var y = M.t; panels.forEach(function (P) { P.top = y; y += P.h + gap; });
    var plotBottom = y - gap, H = plotBottom + M.b;
    svg.setAttribute('viewBox', '0 0 ' + W + ' ' + H); svg.setAttribute('width', W); svg.setAttribute('height', H);
    while (svg.firstChild) svg.removeChild(svg.firstChild);

    var xt = niceTicks(xr[0], xr[1], small ? 4 : 7);
    // grille verticale commune
    xt.forEach(function (t) { panels.forEach(function (P) { svg.appendChild(el('line', { x1: sx(t), x2: sx(t), y1: P.top, y2: P.top + P.h, class: 'grid' })); }); });
    panels.forEach(function (P) {
      P.sy = function (v) { return P.top + P.h - (v - P.yr[0]) / (P.yr[1] - P.yr[0]) * P.h; };
      var want = Math.max(3, Math.floor(P.h / 42)), yt = niceTicks(P.yr[0], P.yr[1], want);
      for (var k = 0; yt.length < 3 && k < 6; k++) yt = niceTicks(P.yr[0], P.yr[1], ++want);   // au moins 3 chiffres par panneau
      minorTicks(yt, P.yr[0], P.yr[1]).forEach(function (t) {
        svg.appendChild(el('line', { x1: M.l - 3, x2: M.l, y1: P.sy(t), y2: P.sy(t), class: 'axis minor' }));
      });
      yt.forEach(function (t) {
        svg.appendChild(el('line', { x1: M.l, x2: W - M.r, y1: P.sy(t), y2: P.sy(t), class: Math.abs(t) < 1e-12 ? 'zero' : 'grid' }));
        svg.appendChild(el('line', { x1: M.l - 5, x2: M.l, y1: P.sy(t), y2: P.sy(t), class: 'axis' }));
        svg.appendChild(el('text', { x: M.l - 8, y: P.sy(t) + 4, class: 'tick', 'text-anchor': 'end' }, fmt(t)));
      });
      svg.appendChild(el('line', { x1: M.l, x2: M.l, y1: P.top, y2: P.top + P.h, class: 'axis' }));
      svg.appendChild(el('line', { x1: M.l, x2: W - M.r, y1: P.top + P.h, y2: P.top + P.h, class: 'axis' }));
      var cy = P.top + P.h / 2, yl = addLabel(svg, 18, cy, P.ylab[0], P.ylab[1], 'label', 'middle');
      if (P.ylab[2]) yl.appendChild(el('tspan', {}, P.ylab[2]));
      yl.setAttribute('transform', 'rotate(-90 18 ' + cy + ')');
      P.series.forEach(function (s) {
        var d = S.map(function (st, i) { return (i ? 'L' : 'M') + sx(st.rho).toFixed(1) + ' ' + P.sy(st[s.k]).toFixed(1); }).join(' ');
        svg.appendChild(el('path', { d: d, class: 'curve ' + s.cls }));
        var last = S[N];
        if (s.lab) addLabel(svg, sx(last.rho) - (s.below ? 30 : 4), P.sy(last[s.k]) + (s.below ? 20 : -9), s.lab[0], s.lab[1], 'clabel ' + s.cls);
      });
    });
    // graduations de l'axe des densités, en bas seulement, avec la valeur de départ rho_cc
    minorTicks(xt, xr[0], xr[1]).forEach(function (t) {
      if (sx(t) - sx(xr[0]) < 6) return;          // trop près du repère rho_cc
      svg.appendChild(el('line', { x1: sx(t), x2: sx(t), y1: plotBottom, y2: plotBottom + 3, class: 'axis minor' }));
    });
    xt.forEach(function (t) {
      svg.appendChild(el('line', { x1: sx(t), x2: sx(t), y1: plotBottom, y2: plotBottom + 5, class: 'axis' }));
      svg.appendChild(el('text', { x: sx(t), y: plotBottom + 19, class: 'tick', 'text-anchor': 'middle' }, fmt(t)));
    });
    if (sx(xt[0]) - sx(xr[0]) > 34) {
      svg.appendChild(el('line', { x1: sx(xr[0]), x2: sx(xr[0]), y1: plotBottom, y2: plotBottom + 5, class: 'axis' }));
      svg.appendChild(el('text', { x: sx(xr[0]), y: plotBottom + 19, class: 'tick tick-cc', 'text-anchor': 'middle' }, fmt(+xr[0].toPrecision(3))));
    }
    addLabel(svg, (M.l + W - M.r) / 2, H - 8, 'baryon mass density ρ (' + unitLabel() + ')', '', 'label', 'middle');
    // repères n_mu et n0 sur toute la hauteur
    var marks = [{ n: nmu, sub: 'μ', left: true }, { n: n0, sub: '0' }];
    if (f.tab && BETA[f.tab].nmu_off) marks.push({ n: BETA[f.tab].nmu_off, sub: 'μ,off', left: true });
    marks.forEach(function (m) {
      var x = sx(conv(mnuc * m.n)); if (x < M.l || x > W - M.r) return;
      svg.appendChild(el('line', { x1: x, x2: x, y1: M.t - 4, y2: plotBottom, class: 'mark' }));
      addLabel(svg, x + (m.left ? -4 : 4), M.t - 8, 'n', m.sub, 'mark-label', m.left ? 'end' : 'start');
    });
    // curseur de lecture
    var cur = el('g', { class: 'cursor', visibility: 'hidden' });
    cur.appendChild(el('line', { x1: 0, x2: 0, y1: M.t, y2: plotBottom, class: 'cursor-line' }));
    var dots = [];
    panels.forEach(function (P) { P.series.forEach(function (s) { var c = el('circle', { r: 4, class: 'dot ' + s.cls }); cur.appendChild(c); dots.push([c, P, s.k]); }); });
    svg.appendChild(cur);
    svg.appendChild(el('rect', { x: M.l, y: M.t, width: W - M.l - M.r, height: plotBottom - M.t, class: 'hit' }));
    current = { f: f, sx: sx, xr: xr, M: M, W: W, cur: cur, dots: dots, plotBottom: plotBottom };

    var es = eta(f, n0), u0 = upsilon(f, n0), yp = (1 - es) / 2, rat = 0.25 * (1 - es * es) * (1 - u0) / yp;
    var tb = f.tab ? BETA[f.tab] : null, est = tb && tb.ncc_est;
    readout.innerHTML = 'With ' + name + ', the core begins at n<sub>cc</sub> ' + (est ? '≈ ' + f.ncc.toFixed(3) + ' fm⁻³ (estimated, see below; ρ<sub>cc</sub> ≈ ' : '= ' + f.ncc.toFixed(4) + ' fm⁻³ (ρ<sub>cc</sub> ≈ ') +
      fmt(+conv(mnuc * f.ncc).toPrecision(3)) + (isCgs() ? ' × ' : ' ') + unitLabel() + '), and muons appear at n<sub>μ</sub> = ' + nmu.toFixed(3) + ' fm⁻³' + (tb && tb.nmu_off ? ' and disappear again at ' + tb.nmu_off.toFixed(3) + ' fm⁻³, as the proton fraction falls' : '') + ' (dotted lines). At saturation density n<sub>0</sub>, the proton fraction is Y<sub>p</sub> = ' +
      yp.toFixed(3) + ' (η = ' + es.toFixed(3) + '), and the inverse isovector effective mass is m/m*<sub>v</sub> = ' + u0.toFixed(3) + ' (m*<sub>v</sub>/m = ' + (1 / u0).toFixed(2) + '). With the protons at rest, a neutron superflow <i>V</i><sub>n</sub> then drives a proton mass current ' +
      'ρ<sub>pn</sub><i>V</i><sub>n</sub> = <strong>' + rat.toFixed(3) + '</strong> × ρ<sub>p</sub><i>V</i><sub>n</sub> (negative: the protons flow backwards).';
    readout.innerHTML += '<br><span class="src">' + (f.tab
      ? 'Proton fraction computed here from beta equilibrium with the ' + name + ' functional (' + SRC[f.src] + '); see below.'
      : 'Proton fraction and n<sub>cc</sub> from ' + (f.p ? SRC.pearson : SRC.potekhin) +
        '; Skyrme parameters for m/m*<sub>v</sub> from ' + (f.p ? SRC.gcp13 : SRC.gcp10) + '.') + '</span>';
    tip.hidden = true;
  }

  function show(evt) {
    var c = current; if (!c) return;
    var r = svg.getBoundingClientRect(), px = (evt.clientX - r.left) * c.W / r.width;
    px = Math.min(Math.max(px, c.sx(c.xr[0])), c.sx(c.xr[1]));
    var x = c.xr[0] + (px - c.sx(c.xr[0])) / (c.sx(c.xr[1]) - c.sx(c.xr[0])) * (c.xr[1] - c.xr[0]);
    var st = state(c.f, toMeV(x) / mnuc);
    c.cur.setAttribute('visibility', 'visible');
    c.cur.firstChild.setAttribute('x1', px); c.cur.firstChild.setAttribute('x2', px);
    c.dots.forEach(function (d) { d[0].setAttribute('cx', px); d[0].setAttribute('cy', d[1].sy(st[d[2]])); });
    var v = function (z) { return (+z.toPrecision(3)).toString(); };
    tip.innerHTML = '<b>ρ = ' + v(st.rho) + (isCgs() ? ' × ' : ' ') + unitLabel() + '</b><br>n = ' + st.n.toFixed(3) + ' fm⁻³ = ' + (st.n / n0).toFixed(2) + ' n<sub>0</sub>' +
      '<table><tr><td><i class="sw c-nn"></i>ρ<sub>nn</sub></td><td>' + v(st.nn) + '</td></tr>' +
      '<tr><td><i class="sw c-pp"></i>ρ<sub>pp</sub></td><td>' + v(st.pp) + '</td></tr>' +
      '<tr><td><i class="sw c-np"></i>ρ<sub>np</sub></td><td>' + v(st.np) + '</td></tr>' +
      '<tr><td>Y<sub>p</sub></td><td>' + st.yp.toFixed(3) + '</td></tr>' +
      '<tr><td>η</td><td>' + st.eta.toFixed(3) + '</td></tr>' +
      '<tr><td>m/m*<sub>v</sub></td><td>' + st.ups.toFixed(3) + '</td></tr></table>';
    tip.hidden = false;
    var scale = r.width / c.W, left = px * scale + 14, tw = tip.offsetWidth;
    if (left + tw > r.width) left = px * scale - tw - 14;
    tip.style.left = Math.max(0, left) + 'px'; tip.style.top = (c.M.t * scale + 6) + 'px';
  }
  function hide() { if (current) current.cur.setAttribute('visibility', 'hidden'); tip.hidden = true; }
  svg.addEventListener('pointermove', show);
  svg.addEventListener('pointerdown', show);
  svg.addEventListener('pointerleave', function (e) { if (e.pointerType === 'mouse') hide(); });
  // au toucher : la bulle se ferme quand on touche ailleurs sur la page
  document.addEventListener('pointerdown', function (e) { if (e.pointerType !== 'mouse' && !svg.contains(e.target)) hide(); });
  var lastW = 0;
  if (window.ResizeObserver) new ResizeObserver(function () { var w = Math.round(svg.getBoundingClientRect().width); if (w !== lastW) { lastW = w; draw(); } }).observe(svg.parentNode);
  Array.prototype.forEach.call(funIn, function (i) { i.addEventListener('change', draw); });
  Array.prototype.forEach.call(unitIn, function (i) { i.addEventListener('change', draw); });
  draw();
})();
