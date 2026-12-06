/* Module interactif : chaleur spécifique d'un superfluide nucléaire en présence d'un superflux (couplage faible).
   V. Allard & N. Chamel, Phys. Rev. C 108, 015801 (2023), arXiv:2403.07766, Eqs. (58), (62), (65), (71), (72).

   Variables réduites : t = T/Tc(0), v = V/V_L (vitesse superfluide effective en unités de la vitesse de Landau),
   D = Delta/Delta(0), k = e^gamma t / pi.
   Gap : D = 1 pour v <= 1 ; pour v > 1, Eq. (62) avec V/Vc(0) = 2v/e (Eq. 58), plafonnée à 1
         (l'ajustement (62) vaut 1.0019 en v = 1, au-delà de Delta(0) sur 1 < v < 1.0016, dans sa marge d'erreur de 0.13 %).
   Eq. (71) normalisée : cV/cN = 3/(4 pi^2 v) [ I(+v, -delta-) - I(-v, delta+) ],
     I(s, L) = Int_L^inf dx sqrt((k x + s)^2 - D^2) x^2 sech^2(x/2), bornes (72) : delta± = (v ± D)/k.
   Quadrature : x = L + u^2 (supprime la racine carrée à la borne), Gauss-Legendre 10 points par panneau, coupure |x| = 60.
   À t = 0 : limite exacte cV/cN = sqrt(1 - (D/v)^2) si v > D, 0 sinon (Eq. 86).
   Courbe de référence (approximations de basse température de l'article) : Eq. (75) pour v < 1, Eq. (78) pour v = 1, Eq. (86) pour v > 1.
   Contrôles (calcul scipy indépendant à partir de (65) et (69)) : écart < 1e-6 ; Fig. 3 et Fig. 4 de l'article retrouvées. */
(function (root) {
  'use strict';
  var G = 0.5772156649015329, EU = Math.E, PI = Math.PI, KT = Math.exp(G) / PI;
  var GX = [-0.9739065285171717, -0.8650633666889845, -0.6794095682990244, -0.4333953941292472, -0.1488743389816312,
             0.1488743389816312, 0.4333953941292472, 0.6794095682990244, 0.8650633666889845, 0.9739065285171717];
  var GW = [0.0666713443086881, 0.1494513491505806, 0.2190863625159820, 0.2692667193099963, 0.2955242247147529,
            0.2955242247147529, 0.2692667193099963, 0.2190863625159820, 0.1494513491505806, 0.0666713443086881];
  var XMAX = 60, NPAN = 120;
  var C78 = 3 / (2 * PI * PI) * Math.sqrt(KT) * (2 * Math.SQRT2 - 1) * (15 * Math.sqrt(PI) / 8) * 1.3414872572509171;   // ≈ 0.933

  /* Eq. (62) avec Eq. (58) : gap réduit à T = 0 */
  function gap(v) {
    if (v <= 1) return 1;
    var r = 2 * v / EU;
    if (r >= 1) return 0;
    return Math.min(1, 0.5081 * Math.sqrt(1 - r) * (3.312 * r - 3.811 / Math.sqrt(r) + 5.842));
  }
  function w(x) { var e = Math.exp(-Math.abs(x)), q = 1 + e; return 4 * x * x * e / (q * q); }   // x^2 sech^2(x/2)
  function I(k, s, D, L) {
    if (L >= XMAX) return 0;
    var f = function (x) { var y = k * x + s, a = y * y - D * D; return a > 0 ? Math.sqrt(a) * w(x) : 0; };
    var sum = 0, i, j, a, b, m, r;
    if (L <= -XMAX) {
      for (i = 0; i < NPAN; i++) {
        a = -XMAX + 2 * XMAX * i / NPAN; b = a + 2 * XMAX / NPAN; m = 0.5 * (a + b); r = 0.5 * (b - a);
        for (j = 0; j < 10; j++) sum += GW[j] * r * f(m + r * GX[j]);
      }
      return sum;
    }
    var U = Math.sqrt(XMAX - L), n = Math.max(40, Math.ceil(U / 0.05));
    for (i = 0; i < n; i++) {
      a = U * i / n; b = U * (i + 1) / n; m = 0.5 * (a + b); r = 0.5 * (b - a);
      for (j = 0; j < 10; j++) { var u = m + r * GX[j]; sum += GW[j] * r * 2 * u * f(L + u * u); }
    }
    return sum;
  }
  /* Eq. (71) normalisée par cN, avec les bornes (72) */
  function ratio(t, v) {
    var D = gap(v);
    if (t <= 0) return v > D ? Math.sqrt(1 - (D / v) * (D / v)) : 0;
    var k = KT * t;
    var val = 3 / (4 * PI * PI * v) * (I(k, v, D, (D - v) / k) - I(k, -v, D, (D + v) / k));
    return Math.max(0, val);
  }
  /* Approximations de basse température de l'article */
  function approx(t, v) {
    var D = gap(v);
    if (Math.abs(v - 1) < 1e-9) return C78 * Math.sqrt(t);                         // Eq. (78)
    if (v > 1) return v > D ? Math.sqrt(1 - (D / v) * (D / v)) : 0;                // Eq. (86)
    if (t <= 0) return 0;
    var k = KT * t, pre = 3 / (4 * Math.SQRT2) * Math.pow(Math.exp(G) * t, -1.5) / v;   // Eq. (75)
    var p = 15 * k * k + 12 * k * (1 - v) + 4 * (1 - v) * (1 - v), q = 15 * k * k + 12 * k * (1 + v) + 4 * (1 + v) * (1 + v);
    return pre * (Math.exp(-(1 - v) / k) * p - Math.exp(-(1 + v) / k) * q);
  }
  var core = { gap: gap, ratio: ratio, approx: approx, VC: EU / 2 };
  if (typeof module !== 'undefined' && module.exports) { module.exports = core; return; }
  root.SpecificHeatCore = core;
})(typeof window !== 'undefined' ? window : this);

(function () {
  'use strict';
  if (typeof document === 'undefined') return;
  var appRoot = document.getElementById('cv-app');
  if (!appRoot) return;
  var P = window.SpecificHeatCore;
  var svg = appRoot.querySelector('svg.figure'), tip = appRoot.querySelector('.tip'), readout = appRoot.querySelector('.readout');
  var vIn = appRoot.querySelector('#vel'), vOut = appRoot.querySelector('#vel-val');
  var NSTEP = +vIn.max;   // dernier cran : e/2 exactement

  function vel() { var i = +vIn.value; return i >= NSTEP ? P.VC : 0.75 + 0.005 * i; }
  function vtxt(v) { return v === P.VC ? 'e/2 ≈ 1.359' : v.toFixed(3); }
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
      var x = +v.toFixed(10);
      if (x < lo - 1e-9 || x > hi + 1e-9) continue;
      if (major.some(function (t) { return Math.abs(t - x) < d * 1e-3; })) continue;
      out.push(x);
    }
    return out;
  }
  /* plus petit majorant « rond » (1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8 × 10^n) */
  function niceCeil(y) {
    var p = Math.pow(10, Math.floor(Math.log10(y))), m = [1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10];
    for (var i = 0; i < m.length; i++) if (m[i] * p >= y * 1.0001) return m[i] * p;
    return 10 * p;
  }
  function fmt(t) { return Math.abs(t) < 1e-12 ? '0' : (+t.toPrecision(4)).toString(); }
  function num(x) { return x === 0 ? '0' : x < 1e-3 ? x.toExponential(2).replace('e', '×10^').replace(/\^(-?\d+)/, function (_, e) { return '<sup>' + e + '</sup>'; }) : x.toFixed(4); }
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

  var TMAX = 0.1, current = null;
  function draw(quick) {
    var v = vel();
    vOut.textContent = vtxt(v);
    var n = quick ? 60 : 200, S = [];
    for (var i = 0; i <= n; i++) { var t = TMAX * i / n; S.push({ t: t, c: P.ratio(t, v), a: P.approx(t, v) }); }
    var W = Math.max(280, Math.round(svg.getBoundingClientRect().width || 640)), small = W < 520;
    var M = { l: 64, r: 14, t: 20, b: 46 }, h = small ? 280 : 340;
    var ymaxData = Math.max.apply(null, S.map(function (s) { return Math.max(s.c, Math.min(s.a, 1.5 * s.c + 0.02)); }));
    var yr = [0, niceCeil(Math.max(ymaxData, 1e-3))];
    var sx = function (x) { return M.l + x / TMAX * (W - M.l - M.r); };
    var sy = function (y) { return M.t + h - (y - yr[0]) / (yr[1] - yr[0]) * h; };
    var H = M.t + h + M.b, bottom = M.t + h;
    svg.setAttribute('viewBox', '0 0 ' + W + ' ' + H); svg.setAttribute('width', W); svg.setAttribute('height', H);
    while (svg.firstChild) svg.removeChild(svg.firstChild);
    var clip = el('clipPath', { id: 'cv-clip' }); clip.appendChild(el('rect', { x: M.l, y: M.t - 2, width: W - M.l - M.r, height: h + 2 }));
    svg.appendChild(clip);

    var xt = niceTicks(0, TMAX, small ? 5 : 10), yt = niceTicks(yr[0], yr[1], Math.max(3, Math.floor(h / 50)));
    minorTicks(yt, yr[0], yr[1]).forEach(function (t) { svg.appendChild(el('line', { x1: M.l - 3, x2: M.l, y1: sy(t), y2: sy(t), class: 'axis minor' })); });
    yt.forEach(function (t) {
      svg.appendChild(el('line', { x1: M.l - 5, x2: M.l, y1: sy(t), y2: sy(t), class: 'axis' }));
      svg.appendChild(el('text', { x: M.l - 8, y: sy(t) + 4, class: 'tick', 'text-anchor': 'end' }, fmt(t)));
    });
    svg.appendChild(el('line', { x1: M.l, x2: M.l, y1: M.t, y2: bottom, class: 'axis' }));
    svg.appendChild(el('line', { x1: M.l, x2: W - M.r, y1: bottom, y2: bottom, class: 'axis' }));
    var cy = M.t + h / 2, yl = label(18, cy, [['c', ''], ['V', 'sub'], ['(q)', 'sup'], [' / c', ''], ['N', 'sub'], ['(q)', 'sup']], 'label', 'middle');
    yl.setAttribute('transform', 'rotate(-90 18 ' + cy + ')'); svg.appendChild(yl);

    var path = function (k) { return S.map(function (s, i) { return (i ? 'L' : 'M') + sx(s.t).toFixed(1) + ' ' + sy(s[k]).toFixed(1); }).join(' '); };
    svg.appendChild(el('path', { d: path('a'), class: 'curve ref', 'clip-path': 'url(#cv-clip)' }));
    svg.appendChild(el('path', { d: path('c'), class: 'curve c-nn' }));
    // légende de la courbe de référence (en haut à gauche, sous le cadre si la courbe est basse)
    var eqn = Math.abs(v - 1) < 1e-9 ? '(78)' : v > 1 ? '(86)' : '(75)';
    var lx = M.l + 12, ly = M.t + 16;
    svg.appendChild(el('line', { x1: lx, x2: lx + 26, y1: ly - 4, y2: ly - 4, class: 'curve ref' }));
    svg.appendChild(el('text', { x: lx + 32, y: ly, class: 'tick' }, (small ? 'approximation, Eq. ' : 'low-temperature approximation, Eq. ') + eqn));

    minorTicks(xt, 0, TMAX).forEach(function (t) { svg.appendChild(el('line', { x1: sx(t), x2: sx(t), y1: bottom, y2: bottom + 3, class: 'axis minor' })); });
    xt.forEach(function (t) {
      svg.appendChild(el('line', { x1: sx(t), x2: sx(t), y1: bottom, y2: bottom + 5, class: 'axis' }));
      svg.appendChild(el('text', { x: sx(t), y: bottom + 19, class: 'tick', 'text-anchor': 'middle' }, fmt(t)));
    });
    svg.appendChild(label((M.l + W - M.r) / 2, H - 8, [[small ? 'temperature T / T' : 'reduced temperature T / T', ''], ['cq', 'sub'], ['(0)', 'sup']], 'label', 'middle'));

    var cur = el('g', { class: 'cursor', visibility: 'hidden' });
    cur.appendChild(el('line', { x1: 0, x2: 0, y1: M.t, y2: bottom, class: 'cursor-line' }));
    var dot = el('circle', { r: 4, class: 'dot c-nn' }); cur.appendChild(dot);
    svg.appendChild(cur);
    svg.appendChild(el('rect', { x: M.l, y: M.t, width: W - M.l - M.r, height: h, class: 'hit' }));
    current = { v: v, sx: sx, sy: sy, M: M, W: W, cur: cur, dot: dot, eqn: eqn };

    var D = P.gap(v), last = S[S.length - 1];
    var regime = v < 1 ? 'Below the Landau velocity, the energy gap is still open and the specific heat is exponentially small at low temperature. '
      : v === P.VC ? 'At the critical velocity V<sub>cq</sub><sup>(0)</sup> = (e/2) V<sub>Lq</sub>, superfluidity is destroyed (Δ<sub>q</sub> = 0) and the specific heat is that of the normal phase. '
      : v > D ? 'The superfluid is gapless: Δ<sub>q</sub>/Δ<sub>q</sub><sup>(0)</sup> = ' + D.toFixed(3) + ' (Eq. 62), yet low-energy excitations exist, so the specific heat stays finite as T → 0, at c<sub>V</sub><sup>(q)</sup>/c<sub>N</sub><sup>(q)</sup> = ' + S[0].c.toFixed(3) + '. '
      : 'At the Landau velocity the gap just closes: the specific heat rises like the square root of the temperature (Eq. 78). ';
    readout.innerHTML = 'V<sub>q</sub>/V<sub>Lq</sub> = ' + vtxt(v) + ' (V<sub>q</sub>/V<sub>cq</sub><sup>(0)</sup> = ' + (2 * v / Math.E).toFixed(3) + '). ' + regime +
      'At T/T<sub>cq</sub><sup>(0)</sup> = 0.1, c<sub>V</sub><sup>(q)</sup>/c<sub>N</sub><sup>(q)</sup> = ' + num(last.c) + '.';
    tip.hidden = true;
  }

  function show(evt) {
    var c = current; if (!c) return;
    var r = svg.getBoundingClientRect(), px = (evt.clientX - r.left) * c.W / r.width;
    px = Math.min(Math.max(px, c.sx(0)), c.sx(TMAX));
    var t = (px - c.M.l) / (c.W - c.M.l - c.M.r) * TMAX, val = P.ratio(t, c.v), ap = P.approx(t, c.v);
    c.cur.setAttribute('visibility', 'visible');
    c.cur.firstChild.setAttribute('x1', px); c.cur.firstChild.setAttribute('x2', px);
    c.dot.setAttribute('cx', px); c.dot.setAttribute('cy', c.sy(val));
    tip.innerHTML = '<b>T/T<sub>cq</sub><sup>(0)</sup> = ' + t.toFixed(4) + '</b>' +
      '<table><tr><td><i class="sw c-nn"></i>c<sub>V</sub>/c<sub>N</sub>, Eq. (71)</td><td>' + num(val) + '</td></tr>' +
      '<tr><td>Eq. ' + c.eqn + '</td><td>' + num(ap) + '</td></tr></table>';
    tip.hidden = false;
    var scale = r.width / c.W, left = px * scale + 14, tw = tip.offsetWidth;
    if (left + tw > r.width) left = px * scale - tw - 14;
    tip.style.left = Math.max(0, left) + 'px'; tip.style.top = (c.M.t * scale + 30) + 'px';
  }
  svg.addEventListener('pointermove', show);
  svg.addEventListener('pointerdown', show);
  svg.addEventListener('pointerleave', function (e) { if (e.pointerType === 'mouse' && current) { current.cur.setAttribute('visibility', 'hidden'); tip.hidden = true; } });
  var pending = false;
  vIn.addEventListener('input', function () {
    vOut.textContent = vtxt(vel());
    if (pending) return; pending = true;
    window.requestAnimationFrame(function () { pending = false; draw(true); });
  });
  vIn.addEventListener('change', function () { draw(false); });
  var lastW = 0;
  if (window.ResizeObserver) new ResizeObserver(function () { var w = Math.round(svg.getBoundingClientRect().width); if (w !== lastW) { lastW = w; draw(false); } }).observe(svg.parentNode);
  draw(false);
})();
