/* Module interactif : gap d'appariement 1S0 et fonction de Yosida généralisée en présence d'un superflux.
   Equations (66)-(68) de V. Allard & N. Chamel, Universe 7, 470 (2021).

   Variables réduites : T = T/Tc(0), V = V/Vc(0) (vitesse superfluide effective), d = Delta/Delta(0).
   Avec a = pi exp(-gamma), u = a E / T, E = sqrt(y^2 + d^2), b = a e V / (2 T) et L(x) = log(1 + exp(-x)) :
     Eq. (66) : log d = (2/pi) e^(gamma-1) (T/V) Int_0^inf dy [L(u+b) - L(u-b)] / E
     Eq. (67) : Y = (12/pi) e^(gamma-2) (T/V^2) Int dy [L(u-b) + L(u+b)]
                 + (24/pi^2) e^(2gamma-3) (T^2/V^3) Int dy [Li2(-e^-(u-b)) - Li2(-e^-(u+b))]
   Comme d Li2(-e^-x)/dx = L(x), Eq. (67) s'écrit sans perte de précision quand V est petit :
     Y = (24/pi^2) e^(2gamma-3) (T^2/V^3) Int dy K(u, b),
     K(u, b) = b [L(u-b) + L(u+b)] - [F(u+b) - F(u-b)],  F(x) = Li2(-e^-x),
     évalué avec Li2 pour b >= 1 et, pour b < 1, comme Int_{-b}^{b} ds [ (L(u-b) + L(u+b))/2 - L(u+s) ] (Gauss-Legendre).
   Contrôles (scripts Python indépendants) : à V -> 0, d et Y redonnent le gap BCS et la fonction de Yosida ;
   à T -> 0, d = 1 jusqu'à la vitesse de Landau V = 2/e puis décroît jusqu'à 0 en V = 1. */
(function (root) {
  'use strict';
  var G = 0.5772156649015329, A = Math.PI * Math.exp(-G), EU = Math.E;
  var C66 = 2 / Math.PI * Math.exp(G - 1), C67 = 24 / (Math.PI * Math.PI) * Math.exp(2 * G - 3);
  // Gauss-Legendre à 10 points sur [-1, 1]
  var GX = [-0.9739065285171717, -0.8650633666889845, -0.6794095682990244, -0.4333953941292472, -0.1488743389816312,
             0.1488743389816312, 0.4333953941292472, 0.6794095682990244, 0.8650633666889845, 0.9739065285171717];
  var GW = [0.0666713443086881, 0.1494513491505806, 0.2190863625159820, 0.2692667193099963, 0.2955242247147529,
            0.2955242247147529, 0.2692667193099963, 0.2190863625159820, 0.1494513491505806, 0.0666713443086881];

  function L(x) { return x > 0 ? Math.log1p(Math.exp(-x)) : -x + Math.log1p(Math.exp(x)); }
  /* Dilogarithme Li2(z) pour z <= 0 */
  function li2neg(z) {
    if (z === 0) return 0;
    if (z < -1) { var l = Math.log(-z); return -Math.PI * Math.PI / 6 - 0.5 * l * l - li2neg(1 / z); }
    if (z < -0.5) { var w = z / (z - 1), m = Math.log(1 - z); return -series(w) - 0.5 * m * m; }   // Landen
    return series(z);
  }
  function series(z) { var s = 0, p = z; for (var k = 1; k < 200; k++) { var t = p / (k * k); s += t; if (Math.abs(t) < 1e-17) break; p *= z; } return s; }
  /* F(x) = Li2(-e^-x), primitive de L : F'(x) = L(x) ; pour x << 0, Li2(-e^-x) = -pi^2/6 - x^2/2 - Li2(-e^x) */
  function F(x) { return x >= 0 ? li2neg(-Math.exp(-x)) : -Math.PI * Math.PI / 6 - 0.5 * x * x - li2neg(-Math.exp(x)); }

  /* Découpage de [0, ymax] : panneaux fins (largeur ~ T/a) autour de E = eV/2, où L(u - b) varie vite */
  function panels(d, T, V) {
    var eb = EU * V / 2, w = T / A, Emax = eb + 40 * w + 0.5;
    var ymax = Math.sqrt(Math.max(Emax * Emax - d * d, 1e-12)), cuts = [0];
    var ys = eb > d ? Math.sqrt(eb * eb - d * d) : 0, lo = Math.max(0, ys - 25 * w), hi = Math.min(ymax, ys + 25 * w);
    function fill(a, b, h) { var n = Math.max(1, Math.ceil((b - a) / h)); for (var i = 1; i <= n; i++) cuts.push(a + (b - a) * i / n); }
    var coarse = Math.max(0.08, 0.5 * w), fine = Math.min(coarse, 0.6 * w);   // à haute T, l'intégrande ne varie que sur l'échelle w
    // près de y = 0, 1/E varie sur l'échelle d : subdivisions géométriques (indispensable quand d est petit)
    var start = 0;
    if (d < coarse) { for (var g = d / 8; g < Math.min(coarse, lo || coarse); g *= 2) cuts.push(g); start = cuts[cuts.length - 1]; }
    if (lo > start) fill(start, lo, coarse);
    fill(Math.max(lo, start), hi, fine);
    if (ymax > hi) fill(hi, ymax, coarse);
    return cuts;
  }
  function integrate(f, cuts) {
    var s = 0;
    for (var i = 0; i < cuts.length - 1; i++) {
      var a = cuts[i], b = cuts[i + 1], m = 0.5 * (a + b), r = 0.5 * (b - a);
      for (var k = 0; k < 10; k++) s += GW[k] * r * f(m + r * GX[k]);
    }
    return s;
  }
  /* Eq. (66) : F(d) = log d - RHS(d) */
  function gapResidual(d, T, V) {
    var b = A * EU * V / (2 * T);
    var I = integrate(function (y) {
      var E = Math.sqrt(y * y + d * d), u = A * E / T;
      return (L(u + b) - L(u - b)) / E;
    }, panels(d, T, V));
    return Math.log(d) - C66 * T / V * I;
  }
  /* Gap réduit : plus grande racine de l'Eq. (66) ; 0 si la seule solution est l'état normal */
  function gap(T, V) {
    var n = 28, prev = gapResidual(1, T, V), dPrev = 1;
    for (var i = 1; i <= n; i++) {
      var d = Math.pow(10, -6 * i / n), f = gapResidual(d, T, V);
      if ((f < 0) !== (prev < 0)) {
        // fausse position (variante Illinois) en log d, entre d (F < 0) et dPrev (F > 0)
        var x0 = Math.log(d), f0 = f, x1 = Math.log(dPrev), f1 = prev, side = 0, x = x0;
        for (var k = 0; k < 40; k++) {
          x = (x0 * f1 - x1 * f0) / (f1 - f0);
          var fx = gapResidual(Math.exp(x), T, V);
          if (Math.abs(fx) < 1e-10 || Math.abs(x1 - x0) < 1e-10) break;
          if ((fx < 0) === (f0 < 0)) { x0 = x; f0 = fx; if (side === -1) f1 *= 0.5; side = -1; }
          else { x1 = x; f1 = fx; if (side === 1) f0 *= 0.5; side = 1; }
        }
        return Math.exp(x);
      }
      prev = f; dPrev = d;
    }
    return 0;
  }
  /* Eq. (67) écrite sans compensation : fonction de Yosida généralisée */
  function yosida(d, T, V) {
    if (d <= 0) return 1;
    var b = A * EU * V / (2 * T);
    var I = integrate(function (y) {
      var u = A * Math.sqrt(y * y + d * d) / T, mean = 0.5 * (L(u - b) + L(u + b));
      if (b >= 1) return 2 * b * mean - (F(u + b) - F(u - b));               // forme exacte (Li2)
      var s = 0;                                                              // b petit : quadrature sans compensation
      for (var k = 0; k < 10; k++) s += GW[k] * (mean - L(u + b * GX[k]));
      return s * b;
    }, panels(d, T, V));
    return C67 * T * T / (V * V * V) * I;
  }
  var core = { gap: gap, yosida: yosida, gapResidual: gapResidual, li2neg: li2neg, VL: 2 / EU };
  if (typeof module !== 'undefined' && module.exports) { module.exports = core; return; }
  root.PairingCore = core;
})(typeof window !== 'undefined' ? window : this);

(function () {
  'use strict';
  if (typeof document === 'undefined') return;
  var appRoot = document.getElementById('pairing-app');
  if (!appRoot) return;
  var P = window.PairingCore;
  var svg = appRoot.querySelector('svg.figure'), tip = appRoot.querySelector('.tip'), readout = appRoot.querySelector('.readout');
  var tIn = appRoot.querySelector('#temp'), tOut = appRoot.querySelector('#temp-val');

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
  function el(name, attrs, text) {
    var e = document.createElementNS('http://www.w3.org/2000/svg', name);
    for (var k in attrs) e.setAttribute(k, attrs[k]);
    if (text != null) e.textContent = text;
    return e;
  }
  /* étiquette : morceaux [texte, 'sub'|'sup'|'tilde'|''] */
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

  var VMIN = 0.01, VMAX = 1, NV = 140, current = null, REF = null;

  function compute(T, nv) {
    var S = [], vc = null;
    for (var i = 0; i <= nv; i++) {
      var V = VMIN + (VMAX - VMIN) * i / nv, d = P.gap(T, V);
      S.push({ V: V, d: d, y: P.yosida(d, T, V) });
    }
    for (var j = 1; j < S.length; j++) if (S[j].d === 0 && S[j - 1].d > 0) {
      // vitesse critique par dichotomie, puis points resserrés juste avant elle (le gap y tombe en racine carrée)
      var lo = S[j - 1].V, hi = S[j].V;
      for (var k = 0; k < 22; k++) { var mid = 0.5 * (lo + hi); if (P.gap(T, mid) > 0) lo = mid; else hi = mid; }
      vc = 0.5 * (lo + hi);
      var extra = [], v0 = S[j - 1].V;
      for (var m = 1; m <= 8; m++) { var v = vc - (vc - v0) * Math.pow(0.5, m), dd = P.gap(T, v); if (dd > 0) extra.push({ V: v, d: dd, y: P.yosida(dd, T, v) }); }
      extra.sort(function (p, q) { return p.V - q.V; });
      extra.push({ V: vc, d: 0, y: 1 });
      S = S.slice(0, j).concat(extra, S.slice(j));
      break;
    }
    if (S[0].d === 0) vc = 0;
    // raffinement : points ajoutés là où le gap varie vite (près de V_c), pour un tracé sans brisures
    for (var pass = 0; pass < 4; pass++) {
      var out = [S[0]], added = 0;
      for (var q = 1; q < S.length; q++) {
        var a = S[q - 1], c = S[q];
        if (c.d > 0 && a.d > 0 && Math.abs(c.d - a.d) > 0.025) {
          var vm = 0.5 * (a.V + c.V), dm = P.gap(T, vm);
          if (dm > 0) { out.push({ V: vm, d: dm, y: P.yosida(dm, T, vm) }); added++; }
        }
        out.push(c);
      }
      S = out; if (!added) break;
    }
    return { S: S, vc: vc };
  }

  function draw(quick) {
    var Tshow = +tIn.value, T = Math.max(Tshow, 0.01);   // T = 0 : solution à T = 0.01 (indiscernable à l'oeil)
    tOut.textContent = Tshow.toFixed(2);
    var res = compute(T, quick ? 45 : NV), S = res.S;
    S = [{ V: 0, d: S[0].d, y: S[0].y }].concat(S);     // V = 0 : valeur à V = 0.01
    if (!REF) { var r0 = compute(0.01, NV).S; REF = [{ V: 0, d: r0[0].d, y: r0[0].y }].concat(r0); }   // référence T = 0
    var W = Math.max(280, Math.round(svg.getBoundingClientRect().width || 640)), small = W < 520;
    var M = { l: 64, r: 14, t: 20, b: 46 }, gap = 14;
    var xr = [0, VMAX];
    var sx = function (x) { return M.l + (x - xr[0]) / (xr[1] - xr[0]) * (W - M.l - M.r); };
    var panels = [
      { h: small ? 200 : 250, yr: [0, 1.05], k: 'd', cls: 'c-nn', ylab: [['Δ', ''], ['q', 'sub'], [' / Δ', ''], ['q', 'sub'], ['(0)', 'sup']] },
      { h: small ? 200 : 250, yr: [0, 1.05], k: 'y', cls: 'c-ups', ylab: [['𝒴', ''], ['q', 'sub']] }
    ];
    var y = M.t; panels.forEach(function (P_) { P_.top = y; y += P_.h + gap; });
    var plotBottom = y - gap, H = plotBottom + M.b;
    svg.setAttribute('viewBox', '0 0 ' + W + ' ' + H); svg.setAttribute('width', W); svg.setAttribute('height', H);
    while (svg.firstChild) svg.removeChild(svg.firstChild);

    var xt = niceTicks(xr[0], xr[1], small ? 5 : 10);
    xt.forEach(function (t) { panels.forEach(function (P_) { svg.appendChild(el('line', { x1: sx(t), x2: sx(t), y1: P_.top, y2: P_.top + P_.h, class: 'grid' })); }); });
    panels.forEach(function (P_) {
      P_.sy = function (v) { return P_.top + P_.h - (v - P_.yr[0]) / (P_.yr[1] - P_.yr[0]) * P_.h; };
      var yt = niceTicks(0, 1, Math.max(3, Math.floor(P_.h / 42)));
      minorTicks(yt, P_.yr[0], P_.yr[1]).forEach(function (t) { svg.appendChild(el('line', { x1: M.l - 3, x2: M.l, y1: P_.sy(t), y2: P_.sy(t), class: 'axis minor' })); });
      yt.forEach(function (t) {
        svg.appendChild(el('line', { x1: M.l, x2: W - M.r, y1: P_.sy(t), y2: P_.sy(t), class: 'grid' }));
        svg.appendChild(el('line', { x1: M.l - 5, x2: M.l, y1: P_.sy(t), y2: P_.sy(t), class: 'axis' }));
        svg.appendChild(el('text', { x: M.l - 8, y: P_.sy(t) + 4, class: 'tick', 'text-anchor': 'end' }, fmt(t)));
      });
      svg.appendChild(el('line', { x1: M.l, x2: M.l, y1: P_.top, y2: P_.top + P_.h, class: 'axis' }));
      svg.appendChild(el('line', { x1: M.l, x2: W - M.r, y1: P_.top + P_.h, y2: P_.top + P_.h, class: 'axis' }));
      var cy = P_.top + P_.h / 2, yl = label(18, cy, P_.ylab, 'label', 'middle');
      yl.setAttribute('transform', 'rotate(-90 18 ' + cy + ')'); svg.appendChild(yl);
      if (Tshow > 0) {
        var dr = REF.map(function (s, i) { return (i ? 'L' : 'M') + sx(s.V).toFixed(1) + ' ' + P_.sy(s[P_.k]).toFixed(1); }).join(' ');
        svg.appendChild(el('path', { d: dr, class: 'curve ref' }));
      }
      var d = S.map(function (s, i) { return (i ? 'L' : 'M') + sx(s.V).toFixed(1) + ' ' + P_.sy(s[P_.k]).toFixed(1); }).join(' ');
      svg.appendChild(el('path', { d: d, class: 'curve ' + P_.cls }));
    });
    if (Tshow > 0) {
      var ly = panels[0].top + panels[0].h - 14, lx = M.l + 12;
      svg.appendChild(el('line', { x1: lx, x2: lx + 26, y1: ly - 4, y2: ly - 4, class: 'curve ref' }));
      svg.appendChild(el('text', { x: lx + 32, y: ly, class: 'tick' }, 'zero temperature'));
    }
    minorTicks(xt, xr[0], xr[1]).forEach(function (t) { svg.appendChild(el('line', { x1: sx(t), x2: sx(t), y1: plotBottom, y2: plotBottom + 3, class: 'axis minor' })); });
    xt.forEach(function (t) {
      svg.appendChild(el('line', { x1: sx(t), x2: sx(t), y1: plotBottom, y2: plotBottom + 5, class: 'axis' }));
      svg.appendChild(el('text', { x: sx(t), y: plotBottom + 19, class: 'tick', 'text-anchor': 'middle' }, fmt(t)));
    });
    svg.appendChild(label((M.l + W - M.r) / 2, H - 8, [[small ? 'superfluid velocity V' : 'reduced effective superfluid velocity V', ''], ['q', 'sub'], [' / V', ''], ['cq', 'sub'], ['(0)', 'sup']], 'label', 'middle'));
    // repères : vitesse de Landau (T = 0) et vitesse où le gap s'annule à cette température
    var marks = Tshow === 0 ? [{ x: P.VL, parts: [['V', ''], ['L', 'sub']], left: true }] : [];   // vitesse de Landau : sens à T = 0 seulement
    if (res.vc != null && res.vc > 0) marks.push({ x: res.vc, parts: [['V', ''], ['c', 'sub'], ['(T)', '']] });
    marks.forEach(function (m) {
      var x = sx(m.x);
      svg.appendChild(el('line', { x1: x, x2: x, y1: M.t - 4, y2: plotBottom, class: 'mark' }));
      var left = m.left || x > W - M.r - 50;
      svg.appendChild(label(x + (left ? -4 : 4), M.t - 8, m.parts, 'mark-label', left ? 'end' : 'start'));
    });
    var cur = el('g', { class: 'cursor', visibility: 'hidden' });
    cur.appendChild(el('line', { x1: 0, x2: 0, y1: M.t, y2: plotBottom, class: 'cursor-line' }));
    var dots = panels.map(function (P_) { var c = el('circle', { r: 4, class: 'dot ' + P_.cls }); cur.appendChild(c); return [c, P_]; });
    svg.appendChild(cur);
    svg.appendChild(el('rect', { x: M.l, y: M.t, width: W - M.l - M.r, height: plotBottom - M.t, class: 'hit' }));
    current = { T: T, Tshow: Tshow, sx: sx, xr: xr, M: M, W: W, cur: cur, dots: dots };

    var y0 = S[0];
    readout.innerHTML = (Tshow === 0
      ? 'At zero temperature, the gap keeps its full value and 𝒴<sub>q</sub> = 0 up to the Landau velocity V<sub>L</sub>/V<sub>cq</sub><sup>(0)</sup> = 2/e ≈ 0.736; beyond it, superfluidity becomes gapless. '
      : 'At T/T<sub>cq</sub><sup>(0)</sup> = ' + Tshow.toFixed(2) + ' and vanishing flow, the gap is reduced to Δ<sub>q</sub>/Δ<sub>q</sub><sup>(0)</sup> = ' +
        y0.d.toFixed(3) + ' and the generalised Yosida function is 𝒴<sub>q</sub> = ' + y0.y.toFixed(3) + ' (the usual BCS values). ') +
      (res.vc == null ? 'The gap survives up to the largest velocity shown.' :
       res.vc === 0 ? 'At this temperature the superfluid is destroyed by any flow in this range.' :
       'The flow destroys superfluidity at V<sub>q</sub>/V<sub>cq</sub><sup>(0)</sup> ≈ ' + res.vc.toFixed(3) + '.');
    tip.hidden = true;
  }

  function show(evt) {
    var c = current; if (!c) return;
    var r = svg.getBoundingClientRect(), px = (evt.clientX - r.left) * c.W / r.width;
    px = Math.min(Math.max(px, c.sx(0)), c.sx(1));
    var V = (px - c.M.l) / (c.W - c.M.l - c.M.r), Vc = Math.max(V, 0.01), d = P.gap(c.T, Vc), yv = P.yosida(d, c.T, Vc);
    c.cur.setAttribute('visibility', 'visible');
    c.cur.firstChild.setAttribute('x1', px); c.cur.firstChild.setAttribute('x2', px);
    c.dots[0][0].setAttribute('cx', px); c.dots[0][0].setAttribute('cy', c.dots[0][1].sy(d));
    c.dots[1][0].setAttribute('cx', px); c.dots[1][0].setAttribute('cy', c.dots[1][1].sy(yv));
    tip.innerHTML = '<b>V<sub>q</sub>/V<sub>cq</sub><sup>(0)</sup> = ' + V.toFixed(3) + '</b>' +
      '<table><tr><td><i class="sw c-nn"></i>Δ<sub>q</sub>/Δ<sub>q</sub><sup>(0)</sup></td><td>' + d.toFixed(4) + '</td></tr>' +
      '<tr><td><i class="sw c-ups"></i>𝒴<sub>q</sub></td><td>' + yv.toFixed(4) + '</td></tr></table>';
    tip.hidden = false;
    var scale = r.width / c.W, left = px * scale + 14, tw = tip.offsetWidth;
    if (left + tw > r.width) left = px * scale - tw - 14;
    tip.style.left = Math.max(0, left) + 'px'; tip.style.top = (c.M.t * scale + 6) + 'px';
  }
  svg.addEventListener('pointermove', show);
  svg.addEventListener('pointerdown', show);
  svg.addEventListener('pointerleave', function (e) { if (e.pointerType === 'mouse' && current) { current.cur.setAttribute('visibility', 'hidden'); tip.hidden = true; } });
  // au toucher : la bulle se ferme quand on touche ailleurs sur la page
  document.addEventListener('pointerdown', function (e) { if (e.pointerType !== 'mouse' && current && !svg.contains(e.target)) { current.cur.setAttribute('visibility', 'hidden'); tip.hidden = true; } });
  var pending = false;
  tIn.addEventListener('input', function () {
    tOut.textContent = (+tIn.value).toFixed(2);
    if (pending) return; pending = true;
    window.requestAnimationFrame(function () { pending = false; draw(true); });
  });
  tIn.addEventListener('change', function () { draw(false); });
  var lastW = 0;
  if (window.ResizeObserver) new ResizeObserver(function () { var w = Math.round(svg.getBoundingClientRect().width); if (w !== lastW) { lastW = w; draw(false); } }).observe(svg.parentNode);
  draw(false);
})();
