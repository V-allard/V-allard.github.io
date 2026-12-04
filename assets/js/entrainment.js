/* Matrice d'entraînement neutron–proton, Eqs. (42)–(44) de Chamel & Allard,
   Phys. Rev. C 100, 065801 (2019), arXiv:2102.02474.
   rho_nn = rho(1+eta)/2 - rho(1-eta^2)(1-Ups)/4
   rho_pp = rho(1-eta)/2 - rho(1-eta^2)(1-Ups)/4
   rho_np = rho_pn = rho(1-eta^2)(1-Ups)/4                                  */
(function () {
  var mp = 938.272046, mn = 939.565379;            // MeV
  var mnuc = 2 / (1 / mn + 1 / mp);                // MeV
  var n0 = 0.16;                                   // fm^-3
  var MEVFM3_TO_GCM3 = 1.78266192e12;              // 1 MeV c^-2 fm^-3 en g cm^-3

  var root = document.getElementById('entrainment-app');
  if (!root) return;
  var etaIn = root.querySelector('#eta'), upsIn = root.querySelector('#ups');
  var etaOut = root.querySelector('#eta-val'), upsOut = root.querySelector('#ups-val');
  var unitIn = root.querySelectorAll('input[name="unit"]');
  var svg = root.querySelector('svg.plot');
  var readout = root.querySelector('.readout');
  var W = 640, H = 400, M = { l: 70, r: 20, t: 20, b: 58 };

  function unit() { for (var i = 0; i < unitIn.length; i++) if (unitIn[i].checked) return unitIn[i].value; return 'cgs'; }
  function conv(rhoMeV) { return unit() === 'cgs' ? rhoMeV * MEVFM3_TO_GCM3 / 1e14 : rhoMeV; }
  function unitLabel() { return unit() === 'cgs' ? '10¹⁴ g cm⁻³' : 'MeV c⁻² fm⁻³'; }

  function niceTicks(min, max, n) {
    var span = max - min, step = Math.pow(10, Math.floor(Math.log10(span / n)));
    [1, 2, 2.5, 5, 10].some(function (m) { if (span / (step * m) <= n) { step *= m; return true; } });
    var t = [], v = Math.ceil(min / step) * step;
    for (; v <= max + 1e-9; v += step) t.push(+v.toFixed(10));
    return t;
  }
  function el(name, attrs, text) {
    var e = document.createElementNS('http://www.w3.org/2000/svg', name);
    for (var k in attrs) e.setAttribute(k, attrs[k]);
    if (text != null) e.textContent = text;
    return e;
  }

  function draw() {
    var eta = +etaIn.value, ups = +upsIn.value;
    etaOut.textContent = eta.toFixed(2); upsOut.textContent = ups.toFixed(2);
    var a = 0.25 * (1 - eta * eta) * (1 - ups);
    var cNN = 0.5 * (1 + eta) - a, cPP = 0.5 * (1 - eta) - a, cNP = a;   // rho_qq' = c * rho
    var x0 = conv(0.5 * mnuc * n0), x1 = conv(3 * mnuc * n0);
    var ys = [cNN, cPP, cNP].map(function (c) { return [c * x0, c * x1]; });
    var flat = [].concat.apply([], ys).concat([0]);
    var y0 = Math.min.apply(null, flat), y1 = Math.max.apply(null, flat);
    var pad = (y1 - y0) * 0.08 || 1; y0 -= y0 < 0 ? pad : 0; y1 += pad;
    var sx = function (x) { return M.l + (x - x0) / (x1 - x0) * (W - M.l - M.r); };
    var sy = function (y) { return H - M.b - (y - y0) / (y1 - y0) * (H - M.t - M.b); };

    while (svg.firstChild) svg.removeChild(svg.firstChild);
    niceTicks(y0, y1, 6).forEach(function (t) {
      svg.appendChild(el('line', { x1: M.l, x2: W - M.r, y1: sy(t), y2: sy(t), class: t === 0 ? 'zero' : 'grid' }));
      svg.appendChild(el('text', { x: M.l - 10, y: sy(t) + 4, class: 'tick', 'text-anchor': 'end' }, t.toFixed(t % 1 ? 1 : 0)));
    });
    niceTicks(x0, x1, 6).forEach(function (t) {
      svg.appendChild(el('line', { x1: sx(t), x2: sx(t), y1: H - M.b, y2: H - M.b + 5, class: 'axis' }));
      svg.appendChild(el('text', { x: sx(t), y: H - M.b + 20, class: 'tick', 'text-anchor': 'middle' }, t.toFixed(t % 1 ? 1 : 0)));
    });
    svg.appendChild(el('line', { x1: M.l, x2: W - M.r, y1: H - M.b, y2: H - M.b, class: 'axis' }));
    svg.appendChild(el('line', { x1: M.l, x2: M.l, y1: M.t, y2: H - M.b, class: 'axis' }));
    svg.appendChild(el('text', { x: (M.l + W - M.r) / 2, y: H - 14, class: 'label', 'text-anchor': 'middle' }, 'baryon mass density ρ (' + unitLabel() + ')'));
    svg.appendChild(el('text', { x: 18, y: (M.t + H - M.b) / 2, class: 'label', 'text-anchor': 'middle', transform: 'rotate(-90 18 ' + (M.t + H - M.b) / 2 + ')' }, 'entrainment matrix (' + unitLabel() + ')'));

    var series = [['nn', cNN, 'c-nn'], ['pp', cPP, 'c-pp'], ['np', cNP, 'c-np']];
    series.forEach(function (s) {
      svg.appendChild(el('line', { x1: sx(x0), y1: sy(s[1] * x0), x2: sx(x1), y2: sy(s[1] * x1), class: 'curve ' + s[2] }));
      var lab = el('text', { x: sx(x1) - 6, y: sy(s[1] * x1) - 8, class: 'clabel ' + s[2], 'text-anchor': 'end' }, 'ρ');
      lab.appendChild(el('tspan', { 'baseline-shift': 'sub', 'font-size': '11px' }, s[0]));
      svg.appendChild(lab);
    });

    var rhop = 0.5 * (1 - eta);
    readout.innerHTML = (eta < 1 && rhop > 0)
      ? 'With the protons at rest, a neutron superflow <i>V</i><sub>n</sub> still drives a proton mass current ' +
        'ρ<sub>pn</sub><i>V</i><sub>n</sub> = <strong>' + (cNP / rhop).toFixed(3) + '</strong> × ρ<sub>p</sub><i>V</i><sub>n</sub>' +
        ' (independent of ρ; a negative value means the protons flow backwards).'
      : 'Pure neutron matter (η = 1): there are no protons, hence no entrainment.';
  }
  [etaIn, upsIn].forEach(function (i) { i.addEventListener('input', draw); });
  Array.prototype.forEach.call(unitIn, function (i) { i.addEventListener('change', draw); });
  draw();
})();
