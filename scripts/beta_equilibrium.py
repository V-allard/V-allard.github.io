"""Composition of cold npe(mu) matter in beta equilibrium for Skyrme functionals
without an analytical fit of the proton fraction (SLy4, LNS, UNEDF0, UNEDF1, Skχm*, BSk27*, BSk30-32).

Port of the Mathematica notebook "Script EoS_Entrainement (Mai 2023)" by V. Allard:
- nucleons: Skyrme energy per nucleon e(n, eta), including the density-dependent t4, t5 terms;
- electrons and muons: free relativistic Fermi gases with exchange (proton exchange ignored);
- beta equilibrium mu_n = mu_p + mu_e, mu_mu = mu_e, charge neutrality n_p = n_e + n_mu.

Writes _data/beta_eq.json, read by pages/explore (assets/js/entrainment.js).
Run:  python3 scripts/beta_equilibrium.py
"""
import json
import numpy as np
from scipy.optimize import brentq

# Constants (NIST CODATA 2010, as in the notebook)
hbarc = 197.3269718; mp = 938.272046; mn = 939.565379; mnuc = 2 / (1 / mn + 1 / mp)
efs, efn, efp = 0.5 * hbarc**2 / mnuc, 0.5 * hbarc**2 / mn, 0.5 * hbarc**2 / mp
me, mmu = 0.510998928, 105.6583715
lam_e, lam_mu = hbarc / me, hbarc / mmu
e2 = 1.602176565 * 100.0 / (4.0 * np.pi * 8.854187817)   # MeV fm
C53 = (3 * np.pi**2 / 2) ** (2 / 3)

# ncc: crust-core transition. None -> estimated here with the thermodynamic (spinodal) criterion,
# which ignores Coulomb and surface effects and overestimates ncc by about 10% for the BSk
# functionals whose ncc is known (BSk22: 0.079 vs 0.0716; BSk24: 0.087 vs 0.0808; BSk26: 0.093 vs 0.0849).
FUNCTIONALS = {
    # Chabanat et al., Nucl. Phys. A 635, 231 (1998)
    "SLy4": dict(t0=-2488.91, t1=486.82, t2=-546.39, t3=13777.0, alpha=1 / 6,
                 x0=0.834, x1=-0.344, x2=-1.0, x3=1.354, ncc=0.080),
    # Cao, Lombardo, Shen & Van Giai, Phys. Rev. C 73, 014313 (2006)
    "LNS": dict(t0=-2484.97, t1=266.735, t2=-337.135, t3=14588.2, alpha=0.16667,
                x0=0.06277, x1=0.65845, x2=-0.95382, x3=-0.03413, ncc=0.077),
    # Kortelainen et al., Phys. Rev. C 82, 024313 (2010)
    "UNEDF0": dict(t0=-1883.68781034, t1=277.50021224, t2=608.430905590, t3=13901.94834463, alpha=0.32195599,
                   x0=0.00974375, x1=-1.77784395, x2=-1.67699035, x3=-0.38079041, ncc=None),
    # Kortelainen et al., Phys. Rev. C 85, 024304 (2012)
    "UNEDF1": dict(t0=-2078.32802326, t1=239.40081204, t2=1575.11954190, t3=14263.64624708, alpha=0.27001801,
                   x0=0.05375692, x1=-5.07723238, x2=-1.36650561, x3=-0.16249117, ncc=None),
    # Zhang, Lim, Holt & Ko, Phys. Lett. B 777, 73 (2018), Table I.
    # (Valentin's older scripts had t2 = -274.553 and x0 = 0.0327488: typos; the published values
    #  below reproduce n0 = 0.1651, E/A = -16.07, K = 230.4, J = 30.94, L = 45.6, m*s = 0.750, m*v = 0.694.)
    "Skχm*": dict(t0=-2260.7, t1=433.189, t2=274.553, t3=12984.4, alpha=0.198029,
                  x0=0.327488, x1=-1.088968, x2=-1.822404, x3=0.442900, ncc=None),
    # Goriely, Chamel & Pearson, Phys. Rev. C 88, 061302(R) (2013)
    "BSk27*": dict(t0=-0.1837060862743065e4, t1=0.3761855572206445e3, t2=-0.6030802735033030e2, t3=0.1152167192513125e5,
                   alpha=0.3, x0=0.4600673711852425, x1=-0.3858531133024580, x2=0.1259817672899405e1,
                   x3=0.6403012547363129, ncc=None),
    # BSk30-32: Goriely, Chamel & Pearson, Phys. Rev. C 93, 034337 (2016)
    "BSk30": dict(t0=-0.2299922169956867e4, t1=0.7606156656599435e3, t2=1e-5, t3=0.1378273010547252e5,
                  alpha=0.2, x0=0.8210584227813642, x1=2.675188070519013, x2=-0.4205132296022516e8,
                  x3=1.062504057919246, t4=-500.0, x4=5.0, beta=0.8333e-1, t5=-40.0, x5=-12.0, gamma=0.25, ncc=None),
    "BSk31": dict(t0=-0.2302011811689878e4, t1=0.7629858221780253e3, t2=1e-5, t3=0.1379783108260108e5,
                  alpha=0.2, x0=0.6766552174633159, x1=2.658108764280795, x2=-0.4222908469908129e8,
                  x3=0.8398187962805197, t4=-500.0, x4=5.0, beta=0.8333e-1, t5=-40.0, x5=-12.0, gamma=0.25, ncc=None),
    "BSk32": dict(t0=-0.2305889950103605e4, t1=0.7688020980849032e3, t2=1e-5, t3=0.1382823168940239e5,
                  alpha=0.2, x0=0.5285183238594050, x1=2.608576811741320, x2=-0.4264941982541864e8,
                  x3=0.6179570286680063, t4=-500.0, x4=5.0, beta=0.8333e-1, t5=-40.0, x5=-12.0, gamma=0.25, ncc=None),
}
N_MAX = 4 * 0.16      # plotted range: n_cc .. 4 n0
N_GRID = 260


def skyrme(p):
    t0, t1, t2, t3, a, x0, x1, x2, x3 = (p[k] for k in "t0 t1 t2 t3 alpha x0 x1 x2 x3".split())
    t4, x4, b, t5, x5, g = (p.get(k, d) for k, d in (("t4", 0.0), ("x4", 0.0), ("beta", 1.0),
                                                      ("t5", 0.0), ("x5", 0.0), ("gamma", 1.0)))

    def c0t(n):
        return 3 * t1 / 16 + t2 / 4 * (5 / 4 + x2) + 3 * t4 / 16 * n**b + t5 / 4 * (5 / 4 + x5) * n**g

    def c1t(n):
        return -t1 / 8 * (0.5 + x1) + t2 / 8 * (0.5 + x2) - t4 / 8 * (0.5 + x4) * n**b + t5 / 8 * (0.5 + x5) * n**g

    def e(n, eta):   # energy per nucleon without rest mass, MeV
        f0 = 0.5 * ((1 + eta) ** (5 / 3) + (1 - eta) ** (5 / 3))
        fk = 0.5 * (efn / efs * (1 + eta) ** (5 / 3) + efp / efs * (1 - eta) ** (5 / 3))
        ft = 0.5 * ((1 + eta) ** (5 / 3) - (1 - eta) ** (5 / 3))
        c0r = 3 / 8 * t0 + 3 / 48 * t3 * n**a
        c1r = -0.25 * t0 * (0.5 + x0) - t3 / 24 * (0.5 + x3) * n**a
        return (0.6 * efs * C53 * n ** (2 / 3) * fk + (c0r + c1r * eta**2) * n
                + 0.6 * (c0t(n) * f0 + c1t(n) * eta * ft) * C53 * n ** (5 / 3))
    return e


def lepton_mu(n, m, lam):
    """Chemical potential (with rest mass) of a relativistic lepton gas with exchange."""
    x = lam * (3 * np.pi**2 * n) ** (1 / 3)
    kin = np.sqrt(m**2 + (hbarc * (3 * np.pi**2 * n) ** (1 / 3)) ** 2)
    h = 1e-6 * n
    def uex(z):
        y = lam * (3 * np.pi**2 * z) ** (1 / 3)
        xi = 1 - 1.5 * (np.sqrt(1 + y * y) / y - np.arcsinh(y) / y**2) ** 2
        return -(e2 / (4 * np.pi**3)) * (3 * np.pi**2 * z) ** (4 / 3) * xi
    return kin + (uex(n + h) - uex(n - h)) / (2 * h)


def lepton_density(mu, m, lam):
    if mu <= m:
        return 0.0
    return brentq(lambda n: lepton_mu(n, m, lam) - mu, 1e-14, 2.0, xtol=1e-16)


def make_solver(e):
    def mun_mup(nn, npp):
        n = nn + npp; eta = (nn - npp) / n; h = 1e-7; he = min(1e-7, 0.5 * (1 - eta))
        p_over_n = n * (e(n * (1 + h), eta) - e(n * (1 - h), eta)) / (2 * h)
        de = (e(n, eta + he) - e(n, eta - he)) / (2 * he)
        base = e(n, eta) + p_over_n
        return mn + base + 2 * npp / n * de, mp + base - 2 * nn / n * de

    def solve(nb):
        def residual(npp):
            mun, mup = mun_mup(nb - npp, npp); mue = mun - mup
            ne = lepton_density(mue, me, lam_e); nmu = lepton_density(mue, mmu, lam_mu)
            return npp - ne - nmu, ne, nmu, mue
        lo = 1e-10 * nb
        if residual(lo)[0] > 0:          # no protons: pure neutron matter (mu_n < mu_p + m_e)
            return 0.0, 0.0, 0.0
        npp = brentq(lambda y: residual(y)[0], lo, 0.5 * nb, xtol=1e-16)
        _, ne, nmu, mue = residual(npp)
        return ne / nb, nmu / nb, mue
    return solve


def ncc_thermodynamic(e, solve):
    """Crust-core transition from the thermodynamic stability of npe(mu) matter in beta equilibrium."""
    def energy(n, x):
        return e(n, 1 - 2 * x)
    def v_ther(n):
        ye, ymu, _ = solve(n); x = ye + ymu; h = 1e-4
        en = (energy(n + h, x) - energy(n - h, x)) / (2 * h)
        enn = (energy(n + h, x) - 2 * energy(n, x) + energy(n - h, x)) / h**2
        exx = (energy(n, x + h) - 2 * energy(n, x) + energy(n, x - h)) / h**2
        enx = (energy(n + h, x + h) - energy(n + h, x - h) - energy(n - h, x + h) + energy(n - h, x - h)) / (4 * h * h)
        return 2 * n * en + n * n * enn - (n * enx) ** 2 / exx
    return brentq(v_ther, 0.03, 0.13, xtol=1e-7)


out = {}
for name, p in FUNCTIONALS.items():
    e = skyrme(p)
    solve = make_solver(e)
    ncc = p["ncc"] if p["ncc"] is not None else round(ncc_thermodynamic(e, solve), 4)
    grid = np.linspace(ncc, N_MAX, N_GRID)
    rows = [solve(nb) for nb in grid]
    # thresholds where mu_e crosses m_mu (muon appearance / disappearance) and where protons vanish
    f = lambda nb: solve(nb)[2] - mmu
    cross = [brentq(f, a, b, xtol=1e-10) for a, b in zip(grid[:-1], grid[1:]) if f(a) * f(b) < 0]
    n_mu = cross[0] if cross else None
    n_mu_off = cross[1] if len(cross) > 1 else None
    nz = [g for g, r in zip(grid, rows) if r[0] == 0.0]
    n_p0 = None
    if nz:
        k = list(grid).index(nz[0])
        n_p0 = brentq(lambda nb: (solve(nb)[0] > 0) - 0.5, grid[k - 1], grid[k], xtol=1e-6)
    r6 = lambda v: None if v is None else round(v, 6)
    out[name] = {"ncc": ncc, "ncc_est": p["ncc"] is None, "nmu": r6(n_mu), "nmu_off": r6(n_mu_off), "np0": r6(n_p0),
                 "dn": round(grid[1] - grid[0], 10),
                 "ye": [round(r[0], 7) for r in rows], "ymu": [round(r[1], 7) for r in rows]}
    print(f"{name}: ncc = {ncc}{' (est.)' if p['ncc'] is None else ''}, n_mu = {r6(n_mu)}, n_mu_off = {r6(n_mu_off)}, "
          f"n_p0 = {r6(n_p0)}, Yp(0.16) = {sum(solve(0.16)[:2]):.4f}, Yp(0.64) = {sum(solve(N_MAX)[:2]):.4f}")

with open("_data/beta_eq.json", "w") as f:
    json.dump(out, f, separators=(",", ":"))
