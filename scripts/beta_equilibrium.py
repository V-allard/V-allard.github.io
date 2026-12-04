"""Composition of cold npe(mu) matter in beta equilibrium for Skyrme functionals
without an analytical fit of the proton fraction (SLy4, LNS).

Port of the Mathematica notebook "Script EoS_Entrainement (Mai 2023)" by V. Allard:
- nucleons: standard Skyrme energy per nucleon e(n, eta) (t0..t3, x0..x3, alpha);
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

FUNCTIONALS = {
    # Chabanat et al., Nucl. Phys. A 635, 231 (1998)
    "SLy4": dict(t0=-2488.91, t1=486.82, t2=-546.39, t3=13777.0, alpha=1 / 6,
                 x0=0.834, x1=-0.344, x2=-1.0, x3=1.354, ncc=0.080),
    # Cao, Lombardo, Shen & Van Giai, Phys. Rev. C 73, 014313 (2006)
    "LNS": dict(t0=-2484.97, t1=266.735, t2=-337.135, t3=14588.2, alpha=0.16667,
                x0=0.06277, x1=0.65845, x2=-0.95382, x3=-0.03413, ncc=0.077),
}
N_MAX = 4 * 0.16      # plotted range: n_cc .. 4 n0
N_GRID = 260


def skyrme(p):
    t0, t1, t2, t3, a, x0, x1, x2, x3 = (p[k] for k in "t0 t1 t2 t3 alpha x0 x1 x2 x3".split())
    c0t = 3 * t1 / 16 + t2 / 4 * (5 / 4 + x2)
    c1t = -t1 / 8 * (0.5 + x1) + t2 / 8 * (0.5 + x2)

    def e(n, eta):   # energy per nucleon without rest mass, MeV
        f0 = 0.5 * ((1 + eta) ** (5 / 3) + (1 - eta) ** (5 / 3))
        fk = 0.5 * (efn / efs * (1 + eta) ** (5 / 3) + efp / efs * (1 - eta) ** (5 / 3))
        ft = 0.5 * ((1 + eta) ** (5 / 3) - (1 - eta) ** (5 / 3))
        c0r = 3 / 8 * t0 + 3 / 48 * t3 * n**a
        c1r = -0.25 * t0 * (0.5 + x0) - t3 / 24 * (0.5 + x3) * n**a
        return (0.6 * efs * C53 * n ** (2 / 3) * fk + (c0r + c1r * eta**2) * n
                + 0.6 * (c0t * f0 + c1t * eta * ft) * C53 * n ** (5 / 3))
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
        n = nn + npp; eta = (nn - npp) / n; h = 1e-7
        p_over_n = n * (e(n * (1 + h), eta) - e(n * (1 - h), eta)) / (2 * h)
        de = (e(n, eta + h) - e(n, eta - h)) / (2 * h)
        base = e(n, eta) + p_over_n
        return mn + base + 2 * npp / n * de, mp + base - 2 * nn / n * de

    def solve(nb):
        def residual(npp):
            mun, mup = mun_mup(nb - npp, npp); mue = mun - mup
            ne = lepton_density(mue, me, lam_e); nmu = lepton_density(mue, mmu, lam_mu)
            return npp - ne - nmu, ne, nmu, mue
        npp = brentq(lambda y: residual(y)[0], 1e-4 * nb, 0.5 * nb, xtol=1e-15)
        _, ne, nmu, mue = residual(npp)
        return ne / nb, nmu / nb, mue
    return solve


out = {}
for name, p in FUNCTIONALS.items():
    solve = make_solver(skyrme(p))
    n_mu = brentq(lambda nb: solve(nb)[2] - mmu, p["ncc"], N_MAX, xtol=1e-10)
    grid = np.linspace(p["ncc"], N_MAX, N_GRID)
    rows = [solve(nb) for nb in grid]
    out[name] = {"ncc": p["ncc"], "nmu": round(n_mu, 6), "dn": round(grid[1] - grid[0], 10),
                 "ye": [round(r[0], 7) for r in rows], "ymu": [round(r[1], 7) for r in rows]}
    print(f"{name}: n_mu = {n_mu:.4f} fm^-3, Yp(0.16) = {sum(solve(0.16)[:2]):.4f}")

with open("_data/beta_eq.json", "w") as f:
    json.dump(out, f, separators=(",", ":"))
