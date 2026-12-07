"""Critical temperature and critical velocity of the neutron and proton 1S0 superfluids
in neutron-star cores, for the /explore/pairing/ page.

The numbers come from V. Allard's code superfluid-NScore (private repository), which
- puts npe(mu) matter in beta equilibrium with the chosen Skyrme functional,
- solves the zero-temperature gap equation together with the particle-number equation
  (self-consistent chemical potential, energy cutoff, reference gaps of the functional),
- solves the finite-temperature gap equation at Delta = 0 for the critical temperature T_cq,
- solves the equation for the zero-temperature critical velocity V_cq^(0).
This script only runs that code on a density grid and writes the results to
_data/pairing_core.json (read by assets/js/pairing-core.js).

Usage:  NSCORE=/path/to/superfluid-NScore python3 scripts/pairing_core.py
(tqdm is not needed: a stub is installed if it is missing.)
"""
import json
import os
import sys
import types
import warnings

import numpy as np

sys.path.insert(0, os.environ.get("NSCORE", "../superfluid-NScore"))
try:
    import tqdm  # noqa: F401
except ImportError:
    sys.modules["tqdm"] = types.SimpleNamespace(tqdm=lambda it, **k: it)
warnings.filterwarnings("ignore")

import functionals as F  # noqa: E402
from beta_equilibrium import BetaEquilibrium  # noqa: E402
from eos_builder import EOSBuilder  # noqa: E402
import pairing as P  # noqa: E402


# Patch (7 Dec 2026): Pairing.Vc_Equation calls split_integral without Delta, so the window
# |x - mu| < 1e-6 E_F around the Fermi surface is left out whatever the gap. When
# Delta/E_F <~ 1e-5 this window carries a large part of the integral and V_c^(0) comes out
# too large (up to 6 V_L instead of e/2 V_L). Here the integral is split at |x - mu| = 0.01 Delta,
# as in the gap equation, and the window is added analytically (sqrt(x) ~ sqrt(mu) across it):
# 2 sqrt(mu) asinh(eps/Delta). V_c^(0)/V_L is then e/2 everywhere.
def _vc_equation(self, Vc_Vf, Delta_Ef, Mu_Ef, Cutoff_Ef):
    if Vc_Vf <= 0 or Vc_Vf >= 1:
        return np.inf
    I0 = self.split_integral(lambda x: np.sqrt(x / ((x - Mu_Ef) ** 2 + Delta_Ef ** 2)), Mu_Ef, Cutoff_Ef, Delta_Ef)
    eps = max(1e-8, 1e-2 * Delta_Ef)                 # window left out by split_integral
    I0 += 2 * np.sqrt(Mu_Ef) * np.arcsinh(eps / Delta_Ef)
    term1 = np.sqrt((1 - Vc_Vf) / (1 + Vc_Vf))
    term2 = np.sqrt((1 - Vc_Vf ** 2) / (1 + Cutoff_Ef - Vc_Vf ** 2))
    atanh_terms = 2 * np.sqrt(1 - Vc_Vf ** 2) * (2 * self.atanh_reg(term1) - self.atanh_reg(term2))
    return I0 + 2 * (1 - np.sqrt(1 + Cutoff_Ef - Vc_Vf ** 2)) - atanh_terms


_cls = next(v for v in vars(P).values() if isinstance(v, type) and hasattr(v, "Vc_Equation"))
_cls.Vc_Equation = _vc_equation

# BSk31 is not in superfluid-NScore's functionals.py: parameters from Goriely, Chamel & Pearson,
# Phys. Rev. C 93, 034337 (2016), as given by V. Allard (self-energy in the pairing, cutoff 6.5 MeV).
# Its crust-core density is the estimate used on /explore/ (thermodynamic instability criterion).
F.FUNCTIONALS.setdefault("BSk31", dict(
    t0=-0.2302011811689878e4, t1=0.7629858221780253e3, t2=1.0e-5, t3=0.1379783108260108e5,
    x0=0.6766552174633159, x1=2.658108764280795, x2=-0.4222908469908129e8, x3=0.8398187962805197,
    t4=-500.0, t5=-40.0, x4=5.0, x5=-12.0, alpha=0.2, beta=0.8333e-1, gamma=0.25,
    ncc=0.0852, self_energy=True, cutoff=6.5))
NCC_ESTIMATED = {"BSk31"}

N0 = 0.16
N_MAX = 1.3 * N0
N_GRID = 241


def run(name):
    f = F.get_functional(name)
    grid = np.linspace(f.ncc, N_MAX, N_GRID)
    eos = EOSBuilder(f, grid, pairing=True)
    t = eos.build()

    def species(q):
        tc = (t[f"Tc{q}_TF{q}"]).to_numpy()            # MeV (the column name is historical)
        vf = t[f"VF{q}"].to_numpy()                      # Fermi velocity, units of c
        vc = t[f"Vc{q}_VF{q}"].to_numpy() * vf           # V_cq^(0), units of c
        vl = t[f"VL{q}_VF{q}"].to_numpy() * vf           # exact Landau velocity min_p E_p/p, units of c
        gap = (t[f"Gap_EF{q}"] * t[f"EF{q}"]).to_numpy()  # MeV
        # density where the superfluid disappears inside the range (bisection on the gap)
        n_end = None
        on = gap > 0
        if on.any() and not on.all():
            k = int(np.argmin(on))                       # first grid point without gap
            lo, hi = grid[k - 1], grid[k]
            beta = BetaEquilibrium(f)
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                st = eos.pairing.solve(beta.solve(mid))
                if st[f"Gap_EF{q}"] > 0:
                    lo = mid
                else:
                    hi = mid
            n_end = round(0.5 * (lo + hi), 6)
        r = lambda a: [float(f"{x:.6g}") for x in a]
        return {"Tc": r(tc), "Vc": r(vc), "VL": r(vl), "VF": r(vf), "gap": r(gap), "n_end": n_end}

    return {"ncc": f.ncc, "ncc_est": name in NCC_ESTIMATED, "n_max": N_MAX, "dn": (N_MAX - f.ncc) / (N_GRID - 1),
            "self_energy": bool(f.self_energy), "cutoff": f.cutoff, "n": species("n"), "p": species("p")}


if __name__ == "__main__":
    out = {name: run(name) for name in ("BSk24", "BSk31")}
    path = os.path.join(os.path.dirname(__file__), "..", "_data", "pairing_core.json")
    with open(path, "w") as fh:
        json.dump(out, fh, separators=(",", ":"))
    for name, d in out.items():
        print(name, "ncc", d["ncc"], "Tc_n max", max(d["n"]["Tc"]), "Tc_p max", max(d["p"]["Tc"]),
              "n_end", d["n"]["n_end"], d["p"]["n_end"])
