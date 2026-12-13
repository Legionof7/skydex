"""Equilibrium of exposed grains receiving just the modeled thermal flare, no hidden EUV."""

from echo import grains
import numpy as np
import pandas as pd
from astropy.constants import sigma_sb
from astropy import units as u
from scipy.optimize import brentq

L = 3.33468623e43  # erg/s
pc = u.pc.to(u.cm)


def mean(T, w, Q):
    x = 14387.76877 / (w * T)
    wt = x**4 / np.expm1(np.minimum(x, 700.0))
    norm = np.trapezoid(wt, np.log(w))
    assert np.isclose(norm, np.pi**4 / 15, rtol=1.0e-4)
    return np.trapezoid(wt * Q, np.log(w)) / norm


def eq(w, Q, evap):
    q = mean(17000, w, Q)

    def power(T):
        return 16 * np.pi * sigma_sb.cgs.value * T**4 * mean(T, w, Q) * pc**2 / q

    # Below 120 K, the grain tables' 1 mm cutoff misses >1e-4 of the Planck integral.
    return np.sqrt(L / power(evap)), brentq(lambda T: power(T) / L - 1, 120, evap), power(evap)


rows = []
for kind, r, lam, absorb, _ in grains():
    # Restrict the reported equilibrium example to grains >=0.01 um; no stochastic heating.
    if r < 0.01:
        continue
    w = np.geomspace(lam.min(), lam.max(), 5000)
    Q = np.interp(w, lam, absorb)
    for evap in [1500, 1800, 2000] if kind == "Gra" else [1200, 1500]:
        rows.append([kind, r, evap, *eq(w, Q, evap)])
gray = eq(w, np.ones_like(w), 1500)
np.testing.assert_allclose(gray[1], (L / (16 * np.pi * pc**2 * sigma_sb.cgs.value)) ** 0.25)
df = pd.DataFrame(rows, columns="grain radius_um assumed_sub_K eq_radius_pc T_1pc_K L_to_heat_1pc".split())
df.to_csv("survival.csv", index=False)
print("Gray limit: radius at 1500 K (pc), temperature at 1 pc (K), luminosity to reach 1500 K there", gray)
print(
    df.groupby(["grain", "assumed_sub_K"])
    .agg({"eq_radius_pc": ["min", "max"], "T_1pc_K": ["min", "max"], "L_to_heat_1pc": "min"})
    .to_string()
)
