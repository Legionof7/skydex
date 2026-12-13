"""One thermal surface at z=1.895. Flux per (10^15 cm)^2 before lensing, in nJy."""

from pathlib import Path
import gzip
import numpy as np
import pandas as pd
import extinction
from astropy.cosmology import FlatLambdaCDM
from astropy import constants as ac
from astropy.time import Time

z = 1.895
day = 86400.0
AU = ac.au.cgs.value
h, c, k, sigma, GM, msun, rsun = [
    a.cgs.value for a in (ac.h, ac.c, ac.k_B, ac.sigma_sb, ac.GM_sun, ac.M_sun, ac.R_sun)
]
dist = FlatLambdaCDM(70, 0.3).luminosity_distance(z).to_value("cm")
gap = (Time("2026-01-10T04:00:00").mjd - 60920.825) / (1 + z)
models = pd.read_csv("../lens6/predictions.csv").query(
    '(mode=="fixed" and source=="ABmean") or (mode=="solved" and source=="AB_lsq")'
)
lenses = {
    p.model + "-" + p.mode: np.array([p.BA_days / (1 + z), abs(p.muA), abs(p.muB)])
    for p in models.itertuples()
}
stress = {
    p.model: np.array([p.BA_days / (1 + z), abs(p.muA), abs(p.muB)])
    for p in pd.read_csv("../lens6/isolated.csv").query("trim_each_edge==0").itertuples()
}
for mode in ["fixed", "solved"]:
    key = "CANUCS_control-" + mode
    stress[key] = lenses.pop(key)
assert len(lenses) == 8 and all(0 < d < gap for d, a, b in lenses.values())
bands = ["f150w", "f210m", "f300m", "f444w", "f140w"]
order = np.array([0, 1, 2, 3, 0, 1, 2, 3, 4, 4])
epoch = np.repeat([0, 1, 2, 3], [4, 4, 1, 1])
labels = ["A150", "A210", "A300", "A444", "B150", "B210", "B300", "B444", "H_A", "H_B"]


def schedule(lens):
    dt, ma, mb = lens
    return np.array([0, -dt, -gap, -gap - dt]), np.array([ma, mb, ma, mb])


ref = (
    pd.read_csv("../type6/forecast.csv")
    .dropna(subset=["measured_njy"])
    .iloc[[2, 3, 4, 5, 6, 7, 8, 9, 0, 1]]
)
assert list(ref.band) == [bands[i] for i in order]
y = ref.measured_njy.to_numpy()
e = ref.error_njy.to_numpy()
configs = {}
for (pr, ap), g in pd.read_csv("../type6/phot.csv").groupby(["product", "method"]):
    g = g.sort_values(["image", "band"])
    v = g.flux.to_numpy()
    s = np.maximum(g.noise, g.all_noise).to_numpy()
    configs[pr + "-" + ap] = (np.r_[v, y[8:]], np.r_[np.hypot(s, 0.07 * v), e[8:]])
np.testing.assert_allclose(configs["i2d-base"], [y, e])
for extra in pd.read_csv("../webb/medium6.csv").query('test=="Jan26-extra"').groupby("obs"):
    number, g = extra
    g = g.sort_values("site")
    a, b = y.copy(), e.copy()
    ii = np.array([0, 4]) + (1 if g.band.iloc[0] == 210 else 2)
    a[ii] = g.change_njy
    b[ii] = np.hypot(g.scatter_njy, 0.07 * g.change_njy)
    configs[f"ref{number}"] = (a, b)
for floor in [0.12, 0.20]:
    configs[f"sys{floor}"] = y, np.sqrt(e**2 + y**2 * (floor**2 - np.r_[np.full(8, 0.07), 0.12, 0.12] ** 2))


def dust_mix(w, graphite):
    # UV-compatible example from the dust exercise: dN/da proportional to a^-2.5.
    out = 0.0
    for kind, fraction in [("Gra", graphite), ("Sil", 1 - graphite)]:
        with gzip.open("../dust6/" + kind + "_81.gz", "rt") as f:
            lines = f.read().splitlines()
        a = 0.0
        v = 0.0
        for i, line in enumerate(lines):
            if "= radius(" not in line:
                continue
            r = float(line.split()[0])
            lo, up, q = 0.005, 0.2, 2.5
            if not lo * 0.99 <= r <= up * 1.01:
                continue
            lam, absorb, scatter = np.loadtxt(lines[i + 2 : i + 243], usecols=(0, 1, 2))[::-1].T
            ext = (absorb + scatter) * r ** (3 - q)
            a += np.interp(w / 1e4, lam, ext)
            v += np.interp(0.55, lam, ext)
        out += fraction * a / v
    return out


def build():
    import sncosmo as sn

    fs = [sn.get_bandpass(name) for name in bands]
    inputs = {}
    for i, f in enumerate(fs):
        w = f.wave
        t = f.trans * np.gradient(w) / w
        t /= t.sum()
        inputs[str(i)] = np.stack([w, t * 10 ** (-0.4 * extinction.ccm89(w, 0.0349 * 3.1, 3.1))])
    np.savez("filters.npz", **inputs)


if not Path("filters.npz").exists():
    build()


class Thermal:
    def __init__(self, bins=None):
        with np.load("filters.npz") as fil:
            profiles = []
            for i in range(5):
                w, t = fil[str(i)]
                if bins:
                    cuts = np.linspace(0, len(t), bins + 1, dtype=int)[:-1]
                    new = np.add.reduceat(t, cuts)
                    w = np.add.reduceat(w * t, cuts) / new
                    t = new
                profiles.append((w, t))
        self.idx = np.cumsum([0] + [len(a[0]) for a in profiles])[:-1]
        wave, wt = np.concatenate(profiles, axis=1)
        rest = wave / (1 + z)
        nu = c * 1e8 / rest
        self.energy = h * nu / k
        self.norm = np.pi * 2 * h * nu**3 / c**2 * (1 + z) * (1e15 / dist) ** 2 * 1e32 * wt
        self.tau = {
            n: -0.4 * np.log(10) * f(rest, 1.0, rv)
            for n, f, rv in [
                ("ccm2", extinction.ccm89, 2.0),
                ("ccm", extinction.ccm89, 3.1),
                ("ccm5", extinction.ccm89, 5.0),
                ("f99", extinction.fitzpatrick99, 3.1),
                ("calz", extinction.calzetti00, 4.05),
            ]
        }
        self.tau["mix"] = -0.4 * np.log(10) * dust_mix(rest, 0.25)

    def __call__(self, T, av, law):
        a = self.norm * np.exp(av * self.tau[law])
        f = a / np.expm1(self.energy / np.maximum(np.asarray(T)[..., None], 300.0))
        return np.add.reduceat(f, self.idx, axis=-1)

    def flux(self, R, T, av, law, lens):
        _, mu = schedule(lens)
        return self(T, av, law)[epoch, order] * (np.asarray(R) ** 2 * mu)[epoch]


spec = Thermal(45)
full = Thermal()
laws = list(full.tau)


def properties(dt, ra, rb, ta, tb):
    la, lb = 4 * np.pi * sigma * 1e30 * np.array([ra, rb]) ** 2 * np.array([ta, tb]) ** 4
    return dict(
        days=dt,
        RB_AU=rb * 1e15 / AU,
        RA_AU=ra * 1e15 / AU,
        growth=ra / rb,
        v_kms=(ra - rb) * 1e10 / (dt * day),
        TB=tb,
        TA=ta,
        dT_day=(ta - tb) / dt,
        LB=lb,
        LA=la,
        Lratio=la / lb,
    )


if __name__ == "__main__":
    # The old example uses assigned temperature and luminosity, with no constraint on radius.
    lens = lenses["Bergamini20-fixed"]
    t, mu = schedule(lens)
    ages = t + 38.6
    T = 17000 - 177 * np.maximum(0, ages)
    L = (
        3.33468623e43
        * np.exp(-0.5 * (np.minimum(0, ages) / 17) ** 2)
        * (1 + np.maximum(0, ages) / 19.4) ** (-5 / 3)
    )
    R = np.sqrt(L / (4 * np.pi * sigma * T**4)) / 1e15
    print("days from A-Jan", t, "temperature", T, "radii (AU)", R * 1e15 / AU)
    print(properties(lens[0], *R[:2], *T[:2]))
    f = full.flux(R, T, 1.75, "ccm2", lens)
    np.testing.assert_allclose(f, ref.dusty_flare, rtol=0.001)
    for law in laws:
        temp = np.geomspace(3500, 60000, 46)
        np.testing.assert_allclose(spec(temp, 2.2, law), full(temp, 2.2, law), rtol=0.001)
    print("Rest-frame gap", gap, "Checks passed")
