"""Bound F210M using the two flanking fluxes, without requiring a dust mass or geometry."""

import gzip
import numpy as np
import pandas as pd
import sncosmo as sn
import extinction
from scipy.optimize import brentq


def grains():
    for kind in ["Gra", "Sil"]:
        with gzip.open(kind + "_81.gz", "rt") as f:
            lines = f.read().splitlines()
            idx = [i for i, line in enumerate(lines) if "= radius(" in line]
            assert len(idx) == 81
            for i in idx:
                radius = float(lines[i].split()[0])
                lam, absorb, scatter = np.loadtxt(lines[i + 2 : i + 243], usecols=(0, 1, 2))[::-1].T
                assert np.all(np.diff(lam) > 0)
                yield kind, radius, lam, absorb, scatter


def bands(names):
    out = []
    for name in names:
        f = sn.get_bandpass(name)
        w = f.wave
        wt = f.trans * np.gradient(w) / w
        wt /= wt.sum()
        out.append((w / 28950.0, wt * 10 ** (-0.4 * extinction.ccm89(w, 3.1 * 0.0349, 3.1))))
    return out


if __name__ == "__main__":
    curves = bands(["f150w", "f210m", "f300m", "f444w"])

    def bb(w, T):
        return w**-3 / np.expm1(14387.76877 / (T * w))

    def colors(T, beta=0.0, grain=None, law=None, av=0.0):
        def flux(w, wt):
            spec = bb(w, T) * w ** (-beta)
            if grain is not None:
                spec *= np.interp(w, *grain)
            if law is not None:
                spec *= 10 ** (-0.4 * law[0](w * 1e4, av, law[1]))
            return wt @ spec

        return np.array([flux(*c) for c in curves])

    # For non-overlapping ordered filters, hotter Planck functions increase blue/red
    # ratios at fixed absorption curve; use the hottest dust and coolest source.
    assert all(curves[i][0].max() < curves[i + 1][0].min() for i in range(3))
    hot = colors(10000)
    x = hot[1] / hot[0]
    ratios = [f[1] / f[0] for f in map(colors, np.geomspace(10000, 1e6, 60))]
    assert np.all(np.diff(ratios) < 0)
    laws = [(extinction.ccm89, r) for r in (2.0, 3.1, 5.0)] + [
        (extinction.calzetti00, 4.05),
        (extinction.fitzpatrick99, 3.1),
    ]

    def reddest(av):
        return max(f[1] / f[0] for f in [colors(10000, law=law, av=av) for law in laws])

    assert np.all(np.diff([reddest(a) for a in np.linspace(0, 3, 21)]) > 0)
    records = []
    for temp in [1500, 1800, 2000, 2100, 2200, 2500]:
        for k, r, lam, absorb, _ in grains():
            f = colors(temp, grain=(lam, absorb))
            records.append([k, r, temp, 0, *f / f[3]])
        for beta in [0.0, 1.0, 1.5, 2.0]:
            f = colors(temp, beta)
            records.append(["power", np.nan, temp, beta, *f / f[3]])
    d = pd.DataFrame(records, columns="grain size_um Tmax beta f150 f210 f300 f444".split())
    d.to_csv("grain_colors.csv", index=False)
    print("Maximum F210/F150 for the hot flare:", x, "with Av<=0.8", reddest(0.8))
    print("Maximum F210/F444 by dust temperature and opacity")
    print(d.groupby(["Tmax", "grain"]).f210.max().unstack().round(4))
    print("Most favorable grains at 2000 K")
    print(d.query("Tmax==2000").sort_values("f210", ascending=False).drop_duplicates("grain").round(4))
    # The bound deliberately counts all F150 as starlike and all F444 as dust.
    # Cross-contributions reduce F210; allowing their full sum favors an echo.
    data = pd.read_csv("../type6/phot.csv")
    rows = []
    for (prod, method, site), g in data.groupby(["product", "method", "image"]):
        g = g.sort_values("band")
        v = g.flux.to_numpy()
        noise = np.maximum(g.noise, g.all_noise).to_numpy()
        runs = [(prod + "-" + method, v, np.hypot(noise, 0.07 * v))]
        if prod == "i2d" and method == "base":
            for floor in [0.12, 0.20]:
                runs.append((f"sys{floor}", v, np.hypot(noise, floor * v)))
            for a in (
                pd.read_csv("../webb/medium6.csv")
                .query('test=="Jan26-extra" and band==210 and site==@site')
                .itertuples()
            ):
                alt = v.copy()
                alt[1] = a.change_njy
                u = noise.copy()
                u[1] = a.scatter_njy
                runs.append(("alt" + str(a.obs), alt, np.hypot(u, 0.07 * alt)))
        for mode, y, e in runs:
            for temp, s in d.groupby("Tmax"):
                for typ, q in [("grains", s.query('grain!="power"')), ("all", s)]:
                    b = q.f210.max()
                    coef = np.array([x, -1.0, 0, b])
                    ceiling = x * y[0] + b * y[3]
                    assert np.isclose(ceiling - y[1], coef @ y)
                    need = lambda av: reddest(av) * y[0] + b * y[3] - y[1]
                    rows.append(
                        [
                            mode,
                            site,
                            temp,
                            typ,
                            *y,
                            *e,
                            x,
                            b,
                            ceiling,
                            y[1] - ceiling,
                            np.linalg.norm(e * coef),
                            -coef @ y - 2 * (abs(coef) @ e),
                            -need(0.8),
                            brentq(need, 0, 6) if need(0) < 0 else 0,
                        ]
                    )
    t = pd.DataFrame(
        rows,
        columns="mode site Tmax opacity f150 f210 f300 f444 e150 e210 e300 e444 x b max210 gap noise gap2 gap08 Av_lower_central".split(),
    )
    t.to_csv("echo.csv", index=False)
    print(t.query('mode=="i2d-base" and opacity=="all" and site=="A"').round(3).to_string(index=False))
    print(
        t.query('Tmax==2000 and opacity=="all"')[
            ["mode", "site", "max210", "f210", "gap", "noise", "gap2", "gap08"]
        ]
        .round(2)
        .to_string(index=False)
    )
