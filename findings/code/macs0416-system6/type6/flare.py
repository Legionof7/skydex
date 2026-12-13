"""Stress-test simple AGN/TDE explanations, including a counterexample with extra freedom.
These are tests of individual assumptions, not population odds or a taxonomy.
"""

import joint as j
from supernova import *
from scipy.optimize import least_squares
from astropy import constants as con
from astropy.time import Time

filters = bands + ["f140w"]
h, c, k, stefan = [a.cgs.value for a in [con.h, con.c, con.k_B, con.sigma_sb]]
dist = cos.luminosity_distance(z).to_value("cm")
gap = j.interval / (1 + z)
future = np.array(
    [(Time(d).mjd - Time("2026-01-10T04:00:00").mjd) / (1 + z) for d in ["2026-07-06", "2026-08-12"]]
)
screen = {
    "ccm": (extinction.ccm89, 3.1),
    "ccm2": (extinction.ccm89, 2.0),
    "ccm5": (extinction.ccm89, 5.0),
    "f99": (extinction.fitzpatrick99, 3.1),
    "calz": (extinction.calzetti00, 4.05),
}


def system(step):
    curves = [bp(b, step) for b in filters]
    wave = np.concatenate([q[0] for q in curves])
    weights = np.concatenate([q[1] * q[2] for q in curves])
    idx = np.cumsum([0] + [len(q[0]) for q in curves])
    nu = c * (1 + z) * 1.0e8 / wave
    dust = {name: -0.4 * np.log(10) * law(wave / (1 + z), 1.0, rv) for name, (law, rv) in screen.items()}
    scal = 1.0e76 * (1 + z) / (4 * np.pi * dist**2) * np.pi / stefan * 2 * h * nu**3 / c**2 * weights

    def spec(temp, av, law, mode="bb", allbands=False):
        # L_bol=1e44 erg/s or f_nu=1 nJy before lensing and extinction at 3e14 Hz.
        x = np.asarray(temp)[:, None]
        if mode == "bb":
            s = scal / (x**4 * np.expm1((h / k * nu) / x))
        else:
            s = weights * (nu / 3.0e14) ** x
        return np.add.reduceat(s * np.exp(np.asarray(av)[..., None] * dust[law]), idx[:-1], axis=1)[
            :, : 5 if allbands else 4
        ]

    return spec


spec = system(80)
exact = system(10)


def fullconfig():
    cfg = list(j.configs[:12])
    yy = j.yy[0].copy()
    er = j.error[0].copy()
    extra = pd.read_csv("../webb/medium6.csv").query('test=="Jan26-extra"')
    for ob, band in [(21, 1), (18, 2), (3, 1)]:
        q = extra[extra.obs == ob].sort_values("site")
        u = yy.copy()
        v = er.copy()
        u[[band, band + 4]] = q.change_njy
        v[[band, band + 4]] = np.hypot(q.scatter_njy, 0.07 * q.change_njy)
        cfg.append((f"alt{ob}", u, v))
    return cfg


def profile(y, e, model):
    return ((y * model / e**2).sum(-1) / (model / e * model / e).sum(-1))[..., None] * model


def spectral(args):
    name, y, e, law = args
    y = y[:8].reshape(2, 4)
    e = e[:8].reshape(2, 4)
    out = []
    for label, bounds, ini in [
        ("disk", (-1, 1 / 3), [0.0, 0.2, 1.0]),
        ("slope", (-4, 2), [0.5, 1.0, 2.0]),
        ("cool", (2000, 100000), [4900.0, 6400.0, 0.1]),
        ("hot", (15000, 50000), [16000.0, 30000.0, 2.0]),
        ("warm", (10000, 100000), [10500.0, 35000.0, 2.0]),
        ("separate_dust", (15000, 50000), [16000.0, 30000.0, 2.8, 2.0]),
    ]:
        mode = "pl" if label in ("disk", "slope") else "bb"

        def flux(p, func=spec):
            return profile(y, e, func(p[:2], p[2:], law, mode))

        def diff(p):
            return ((flux(p) - y) / e).ravel()

        lo, hi = bounds
        fit = least_squares(
            diff,
            ini,
            bounds=([lo, lo] + [0.0] * (len(ini) - 2), [hi, hi] + [6.0] * (len(ini) - 2)),
            x_scale="jac",
        )
        assert fit.success
        pred = flux(fit.x, exact)
        assert np.max(abs(pred - flux(fit.x)) / e) < 0.03
        out.append(
            [
                name,
                label,
                law,
                *fit.x[:2],
                fit.x[2],
                fit.x[-1],
                np.sum(((pred - y) / e) ** 2),
                *pred.ravel(),
            ]
        )
    return out


def tde_model(p, ln, law, func=spec, late=False):
    _, dt, ratio, mu = ln
    shift = dt / (1 + z)
    # Rest day zero is the phase sampled at A in January. Temperature at peak, then linear.
    T, av, tpk, sig, t0, dT = p
    time = np.array([0.0, -shift, -gap, -gap - shift, *[a for t in future for a in (t, t - shift)]])[
        : 8 if late else 4
    ]
    t = time - tpk
    L = np.exp(-0.5 * (np.minimum(t, 0) / sig) ** 2) * (1 + np.maximum(t, 0) / t0) ** (-5 / 3)
    temp = np.clip(T + np.maximum(t, 0) * dT, 10000, 100000)
    lens = np.tile([ratio * mu, mu], len(t) // 2)
    f = func(temp, av, law, allbands=True) * (L * lens)[:, None]
    return np.r_[f[:2, :4].ravel(), f[2:, 4]], temp


def timefit(args):
    name, y, e, ln, law, evolve = args

    def unpack(p):
        return p if evolve else np.r_[p, 0.0]

    def res(p):
        m, _ = tde_model(unpack(p), ln, law)
        return (profile(y, e, m) - y) / e

    def fit(seed):
        n = 5 + int(evolve)
        return least_squares(
            res,
            seed[:n],
            bounds=(
                [10000.0, 0.0, -85, 1.0, 1.0, -200.0][:n],
                [100000.0, 6.0, 25, 32.0, 1000.0, 200.0][:n],
            ),
            x_scale=[15000, 2, 20, 12, 50, 150][:n],
            max_nfev=450,
        )

    tries = [
        fit(init)
        for init in [
            [14000, 2.2, -40, 10, 70, -120],
            [25000, 2.8, -30, 18, 40, -195],
            [11500, 2.0, -46, 8, 50, 50],
            [14000, 2.1, -17, 18, 30, -160],
        ]
    ]
    best = min((q for q in tries if q.success), key=lambda x: x.cost)
    p = unpack(best.x)
    m, temp = tde_model(p, ln, law, exact, True)
    amp = (m[:10] * y / e**2).sum() / (m[:10] ** 2 / e**2).sum()
    pred = m * amp
    assert np.max(abs((pred[:10] - y) / e - res(best.x))) < 0.04
    return [
        name,
        ln[0],
        law,
        evolve,
        *p,
        np.log10(amp) + 44,
        *temp[:2],
        np.sum(((pred[:10] - y) / e) ** 2),
        *pred,
    ]


if __name__ == "__main__":
    for law in screen:
        # Max color change from cooling 50,000 to 15,000 K under the same screen.
        both = []
        for av in np.arange(0, 6.01, 0.05):
            a = exact([15000, 50000], av, law)
            both.append(-2.5 * np.log10(a[0, 0] * a[1, 3] / (a[0, 3] * a[1, 0])))
        print("color at Av 0 and max", law, both[0], max(both))
    cfg = fullconfig()
    with Pool(5) as pool:
        rows = pool.map(spectral, [(*v, law) for v in cfg for law in screen])
        df = pd.DataFrame(
            sum(rows, []), columns="mode type law TA_slopeA TB_slopeB AvA AvB chi2".split() + names
        ).sort_values("chi2")
        df.to_csv("flare_sed.csv", index=False)
        print(
            df.query('mode=="i2d-base"').pivot(index="type", columns="law", values="chi2").round(2),
            flush=True,
        )
        print(df.query('mode=="i2d-base" and law=="ccm"').round(2).to_string(index=False), flush=True)
        print(
            df.query('law=="ccm"').pivot(index="mode", columns="type", values="chi2").round(2), flush=True
        )
        tasks = [
            (*v, ln, law, evolve)
            for v in cfg
            for ln in j.lens
            for law in screen
            for evolve in [False, True]
            if (
                v[0] == "i2d-base"
                or (law == "ccm" and ln[0] in ["Bergamini19-fixed", "CANUCS-pair", "CANUCS_control-solved"])
            )
        ]
        rows = pool.map(timefit, tasks)
    d = pd.DataFrame(
        rows,
        columns="mode lens law evolve Tpeak Av tpeak rise decay dT logL TA TB chi2".split()
        + names
        + " H_A H_B JulyA JulyB AugA AugB".split(),
    ).sort_values("chi2")
    d.to_csv("flare_joint.csv", index=False)
    print(d.query('mode=="i2d-base"').groupby(["law", "evolve"]).head(1).round(2).to_string(index=False))
    print(
        d.query('law=="ccm"')
        .pivot_table(index="mode", columns="evolve", values="chi2", aggfunc="min")
        .round(2)
    )
