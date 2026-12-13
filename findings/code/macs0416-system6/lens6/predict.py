"""MACS0416 fold pair: independent smooth models. Inputs are astrometry only."""

from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy.integrate import simpson
from scipy.ndimage import map_coordinates
from scipy.optimize import root, least_squares
from astropy import constants as const, units as u
from astropy.cosmology import FlatLambdaCDM
from astropy.io import fits

cos = FlatLambdaCDM(70, 0.3)
zl, zs = 0.396, 1.895


def ratio(z):
    return 1 - (cos.comoving_distance(zl) / cos.comoving_distance(z)).value


f = ratio(zs)
tau = ((1 + zl) * cos.angular_diameter_distance(zl) / const.c / f).to_value(u.day) * u.arcsec.to(u.rad) ** 2
ref = np.array([64.038142, -24.067472])
rd = np.array([[64.041575, -24.062004], [64.042959, -24.062861], [64.047654, -24.068904]])


def sky(coords):
    dra, ddec = (coords - ref).T
    return 3600 * (-dra * np.cos(np.deg2rad(ref[1])) + 1j * ddec)


def cat(path):
    return pd.read_csv(path, sep=r"\s+", header=None, comment="#", index_col=0)[[1, 2]]


# HST and JWST catalogs have different origins. Match 4 knot triplets, not transient fluxes.
new = sky(cat("../webb/multi.txt").loc[[f"D6{k}.{i}" for k in "abcd" for i in "123"]].values)
old = sky(cat("arcs.cat").loc[[f"5.{k}{i}" for k in "2345" for i in "cba"]].values)
shift = np.median((old - new).real) + 1j * np.median((old - new).imag)
pos = sky(rd) + shift


def analytic(path):
    # Lenstool profiles 81, using the complex PIEMD gradient in the Lenstool manual.
    text = Path(path).read_text()
    halos = re.findall(r"^potentiel [^\n]*\n(.*?)^\s*end", text, re.M | re.S)
    assert len(halos) == int(re.search(r"nlentille\s+(\d+)", text)[1])
    params = pd.DataFrame(
        [dict(line.split()[:2] for line in h.splitlines() if line.strip()) for h in halos]
    ).astype(float)
    assert (params.profil == 81).all() and (params.z_lens == zl).all()
    x, y, pa, a, s, sigma, e2 = (
        params[["x_centre", "y_centre", "angle_pos", "core_radius", "cut_radius", "v_disp", "ellipticite"]]
        .to_numpy()
        .T
    )
    e = e2 / (1 + np.sqrt(1 - e2**2))
    q = (1 - e) / (1 + e)
    rot = np.exp(1j * np.deg2rad(pa))
    # Lenstool 6 pi (v_disp/c)^2 Dls/Ds in arcsec.
    b = 6 * 648000 * f * (sigma / const.c.to_value(u.km / u.s)) ** 2 * s / (s - a)
    ell = e > 0

    def alpha(theta):
        z = (np.asarray(theta)[..., None] - x - 1j * y) * rot.conj()
        r2 = (z.real / (1 + e)) ** 2 + (z.imag / (1 - e)) ** 2
        w = z[..., ell]
        h = 2j * np.sqrt(e[ell])

        def grad(r):
            t = np.sqrt(r2 + r * r)
            ans = z / (t + r)
            num = q[ell] * w.real - 1j * w.imag / q[ell] + h * t[..., ell]
            ans[..., ell] = (1 - e[ell] ** 2) / h * np.log(num / (w.conj() + h * r[ell]))
            return ans

        return np.sum(rot * b * (grad(a) - grad(s)), axis=-1)

    return alpha


def derivative(alpha, theta, h=0.001):
    dx, dy = [(alpha(theta + step) - alpha(theta - step)) / (2 * h) for step in [h, 1j * h]]
    return dx, dy


def magnification(alpha, theta):
    dx, dy = derivative(alpha, theta)
    return 1 / ((1 - dx.real) * (1 - dy.imag) - dx.imag * dy.real)


def check_maps():
    header = fits.Header.fromfile("map.hdr")
    scale = 3600 * header["CDELT2"]
    with np.load("maps.npz") as maps:
        arrays = {k: v.astype(float) for k, v in maps.items()}

    def sample(k, theta):
        y = theta.imag / scale + header["CRPIX2"] - 2301
        x = theta.real / scale + header["CRPIX1"] - 1901
        return map_coordinates(arrays[k], [y, x], order=1, cval=np.nan)

    def alpha(theta):
        return f * (sample("deflect_X_arcsec", theta) + 1j * sample("deflect_Y_arcsec", theta))

    dx, dy = derivative(alpha, pos, scale)
    k, g = sample("kappa", pos), sample("gamma", pos)
    mu = lambda frac: 1 / ((1 - frac * k) ** 2 - (frac * g) ** 2)
    theory = analytic("Caminha16.par")
    print("map scale, k, g", scale, k, g)
    print(
        "derivative k,g",
        0.5 * (dx.real + dy.imag) / f,
        0.5 * np.hypot(dx.real - dy.imag, dx.imag + dy.real) / f,
    )
    print("z2 map vs computed", sample("magnification_z2", pos), mu(ratio(2)))
    print("map defl, analytical", alpha(pos), theory(pos))
    print("map mu, analytical", mu(f), magnification(theory, pos))
    z2 = abs(magnification(lambda t: theory(t) * ratio(2) / f, pos))
    print("analytical abs(mu) at z2", z2)
    np.testing.assert_allclose(z2, sample("magnification_z2", pos), rtol=0.001)
    np.testing.assert_allclose(alpha(pos), theory(pos), atol=0.002)
    for method in [alpha, theory]:
        print("map vs analytical BA, CA (AB source)", delays(method, pos, (pos - method(pos))[:2].mean()))


def integral(alpha, p, q, n=513):
    t = np.linspace(0, 1, n)
    d = q - p
    return simpson((alpha(p + t * d) * d.conjugate()).real, x=t)


def delays(alpha, theta, beta):
    a, b, c = theta
    pot = np.array([integral(alpha, a, p) for p in (b, c)])
    return tau * ((abs(theta[1:] - beta) ** 2 - abs(a - beta) ** 2) / 2 - pot)


def stationary(alpha, theta, beta):
    def equation(v):
        point = v.view(complex)
        return (point - alpha(point) - beta).view(float)

    sol = root(equation, theta.view(float), tol=1e-10)
    assert sol.success and np.max(abs(sol.fun)) < 1e-7
    return sol.x.view(complex)


def run_model(name, alpha, theta):
    b = theta - alpha(theta)
    ab = b[:2].mean()
    dt = delays(alpha, theta, ab)
    # A conservative gradient field must give the same potential along A->C and A->B->C.
    loop = tau * sum(integral(alpha, p, q, 1025) for p, q in zip(theta, np.roll(theta, -1)))
    assert abs(loop) < 0.01
    dx, dy = derivative(alpha, theta)
    assert np.max(abs(dx.imag - dy.real)) < 1e-5
    print(name, "trace of inverse magnification matrix", 2 - dx.real - dy.imag, "loop days", loop)

    # Equal-weight least squares on A/B astrometry alone; C is not a transient detection.
    def residual(v):
        return (stationary(alpha, theta, v[0] + 1j * v[1]) - theta)[:2].view(float)

    fit = least_squares(residual, [ab.real, ab.imag])
    assert fit.success
    for key, beta in [
        ("ABmean", ab),
        ("A", b[0]),
        ("B", b[1]),
        ("ABCmean", b.mean()),
        ("AB_lsq", complex(*fit.x)),
    ]:
        for mode in ["fixed", "solved"]:
            if mode == "fixed":
                p = theta
                d = dt - tau * ((beta - ab).conjugate() * (theta[1:] - theta[0])).real
            else:
                p = stationary(alpha, theta, beta)
                d = delays(alpha, p, beta)
            mu = magnification(alpha, p)
            assert tuple(np.sign(mu)) == (1, -1, 1)
            yield [
                name,
                mode,
                key,
                abs(b[1] - b[0]),
                abs(b[2] - b[0]),
                *abs(p - theta),
                *mu,
                abs(mu[0] / mu[1]),
                *d,
                d[0] / (1 + zs),
                d[1] / 365.25,
            ]


if __name__ == "__main__":
    print(
        "ratio and days/arcsec²", f, tau, "shift W+iN, scatter", shift, np.std(old - new), "positions", pos
    )
    print("d delay/d beta, days/arcsec", tau * abs(pos[1:] - pos[0]))
    check_maps()
    results = []
    controls = []
    for name in [
        "Caminha16.par",
        "Bergamini19.par",
        "Bergamini20.par",
        "Bergamini22.par",
        "../webb/best.txt",
    ]:
        alpha = analytic(name)
        theta = pos if "webb" not in name else sky(rd) - sky(np.array([64.038217, -24.067501]))
        label = "CANUCS_control" if "webb" in name else Path(name).stem
        results.extend(run_model(label, alpha, theta))
        if "webb" not in name:
            for key, t in [("registered", theta), ("unregistered", sky(rd)), ("knot5.4", old[6:9])]:
                beta = t - alpha(t)
                mu = magnification(alpha, t)
                ba, ca = delays(alpha, t, beta[:2].mean())
                controls.append(
                    [
                        label,
                        key,
                        abs(beta[0] - beta[1]),
                        abs(mu[0] / mu[1]),
                        ba,
                        ca,
                        delays(alpha, t, beta[[0, 2]].mean())[1],
                    ]
                )
    table = pd.DataFrame(
        results,
        columns="model mode source dbAB dbAC shiftA shiftB shiftC muA muB muC ratio_AB BA_days CA_days BA_rest_days CA_years".split(),
    )
    table.to_csv("predictions.csv", index=False)
    print(table[table.source.isin(["ABmean", "AB_lsq"])].round(3).to_string(index=False))
    pd.DataFrame(
        controls, columns="model position dbAB ratio_AB BA_days CA_days CA_days_ACmean".split()
    ).to_csv("controls.csv", index=False)
