"""Two lines of sight, one SN at two phases. No probability or fitted redshift."""

import sys
import numpy as np
import pandas as pd
import sncosmo as sn
import extinction
from astropy.cosmology import FlatLambdaCDM
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

z = 1.895
cos = FlatLambdaCDM(70, 0.3)
dm = cos.distmod(z).value
muB = 5.62972
ratio = 8.47286 / muB
bands = ["f150w", "f210m", "f300m", "f444w"]
names = [x + b[1:4] for x in "AB" for b in bands]
avgrid = np.arange(0, 3.001, 0.05)
mw = 0.0349
types = {a["name"]: a["type"] for a in sn.models._SOURCES.get_loaders_metadata()}


def templates():
    for key in types:
        if key.startswith(("snana-", "nugent-")) or key in ["hsiao", "salt3-nir"]:
            if sn.get_source(key).maxwave() * (1 + z) < sn.get_bandpass(bands[-1]).maxwave():
                continue
            for shape in {"hsiao": [0.8, 0.9, 1.0, 1.1, 1.2], "salt3-nir": [-2.0, -1.0, 0.0, 1.0, 2.0]}.get(
                key, [1.0]
            ):
                yield (key, shape)


def family(k):
    if k == "nugent-sn91bg":
        return "91bg"
    if types[k] == "SN Ia":
        return "Ia"
    if types[k] in ["SN Ic", "SN Ib", "SN Ib/c"]:
        return "Ib/c"
    return "II"


@lru_cache(None)
def bp(b, step=25):
    filt = sn.get_bandpass(b)
    edges = np.linspace(
        filt.minwave(), filt.maxwave(), int(np.ceil((filt.maxwave() - filt.minwave()) / step)) + 1
    )
    w = (edges[1:] + edges[:-1]) / 2
    wt = filt(w) / w
    wt /= wt.sum()
    return w, wt, 10 ** (-0.4 * extinction.ccm89(w, 3.1 * mw, 3.1))


def data(prod="i2d", method="base", floor=0.07):
    d = pd.read_csv("phot.csv").query("product==@prod and method==@method").sort_values(["image", "band"])
    y = d.flux.to_numpy()
    err = np.hypot(np.maximum(d.noise, d.all_noise).to_numpy(), floor * y)
    return y, err


@lru_cache(None)
def tabulate(k, shape):
    s = sn.get_source(k)
    stretch = shape if k == "hsiao" else 1.0
    if k == "salt3-nir":
        s.set(x1=shape, c=0.0)
    peak = s.peakphase("bessellb", sampling=0.25)
    ph = (
        np.arange(
            np.ceil((s.minphase() - peak) * stretch * 2),
            np.floor(min(150, (s.maxphase() - peak) * stretch) * 2) + 1,
        )
        * 0.5
    )
    # Model with rest B peak of -18 AB apparent through image B, then profile normalization.
    m0 = s.peakmag("bessellb", "ab", sampling=0.25)
    fac = 10 ** (-0.4 * (-18 + dm - m0)) * muB / (1 + z)
    calc = []
    for b in bands:
        w, wt, milky = bp(b)
        dust = 10 ** (-0.4 * avgrid[:, None] * extinction.ccm89(w / (1 + z), 1.0, 3.1))
        f = s.flux(ph / stretch + peak, w / (1 + z)) * fac * w**2 / 2.99792458e18 * 1e32
        calc.append((f * (wt * milky)) @ dust.T)
    return ph, np.stack(calc, axis=2), s.version, peak


def configurations():
    for prod in ["i2d", "cal"]:
        for method in ["base", "core", "wide", "far"]:
            yield prod + "-" + method, data(prod, method), np.ones(8, bool)
    for e in [0.0, 0.12, 0.20]:
        yield "floor" + str(e), data(floor=e), np.ones(8, bool)
    for i, b in enumerate(bands):
        yield "omit" + b, data(), np.arange(8) % 4 != i
    yield "Aonly", data(), np.arange(8) < 4
    yield "Bonly", data(), np.arange(8) >= 4


def fit(task):
    k, shape, settings, mode = task
    ph, ls, version, peak = tabulate(k, shape)
    if not np.isfinite(ls).all():
        print("nonfinite", k, flush=True)
        return []
    configs = list(configurations())
    out = []
    if mode == "scan":
        configs = configs[:1]
    yy = np.array([p[1][0] for p in configs])
    err = np.array([p[1][1] for p in configs])
    w = np.array([p[2] for p in configs]) / err**2
    for dt, r in settings:
        # dt is arrival time B minus A. At one telescope date A sees the later stage for dt>0.
        shift = dt / (1 + z)
        valid = (ph + shift >= ph[0]) & (ph + shift <= ph[-1])
        bb = np.where(valid)[0]
        xx = np.clip(bb + shift * 2, 0, len(ph) - 1)
        jj = np.minimum(xx.astype(int), len(ph) - 2)
        f = (xx - jj)[:, None, None]
        flux = np.concatenate([((1 - f) * ls[jj] + f * ls[jj + 1]) * r, ls[bb]], axis=-1).reshape(-1, 8)
        keep = np.all(flux > 0, axis=1)
        if not keep.any():
            continue
        xy = flux @ (yy * w).T
        xx = flux**2 @ w.T
        score = (w * yy**2).sum(1) - xy**2 / np.maximum(xx, 1.0e-100)
        score[~keep] = np.inf
        for i, ix in enumerate(np.argmin(score, axis=0)):
            fac = xy[ix, i] / xx[ix, i]
            p = ph[bb[ix // len(avgrid)]]
            av = avgrid[ix % len(avgrid)]
            pred = flux[ix] * fac
            res = (pred - yy[i]) / err[i]
            idx = configs[i][2]
            assert np.isclose(score[ix, i], res[idx] @ res[idx], atol=1.0e-5)
            out.append(
                [
                    configs[i][0],
                    family(k),
                    k,
                    version,
                    shape,
                    dt,
                    r,
                    p + shift,
                    p,
                    av,
                    -18 - 2.5 * np.log10(fac),
                    score[ix, i],
                    res[~idx] @ res[~idx],
                    np.max(abs(res)),
                    *pred,
                ]
            )
    return out


def run(mode, settings):
    with Pool(6) as pool:
        results = pool.map(fit, [(k, x, settings, mode) for k, x in templates()])
    d = pd.DataFrame(
        sum(results, []),
        columns="mode family model version shape delay ratio phaseA phaseB Av MB chi2 test_chi2 max_residual".split()
        + names,
    )
    d = d.sort_values("chi2")
    d.to_csv(mode + ".csv", index=False)
    a = d.query('mode=="i2d-base"')
    print("Models", len(a.model.unique()), "shapes", a[["model", "shape"]].drop_duplicates().shape[0])
    print(
        a.groupby(["family", "delay"] if mode == "main" else ["family"])
        .head(2)
        .round(2)
        .to_string(index=False)
    )
    if mode == "main":
        cv = d[d["mode"].str.startswith("omit")].groupby(["family", "mode", "delay"]).head(1)
        print("holdout chi2", cv.groupby(["family", "delay"]).test_chi2.sum().round(1))
        print(
            "other apertures",
            d[d["mode"].str.contains("-")]
            .pivot_table(index=["mode", "delay"], columns="family", values="chi2", aggfunc="min")
            .round(2),
        )
        print(d.query('mode=="i2d-base"').drop_duplicates("model").head(10).round(2).to_string(index=False))


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "main":
        run(mode, [(53.47, ratio), (74.40, ratio)])
    if mode == "scan":
        run(mode, [(dt, rr) for dt in np.arange(-100, 121, 5) for rr in (1.0, 1.25, ratio, 1.8, 2.1)])
    if mode == "external":
        run(mode, [(float(d), float(r)) for d, r in zip(sys.argv[2::2], sys.argv[3::2])])
