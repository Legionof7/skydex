"""Test frozen Euclid fits at the times of individual Palomar frames, without fitting their normalization."""

import sys
from palomar_test import group, ctrl, mid, mad, pd, np, fits, Path, WCS, sep, hashlib
from typing38 import predict

stars = pd.read_csv("stars.csv")
stars["d"] = np.hypot((stars.ra - 267.880133574) * 0.414, stars.dec - 65.538142607) * 3600
stars = stars.nsmallest(2, "d")


def apcorr(fn, t):
    assert hashlib.sha256(fn.read_bytes()).hexdigest() == t.sha
    z, h = fits.getdata(fn, header=True)
    assert h["DBPID"] == t.pid
    x, y = WCS(h).all_world2pix(stars.ra.values, stars.dec.values, 0)
    z = np.ascontiguousarray(z, dtype=float)
    z = (z - np.nanmedian(z)) * 10 ** ((23.9 - h["MAGZP"]) / 2.5)
    assert min(x.min(), y.min(), z.shape[0] - y.max(), z.shape[1] - x.max()) > 9
    total = sep.sum_circle(z, x, y, 5.0, bkgann=(7.0, 9.0), subpix=5)[0] * 10 ** (-0.4 * h["APCOR5"])
    ap = sep.sum_circle(z, x, y, 2.0, bkgann=(4.0, 6.0), subpix=5)[0]
    yy, xx = np.mgrid[-5:6, -5:6]
    X = xx + np.rint(x)[:, None, None].astype(int)
    Y = yy + np.rint(y)[:, None, None].astype(int)
    sig = t.seeing / 2.355
    r = np.hypot(X - x[:, None, None], Y - y[:, None, None])
    dat = z[Y, X]
    p = np.exp(-0.5 * (r / sig) ** 2) / (2 * np.pi * sig**2)
    sky = np.nanmedian(np.where((r > 3.9) & (r <= 5.5), dat, np.nan), axis=(1, 2))
    gaussian = ((dat - sky[:, None, None]) * p).sum(axis=(1, 2)) / (p**2).sum(axis=(1, 2))
    return [*total, *gaussian, *ap, 10 ** (-0.4 * h["APCOR3"])]


def load(more):
    rows = []
    fs = []
    for name, arr in [("palomar", "palomar-phot"), ("extend", "extend")][: 1 + int(more)]:
        d = pd.read_csv(name + ".csv").query('status=="ok"').reset_index(drop=True)
        a = np.load(arr + ".npz")
        assert np.array_equal(a["pid"], d.pid.values)
        c = pd.DataFrame(
            [apcorr(Path("palomar") / f"{t.pid}.fits", t) for t in d.itertuples()],
            columns=["T1", "T2", "G1", "G2", "A1", "A2", "apcor"],
        )
        c["gauss"] = 0.5 * (c.T1 / c.G1 + c.T2 / c.G2)
        c["aper"] = 0.5 * (c.T1 / c.A1 + c.T2 / c.A2)
        vals = a["flux"] * c[["gauss", "apcor"]].to_numpy()[:, :, None]
        rows.append(pd.concat([d, c], axis=1))
        fs.append(vals)
    df = pd.concat(rows, ignore_index=True)
    assert df.pid.is_unique
    print(
        df.groupby("band")[["T1", "T2", "gauss", "aper", "apcor"]]
        .agg(["min", "median", "max"])
        .round(3)
        .T
    )
    return df, np.concatenate(fs)


def compute(more=True):
    df, fs = load(more)
    out = []
    bins = []
    models = pd.read_csv("nir.csv").iloc[:5]
    for k, method in enumerate(["Gaussian", "aperture"]):
        for b in ["zg", "zr"]:
            baseline = group(fs[(df.phase == "before") & (df.band == b), k])
            edges = [60485, 60495, 60505, 60513, 60522, 60532, 60545, 60555, 60565, 60585, 60630]
            for lo, hi in [*zip(edges, edges[1:]), (60505, 60545)]:
                subset = df.loc[(df.band == b) & (df.mjd >= lo) & (df.mjd < hi)].sort_values("mjd")
                n = len(subset)
                if n < 2:
                    continue
                values = fs[subset.index, k]
                w = np.array([mad(r[ctrl]) for r in values]) ** -2
                w /= w.sum()
                d = group(values) - baseline
                row = dict(
                    method=method,
                    band=b,
                    lo=lo,
                    hi=hi,
                    n=n,
                    mjd=w @ subset.mjd,
                    flux=d[mid] - np.nanmedian(d[ctrl]),
                    err=mad(d[ctrl]),
                )
                for r in models.itertuples():
                    pred = predict(r.model, subset.mjd.values - 60500, [b] * n, r)
                    row[r.model] = pred @ w
                if (lo, hi) == (60505, 60545):
                    out.append(row)
                else:
                    bins.append(row)
    df.to_csv("cal-palomar.csv", index=False)
    pd.DataFrame(out).to_csv("window.csv", index=False)
    pd.DataFrame(bins).to_csv("pal.csv", index=False)
    print(pd.DataFrame(out).round(2).to_string(index=False))
    print(pd.DataFrame(bins).query('method=="Gaussian"').round(2).to_string(index=False))


if __name__ == "__main__":
    compute("initial" not in sys.argv)
