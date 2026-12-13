"""Fixed-position test of Euclid 38 in ZTF science cutouts; no image or peak selection on target flux."""

import sep
from ztf import *

dy, dx = np.mgrid[-42:43:6, -42:43:6]
u, v = dx.ravel(), dy.ravel()
mid = len(u) // 2
ctrl = np.hypot(u, v) > 8


def mad(a):
    return 1.4826 * np.nanmedian(abs(a - np.nanmedian(a)))


def one(t):
    fn = folder / f"{t.pid}.fits"
    assert hashlib.sha256(fn.read_bytes()).hexdigest() == t.sha
    z, h = fits.getdata(fn, header=True)
    assert abs(h["OBSMJD"] - t.mjd) < 1e-4 and h["DBPID"] == t.pid
    w = WCS(h)
    x, y = w.all_world2pix(RA - u / 3600 / np.cos(np.deg2rad(DEC)), DEC + v / 3600, 0)
    z = np.ascontiguousarray(z, dtype=float)
    z = (z - np.nanmedian(z)) * 10 ** ((23.9 - h["MAGZP"]) / 2.5)
    sigma = t.seeing / 2.355
    ap, _, flags = sep.sum_circle(z, x, y, 2.0, bkgann=(4.0, 6.0), subpix=5)
    yy, xx = np.mgrid[-5:6, -5:6]
    X = xx + np.rint(x)[:, None, None].astype(int)
    Y = yy + np.rint(y)[:, None, None].astype(int)
    r = np.hypot(X - x[:, None, None], Y - y[:, None, None])
    dat = z[Y, X]
    p = np.exp(-0.5 * (r / sigma) ** 2) / (2 * np.pi * sigma**2)
    sky = np.nanmedian(np.where((r > 3.9) & (r <= 5.5), dat, np.nan), axis=(1, 2))
    flux = ((dat - sky[:, None, None]) * p).sum(axis=(1, 2)) / (p**2).sum(axis=(1, 2))
    return np.array([flux, ap])


def group(vals):
    noise = np.array([mad(r[ctrl]) for r in vals])
    wt = noise[:, None] ** -2
    center = np.nanmedian(vals, axis=0)
    clipped = np.clip(vals, center - 4.5 * noise[:, None], center + 4.5 * noise[:, None])
    return np.nansum(clipped * wt, axis=0) / (np.isfinite(clipped) * wt).sum(axis=0)


def test():
    df = pd.read_csv("palomar.csv").query('status=="ok"').reset_index(drop=True)
    assert df.pid.is_unique
    values = np.array([one(t) for t in df.itertuples()])
    np.savez_compressed("palomar-phot.npz", pid=df.pid.values, u=u, v=v, flux=values)
    results = []
    rows = []
    for k, method in enumerate(["Gaussian", "aperture"]):
        for label, ok in [
            ("all", df.pid > 0),
            ("r", df.band == "zr"),
            ("g", df.band == "zg"),
            ("825", df.field == 825),
            ("826", df.field == 826),
            ("even", df.mjd.astype(int) % 2 == 0),
            ("odd", df.mjd.astype(int) % 2 == 1),
        ]:
            parts = {}
            for phase in ["before", "bright", "late"]:
                mask = ok & (df.phase == phase)
                data = values[mask, k, :]
                if len(data) < 2:
                    continue
                parts[phase] = group(data)
                if phase == "before" or "before" not in parts:
                    continue
                d = parts[phase] - parts["before"]
                err = mad(d[ctrl])
                cen = np.nanmedian(d[ctrl])
                signal = d[mid] - cen
                results.append(
                    dict(
                        method=method,
                        subset=label,
                        when=phase,
                        n0=sum(ok & (df.phase == "before")),
                        n1=mask.sum(),
                        delta=signal,
                        scatter=err,
                        ratio=signal / err,
                        higher=sum(d[ctrl] >= d[mid]),
                        nctrl=np.isfinite(d[ctrl]).sum(),
                    )
                )
        for t, q in zip(df.itertuples(), values[:, k]):
            rows.append(
                dict(
                    pid=t.pid,
                    mjd=t.mjd,
                    phase=t.phase,
                    band=t.band,
                    method=method,
                    flux=q[mid],
                    mad=mad(q[ctrl]),
                )
            )
    pd.DataFrame(rows).to_csv("palomar-flux.csv", index=False)
    d = pd.DataFrame(results)
    d.to_csv("palomar-results.csv", index=False)
    print(d.round(3).to_string(index=False))


if __name__ == "__main__":
    test()
