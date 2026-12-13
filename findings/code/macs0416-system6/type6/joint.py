"""Joint test of HST and JWST difference fluxes. No post-January data used."""

import supernova as s
from supernova import np, pd, Pool
from astropy.time import Time

interval = Time("2026-01-10T04:00:00").mjd - 60920.825
obs = pd.read_csv("sep140.csv").query('name=="visit"')
models = pd.read_csv("../lens6/predictions.csv").query(
    '(mode=="fixed" and source=="ABmean") or (mode=="solved" and source=="AB_lsq")'
)
lens = [(p.model + "-" + p.mode, p.BA_days, p.ratio_AB, abs(p.muB)) for p in models.itertuples()]
lens += [("CANUCS-A", 53.47, s.ratio, s.muB), ("CANUCS-pair", 74.40, s.ratio, s.muB)]


def measurements(cfg, ap=0.15, floor=0.12):
    y, e = cfg
    h = obs[obs.radius == ap].sort_values("image")
    return np.r_[y, h.nJy], np.r_[e, np.hypot(h.scatter_nJy, floor * h.nJy)]


configs = [(mode, *measurements(cfg)) for mode, cfg, _ in list(s.configurations())[:8]]
configs += [("hst" + str(r), *measurements(s.data(), r)) for r in [0.26, 0.39]]
configs += [("sys" + str(v), *measurements(s.data(floor=v), floor=v)) for v in [0.12, 0.20]]
configs += [("omit" + b, *measurements(s.data())) for b in s.bands]
yy = np.array([c[1] for c in configs])
error = np.array([c[2] for c in configs])
weight = 1 / error**2
for j in range(4):
    weight[-4 + j, [j, j + 4]] = 0


def fit(task):
    k, shape, scan = task
    ph, ls, version, peak = s.tabulate(k, shape)
    if not np.isfinite(ls).all():
        return []

    def sample(x):
        i = np.clip((x - ph[0]) * 2, 0, len(ph) - 1)
        j = np.minimum(i.astype(int), len(ph) - 2)
        a = (i - j)[:, None, None]
        return np.where((x < ph[0])[:, None, None], 0.0, (1 - a) * ls[j] + a * ls[j + 1])

    settings = (
        lens
        if not scan
        else [("grid", dt, r, s.muB) for dt in range(25, 116, 5) for r in [1.0, 1.25, 1.5, 1.75, 2.0, 2.25]]
    )
    w = weight[:1] if scan else weight
    y = yy[: len(w)]
    out = []
    for label, dt, r, mb in settings:
        shift = dt / (1 + s.z)
        gap = interval / (1 + s.z)
        b = ph[(ph + shift <= ph[-1]) & (ph + shift - gap >= ph[0])]
        if not len(b):
            continue
        a = b + shift
        flux = np.concatenate(
            [
                sample(a)[:, :, :4] * r,
                sample(b)[:, :, :4],
                sample(a - gap)[:, :, 4:] * r,
                sample(b - gap)[:, :, 4:],
            ],
            axis=-1,
        ).reshape(-1, 10)
        keep = np.all(flux[:, :9] > 0, axis=1) & (flux[:, 9] >= 0)
        if not keep.any():
            continue
        xy = flux @ (y * w).T
        xx = flux**2 @ w.T
        score = (w * y**2).sum(1) - xy**2 / np.maximum(xx, 1.0e-100)
        score[~keep] = np.inf
        for i, ix in enumerate(np.argmin(score, axis=0)):
            fac = xy[ix, i] / xx[ix, i]
            p = b[ix // len(s.avgrid)]
            av = s.avgrid[ix % len(s.avgrid)]
            pred = flux[ix] * fac
            res = (pred - y[i]) / error[i]
            idx = w[i] > 0
            assert np.isclose(score[ix, i], res[idx] @ res[idx], atol=1.0e-5)
            out.append(
                [
                    configs[i][0],
                    s.types[k],
                    k,
                    version,
                    shape,
                    label,
                    dt,
                    r,
                    mb,
                    p + shift,
                    p,
                    p + shift - gap,
                    p - gap,
                    ph[0],
                    av,
                    -18 - 2.5 * np.log10(fac * s.muB / mb),
                    score[ix, i],
                    res[~idx] @ res[~idx],
                    np.max(abs(res)),
                    *pred,
                ]
            )
    return out


if __name__ == "__main__":
    scan = "scan" in s.sys.argv
    s.bands.append("f140w")
    tasks = [
        (k, shape, scan)
        for k, shape in s.templates()
        if s.sn.get_source(k).maxwave() * (1 + s.z) >= s.sn.get_bandpass("f444w").maxwave()
    ]
    print("interval", interval, "shapes", len(tasks), "flux", yy[0], "error", error[0], flush=True)
    with Pool(5) as pool:
        result = pool.map(fit, tasks)
    d = pd.DataFrame(
        sum(result, []),
        columns="mode family model version shape lens delay ratio muB phaseA phaseB SeptA SeptB min_phase Av MB chi2 heldout_chi2 max_residual".split()
        + s.names
        + ["H_A", "H_B"],
    )
    d = d.sort_values("chi2")
    d.to_csv("jointscan.csv" if scan else "joint.csv", index=False)
    m = d.query('mode=="i2d-base"')
    print(m.drop_duplicates("model").head(12).round(2).to_string(index=False))
    if not scan:
        print(m.drop_duplicates("lens").iloc[:, :17].round(2).to_string(index=False))
        print(d.drop_duplicates("mode").iloc[:, :18].round(2).to_string(index=False))
