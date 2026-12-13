"""Cross-check with SNCosmo's own AB integrations, held-out epochs and smooth continua."""

from typing38 import *
from scipy.optimize import minimize_scalar
from astropy.time import Time


def verify():
    table = pd.read_csv("nir.csv")
    d = data("nir")
    out = []
    assert len(table) == 60 and len(d) == 23
    for r in table.itertuples():
        k = r.model
        direct = sn.Model(
            source=k,
            effects=[sn.CCM89Dust(), sn.CCM89Dust()],
            effect_names=["host", "mw"],
            effect_frames=["rest", "obs"],
        )
        direct.set(z=r.z, t0=r.t0, mwebv=0.041)
        if k == "salt3-nir":
            direct.set(x0=r.amp, x1=r.width, c=r.color)
            t = d.mjd.values
        else:
            direct.set(amplitude=r.amp, hostebv=r.color)
            t = r.t0 + (d.mjd.values - r.t0) / r.width + direct.source.peakphase("bessellb") * (1 + r.z)
        assert t.min() >= direct.mintime() - 0.0001 and t.max() <= direct.maxtime() + 0.0001
        yy = direct.bandflux(
            d.band.map(names).to_numpy(), t.clip(direct.mintime(), direct.maxtime()), zp=23.9, zpsys="ab"
        )
        test = predict(k, d.time, d.band, r)
        assert np.allclose(yy, test, rtol=0.0001) and np.isfinite(test).all()
        out.append(
            dict(
                model=k,
                kind=r.kind,
                score=np.sqrt(np.mean(((yy - d.flux) / d.sigma) ** 2)),
                medfrac=np.median(abs(yy / d.flux - 1)),
                peak_magnitude=r.MB,
            )
        )
        if k in list(table.model[:5]) + ["nugent-sn91bg", "nugent-sn91t"]:
            d[k] = yy
    summary = pd.DataFrame(out).sort_values("score")
    print(summary.head(6))
    summary.to_csv("direct.csv", index=False)
    d.to_csv("results.csv", index=False)
    print("no redshift prior and no luminosity prior")
    late = pd.read_csv("flux.csv").query("60642<mjd<60645").copy()
    for r in table.head(5).itertuples():
        late[r.model] = predict(r.model, late.mjd - 60500, late.band, r)
        m = Template(r.model, step=5)
        z, t0, scale, c = m.params([r.z, r.t0 - 60500, r.width, r.color])
        w, wt, *_ = band("B", 5, 0.0)
        f = m.raw((np.array([r.tB, r.tB + 15 * (1 + z)]) - r.t0) / scale + m.peak, w, wt, c)
        print(
            r.model,
            "DM15",
            2.5 * np.log10(f[0] / f[1]),
            "lookback",
            Planck18.lookback_time(z),
            "tpeak B",
            Time(r.tB, format="mjd").iso,
        )
    late.to_csv("hold-nov.csv", index=False)
    print(late[["band", "obs", "flux", "hsiao", "snana-2007pg"]].round(3))
    sept = pd.read_csv("flux.csv").query("obs==4022").copy()
    for r in pd.read_csv("variants.csv").query('mode=="noSep"').head(5).itertuples():
        sept[r.model] = predict(r.model, sept.mjd - 60500, sept.band, r)
    sept.to_csv("hold-sep.csv", index=False)


def controls():
    d = data("nir")
    A = d.pivot(index="obs", columns="band", values="flux")
    S = d.pivot(index="obs", columns="band", values="sigma").fillna(np.inf).values
    Y = A.fillna(0).values
    wt = S**-2

    def profile(col, keep=False):
        obj = np.broadcast_to(col, Y.shape)
        ys = (wt * Y * obj).sum(1) / (wt * obj**2).sum(1)
        pred = ys[:, None] * obj
        if keep:
            return pred
        return np.sqrt(np.sum(((Y - pred) / S) ** 2) / len(d))

    # Achromatic fluxes: free constant color, six arbitrary amplitudes. Also try a blackbody of any temperature at each epoch.
    best = least_squares(
        lambda v: ((Y - profile(np.r_[v, 1.0], True)) / S).ravel(), np.ones(3), bounds=(0, np.inf)
    )
    print("constant colors, free amplitude:", profile(np.r_[best.x, 1.0]))

    def bb(temp):
        res = []
        for b in A.columns:
            w, t, *_ = band(b, 10, 0.041)
            res.append(t @ ((w / 5000.0) ** -5 / np.expm1(1.438776877e8 / w / temp)))
        return np.array(res)

    def score(T, i):
        resid = (Y - profile(bb(T), True)) / S
        return (resid[i] ** 2).sum()

    fits = [
        minimize_scalar(score, bounds=(1700, 120000), args=(i,), method="bounded") for i in range(len(Y))
    ]
    pred = profile(np.array([bb(f.x) for f in fits]), True)
    print("free brightness and temperature each date:", np.sqrt(sum(f.fun for f in fits) / len(d)))
    pd.DataFrame(pred, index=A.index, columns=A.columns).assign(observer_T=[r.x for r in fits]).to_csv(
        "blackbody.csv"
    )
    print(pd.read_csv("blackbody.csv").round(3))
    # Check whether September J could be a calibration artifact common to the field.
    r = A.loc[4022] / A.loc[2989]
    print("retained fractions from August 4 to September 28", r.round(3))


if __name__ == "__main__":
    verify()
    controls()
