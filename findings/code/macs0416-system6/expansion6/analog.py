"""Redshift published pairs of blackbody fits to the cluster source. No fitted curve or peak date."""

from light import *


def get_meta():
    from bs4 import BeautifulSoup
    import requests

    url = "https://iopscience.iop.org/article/10.3847/1538-4357/abe4d8"
    data = requests.get(url, timeout=40)
    data.raise_for_status()
    tables = BeautifulSoup(data.content, "html.parser").find_all("table")

    def col(i, j):
        rows = [[v.get_text(" ", strip=True) for v in tr.find_all("td")] for tr in tables[i].select("tr")]
        return {r[0]: r[j] for r in rows if r}

    cls = col(0, 4)
    reds = col(3, 2)
    assert len(cls) == 38 and cls.keys() == reds.keys()
    pd.DataFrame(
        dict(event=list(cls), category=list(cls.values()), redshift=[float(reds[k]) for k in cls])
    ).to_csv("hinkle_meta.csv", index=False)


def empirical():
    if not Path("hinkle_meta.csv").exists():
        get_meta()
    meta = pd.read_csv("hinkle_meta.csv")
    a = pd.read_csv(
        "hinkle7.txt", sep=r"\s+", skiprows=25, names="event iau mjd L Ll Lu R Rl Ru T Tl Tu".split()
    )
    assert len(a) == 798 and a.event.isin(meta.event).all()
    a = a.merge(meta, on="event")
    pairs = a.merge(a, on=["event", "iau", "category", "redshift"], suffixes=("B", "A"))
    pairs["dt"] = (pairs.mjdA - pairs.mjdB) / (1 + pairs.redshift)
    dt, ma, mb = np.array(list(lenses.values())).T
    p = pairs[pairs.dt.between(dt.min(), dt.max())].reset_index(drop=True).copy()
    p["growth"] = 10 ** (p.RA - p.RB)
    p["cool"] = 10 ** (p.TA - p.TB)
    p["decline"] = 10 ** (p.LA - p.LB)
    p["v_kms"] = (10**p.RA - 10**p.RB) / (p.dt * day * 1e5)
    p["precise"] = p[["TlA", "TuA", "TlB", "TuB"]].max(axis=1) <= 0.05
    # A, the later phase, first. Apply common extinction and a free overall luminosity.
    T = 10 ** p[["TA", "TB"]].to_numpy()
    R2 = 10 ** (2 * (p[["RA", "RB"]].to_numpy() - 15))
    near = abs(p.dt.to_numpy()[:, None] - dt) < 2.0
    assert near.any(axis=1).all()
    index = np.arange(len(p))
    best = np.full(len(p), np.inf)
    reddest = np.full(len(p), -np.inf)
    ci, cj = np.triu_indices(4, 1)
    maxima = np.full((len(p), 6), -np.inf)
    for law in laws:
        for av in np.arange(0.0, 4.001, 0.025):
            m = spec(T, av, law)[:, :, :4] * R2[:, :, None]
            dcolor = 2.5 * np.log10(m[:, 0, 3] * m[:, 1, 0] / (m[:, 0, 0] * m[:, 1, 3]))
            reddest = np.maximum(reddest, dcolor)
            diffs = 2.5 * np.log10(m[:, 0] / m[:, 1])
            maxima = np.maximum(maxima, diffs[:, cj] - diffs[:, ci])
            model = (m[:, None, :, :] * np.stack([ma, mb], axis=1)[None, :, :, None]).reshape(
                len(p), len(dt), 8
            )
            scale = np.sum(y[:8] * model / e[:8] ** 2, axis=-1) / np.sum((model / e[:8]) ** 2, axis=-1)
            residual = (model * scale[:, :, None] - y[:8]) / e[:8]
            score = np.sum(residual**2, axis=-1)
            score[~near] = np.inf
            j = np.argmin(score, axis=1)
            value = score[index, j]
            mask = value < best
            best[mask] = value[mask]
            if not mask.any():
                continue
            p.loc[mask, "law"] = law
            p.loc[mask, "av"] = av
            p.loc[mask, "lens"] = np.array(list(lenses))[j[mask]]
            p.loc[mask, "scale"] = scale[index, j][mask]
            p.loc[mask, "worst"] = np.max(abs(residual[index, j]), axis=1)[mask]
    p["score"] = best
    p["reddest"] = reddest
    p.to_csv("analog.csv", index=False)
    for name, subset in [
        ("TDE", p.query('category=="TDE"')),
        ("TDE, better T", p.query('category=="TDE" and precise')),
        ("qiz", p.query('iau=="AT2019qiz"')),
        ("other", p.query('category!="TDE"')),
    ]:
        print(
            name,
            len(subset),
            "pairs for",
            subset.event.nunique(),
            "objects, max delta",
            subset.reddest.max(),
        )
        gr = subset.query("growth>=1.2 and decline<1")
        print("radius up >=20% while fading", len(gr), "pairs from", gr.event.nunique(), "objects")
        cols = "event iau mjdB mjdA dt growth cool decline TB TA reddest score worst precise".split()
        print(
            pd.concat([subset.nlargest(1, "reddest"), subset.nsmallest(1, "score")])[cols]
            .round(3)
            .to_string(index=False)
        )
    # Check grid approximation at full bandpass resolution for the leading analogs.
    for i, q in p.groupby("event").score.idxmin().items():
        r = p.loc[q]
        lens = lenses[r.lens]
        m = full.flux(np.sqrt(np.r_[R2[q], 0, 0]), np.r_[T[q], 0, 0], r.av, r.law, lens)[:8] * r.scale
        assert abs(np.sum(((m - y[:8]) / e[:8]) ** 2) - r.score) < 0.1
    np.testing.assert_allclose(maxima[:, 2], reddest, atol=1.0e-10)
    colors = []
    tde = p.category == "TDE"
    for tag, (obs, err) in configs.items():
        for k, (a, b) in enumerate(zip(ci, cj)):
            d, f = a + 4, b + 4
            col = 2.5 * np.log10(obs[b] * obs[d] / (obs[a] * obs[f]))
            errcol = 2.5 / np.log(10) * np.linalg.norm((err / obs)[[a, b, d, f]])
            colors.append(
                dict(
                    config=tag,
                    color=bands[a] + "-" + bands[b],
                    observed=col,
                    approx_error=errcol,
                    max_TDE=maxima[tde, k].max(),
                    max_precise=maxima[tde & p.precise, k].max(),
                    max_qiz=maxima[p.iau == "AT2019qiz", k].max(),
                )
            )
    z = pd.DataFrame(colors)
    z.to_csv("colors.csv", index=False)
    print("January color differential and first-order error ignoring covariance")
    print(z.query('config=="i2d-base"').round(4).to_string(index=False))
    print(
        z[z.config.str.startswith(("cal-", "i2d-"))]
        .groupby("color")["observed"]
        .agg(["min", "max"])
        .round(4)
    )


if __name__ == "__main__":
    empirical()
