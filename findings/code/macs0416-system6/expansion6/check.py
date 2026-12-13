"""Hubble backcast and independent checks of ballistics, column and synthetic flux."""

from wind import *
from astropy.modeling.models import BlackBody
from astropy import units as u
from scipy.integrate import quad
from scipy.optimize import brentq


def backcast():
    df = (
        pd.read_csv("rates.csv")
        .query(
            'primary and forced_growth.isna() and ((case=="moderate" and law=="ccm") or (case=="light" and law=="ccm2") or case=="clear")'
        )
        .copy()
    )
    hold = []
    for r in df.itertuples():
        lens = lenses[r.lens]
        age = schedule(lens)[0] + r.days * r.growth / (r.growth - 1.0)
        beta = np.log(r.TB / r.TA) / np.log(r.growth)
        R = np.maximum(age, 0.0) * r.v_kms * day / 1e10
        T = r.TA * (np.maximum(age, 1.0) / age[0]) ** (-beta)
        f = full.flux(R, T, r.Av, r.law, lens)
        obs, err = configs[r.config]
        res = (f - obs) / err
        assert abs(res[:8] @ res[:8] - r.score) < 1.0e-6
        hold.append(
            dict(
                config=r.config,
                lens=r.lens,
                case=r.case,
                v_kms=r.v_kms,
                beta=beta,
                ageHB=age[3],
                ageHA=age[2],
                ageB=age[1],
                ageA=age[0],
                HA=f[8],
                HB=f[9],
                worst_H=max(abs(res[8:])),
                score_webb=r.score,
                score_hst=res[8:] @ res[8:],
            )
        )
    b = pd.DataFrame(hold)
    b.to_csv("backcast.csv", index=False)
    print("January only -> HST; moderate dust and default extraction")
    print(b.query('config=="i2d-base" and case=="moderate"').round(2).to_string(index=False))
    print("Numbers of 8 lens choices within twice the error on BOTH Hubble fluxes")
    print(
        b.assign(close=b.worst_H < 2).pivot_table(
            index="config", columns="case", values="close", aggfunc="sum"
        )
    )
    print("Cost of forcing equal radii, common set of three laws, best over lenses/laws, January only")
    p = (
        pd.read_csv("rates.csv")
        .query(
            'primary and case in ("light","hot") and (forced_growth==1 or forced_growth.isna()) and law in ("ccm2","mix","ccm")'
        )
        .groupby(["config", "case", "forced_growth"], dropna=False)
        .score.min()
        .unstack()
    )
    print((p.iloc[:, 0] - p.iloc[:, 1]).unstack().round(2))


def verify_wind(row):
    # Reconstruct a trajectory by quadrature in radius, independent of the analytic inverse.
    obj = sim[row.sim]
    m = 10**row.logMBH
    gm = GM * m
    s = np.sqrt(m / 1e6)
    v = row.vinf_kms * 1e5
    r0 = 2 * rsun * obj.rstar * (m / obj.star) ** (1 / 3) / obj.beta

    def vlocal(r):
        return np.sqrt(v**2 + row.gravity * 2 * gm / r)

    def days_to(r):
        return quad(lambda a: 1 / vlocal(a), r0, r, epsrel=1e-10)[0] / day

    lens = lenses[row.lens]
    radius = np.array([row.RA_AU, row.RB_AU, row.R_HA, row.R_HB]) * AU
    age = schedule(lens)[0] + row.ageA
    assert age[-1] < 0
    temps = np.array([row.TA, row.TB, row.T_HA, row.T_HB])
    tau_list = []
    for t, r, expected_lag, T in zip(age[:3], radius[:3], [row.flow_A, row.flow_B, row.flow_HA], temps[:3]):
        lag = days_to(r)
        assert 0 < lag < t and abs(lag - expected_lag) < 0.001
        upper = r0 + 1.01 * day * t * vlocal(r0)
        edge = brentq(lambda u: days_to(u) - t, r0, upper)

        # Integrate rho(r) dr directly, rather than shell masses in launch time.
        def integrand(u):
            mdot = obj.relative(max(0.0, t - days_to(u)) / s) * obj.rate_peak / s
            return row.kap * row.wind_fraction * mdot / (4 * np.pi * u * u * vlocal(u))

        tau = quad(integrand, r, edge, epsrel=1e-5, limit=500)[0]
        tau_list.append(tau)
        assert abs(tau - 2 / 3) < 0.002
        L = row.eff * c**2 * obj.relative(t / s) * obj.rate_peak / s
        np.testing.assert_allclose(4 * np.pi * sigma * r * r * T**4, L, rtol=1.0e-6)
    # Independent Planck function and integration over saved filter weights.
    assert row.law == "mix"
    ym = []
    with np.load("filters.npz") as band:
        for j, i in enumerate(order):
            if radius[epoch[j]] == 0:
                ym.append(0.0)
                continue
            wave, w = band[str(i)]
            rest = wave / (1 + z)
            T = temps[epoch[j]]
            B = BlackBody(T * u.K)(rest * u.AA).to_value(u.nJy / u.sr)
            f = np.pi * B * (1 + z) * (radius[epoch[j]] / dist) ** 2
            ym.append(
                (w * 10 ** (-0.4 * row.AV * dust_mix(rest, 0.25)) * f).sum() * schedule(lens)[1][epoch[j]]
            )
    np.testing.assert_allclose(ym, [row[j] for j in labels], rtol=1.0e-6)
    print(
        "gravity, tau(A,B,HA), high-resolution residuals",
        row.gravity,
        np.round(tau_list, 6),
        np.round((np.array(ym) - y) / e, 2),
    )


def empirical_check():
    p = pd.read_csv("analog.csv").query('category=="TDE"')
    # No extra extinction is the most generous case for the maximum reddening checked here.
    for g in [p, p.query("precise")]:
        r = g.loc[g.reddest.idxmax()]
        a, b = full(10 ** np.array([r.TA, r.TB]), 0.0, "ccm")
        color = -2.5 * np.log10((a[0] / a[3]) / (b[0] / b[3]))
        assert abs(r.reddest - color) < 0.001
        print("N, objects, max color difference (full filter)", len(g), g.event.nunique(), color)
    d = pd.read_csv("wind.csv")
    ok = good(d)
    print("January and Hubble, best found by lens")
    u = pd.read_csv("ejecta.csv").query('success and config=="i2d-base" and model=="uniform"')
    print(
        pd.concat(
            [
                u.groupby("lens").score.min().rename("simple"),
                ok.pivot_table(index="lens", columns="gravity", values="score", aggfunc="min"),
            ],
            axis=1,
        ).round(2)
    )
    for _, r in ok.groupby("gravity").head(1).iterrows():
        verify_wind(r)


if __name__ == "__main__":
    backcast()
    empirical_check()
