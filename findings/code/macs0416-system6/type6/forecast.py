"""Check the numerical counterexample and forecast the *illustrative* fluxes, not confidence intervals."""

from flare import *
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.modeling.models import BlackBody
from astropy import units as u

y, e = j.yy[0], j.error[0]
ln = next(v for v in j.lens if v[0] == "Bergamini20-fixed")
p = [17000.0, 1.75, -38.6, 17.0, 19.4, -177.0]
m, t = tde_model(p, ln, "ccm2", exact, True)
amp = profile(y, e, m[:10])[0] / m[0]
peak = amp * 1.0e44
pred = m * amp
res = (pred[:10] - y) / e
print("thermal flare example T, L, chi2", t, peak, res @ res)
print("residuals", res.round(2))
assert np.max(abs(res)) < 2


def one(ti, mu, b, temp_floor=10000.0):
    age = ti - p[2]
    temp = max(temp_floor, p[0] + p[-1] * max(age, 0))
    power = peak * (np.exp(-0.5 * (age / p[3]) ** 2) if age < 0 else (1 + age / p[4]) ** (-5 / 3))
    radius_sq = power / (4 * np.pi * stefan * temp**4)
    wave, wgt, foreground = bp(b, 5)
    rest = wave / (1 + z)
    bb = BlackBody(temperature=temp * u.K)
    flux = bb(rest * u.AA).to_value("nJy/sr") * np.pi * radius_sq / dist**2 * (1 + z) * mu
    return np.dot(wgt, flux * foreground * 10 ** (-0.4 * extinction.ccm89(rest, p[1], 2.0)))


_, dt, rat, mu = ln


def when(which, day):
    return day - dt / (1 + z) * which, mu * (1 if which else rat)


check = [one(*when(i, 0), b) for i in range(2) for b in bands] + [
    one(*when(i, d), "f140w") for d in [-gap, *future] for i in range(2)
]
np.testing.assert_allclose(check, pred, rtol=1.0e-4)
snfits = pd.read_csv("joint.csv").query('mode=="i2d-base"')
plateau = snfits.query('model=="nugent-sn2p"').iloc[0]
short = snfits.iloc[0]


def model(row):
    s = sn.get_source(row.model)
    snm = sn.Model(source=s, effects=[sn.CCM89Dust()], effect_names=["host"], effect_frames=["rest"])
    snm.set(z=z, hostebv=row.Av / 3.1)
    phase0 = s.peakphase("bessellb", sampling=0.25)
    snm.set_source_peakabsmag(row.MB, "bessellb", "ab", cosmo=cos, sampling=0.25)

    def evaluate(i, day, b):
        time = (phase0 + (row.phaseB if i else row.phaseA) + day) * (1 + z)
        if time < snm.mintime() or time > snm.maxtime():
            return np.nan
        foreground = 10 ** (
            -0.4 * extinction.ccm89(np.array([sn.get_bandpass(b).wave_eff]), 3.1 * mw, 3.1)[0]
        )
        return row.muB * (1 if i else row.ratio) * snm.bandflux(b, time, zp=31.4, zpsys="ab") * foreground

    return evaluate


rows = []
iip = model(plateau)
ia = model(short)
for date, day, fs in [
    ("2025-09-02", -gap, ["f140w"]),
    ("2026-01-10", 0, bands),
    ("2026-07-06", future[0], ["f140w"]),
    ("2026-08-12", future[1], ["f140w"]),
    (
        "2026-12-07",
        (Time("2026-12-07").mjd - Time("2026-01-10T04:00:00").mjd) / (1 + z),
        ["f150w", "f200w", "f277w", "f356w"],
    ),
]:
    for i in range(2):
        for b in fs:
            ix = (i + 8 if day < 0 else bands.index(b) + 4 * i) if day <= 0 else None
            if ix is not None:
                assert (
                    abs(iip(i, day, b) - plateau[names[ix] if ix < 8 else ["H_A", "H_B"][i]]) < 0.03 * e[ix]
                )
            rows.append(
                [
                    date,
                    "AB"[i],
                    b,
                    y[ix] if ix is not None else np.nan,
                    e[ix] if ix is not None else np.nan,
                    one(*when(i, day), b),
                    iip(i, day, b),
                    ia(i, day, b),
                ]
            )
d = pd.DataFrame(
    rows, columns="date site band measured_njy error_njy dusty_flare II_P scaled_Ia_shape".split()
)
print(d.round(2).to_string(index=False))
d.dropna(subset=["measured_njy"]).to_csv("forecast.csv", index=False)
