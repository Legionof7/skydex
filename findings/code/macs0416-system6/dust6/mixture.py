"""Can a different extinction curve evade the shared-screen test? Seek counterexamples only."""

from echo import grains, bands
import numpy as np
import pandas as pd
import extinction
from astropy.table import Table
from astropy.cosmology import FlatLambdaCDM
from astropy.constants import sigma_sb, h, c, k_B
from astropy.time import Time
from scipy.optimize import minimize_scalar, nnls

z = 1.895
obs = pd.read_csv("../type6/forecast.csv").dropna(subset=["measured_njy"])
y = obs.measured_njy.to_numpy()
err = obs.error_njy.to_numpy()
lens = (
    pd.read_csv("../lens6/predictions.csv")
    .query('model=="Bergamini20" and mode=="fixed" and source=="ABmean"')
    .iloc[0]
)
phase = (
    Time(obs.date.str.cat(pd.Series(["T04:00:00"] * len(obs))).to_numpy(dtype=str)).mjd
    - Time("2026-01-10T04:00:00").mjd
) / (1 + z)
phase[:2] = (60920.825 - Time("2026-01-10T04:00:00").mjd) / (1 + z)
phase += 38.6 - (obs.site == "B").to_numpy() * lens.BA_rest_days
T = 17000 - 177 * np.maximum(0, phase)
assert min(T) > 10000
L = (
    np.where(obs.site == "A", lens.muA, abs(lens.muB))
    * 3.33468623e43
    * np.exp(-0.5 * (np.minimum(0, phase) / 17) ** 2)
    * (1 + np.maximum(0, phase) / 19.4) ** (-5 / 3)
)
D = FlatLambdaCDM(70, 0.3).luminosity_distance(z).to_value("cm")


def planck(w, t):
    freq = c.cgs.value * 1.0e4 / w
    return 2 * h.cgs.value * freq**3 / c.cgs.value**2 / np.expm1((h.cgs.value / k_B.cgs.value) * freq / t)


flash = bands(obs.band)
fwl = np.concatenate([w for w, wt in flash])
ix = np.cumsum([0] + [len(w) for w, wt in flash])[:-1]
f0 = np.concatenate(
    [
        planck(w, t) * wt * l * (1 + z) / (4 * sigma_sb.cgs.value * t**4 * D**2) * 1.0e32
        for t, l, (w, wt) in zip(T, L, flash)
    ]
)


def ff(av, law):
    return np.add.reduceat(f0 * 10 ** (-0.4 * av * law), ix)


original = ff(1.75, extinction.ccm89(fwl * 1e4, 1.0, 2.0))
np.testing.assert_allclose(original, obs.dusty_flare, rtol=0.001)
host = []
for b in [435, 606, 814]:
    a = Table.read(f"acs{b}.xml", format="votable")
    w = np.asarray(a["Wavelength"])
    wt = np.asarray(a["Transmission"]) * np.gradient(w) / w
    host.append((w / 28950.0, wt / wt.sum() * 10 ** (-0.4 * extinction.ccm89(w, 3.1 * 0.0349, 3.1))))
host += bands(["f090w", "f115w", "f150w", "f200w", "f277w", "f356w", "f444w"])
hw = np.concatenate([w for w, wt in host])
hi = np.cumsum([0] + [len(w) for w, wt in host])[:-1]
temps = np.array([3000, 4500, 6500, 9500, 15000, 25000, 40000, 55000])
h0 = planck(hw, temps[:, None]) * np.concatenate([wt for w, wt in host])
h0 /= h0.max(axis=1)[:, None]
meas = (
    pd.read_csv("local_light.csv")
    .query('width==.21 and bg==.52 and rot==0 and stack=="all" and dx==dy==0')
    .pivot(index="filter", columns="site", values="MJy_sr")
    .loc[[435, 606, 814, 90, 115, 150, 200, 277, 356, 444]]
    .to_numpy()
    .T
)
scale = meas[:, 2]
norm = meas / scale[:, None]
target = norm.mean(axis=0)


def test(label, law, lo=0, up=0, q=0, frac=0):
    def fitness(av, detail=False):
        f = ff(av, law[: len(fwl)])
        amp = np.sum(f * y / err**2) / np.sum((f / err) ** 2)
        r = (f * amp - y) / err
        chi = r @ r
        return (chi, abs(r).max(), amp, *f * amp) if detail else chi

    sol = minimize_scalar(fitness, bounds=(0, 5), method="bounded")
    av = sol.x
    star = np.add.reduceat(h0 * 10 ** (-0.4 * av * law[len(fwl) : -1]), hi, axis=1)
    # Flexible nonnegative mixture of thermal continua. No physical stellar population inferred.
    coef, _ = nnls((star / target).T, np.ones(len(target)))
    pred = coef @ star
    delta = abs(pred / norm - 1)
    return [
        label,
        lo,
        up,
        q,
        frac,
        av,
        law[-1],
        delta.max(),
        delta[:, :3].max(),
        *fitness(av, True),
        *pred,
        *coef,
    ]


wave = np.r_[fwl, hw, 0.44]
rows = []
for law, rv in [
    (extinction.ccm89, 2.0),
    (extinction.ccm89, 3.1),
    (extinction.ccm89, 5.0),
    (extinction.fitzpatrick99, 3.1),
    (extinction.calzetti00, 4.05),
]:
    rows.append(test(law.__name__ + str(rv), law(wave * 1.0e4, 1.0, rv)))
grid = list(grains())
r = np.array([v[1] for v in grid[:81]])
ext = np.array([np.interp(wave, lam, a + s) for k, size, lam, a, s in grid]).reshape(2, 81, -1)
v = np.array([np.interp(0.55, lam, a + s) for k, size, lam, a, s in grid]).reshape(2, 81)
for lower in [0.005, 0.02, 0.04, 0.06, 0.08, 0.1, 0.125, 0.15]:
    for upper in [0.16, 0.2, 0.25, 0.32, 0.5]:
        for q in [3.5, 2.5]:
            # Equally spaced log radius: number per radius ∝ a^-q, cross section ∝ a^2.
            weight = r ** (3 - q) * ((r >= lower * 0.99) & (r <= upper * 1.01))
            if (weight > 0).sum() < 2:
                continue
            curves = (weight @ ext) / (v @ weight)[:, None]
            for frac in [0, 0.25, 0.5, 0.75, 1.0]:
                rows.append(
                    test("mixture", frac * curves[0] + (1 - frac) * curves[1], lower, upper, q, frac)
                )
df = pd.DataFrame(
    rows,
    columns="law lower upper q graphite_fraction_V Av AB_AV max_host_res max_UV_res score worst_flash_res Lscale".split()
    + ["f" + str(i) for i in range(10)]
    + ["host" + str(i) for i in range(10)]
    + ["T" + str(t) for t in temps],
)
df.to_csv("mixtures.csv", index=False)
print("Target host colors normalized to F814W", norm.round(3))
print("Control dust curves")
print(df.iloc[:5, :12].round(3).to_string(index=False))
print("Sorted by transient score")
print(df.nsmallest(6, "score").iloc[:, :12].round(3).to_string(index=False))
print("Within 15% on the ten pre-event bands in both images")
print(df.query("max_host_res<.15").nsmallest(6, "score").iloc[:, :12].round(3).to_string(index=False))
print("Within two noise scales on the transient")
print(
    df.query("worst_flash_res<2").nsmallest(6, "max_host_res").iloc[:, :12].round(3).to_string(index=False)
)
