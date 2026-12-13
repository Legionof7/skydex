"""Test whether the same extinction covers ordinary UV-emitting stars and the flare."""

import numpy as np
import pandas as pd
import sncosmo as sn
import extinction
from astropy.table import Table
from astropy import constants as const
from astropy import units as u
from astropy.cosmology import FlatLambdaCDM
from scipy.optimize import brentq

z = 1.895
zl = 0.396
laws = {
    "ccm2": (extinction.ccm89, 2.0),
    "ccm": (extinction.ccm89, 3.1),
    "ccm5": (extinction.ccm89, 5.0),
    "f99": (extinction.fitzpatrick99, 3.1),
    "calz": (extinction.calzetti00, 4.05),
}
curves = []
for b in ["435", "606", "814", "150", "444", "300"]:
    if b in ("435", "606", "814"):
        t = Table.read("acs" + b + ".xml", format="votable")
        w, r = np.array(t["Wavelength"]), np.array(t["Transmission"])
    else:
        f = sn.get_bandpass("f" + b + ("m" if b == "300" else "w"))
        w, r = f.wave, f.trans
    wt = r * np.gradient(w) / w
    wt /= wt.sum()
    curves.append((w, wt * 10 ** (-0.4 * extinction.ccm89(w, 0.0349 * 3.1, 3.1))))


def bands(keys, law, av, alpha=None, temp=None, redshift=z):
    law_fn, rv = laws[law]
    out = []
    for i in keys:
        w, wt = curves[i]
        rest = w / (1 + z)
        emission = (
            (w / 6000) ** (-alpha)
            if temp is None
            else (1e4 / rest) ** 3 / np.expm1(1.438776877e8 / (rest * temp))
        )
        attenuation = 10 ** (-0.4 * law_fn(w / (1 + redshift), av, rv))
        out.append(np.sum(emission * attenuation * wt))
    return np.array(out)


df = pd.read_csv("local_light.csv")
uv = df[df["filter"].isin([435, 606, 814])]
colors = uv.pivot(
    index=["site", "width", "bg", "rot", "stack", "dx", "dy"], columns="filter", values="MJy_sr"
)
colors = colors[[435, 606]].div(colors[814], axis=0)
colors.to_csv("uv_ratios.csv")
base = colors.query('width==.21 and bg==.52 and rot==0 and stack=="all" and dx==dy==0').to_numpy()
print(
    "F435W and F606W relative to F814W", base, "extremes", colors.min().to_numpy(), colors.max().to_numpy()
)
sample = (
    pd.read_csv("../type6/forecast.csv")
    .query('date=="2026-01-10" and site=="A" and band in ["f150w","f444w"]')
    .sort_values("band")
)
(b, r), (eb, er) = sample.measured_njy.to_numpy(), sample.error_njy.to_numpy()
blue = (b + 2 * eb) / (r - 2 * er)
best = (
    pd.read_csv("../type6/flare_joint.csv")
    .query('mode=="i2d-base" and evolve')
    .drop_duplicates("law")
    .set_index("law")
)
rows = []
ceilings = []
for law in laws:
    chosen = best.loc[law]
    av = chosen.Av

    def light(a, alpha):
        f = bands([0, 1, 2], law, a, alpha=alpha)
        return f[:2] / f[-1]

    def red(temp, a):
        p, q = bands([3, 4], law, a, temp=temp)
        return p / q

    for alpha in [0.0, 0.5, 1.0, 1.5, 2.0]:
        f = light(av, alpha)
        rows.append([law, av, chosen.chi2, alpha, *f])
    # Flux scales varied in opposite directions. This is not a confidence limit.
    av_required = brentq(lambda a: red(10000, a) - blue, 0, 6)
    av_center = brentq(lambda a: red(10000, a) - b / r, 0, 6)
    assert np.isclose(
        av_required,
        pd.read_csv("../type6/dust_limit.csv")
        .query('mode=="i2d-base" and law==@law and K==10000')
        .Av_extreme.iloc[0],
        atol=0.004,
    )
    for alpha in [0.5, 1, 2]:
        for label, level in [
            ("A", base[0]),
            ("B", base[1]),
            ("minimum", colors.min().to_numpy()),
            ("extra_20pct", 0.8 * colors.min().to_numpy()),
        ]:
            # No upper bound if both predicted ratios stay above the observed ones.
            def gap(a):
                return min(light(a, alpha) / level) - 1

            limit = brentq(gap, 0, 6) if gap(6) < 0 and gap(0) > 0 else np.nan
            ceilings.append(
                [
                    law,
                    alpha,
                    label,
                    limit,
                    av_required,
                    av_center,
                    brentq(lambda t: red(t, 0.8) - b / r, 2000, 50000),
                    brentq(lambda t: red(t, 0.8) - blue, 2000, 50000),
                ]
            )

s = pd.DataFrame(rows, columns="law flare_Av flare_chi2 alpha predicted435 predicted606".split())
s.to_csv("shared_screen.csv", index=False)
print(s[s.alpha == 2].round(3).to_string(index=False))
t = pd.DataFrame(
    ceilings,
    columns="law alpha case max_Av_UV min_Av_flare_extreme min_Av_flare_central T_at_Av08 T_extreme_at_Av08".split(),
)
t.to_csv("bounds.csv", index=False)
print(t.query('alpha==2 and case=="minimum"').round(3).to_string(index=False))
print(t.pivot(index=["law", "alpha"], columns="case", values="max_Av_UV").round(2).to_string())
contrast = pd.read_csv("../type6/colors.csv").iloc[0].color150_300
for law in ["ccm2", "ccm", "ccm5", "f99"]:
    # Lens-plane extinction that produces the measured transient color difference by itself.
    delta = 2.5 * np.log10(base[1] / base[0])
    print("resolved B/A colors mag", law, delta.round(3))

    def ab(a):
        # Flat reference spectrum, same intrinsic color in both images.
        f = bands([0, 1, 2, 3, 5], law, a, alpha=0.0, redshift=zl) / bands(
            [0, 1, 2, 3, 5], law, 0, alpha=0.0, redshift=zl
        )
        return -2.5 * np.log10(f / f[-1])

    av = brentq(lambda a: ab(a)[3] - contrast, 0, 10)
    print(
        "lens Av, implied 435-814,606-814,150-300",
        np.round([av, ab(av)[0] - ab(av)[2], ab(av)[1] - ab(av)[2], ab(av)[3]], 3),
    )

# At a screen near the source the two rays are almost coincident. Flat, thin lens.
cos = FlatLambdaCDM(70, 0.3)
dl, ds = cos.comoving_distance([zl, z]).value
dtheta = 5.497 * dl / (ds - dl)
L = 3.33468623e43 * u.erg / u.s
T = 17000 * u.K
radius = (L / (4 * np.pi * const.sigma_sb * T**4)) ** 0.5
rsub = 0.056 * np.sqrt(L.to_value(u.erg / u.s) / 5e43)
width = cos.kpc_proper_per_arcmin(z).value * 1000 * 0.21 / 60
print(
    "sightlines AU per pc",
    dtheta,
    "radius AU",
    radius.to_value(u.au),
    "scaled dust survival pc",
    rsub,
    "unlensed beam pc",
    width,
)
print("equivalent beam diameters pc at magnifications 7.22, 3.96", width / np.sqrt([7.22, 3.96]))
print(
    "example cloud radius AU, distance pc, intercepted fraction and projected beam fraction at A",
    100,
    1,
    (100 / 206265) ** 2 / 4,
    (200 / 206265 / (width / np.sqrt(7.22))) ** 2,
)
