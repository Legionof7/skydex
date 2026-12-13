"""How much single-screen host extinction would a hot blackbody at A require?"""

from scipy.optimize import brentq
from flare import exact, j, np, pd, screen


def blue_red(temp, av, law):
    f = exact(np.atleast_1d(temp), av, law)
    return f[:, 0] / f[:, 3]


def solve(temp, target, law):
    return brentq(lambda av: blue_red(temp, av, law)[0] - target, 0, 8)


# Check the extrema used here with passband integrals, not effective wavelengths.
for law in screen:
    temperatures = np.geomspace(10000, 100000, 201)
    assert all(np.all(np.diff(blue_red(temperatures, av, law)) > 0) for av in np.arange(0, 6.1, 0.25))
    assert np.all(np.diff(blue_red(np.full(121, 10000), np.linspace(0, 6, 121), law)) < 0)

rows = []
for mode, y, e in j.configs[:8] + j.configs[10:12]:
    # A alone: no magnification, delay, or rise/decline model. Favor the hottest possible color.
    ratio = y[0] / y[3]
    extreme = (y[0] + 2 * e[0]) / (y[3] - 2 * e[3])
    for law in screen:
        for temp in [8000, 10000, 15000, 20000, 50000]:
            rows.append(
                [
                    mode,
                    law,
                    temp,
                    ratio,
                    extreme,
                    blue_red(temp, 0, law)[0],
                    solve(temp, ratio, law),
                    solve(temp, extreme, law),
                ]
            )

df = pd.DataFrame(rows, columns="mode law K ratio blue_extreme unreddened Av Av_extreme".split())
df.to_csv("dust_limit.csv", index=False)
print(df.query('mode=="i2d-base" and K==10000').round(3).to_string(index=False))
print(df.query("K==10000").groupby("mode").Av_extreme.min().round(3))
print(df.query('mode=="i2d-base"').groupby("K").Av_extreme.min().round(3))
