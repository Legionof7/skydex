from native import *
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from matplotlib import pyplot as plt
from astropy.coordinates import SkyCoord
import matplotlib as mpl


def arc(pair):
    o, b = pair
    return [np.load("stack/s" + i + ".npz")["avg"] for i in pair]


def fitsource(im, x, y, scale):
    r = 5
    ix = round(x)
    iy = round(y)
    t = im[iy - r : iy + r + 1, ix - r : ix + r + 1]
    yy, xx = np.mgrid[-r : r + 1, -r : r + 1]

    def model(p):
        xo, yo, s, a, c, dx, dy = p
        return a * np.exp(-0.5 * ((xx - xo) ** 2 + (yy - yo) ** 2) / s**2) + c + dx * xx + dy * yy

    fit = least_squares(
        lambda p: (model(p) - t).ravel(),
        [x - ix, y - iy, 1.0, t.max(), 0, 0, 0],
        bounds=([-2, -2, 0.3, 0, -1, -1, -1], [2, 2, 2, 3, 1, 1, 1]),
    )
    xo, yo, s, a = fit.x[:4]
    return ix + xo, iy + yo, s * scale * 2.355, a, np.std(model(fit.x) - t)


pairs = [("0150", "2150"), ("3150", "2150"), ("5210", "2210"), ("1300", "2300"), ("0444", "2444")]
rows = []
store = {}
fitcoords = []
for pair in pairs:
    o, b = pair
    sw = int(o[1:]) < 250
    scale = 0.0315 if sw else 0.063
    ref, cur = arc(pair)
    im = cur - ref
    for label in "AB":
        x, y = positions["s"][label][int(sw)]
        xx, yy, width, amp, rms = fitsource(im, x, y, scale)
        ra, de = coord("s", sw, xx, yy)
        rows.append([label, o, b, xx, yy, ra, de, width, amp, rms])
        fitcoords.append([ra, de])
    cx, cy = np.mean([positions["s"][label][int(sw)] for label in "AB"], 0).round().astype(int)
    h = int(3.6 / scale)
    w = int(5.75 / scale)
    sl = np.s_[cy - h : cy + h + 1, cx - w : cx + w + 1]
    store[o] = ref[sl]
    store[b] = cur[sl]
pd.DataFrame(
    rows, columns="id ref current x y ra dec apparent_FWHM_arcsec peak_MJy_sr fit_rms".split()
).to_csv("psf.csv", index=False)
np.savez("arc-stamps.npz", **store)
fig, axes = plt.subplots(3, 2, figsize=(12, 11), layout="constrained", facecolor="#101824")
prods = [
    ("3150", None, "F150W  •  7–8 Jan 2025"),
    ("2150", None, "F150W  •  10 Jan 2026"),
    ("2150", "3150", "F150W   /   2026 − 2025"),
    ("2210", "5210", "F210M   /   2026 − 2023"),
    ("2300", "1300", "F300M   /   2026 − 2024"),
    ("2444", "0444", "F444W   /   2026 − 2023"),
]
for ax, (b, o, title) in zip(axes.ravel(), prods):
    sw = int(b[1:]) < 250
    scale = 0.0315 if sw else 0.063
    im = store[b]
    hh, ww = (np.array(im.shape) - 1) // 2
    if o:
        im = im - store[o]
        im = nd.gaussian_filter(im, 0.68)
        lim = {"2150": 0.15, "2210": 0.27, "2300": 0.16, "2444": 0.09}[b]
        ax.imshow(im, origin="lower", vmin=-lim, vmax=lim, cmap="RdBu_r", interpolation="nearest")
    else:
        ax.imshow(
            np.arcsinh(22 * nd.gaussian_filter(im, 0.62)),
            origin="lower",
            cmap="gray",
            vmin=-0.45,
            vmax=2.6,
            interpolation="nearest",
        )
    ax.axis("off")
    ax.set_title(title, color="white", fontsize=13, loc="left", pad=7)
    x0, y0 = np.mean([positions["s"][label][int(sw)] for label in "AB"], 0).round()
    for label in "AB":
        x, y = positions["s"][label][int(sw)]
        x += ww - x0
        y += hh - y0
        color = "#118171" if o else "#89ffdb"
        ax.add_patch(plt.Circle((x, y), 0.32 / scale, fill=False, lw=1.4, color=color))
        ax.text(
            x + 0.24 / scale,
            y + 0.46 / scale,
            label,
            ha="center",
            va="bottom",
            color=color,
            weight="bold",
            fontsize=12,
        )
    x = 0.45 / scale
    y = 0.42 / scale
    color = "#101824" if o else "white"
    ax.plot([x, x + 1 / scale], [y, y], color=color, lw=2)
    ax.text(x + 0.5 / scale, y + 0.13 / scale, "1″", color=color, ha="center", va="bottom")
fig.suptitle(
    "MACS J0416.1−2403   /   Two brightenings on the same lensed arc",
    color="white",
    fontsize=18,
    weight="bold",
)
fig.supxlabel(
    "JWST NIRCam   •   north up, east left   •   differences: red brighter, blue fainter   •   separate stretches per filter",
    color="white",
    fontsize=11,
)
fig.savefig("pair.png", dpi=145)
plt.close(fig)
