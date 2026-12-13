"""North-up difference cutouts centered at the fixed Webb positions."""

import numpy as np
from scipy import ndimage as nd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

z = np.load("local.npz")
wpos = z["i2d150pos"]
hpos = (wpos - 280) / 2 + 130
h = np.load("hst140.npz")["stack"]
hst = h[-1] - np.median(h[:-1], axis=0)
webb = z["i2d150"][1] - z["i2d150"][0]
fig = plt.figure(figsize=(9, 8.9), facecolor="#0e1927")
fig.text(
    0.50,
    0.945,
    "Hubble saw A first. Webb saw both.",
    color="white",
    weight="bold",
    fontsize=23,
    ha="center",
)
fig.text(
    0.5,
    0.9,
    "MACS J0416.1−2403    /    System 6    •    Change from earlier images",
    color="#bfd5df",
    fontsize=13,
    ha="center",
)
cmap = LinearSegmentedColormap.from_list(
    "diff", ["#208bd2", "#154a76", "#081321", "#603624", "#ea954d", "#fff1ab", "#fffce9"]
)
v, u = np.mgrid[-100:101, -100:101] * 0.0075
for j, (im, pos, px, lim, when, band) in enumerate(
    [
        (hst, hpos, 0.06, 6.8, "2 September 2025", "Hubble  F140W  −  August 2014"),
        (webb, wpos, 0.03, 0.47, "10 January 2026", "Webb  F150W  −  January 2025"),
    ]
):
    x0 = 0.135 + 0.417 * j
    fig.text(x0 + 0.198, 0.842, when, color="white", weight="bold", fontsize=16, ha="center")
    fig.text(x0 + 0.198, 0.809, band, color="#bfd5df", fontsize=11, ha="center")
    for i, (x, y) in enumerate(pos):
        a = fig.add_axes([x0, 0.459 - i * 0.347, 0.396, 0.333])
        a.set_axis_off()
        data = nd.map_coordinates(im, [y + v / px, x + u / px], order=1)
        assert np.isfinite(data).all()
        a.imshow(
            data,
            origin="lower",
            extent=[-0.75, 0.75, -0.75, 0.75],
            aspect="equal",
            cmap=cmap,
            vmin=-lim * 0.5,
            vmax=lim,
            interpolation="bilinear",
        )
        for dx, dy in [(0, 1), (0, -1), (1, 0), (-1, 0)]:
            step = np.array([0.194, 0.275])
            a.plot(dx * step, dy * step, color="#8ff6e4", lw=1.6)
        if not j:
            fig.text(
                0.087,
                0.617 - i * 0.347,
                "AB"[i],
                ha="center",
                va="center",
                color="#8ff6e4",
                weight="bold",
                fontsize=24,
            )
        if i == 1 and j == 1:
            a.plot([0.36, 0.66], [-0.64, -0.64], color="white", lw=2)
            a.text(0.51, -0.588, "0.3″", color="white", ha="center", fontsize=10)
fig.text(
    0.5,
    0.061,
    "Gold shows added light. Blue shows less light. Marks are fixed to the Webb positions.",
    ha="center",
    color="#e5edf5",
    fontsize=11,
)
fig.text(
    0.5,
    0.031,
    "North up, east left. Each column has its own brightness scale. The filters differ.",
    ha="center",
    color="#b4c8d9",
    fontsize=10,
)
fig.savefig("sequence.png", dpi=170)
