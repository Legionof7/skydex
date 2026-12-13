"""Same-filter comparison, September 2025 minus August 2014. No 2026 data here."""

from pathlib import Path
import requests, hashlib
import numpy as np
import pandas as pd
import sep
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as nd, signal
from scipy.optimize import least_squares

keys = ["ic8o" + n + "020" for n in ["38", "45", "55", "51", "63"]] + ["ifjz11020"]
size = 130
scale = 0.06
Y, X = np.mgrid[-size : size + 1, -size : size + 1]
ra, dec = 64.04225, -24.06242
with np.load("local.npz") as data:
    ref = nd.gaussian_filter(data["i2d150"][0], 3.0)[20:541:2, 20:541:2] * (scale / 206264.806) ** 2 * 1e15
    pos = (data["i2d150pos"] - 280) / 2 + size


def get(key):
    url = f"https://stpubdata.s3.amazonaws.com/hst/public/{key[:4]}/{key}/{key}_drz.fits"
    path = Path(key + ".fits")
    if not path.exists():
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    with fits.open(path) as h:
        p = h[0].header
        hdr = h["SCI"].header
        assert p["FILTER"] == "F140W" and hdr["BUNIT"] == "ELECTRONS/S"
        w = WCS(hdr)
        x, y = w.world_to_pixel_values(
            ra - X * scale / 3600 / np.cos(np.deg2rad(dec)), dec + Y * scale / 3600
        )
        coords = [y, x]
        raw = h["SCI"].data
        wt = h["WHT"].data
        factor = (
            p["PHOTFLAM"]
            * p["PHOTPLAM"] ** 2
            / 2.99792458e18
            * 1e32
            * (scale / 3600) ** 2
            / abs(np.linalg.det(w.pixel_scale_matrix))
        )
        a = nd.map_coordinates(np.nan_to_num(raw).astype(float), coords, order=3) * factor
        b = nd.map_coordinates(wt, coords, order=1) / p["EXPTIME"]
        return [key, url, hashlib.sha256(path.read_bytes()).hexdigest(), p["DATE-OBS"], p["EXPTIME"]], a, b


def align(a):
    def band(im):
        sm = nd.gaussian_filter(np.clip(im, -4, 45), 1.35)
        return (sm - nd.gaussian_filter(sm, 4)) / np.maximum(sm, 13)

    t = band(a)
    q = band(ref)
    mask = (abs(q) > 0.035) & (abs(X) < 105) & (abs(Y) < 105)
    for x, y in pos:
        mask &= np.hypot(X + size - x, Y + size - y) * scale > 0.95
    corr = signal.fftconvolve(t, (q * mask)[::-1, ::-1], mode="same")[
        size - 17 : size + 18, size - 17 : size + 18
    ]
    init = np.array(np.unravel_index(corr.argmax(), corr.shape)) - 17

    def fit(p):
        return (
            nd.map_coordinates(t, [Y[mask] + size + p[0], X[mask] + size + p[1]], order=1) - p[2] * q[mask]
        )

    p = least_squares(fit, [*init, 1.0], loss="soft_l1", f_scale=0.033).x
    return p[:2], np.corrcoef(fit(p) + p[2] * q[mask], q[mask])[0, 1]


def build():
    log = []
    stack = []
    for k in keys:
        info, a, wt = get(k)
        d, c = align(a)
        b = nd.shift(a, -d, order=3)
        b[nd.shift(wt, -d, order=1) < 0.6] = np.nan
        log.append([*info, *d, c])
        print(k, d.round(2), round(c, 3), flush=True)
        assert c > 0.8
        stack.append(b)
    pd.DataFrame(log, columns="id url sha256 date seconds dy dx corr".split()).to_csv(
        "hubble_inputs.csv", index=False
    )
    np.savez_compressed("hst140.npz", stack=stack)


if not Path("hst140.npz").exists():
    build()
stack = np.load("hst140.npz")["stack"]
rows = []
grid = np.mgrid[-10:11, -10:11].reshape(2, -1).T * 0.58 / scale + size
grid = grid[np.min(np.linalg.norm(grid[:, None, :] - pos[None, :, :], axis=-1), axis=1) * scale > 0.86]
x, y = np.vstack([pos, grid]).T.copy()
sb = nd.map_coordinates(ref, [y, x], order=1)
sb -= np.median(sb[2:])
for name, template in [("all", stack[:-1]), ("odd", stack[:-1:2]), ("even", stack[1:-1:2])]:
    diff = stack[-1] - np.median(template, axis=0)
    for r in [0.16, 0.22, 0.28]:
        f = sep.sum_circle(diff, x, y, r / scale, subpix=0, bkgann=(0.34 / scale, 0.48 / scale))[0]
        for i, label in enumerate("AB"):
            ctrl = f[2:][(sb[2:] > 0.35 * sb[i]) & (sb[2:] < 2.8 * sb[i]) & np.isfinite(f[2:])]
            assert len(ctrl) > 15 and np.isfinite(f[i])
            scat = 1.4826 * np.median(abs(ctrl - np.median(ctrl)))
            rows.append([name, label, r, len(ctrl), f[i] - np.median(ctrl), scat])
d = pd.DataFrame(rows, columns="reference image radius_arcsec ncontrol difference_nJy MAD_nJy".split())
print(d.round(2).to_string(index=False))
d.to_csv("hubble.csv", index=False)
