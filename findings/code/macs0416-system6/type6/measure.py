"""Calibrated aperture photometry at fixed positions on two reductions of one visit."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import ndimage as nd
import sep

webb = Path("../webb")
bands = ["F150W", "F210M", "F300M", "F444W"]
tags = ["3150", "5210", "1300", "0444"]


def build():
    xy0 = pd.read_csv(webb / "psf.csv").groupby("id")[["ra", "dec"]].median().to_numpy()
    mosaics = pd.read_csv(webb / "mosaics.csv", dtype={"tag": str}).set_index("tag")

    def xy(zero, pixel):
        return (xy0 - zero) * [-3600 * np.cos(np.deg2rad(zero[1])), 3600] / pixel

    cut = {}
    for j, o in enumerate(tags):
        n = "2" + o[1:]
        pix = 0.0315 if j < 2 else 0.063
        zero = [64.04225, -24.06242] if j < 2 else [64.039, -24.071]
        p = xy(zero, pix) + 1024
        cx, cy = np.rint(p.mean(0)).astype(int)
        size = round(7.7 / pix)
        sl = np.s_[cy - size : cy + size + 1, cx - size : cx + size + 1]

        def stack(t):
            with np.load(webb / f"stack/s{t}.npz") as v:
                return np.where(v["sw"][sl] > 0, v["avg"][sl], np.nan)

        def i2d(t):
            with np.load(webb / f"i2d/{t}.npz") as v:
                shift = -mosaics.loc[t, ["dy", "dx"]].to_numpy(float)
                return np.where(
                    nd.shift(v["valid"].astype(float), shift, order=1) > 0.99,
                    nd.shift(v["img"], shift, order=3),
                    np.nan,
                )

        for name, r, q, positions, px in [
            ("cal", stack(o), stack(n), p - [cx, cy] + size, pix),
            (
                "i2d",
                i2d(o),
                i2d(n),
                xy([64.04225, -24.06242], 0.03) + 280 + mosaics.loc[o, ["tie_x", "tie_y"]].to_numpy(float),
                0.03,
            ),
        ]:
            key = name + o[1:]
            cut[key] = np.stack([r, q])
            cut[key + "pos"] = positions
            cut[key + "pix"] = px
    np.savez_compressed("local.npz", **cut)


def measure():
    if not Path("local.npz").exists():
        build()
    z = np.load("local.npz")
    ee = pd.read_csv("ee.csv")
    out = []
    comp = {}

    def mad(x):
        return 1.4826 * np.median(abs(x - np.median(x)))

    for j, band in enumerate(bands):
        sw = j < 2
        unit = 0.03075 if sw else 0.063
        curves = list(ee[ee["filter"] == band].groupby("branch"))
        for reduction in ["i2d", "cal"]:
            k = reduction + band[1:4]
            ref, now = z[k]
            pos = z[k + "pos"]
            scale = float(z[k + "pix"])
            grid = np.mgrid[-15:16, -15:16].reshape(2, -1).T * 0.44 / scale + pos.mean(axis=0)
            grid = grid[
                np.min(np.linalg.norm(grid[:, None, :] - pos[None, :, :], axis=-1), axis=1) * scale > 0.74
            ]
            x, y = np.vstack([pos, grid]).T.copy()
            diff = np.ascontiguousarray(now - ref, dtype=float)
            surf = nd.map_coordinates(nd.gaussian_filter(np.nan_to_num(ref), 0.07 / scale), [y, x], order=1)
            surf -= np.median(surf[2:])
            for method, radius, r1, r2 in [
                ("base", 0.115 if sw else 0.18, 0.27, 0.38),
                ("core", 0.085 if sw else 0.14, 0.22, 0.32),
                ("wide", 0.16 if sw else 0.235, 0.33, 0.45),
                ("far", 0.115 if sw else 0.18, 0.45, 0.6),
            ]:

                def corr(curve):
                    a, b, c = np.interp(np.array([radius, r1, r2]) / unit, curve.radius, curve.eefraction)
                    return a - (c - b) * radius**2 / (r2**2 - r1**2)

                es = np.array([corr(curve) for _, curve in curves])
                e = es[0]
                val = (
                    sep.sum_circle(diff, x, y, radius / scale, subpix=0, bkgann=(r1 / scale, r2 / scale))[0]
                    * (scale / 206264.806) ** 2
                    * 1e15
                    / e
                )
                ok = (np.arange(len(x)) >= 2) & np.isfinite(val)
                comp[k + method] = np.stack([x, y, surf, val])
                for i, src in enumerate("AB"):
                    mask = ok & (surf > surf[i] * 0.45) & (surf < surf[i] * 2.2)
                    control = val[mask]
                    assert len(control) > 25
                    bg = np.median(control)
                    sigma = mad(control)
                    v = val[i] - bg
                    out.append(
                        [
                            reduction,
                            method,
                            src,
                            band,
                            radius,
                            r1,
                            r2,
                            e,
                            es.min(),
                            es.max(),
                            len(control),
                            bg,
                            v,
                            sigma,
                            mad(val[ok]),
                            31.4 - 2.5 * np.log10(v),
                        ]
                    )
    d = pd.DataFrame(
        out,
        columns="product method image band radius inner outer ee ee_lo ee_hi nctrl bg flux noise all_noise AB".split(),
    )
    d.to_csv("phot.csv", index=False)
    np.savez_compressed("controls.npz", **comp)
    print(d.query('method=="base"').round(3).to_string(index=False))
    print(d.pivot(index=["product", "method"], columns=["image", "band"], values="flux").round(1))
    pivot = d.pivot(index=["product", "method", "band"], columns="image", values="flux")
    print((pivot.A / pivot.B).unstack().round(3))
    print(
        "color A minus B",
        ((pivot.A / pivot.B).unstack().apply(lambda t: -2.5 * np.log10(t / t["F300M"]), axis=1)).round(3),
    )


if __name__ == "__main__":
    measure()
