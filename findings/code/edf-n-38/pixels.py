"""Optional full pixel checks from public archives. Work on a disposable copy."""

import hashlib
from pathlib import Path
import sys
import time

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import pandas as pd
from PIL import Image
import requests
from scipy import ndimage as nd

import frames
import holdout
import measure
import palomar_test as pt


def download(path, url, sha, offset=None, size=None):
    if not path.exists():
        time.sleep(1)
        headers = {} if offset is None else {"Range": f"bytes={offset}-{offset + size - 1}"}
        with requests.get(url, headers=headers, stream=True, timeout=90) as r:
            r.raise_for_status()
            if offset is not None:
                assert r.status_code == 206 and r.headers["Content-Range"].startswith(
                    f"bytes {offset}-{offset + size - 1}/"
                )
            data = r.content
            assert hashlib.sha256(data).hexdigest() == sha, (
                path,
                "new or different data; inspect before reuse",
            )
            path.write_bytes(data)
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == sha, path
    return data


def stacks():
    Path("frames").mkdir(exist_ok=True)
    d = pd.read_csv("flux.csv")
    hashes = {(t.obs, t.band): t.sha for t in d.itertuples()}
    hashes[2213, "VIS"] = "f3d7dfddd1717cba06cba476669b87e93c96e0d4cd01184db0e791505989275c"
    old = pd.read_csv("photometry.csv")
    for (obs, b), sha in hashes.items():
        t = measure.inv.loc[obs, b]
        url = t.cutout_access_url + f"&POS=CIRCLE,{measure.ra:.9f},{measure.dec:.9f},0.0032"
        f = Path(f"frames/38-{b}-{obs}.fits")
        download(f, url, sha)
        h = fits.getheader(f)
        if b == "VIS":
            assert abs(h["MJD-OBS"] - t.t_min) < 1e-5 and h["OBS_ID"] == obs
        if (obs, b) == (2704, "NIR_Y"):
            continue
        test = frames.get((38, b, obs, measure.ra, measure.dec, t.t_min, url))
        prev = old[(old.obs == obs) & (old.band == b)].iloc[0]
        np.testing.assert_allclose(
            [test["flux"], test["mad"]], [prev.measured, prev.local_mad], rtol=1e-5, atol=1e-7
        )
    y, x = np.mgrid[-40:41, -40:41]
    rad = np.hypot(x, y)

    def aperture(image):
        return (
            np.nansum(image[rad < 2.45])
            - np.nanmedian(image[(rad > 4) & (rad < 6)]) * (rad < 2.45).sum()
        )

    for b, group in old.groupby("band"):

        def read(obs):
            return np.load(f"frames/38-{b}-{obs}.npy")

        early = np.stack([read(obs) for obs in group.sort_values("mjd").query("mjd<60500").obs])
        base = np.nanmedian(early, axis=0)
        for t in group.itertuples():
            delta = read(t.obs) - base
            np.testing.assert_allclose(aperture(delta), t.difference, atol=1e-7)
            if b == "VIS" and 60500 < t.mjd < 60645:
                sky = [
                    aperture(np.roll(delta, (i, j), axis=(0, 1)))
                    for i in range(-30, 31, 6)
                    for j in range(-30, 31, 6)
                    if np.hypot(i, j) > 9
                ]
                assert (
                    np.isfinite(sky).sum() == t.n_control
                    and np.sum(sky >= np.float64(t.difference)) == t.n_control_ge
                )
        if b == "VIS":

            def pos(img):
                smooth = nd.gaussian_filter(np.nan_to_num(img), 0.9)
                at = np.unravel_index(np.where(rad < 4.5, smooth, -np.inf).argmax(), rad.shape)
                return 0.1 * x[at], 0.1 * y[at], smooth[at]

            for a, t in zip(
                [early, early[::2], early[1::2]], pd.read_csv("offsets.csv").itertuples(), strict=True
            ):
                ref = np.nanmedian(a, axis=0)
                np.testing.assert_allclose(
                    [*pos(ref), *pos(read(2989) - ref)],
                    [t.xref, t.yref, t.ref_peak, t.xdiff, t.ydiff, t.diff_peak],
                    atol=1e-7,
                )
            for label, img in [
                ("pre", base),
                ("aug04", read(2989)),
                ("sep28", read(4022)),
                ("nov30", read(5027)),
            ]:
                render(img[10:71, 10:71], 0.002, -1.4, 5.9, Path(f"vis-{label}.png"))
    if "stars" in sys.argv:
        measure.fetch()
    measure.science()


def quadrants():
    folder = Path("quads")
    folder.mkdir(exist_ok=True)
    flags = pd.read_csv("flag_checks.csv").set_index("cal_id")
    for t in pd.read_csv("detectors.csv").itertuples():
        f = flags.loc[t.cal_id]

        def part(start, size, sha):
            name = t.url.split("file_name=")[-1]
            return download(folder / f"{name}_{start}_{size}", t.url, sha, start, size)

        step = 2 * 16934400
        h = fits.Header.fromstring(part(t.header_start, 8640, t.header_sha))
        fh = fits.Header.fromstring(part(t.header_start + step, 8640, f.flag_header_sha))
        assert (
            h["EXTNAME"] == t.quad
            and fh["EXTNAME"] == t.flag_ext
            and abs(h["MJD-OBS"] - t.mjd) < 0.00002
        )
        px, py = WCS(h).world_to_pixel_values(measure.ra, measure.dec)
        assert np.hypot(px - t.px, py - t.py) < 1e-5
        a = np.frombuffer(part(t.data_start, 31 * 8192, t.data_sha), ">f4").reshape(31, 2048)
        m = np.frombuffer(part(t.data_start + step, 31 * 8192, t.flag_sha), ">i4").reshape(a.shape)
        mask = m.astype("i8") * fh.get("BSCALE", 1) + fh.get("BZERO", 0)
        safe = (mask.astype("i8") & ~(1 << 24)) == 0
        r = np.hypot(np.arange(31)[:, None] - (t.py - round(t.py) + 15), np.arange(2048)[None, :] - t.px)
        ap = r < 3.4
        sky = (r > 6) & (r < 11)
        image = nd.gaussian_filter(np.nan_to_num(a - np.nanmedian(a[sky])), 0.65)
        dist = r.flat[np.where(r < 5, image, -np.inf).argmax()]
        assert abs(dist - f.peak_dist_px) < 1e-5 and (~safe[ap]).sum() == f.flagged_aperture_pixels
        clean = safe[ap].all() and np.isfinite(a[ap]).all() and (sky & safe).sum() > 80
        assert (clean and dist < 1) == f.centered_clear
        if clean:
            val = (
                (a[ap] - np.nanmedian(a[sky & safe])).sum()
                * 10 ** ((23.9 - float(h["MAGZEROP"])) / 2.5)
                / h["EXPTIME"]
            )
            np.testing.assert_allclose(val, f.clear_flux_microJy, rtol=1e-5)
    print("Rechecked SCI and FLG strips:", len(flags))


def render(img, scale, lo, hi, path):
    pixels = np.clip((np.arcsinh(img[::-1] / scale) - lo) / (hi - lo), 0, 1)
    im = Image.fromarray(np.rint(255 * pixels).astype("uint8")).resize(
        (512, 512), Image.Resampling.BICUBIC
    )
    im.save(path, quality=82, method=6)


def palomar():
    folder = Path("palomar")
    folder.mkdir(exist_ok=True)
    original = pd.read_csv("palomar.csv").query('status=="ok"')
    more = pd.read_csv("extend.csv")
    for t in pd.concat([original, more]).itertuples():
        download(folder / f"{t.pid}.fits", t.url, t.sha)
    pt.test()
    np.savez_compressed(
        "extend.npz", pid=more.pid.values, flux=np.array([pt.one(t) for t in more.itertuples()])
    )
    holdout.compute()
    # Direct images only. Smoothing, reprojection and clipping are for display, never photometry.
    dy, dx = np.mgrid[-32:33, -32:33] * 0.5
    for phase, g in original.query('band=="zr"').groupby("phase"):
        ims = []
        for t in g.itertuples():
            z, h = fits.getdata(folder / f"{t.pid}.fits", header=True)
            px, py = WCS(h).all_world2pix(
                pt.RA - dx / 3600 / np.cos(np.deg2rad(pt.DEC)), pt.DEC + dy / 3600, 0
            )
            z = (np.nan_to_num(z, nan=np.nanmedian(z)) - np.nanmedian(z)) * 10 ** (
                (23.9 - h["MAGZP"]) / 2.5
            )
            im = nd.map_coordinates(
                nd.gaussian_filter(z, np.sqrt(2.8**2 - t.seeing**2) / 2.355), [py, px], order=3
            )
            ims.append(im - np.nanmedian(im))
        a = np.stack(ims)
        m = np.median(a, axis=0)
        s = 1.4826 * np.median(abs(a - m), axis=0)
        stack = np.average(
            np.clip(a, m - 5 * s, m + 5 * s), axis=0, weights=10 ** (0.8 * (g.maglimit - 20))
        )
        render(stack[10:55, 10:55], 0.14, -1.1, 2.45, Path(f"{phase}.webp"))


if __name__ == "__main__":
    for key, func, tables in [
        ("euclid", stacks, ["flux", "starcheck"]),
        ("detectors", quadrants, []),
        ("ztf", palomar, ["palomar-results", "cal-palomar", "window", "pal"]),
    ]:
        if len(sys.argv) > 1 and key not in sys.argv:
            continue
        saved = {name: pd.read_csv(name + ".csv") for name in tables}
        func()
        for name, old in saved.items():
            pd.testing.assert_frame_equal(
                old, pd.read_csv(name + ".csv"), check_dtype=False, atol=1e-5, rtol=1e-5
            )
        print("Verified", key, flush=True)
