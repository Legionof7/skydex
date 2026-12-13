"""Native-pixel aperture photometry. See pixels.py for the input manifest."""

from pathlib import Path
import warnings, sys, hashlib, requests, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, sep
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

warnings.simplefilter("ignore", FITSFixedWarning)
ra, dec = 267.8801335742594, 65.53814260684344
inv = pd.read_csv("inventory.csv").drop_duplicates(["obs_id", "filter"]).set_index(["obs_id", "filter"])
stars = pd.read_csv("stars.csv")
stars["d"] = np.hypot((stars.ra - ra) * 0.414, stars.dec - dec) * 3600
stars = stars.query("12<f<135 and 12<j<320").nsmallest(7, "d")
folder = Path("stars")
folder.mkdir(exist_ok=True)


def measure(path, x, y, band, center=False):
    a, h = fits.getdata(path, header=True)
    w = WCS(h)
    px, py = map(float, w.world_to_pixel_values(x, y))
    pix = 3600 * np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))
    vis = band == "VIS"
    assert float(h["MAGZEROP" if vis else "ZPAB"]) == 23.9
    a = np.ascontiguousarray(a, dtype=float)

    def rad():
        return pix * np.hypot(*[v - c for v, c in zip(np.indices(a.shape), [py, px])])

    if center:
        for _ in range(4):
            r = rad()
            p = r < (0.38 if vis else 0.68)
            yy, xx = np.where(p)
            data = a[p] - np.nanmedian(a[(r > 1.6) & (r < 2.6)])
            assert np.isfinite(data).all() and data.sum() > 3
            px, py = xx @ data / data.sum(), yy @ data / data.sum()
    r = rad()
    assert min(px, py, a.shape[1] - px, a.shape[0] - py) * pix > 3.6
    a0 = 0.3 if vis else 0.56
    assert np.all(np.isfinite(a[r < a0])) and np.all(a[r < a0] != 0)

    def ap(radius, sky):
        return sep.sum_circle(a, [px], [py], radius / pix, bkgann=tuple(np.array(sky) / pix), subpix=0)[
            0
        ][0]

    small = ap(a0, (2.2 * a0, 3.3 * a0))
    wide = ap(a0 * 1.45, (2.2 * a0, 3.3 * a0))
    return dict(
        small=small,
        wide=wide,
        F12=ap(1.2, (2.6, 3.5)),
        F20=ap(2.0, (2.6, 3.5)),
        F25=ap(2.5, (2.6, 3.5)),
        peak=np.max(a[r < a0]),
        sat=h["SATURATE"],
        sha=hashlib.sha256(path.read_bytes()).hexdigest(),
    )


def get(job):
    star, obs, b = job
    path = folder / f"{star.object_id}-{obs}-{b}.fits"
    url = inv.loc[(obs, b), "cutout_access_url"] + f"&POS=CIRCLE,{star.ra:.9f},{star.dec:.9f},0.0018"
    out = dict(star=star.object_id, obs=obs, band=b, url=url)
    try:
        if not path.exists():
            time.sleep(0.35)
            r = requests.get(url, timeout=45)
            r.raise_for_status()
            assert r.content.startswith(b"SIMPLE")
            path.write_bytes(r.content)
        return dict(**out, **measure(path, star.ra, star.dec, b, True), status="ok")
    except Exception as e:
        return dict(**out, status=type(e).__name__)


def fetch():
    jobs = [
        (s, o, b)
        for o in (2989, 3348, 4022)
        for b in ("VIS", "NIR_Y", "NIR_J", "NIR_H")
        for s in stars.itertuples()
    ]
    with ThreadPoolExecutor(4) as pool:
        res = []
        for v in pool.map(get, jobs):
            res.append(v)
            if len(res) % 14 == 0:
                print(len(res), v["status"], flush=True)
                pd.DataFrame(res).to_csv("starcheck.csv", index=False)


def mad(x):
    return 1.4826 * np.nanmedian(abs(x - np.nanmedian(x)))


def science():
    st = pd.read_csv("starcheck.csv").query('status=="ok" and peak<0.9*sat').copy()
    st["apcor"] = st.F20 / st.small
    st["widecor"] = st.F20 / st.wide
    st["growth"] = st.F25 / st.F20
    print(
        st.groupby("band")
        .agg({"apcor": ["count", "median", mad], "widecor": ["median", mad], "growth": ["median", mad]})
        .round(4)
    )
    print(st.groupby(["band", "obs"]).apcor.median().round(3))
    cal = st.groupby("band")[["apcor", "widecor"]].median()
    data = pd.read_csv("photometry.csv").query("masked==0")
    res = []
    for t in data.itertuples():
        v = measure(Path(f"frames/38-{t.band}-{t.obs}.fits"), ra, dec, t.band)
        res.append(dict(band=t.band, obs=t.obs, mjd=t.mjd, mad=t.local_mad, old=t.difference, **v))
    b = "NIR_Y"
    o = 2704
    v = measure(Path("frames/38-NIR_Y-2704.fits"), ra, dec, b)
    res.append(dict(band=b, obs=o, mjd=inv.loc[(o, b), "t_min"], mad=0.10, old=np.nan, **v))
    d = pd.DataFrame(res).sort_values("mjd").join(cal, on="band")
    d["flux"] = 0.0
    d["alt"] = 0.0
    d["err"] = 0.0
    for b, t in d.groupby("band"):
        ref = t[t.mjd < 60500]
        print(b, "pre", len(ref), ref.small.median(), mad(ref.small))
        d.loc[t.index, "flux"] = (t.small - ref.small.median()) * t.apcor
        d.loc[t.index, "alt"] = (t.wide - ref.wide.median()) * t.widecor
        d.loc[t.index, "err"] = np.maximum(1.2 * t["mad"], mad(ref.small)) * t.apcor
    print(
        d.query("60500<mjd<60600")[["band", "mjd", "small", "flux", "alt", "err"]]
        .round(3)
        .to_string(index=False)
    )
    d.to_csv("flux.csv", index=False)


if __name__ == "__main__":
    if "fetch" in sys.argv:
        fetch()
    science()
