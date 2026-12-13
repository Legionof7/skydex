"""Independent Palomar test. Freeze the coordinates and the windows from Euclid, before measuring any ZTF pixels."""

from pathlib import Path
import time, requests, hashlib, warnings
import pandas as pd, numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

warnings.simplefilter("ignore", FITSFixedWarning)
RA, DEC = 267.880133574, 65.538142607
root = "https://irsa.ipac.caltech.edu/ibe/"
query = (
    root
    + "search/ztf/products/sci?POS=267.880133574%2C65.538142607&ct=csv&where=obsjd%3E2460380%20and%20obsjd%3C2460630"
)
folder = Path("palomar")
session = requests.Session()


def plan():
    if not Path("ztf38.csv").exists():
        ans = requests.get(query, timeout=90)
        ans.raise_for_status()
        Path("ztf38.csv").write_bytes(ans.content)
    s = pd.read_csv("ztf38.csv")
    assert s.pid.is_unique
    s["mjd"] = s.obsjd - 2400000.5
    s["phase"] = np.select(
        [s.mjd < 60485, s.mjd.between(60505, 60545), s.mjd >= 60585],
        ["before", "bright", "late"],
        "omit",
    )
    s = s[
        (s.infobits == 0)
        & (s.seeing <= 2.7)
        & (s.maglimit >= 20.2)
        & (s.fid <= 2)
        & s.field.isin([825, 826])
        & (s.phase != "omit")
    ]
    return (
        s.sort_values("maglimit", ascending=False)
        .groupby(["field", "filtercode", "phase"])
        .head(50)
        .sort_values("mjd")
    )


def get(r):
    f = str(r.filefracday)
    name = f"ztf_{f}_{r.field:06d}_{r.filtercode}_c{r.ccdid:02d}_o_q{r.qid}_sciimg.fits"
    url = (
        root
        + f"data/ztf/products/sci/{f[:4]}/{f[4:8]}/{f[8:]}/{name}?center={RA},{DEC}&size=120px&gzip=false"
    )
    path = folder / f"{r.pid}.fits"
    record = dict(
        pid=r.pid,
        mjd=r.mjd,
        phase=r.phase,
        field=r.field,
        band=r.filtercode,
        maglimit=r.maglimit,
        seeing=r.seeing,
        url=url,
    )
    try:
        if not path.exists():
            time.sleep(1.25)
            res = session.get(url, timeout=35)
            if res.status_code in (429, 503):
                time.sleep(max(float(res.headers.get("Retry-After", "0")), 3))
            res.raise_for_status()
            if not res.content.startswith(b"SIMPLE"):
                return dict(**record, status="not FITS")
            path.write_bytes(res.content)
        data, h = fits.getdata(path, header=True)
        assert abs(h["OBSMJD"] - r.mjd) < 1e-4 and h["DBPID"] == r.pid
        x, y = WCS(h).world_to_pixel_values(RA, DEC)
        assert min(x, y, data.shape[1] - x, data.shape[0] - y) > 50
        return dict(**record, status="ok", sha=hashlib.sha256(path.read_bytes()).hexdigest())
    except Exception as e:
        return dict(**record, status=type(e).__name__ + ": " + str(e)[:50])


if __name__ == "__main__":
    folder.mkdir(exist_ok=True)
    s = plan()
    print(s.groupby(["field", "filtercode", "phase"]).size(), len(s), flush=True)
    rows = []
    for v in map(get, s.itertuples()):
        rows.append(v)
        if len(rows) % 25 == 0 or len(rows) == 1:
            print(len(rows), v["status"], flush=True)
            pd.DataFrame(rows).to_csv("palomar.csv", index=False)
    d = pd.DataFrame(rows)
    d.to_csv("palomar.csv", index=False)
    print(d.groupby(["phase", "band", "status"]).size())
