from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests, io, sys, hashlib, time, warnings
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

warnings.simplefilter("ignore", FITSFixedWarning)
warnings.filterwarnings("ignore", message="File may have been truncated")
centers = {"s": ("MACS0416", 64.039, -24.071, [])}


def fetch(r):
    name = r.observation_id
    fn = Path("raw") / (r.tag + "_" + name + ".npz")
    if fn.exists():
        return
    u = f"https://stpubdata.s3.amazonaws.com/jwst/public/{name[:7]}/{name[:13]}/{name}_cal.fits"
    for i in range(3):
        try:
            resp = requests.get(u, headers={"Range": "bytes=0-50457599"}, timeout=40)
            resp.raise_for_status()
            assert len(resp.content) == 50457600
            with fits.open(io.BytesIO(resp.content)) as h:
                p = h[0].header
                sc = h["SCI"].header
                assert (
                    sc["BUNIT"] == "MJy/sr"
                    and p["FILENAME"] == name + "_cal.fits"
                    and p["FILTER"] == r.filter
                )
                np.savez(
                    fn,
                    url=u,
                    sha256=hashlib.sha256(resp.content).hexdigest(),
                    header=sc.tostring(),
                    primary=p.tostring(),
                    im=h["SCI"].data,
                    err=h["ERR"].data,
                    dq=h["DQ"].data,
                    mid=p["EXPMID"],
                    exp=p["EFFEXPTM"],
                )
            print(fn, flush=True)
            return
        except requests.RequestException:
            if i == 2:
                raise
