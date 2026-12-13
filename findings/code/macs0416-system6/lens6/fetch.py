"""Public CLASH-VLT maps (small strips via HTTP range) and model parameters."""

from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path

from astropy.io import fits
import numpy as np
import requests

base = "https://www.fe.infn.it/astro/lensing/M0416_"
model = "Caminha16/lenstool_files/MACS0416_lenstool_Caminha2016_best_params.par"
files = {"Caminha16.par": model, "arcs.cat": "Bergamini22/obs_arcs.cat"}
for yr in [19, 20, 22]:
    files[f"Bergamini{yr}.par"] = f"Bergamini{yr}/best.par"
fields = ["deflect_X_arcsec", "deflect_Y_arcsec", "gamma", "kappa", "magnification_z2"]
for key in fields:
    files[key] = f"Caminha16/{key}.fits"


def get(url, first=None, last=None):
    headers = {} if first is None else {"Range": f"bytes={first}-{last}"}
    r = requests.get(url, headers=headers, timeout=50)
    r.raise_for_status()
    if headers:
        assert r.status_code == 206 and len(r.content) == last - first + 1
    return r.content


def fetch(key):
    url = base + files[key]
    if key not in fields:
        data = get(url)
        Path(key).write_bytes(data)
        return key, url, hashlib.sha256(data).hexdigest(), None
    header = get(url, 0, 2879)
    h = fits.Header.fromstring(header)
    assert h["BITPIX"] == -32 and h["NAXIS1"] == 5000 and h["NAXIS2"] == 5000
    if key == fields[0]:
        Path("map.hdr").write_bytes(header)
    data = get(url, 2880 + 2300 * 20000, 2879 + 2920 * 20000)
    cut = np.frombuffer(data, ">f4").reshape(-1, 5000)[:, 1900:2400].copy()
    return key, url, hashlib.sha256(header + data).hexdigest(), cut


if __name__ == "__main__":
    with ThreadPoolExecutor(4) as pool:
        results = list(pool.map(fetch, files))
    np.savez_compressed("maps.npz", **{k: a for k, _, _, a in results if a is not None})
    with open("inputs.csv", "w") as f:
        print("id,url,sha256_whole_or_header_and_rows_2300_to_2919", file=f)
        for k, url, digest, _ in results:
            print(k, url, digest, sep=",", file=f)
