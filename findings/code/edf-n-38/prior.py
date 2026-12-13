"""Read-only refresh. Never turn a timeout, malformed page or failed control into zero matches."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import io
from pathlib import Path
import zipfile

from astropy.coordinates import SkyCoord
import numpy as np
import pandas as pd
import requests

target = (267.8801335742594, 65.53814260684344)
rr = (291.366, 42.7844)
ztf = (268.2379883, 64.6822668)  # AT 2024abst
tap = {
    "SIMBAD": (
        "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
        "basic",
        "main_id,ra,dec,otype",
        12,
    ),
    "Gaia": (
        "https://gea.esac.esa.int/tap-server/tap/sync",
        "gaiadr4.gaia_source",
        "source_id,ra,dec",
        5,
    ),
    "NED": ("https://ned.ipac.caltech.edu/tap/sync", "NEDTAP.objdir", "prefname,ra,dec,prefphytype", 10),
}


def tns():
    url = "https://www.wis-tns.org/sites/default/files/tns_public_objects/tns_public_objects.csv.zip"
    r = requests.get(
        url,
        headers={"User-Agent": 'tns_marker{"tns_id":0,"type":"guest","name":"Amp archival search"}'},
        timeout=100,
    )
    r.raise_for_status()
    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
        stamp = z.open(z.namelist()[0]).readline().decode().strip()
    df = pd.read_csv(
        io.BytesIO(r.content),
        compression="zip",
        skiprows=1,
        usecols=["name", "ra", "declination", "time_received"],
    )
    assert len(df) > 210000 and df[["ra", "declination"]].notna().all().all()
    coords = SkyCoord(df.ra, df.declination, unit="deg")
    assert (coords.separation(SkyCoord(*ztf, unit="deg")).arcsec[df.name == "2024abst"] < 1).any()
    sep = coords.separation(SkyCoord(*target, unit="deg")).arcsec
    assert np.isfinite(sep).all()
    Path("tns.zip").write_bytes(r.content)
    return f"TNS {stamp} UTC, {len(df)} rows, latest {df.time_received.max()}, SHA256 {sha256(r.content).hexdigest()}, nearest {df.name.iloc[sep.argmin()]} {sep.min():.4f} arcsec, within 60 arcsec: {(sep < 60).sum()}"


def search(db, point):
    a, d = point
    if db in tap:
        url, table, cols, radius = tap[db]
        query = f"SELECT {cols} FROM {table} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a},{d},{radius / 3600}))"
        r = requests.get(
            url, params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query), timeout=60
        )
        r.raise_for_status()
        table = pd.read_csv(io.BytesIO(r.content), dtype=str)
        assert list(table.columns) == cols.split(",")
        rows = [(s.iloc[0], float(s.ra), float(s.dec)) for _, s in table.iterrows()]
    elif db == "ALeRCE":
        r = requests.get(
            "https://api.alerce.online/ztf/v1/objects/",
            params=dict(ra=a, dec=d, radius=8, page=1, page_size=50, count="true"),
            timeout=60,
        )
        r.raise_for_status()
        j = r.json()
        assert len(j["items"]) == j["total"] and not j["has_next"]
        rows = [(t["oid"], t["meanra"], t["meandec"]) for t in j["items"]]
    elif db == "Fink":
        r = requests.post(
            "https://api.ztf.fink-portal.org/api/v1/conesearch",
            json={"ra": a, "dec": d, "radius": 10},
            timeout=60,
        )
        r.raise_for_status()
        j = r.json()
        assert isinstance(j, list)
        rows = [(t["i:objectId"], t["i:ra"], t["i:dec"]) for t in j]
    elif db == "VSX":
        r = requests.get(
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={
                "-source": "B/vsx/vsx",
                "-c": f"{a:.7f} {d:.7f}",
                "-c.rs": 60,
                "-out": "_r,Name,Type,RAJ2000,DEJ2000",
                "-out.max": 100,
            },
            timeout=60,
        )
        r.raise_for_status()
        assert (
            "#Name: B/vsx/vsx" in r.text
            and "#Column\tDEJ2000" in r.text
            and "error" not in r.text.lower()
        )
        rows = []
        for line in r.text.splitlines():
            if line.lstrip()[:1].isdigit():
                _, name, _, x, y = line.split("\t")
                rows.append((name.strip(), float(x), float(y)))
        assert len(rows) < 100
    return [
        (
            key,
            round(float(SkyCoord(ra, dec, unit="deg").separation(SkyCoord(a, d, unit="deg")).arcsec), 3),
        )
        for key, ra, dec in rows
    ]


def check(db):
    try:
        if db == "TNS":
            return tns()
        pos, name = {
            "NED": ((267.8762042, 65.5399579), "J175130.28"),
            "Gaia": (rr, "2125982599343482624"),
            "ALeRCE": (ztf, "ZTF24abtkbhs"),
            "Fink": (ztf, "ZTF24abtkbhs"),
        }.get(db, (rr, "RR Lyr"))
        c = search(db, pos)
        assert any(name in key for key, _ in c), c
        return f"{db}: positive control {name}; target cone (ID, arcsec) {search(db, target)}"
    except Exception as e:
        return f"{db}: INCONCLUSIVE {type(e).__name__}: {e}"


if __name__ == "__main__":
    with ThreadPoolExecutor(4) as pool:
        results = list(pool.map(check, ["TNS", *tap, "ALeRCE", "Fink", "VSX"]))
    print("\n".join(results))
    if any("INCONCLUSIVE" in s for s in results):
        raise SystemExit(1)
