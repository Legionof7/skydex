"""Small independent cone-query replay for the host and spectroscopy. No spectrum is required for the fit."""

from concurrent.futures import ThreadPoolExecutor
import io
import sys
from astropy.coordinates import SkyCoord
import requests
import pandas as pd
from prior import target

esa = "https://eas.esac.esa.int/tap-server/tap/sync"
dl = "https://datalab.noirlab.edu/tap/sync"
source = "m.object_id,m.right_ascension AS ra,m.declination AS dec,p.phz_median,p.phz_70_int"
host = "dr1.mer_catalogue_deep_survey AS m LEFT JOIN dr1.phz_photo_z_deep_survey AS p ON m.object_id=p.object_id"
queries = [
    (esa, host, source, "m.right_ascension", "m.declination", 6),
    (
        esa,
        "dr1.spectra_source_deep_visits",
        "source_id,ra_obj AS ra,dec_obj AS dec",
        "ra_obj",
        "dec_obj",
        6,
    ),
    (esa, "dr1.spectra_source_deep", "source_id,ra_obj AS ra,dec_obj AS dec", "ra_obj", "dec_obj", 8),
    (
        dl,
        "desi_dr1.zpix",
        "targetid,mean_fiber_ra AS ra,mean_fiber_dec AS dec,z,zwarn",
        "mean_fiber_ra",
        "mean_fiber_dec",
        72,
    ),
    (dl, "sdss_dr17.specobj", "specobjid,ra,dec,z,zwarning", "ra", "dec", 72),
]


def inspect(job):
    url, table, cols, x, y, r = job
    a, d = target
    if url == esa:
        region = f"1=CONTAINS(POINT({x},{y}),CIRCLE({a},{d},{r / 3600}))"
    else:
        region = f"q3c_radial_query({x},{y},{a},{d},{r / 3600})"
    query = f"SELECT {cols} FROM {table} WHERE {region}"
    result = requests.get(
        url, params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query), timeout=90
    )
    result.raise_for_status()
    if result.content.lstrip().startswith(b"<"):
        raise RuntimeError(f"{table}: archive returned XML or HTML, not a CSV. Query inconclusive.")
    df = pd.read_csv(io.BytesIO(result.content), dtype=str)
    return summarize(table, r, df)


def summarize(table, r, df):
    df["arcsec"] = (
        SkyCoord(df.ra.astype(float), df.dec.astype(float), unit="deg")
        .separation(SkyCoord(*target, unit="deg"))
        .arcsec
    )
    assert df.arcsec.notna().all() and len(df) < 10000
    return (
        table.split()[0],
        r,
        len(df),
        int((df.arcsec < 2).sum()),
        df.nsmallest(1, "arcsec").to_dict("records"),
    )


if __name__ == "__main__":
    for file, x, y in [
        ("desi", "mean_fiber_ra", "mean_fiber_dec"),
        ("sdss", "ra", "dec"),
        ("ssdf", "RA", "DEC"),
    ]:
        saved = pd.read_csv(file + ".csv", dtype=str).rename(columns={x: "ra", y: "dec"})
        print(*summarize(file, "saved", saved))
    with ThreadPoolExecutor(3) as pool:
        for line in pool.map(inspect, queries if "--refresh-datalab" in sys.argv else queries[:3]):
            print(*line, flush=True)
