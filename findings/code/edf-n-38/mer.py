"""Public Euclid DR1 EDF-N single-visit MER search inputs, plus image inventories."""

import hashlib
import io
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import requests

fields = {
    "south": (268.81, 64.82, 0.245),
    "east": (269.96, 65.44, 0.245),
    "west": (268.15, 65.68, 0.245),
}
url = "https://eas.esac.esa.int/tap-server/tap/sync"


def tap(query, path, endpoint=url):
    f = Path(path)
    if not f.exists():
        r = requests.get(
            endpoint,
            params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=900000, QUERY=query),
            timeout=145,
        )
        if r.status_code != 200 or r.content[:1] == b"<":
            raise ValueError((r.status_code, r.text[:550]))
        t = pd.read_csv(io.BytesIO(r.content))
        assert len(t) < 900000
        f.write_bytes(r.content)
        print(path, len(t), hashlib.sha256(r.content).hexdigest(), flush=True)
        return t
    return pd.read_csv(f)


def inventory(x, y, path):
    return tap(
        f"SELECT obs_id,filter,dataproduct_subtype,t_min,t_max,file_name,cutout_access_url FROM ivoa.obscore WHERE environment='DR1' AND dataproduct_subtype in ('DpdVisStackedFrame','DpdNirStackedFrame') AND 1=CONTAINS(POINT({x},{y}),s_region)",
        path,
    )


def load(k):
    a, b, r = fields[k]
    sql = f" FROM dr1.mer_catalogue_deep_visits WHERE 1=CONTAINS(POINT(right_ascension,declination),CIRCLE({a},{b},{r})) AND flux_vis_1fwhm_aper>0.14 AND flux_vis_1fwhm_aper>5*fluxerr_vis_1fwhm_aper"
    cols = "object_id,right_ascension as ra,declination as de,patch_id_list as patch,flux_vis_1fwhm_aper as flux,fluxerr_vis_1fwhm_aper as err,flux_vis_2fwhm_aper as wide,flag_vis,det_quality_flag"
    df = tap("SELECT " + cols + sql, f"{k}.bulk")
    count = tap(
        "SELECT patch_id_list as patch,count(*) as n" + sql + " GROUP BY patch_id_list", f"{k}.counts"
    )
    assert df.groupby("patch").size().to_dict() == count.set_index("patch").n.to_dict()
    print(k, len(df), count.to_string(index=False), flush=True)
    return df


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        jobs = [pool.submit(load, k) for k in sys.argv[1:]]
        for j in jobs:
            try:
                j.result()
            except Exception as e:
                print(e)
