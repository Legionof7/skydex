"""Recreate the public Webb exposure set directly from the saved sources.csv.

Run only on a new empty working directory with sources.csv and scripts copied in.
"""

from access import *
from types import SimpleNamespace


def reload(r):
    band = r.tag[2:]
    fetch(
        SimpleNamespace(
            observation_id=r.obs,
            tag=r.tag,
            filter="F" + band + ("M" if band in {"210", "300", "410"} else "W"),
        )
    )
    with np.load(Path("raw") / (r.tag + "_" + r.obs + ".npz")) as z:
        assert str(z["sha256"]) == r.first_50457600_sha256, (r.obs, "archive may have reprocessed this CAL")


if __name__ == "__main__":
    Path("raw").mkdir(exist_ok=True)
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(reload, pd.read_csv("sources.csv").itertuples(index=False)))
