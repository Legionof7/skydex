"""Replay the reported comparisons from the archived measurement tables, without downloading images."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from shutil import copy2
import numpy as np
import pandas as pd
from astropy.time import Time
import yaml


def read(name):
    # Parse viewer columns exactly as YAML does, including the last decimal place.
    return pd.read_csv(name + ".csv", converters={k: float for k in ["mjd", "flux", "err"]})


def measurements():
    m = read("flux")
    assert not m.duplicated(["band", "obs"]).any() and m.sha.is_unique
    star = read("starcheck").query('status=="ok" and peak<0.9*sat')
    print("Stellar calibrations:", len(star), "of", len(read("starcheck")))
    for band, t in m.groupby("band"):
        s = star[star.band == band]
        factor = (s.F20 / s.small).median()
        early = t[t.mjd < 60500]
        base = early.small.median()
        noise = 1.4826 * (early.small - base).abs().median()
        np.testing.assert_allclose((t.small - base) * factor, t.flux, atol=1e-10)
        np.testing.assert_allclose(factor * np.maximum(noise, 1.2 * t["mad"]), t.err, atol=1e-10)
        print(band, len(early), "baseline frames; correction", factor)
    core = m.query("60500<mjd<60600")
    peak = core.query('band=="VIS"').nlargest(1, "flux").iloc[0]
    print("Brightest VIS visit:", Time(peak.mjd, format="mjd").iso, peak.flux, peak.err)
    print(
        m.query("60483.9<mjd<60645").pivot(index="obs", columns="band", values=["flux", "err"]).round(4)
    )
    q = read("flag_checks").query("centered_clear")
    print("Clear VIS exposures:", len(q), "from", q.obs.nunique(), "visits")
    print("Catalog screen:", read("cuts").sum(numeric_only=True).to_dict())
    subprocess.run([sys.executable, "-B", "control.py"], check=True)
    p = read("cal-palomar")
    assert p.pid.is_unique and p.sha.is_unique
    print("Palomar:", p.groupby(["phase", "band"]).size())
    print("Detection checks:", read("palomar-results").query('when=="bright"'))
    print("Calibrated:", read("window").round(3))
    print(
        "November:",
        read("hold-nov").query('band=="VIS"')[["obs", "flux", "err", "hsiao", "snana-2007pg"]],
    )
    bins = read("pal").query('method=="Gaussian" and 60495<mjd<60585')
    for key in ["hsiao", "salt3-nir", "snana-2007pg"]:
        e = (bins[key] - bins.flux) / bins.err
        assert e.notna().all()
        print(key, len(e), "bins,", bins.n.sum(), "frames, RMS", np.sqrt(np.mean(e**2)))
    for table in ["variants", "timing", "joint"]:
        for mode, g in read(table).groupby("mode"):
            print(
                mode,
                len(g),
                "templates, best by type:",
                g.groupby("kind").score.min().nsmallest(2).to_dict(),
            )


def plot_check():
    page = Path("../../edf-n-38.md")
    if not page.exists():
        return
    front = yaml.safe_load(page.read_text().split("---", 2)[1])
    series = front["viewer_data"]["plot"]["series"]
    e = read("flux").query("60480<mjd<60645")
    z = read("pal").query('method=="Gaussian" and band=="zr"')
    for chart, rows in zip(series, [e[e.band == "VIS"], e[e.band == "NIR_J"], z], strict=True):
        np.testing.assert_array_equal(chart["points"], rows[["mjd", "flux", "err"]].to_numpy())
    print("All plotted measurements and local scatter estimates match the CSVs.")


def refit():
    with TemporaryDirectory() as tmp:
        for name in ["flux.csv", "variants.csv", "checks.py", "typing38.py"]:
            copy2(name, tmp)
        for cmd in [["typing38.py", "nir"], ["checks.py"]]:
            subprocess.run([sys.executable, "-B", *cmd], cwd=tmp, check=True)
        for table in ["nir", "direct", "blackbody", "results", "hold-nov", "hold-sep"]:
            pd.testing.assert_frame_equal(
                read(table),
                pd.read_csv(Path(tmp) / (table + ".csv")),
                check_dtype=False,
                rtol=2e-4,
                atol=1e-4,
            )
    print("Reproduced Euclid fits, synthetic photometry and holdouts.")


if __name__ == "__main__":
    measurements()
    plot_check()
    if "--tables-only" not in sys.argv:
        refit()
