"""Replay from the shipped tables, without fetching pixels. Run with assertions enabled."""

from hashlib import sha256
import io
from pathlib import Path
import sys
from zipfile import ZipFile

from astropy.coordinates import SkyCoord
from astropy.time import Time
import numpy as np
import pandas as pd
import yaml

root = Path(__file__).resolve().parent


def table(name):
    # The scan contains a literal 'null' class. Keep it distinct from empty measurements.
    converters = {k: float for k in ("measured_njy", "error_njy")} if name == "type6/forecast" else None
    return pd.read_csv(root / (name + ".csv"), keep_default_na=False, na_values=[""], converters=converters)


def span(x):
    return round(x.min(), 5), round(x.max(), 5)


psf = table("webb/psf")
ab = psf.groupby("id")[["ra", "dec"]].median()
sky = SkyCoord(ab.ra, ab.dec, unit="deg")
print("ICRS deg", ab.to_dict(), "separation (arcsec)", sky[0].separation(sky[1]).arcsec)
for i, (_, g) in enumerate(psf.groupby("id")):
    print(
        g.id.iloc[0],
        "max centroid offset (arcsec)",
        sky[i].separation(SkyCoord(g.ra, g.dec, unit="deg")).arcsec.max(),
    )
scan = table("webb/matched")
print(scan.groupby("kind").size(), scan.loc[scan.sep < 0.2, ["kind", "joint", "near", "sep"]])
host = table("webb/hostmap")
print(
    "Old image mapping errors (arcsec)",
    host.groupby([host.template % 1000, "parity"]).residual_arcsec.agg(["min", "max"]),
)

source = table("webb/sources")
ap = table("webb/apertures").merge(
    source[["tag", "obs", "mid_mjd"]], on=["tag", "obs", "mid_mjd"], validate="many_to_one"
)
assert len(ap) == 3 * len(source) and not ap.duplicated(["obs", "id"]).any()
count = 0
for row in table("webb/split").itertuples():
    s = ap[ap.id == "AB".index(row.source)]
    delta = s[s.tag == row.new].njy - s[s.tag == row.old].njy.median()
    assert len(delta) == 4 and (delta.dropna() > 0).all()
    count += delta.count()
    print(
        row.source,
        row.new,
        "usable, native median change",
        delta.count(),
        delta.median(),
        "split estimates",
        row.even_approx,
        row.odd_approx,
        "above/null/controls",
        row.higher,
        row.absnullhigher,
        row.Nmatched,
    )
print("Positive / attempted", count, "/", len(table("webb/split")) * 4)
epochs = source[source.tag.str.startswith("s2")].mid_mjd
print("Webb exposure midpoints UTC", Time([epochs.min(), epochs.max()], format="mjd").iso)
history = table("webb/history6").query('mode=="base" and date<"2026"')
print("Pre-event comparisons and largest absolute scatter ratio", len(history), history.ratio.abs().max())
print(
    "Long-channel changes at host C",
    table("webb/phot").query('source=="C" and ref in ["s0444","s1300"]')[["ref", "delta_njy"]],
)

h = table("type6/sep140").query("radius==0.15")
flt = table("type6/flt_inputs")
hits = h[h.name.isin(flt.key) & (h.image == "A")]
assert len(hits) == 4 and (hits.nJy > 0).all() and (flt.dqA == 0).all()
print(h[["name", "image", "nJy", "scatter_nJy", "A_offset", "A_FWHM"]].round(4))
print(
    table("type6/fixed140").query('site=="A" and width==0.22')[
        ["frame", "ratio", "n_controls", "n_as_bright"]
    ]
)
ht = h[h.name == "visit"].sort_values("image")
w = table("type6/phot").query('product=="i2d" and method=="base"').sort_values(["image", "band"])
y = np.r_[ht.nJy, w.flux]
err = np.r_[
    np.hypot(ht.scatter_nJy, 0.12 * ht.nJy), np.hypot(np.maximum(w.noise, w.all_noise), 0.07 * w.flux)
]
obs = table("type6/forecast").dropna(subset=["measured_njy"])
assert list(obs.site) == list("ABAAAABBBB") and list(obs.band) == ["f140w"] * 2 + list(w.band.str.lower())
np.testing.assert_allclose([y, err], [obs.measured_njy, obs.error_njy], rtol=1e-10)
print(obs.to_string(index=False))
page = root.parents[1] / (root.name + ".md")
if page.exists():
    meta = yaml.safe_load(page.read_text().split("---", 2)[1])
    np.testing.assert_allclose(
        [meta["coords"][k] for k in ("ra_deg", "dec_deg")], ab.loc["A"], rtol=0, atol=1e-12
    )
    series = meta["viewer_data"]["plot"]["series"]
    assert len(series) == 2
    for i, site in enumerate("AB"):
        p = obs[(obs.site == site) & (obs.date == "2026-01-10")]
        assert series[i]["label"].startswith(site)
        np.testing.assert_array_equal(
            series[i]["points"], np.c_[p.band.str[1:4].astype(float) / 100, p.measured_njy, p.error_njy]
        )
    print("Finding", sha256(page.read_bytes()).hexdigest(), "viewer data checked")

model = table("lens6/predictions").query(
    'model!="CANUCS_control" and ((source=="ABmean" and mode=="fixed") or (source=="AB_lsq" and mode=="solved"))'
)
print(model[["model", "mode", "BA_days", "BA_rest_days", "CA_years", "ratio_AB", "shiftA", "shiftB"]])
print("Isolated map stress test", span(table("lens6/isolated").query("trim_each_edge==0").BA_days))
sn = table("type6/joint")
sn0 = sn.query('mode=="i2d-base"')
print(
    "SN templates/shapes/lenses",
    sn0.model.nunique(),
    len(sn0[["model", "shape"]].drop_duplicates()),
    sn0.lens.nunique(),
)
order = np.r_[2:10, 0:2]
fluxcols = "A150 A210 A300 A444 B150 B210 B300 B444 H_A H_B".split()


def scores(d):
    return np.sum(((d[fluxcols].to_numpy() - y[order]) / err[order]) ** 2, axis=1)


np.testing.assert_allclose(scores(sn0), sn0.chi2, rtol=1e-6)
print(
    sn.sort_values("chi2").drop_duplicates("mode")[["mode", "model", "lens", "MB", "chi2", "heldout_chi2"]]
)
print("Dusty flare example score", np.sum(((obs.dusty_flare - y) / err) ** 2))
print(table("type6/dust_limit").query('mode=="i2d-base" and K==10000'))
old = (
    table("dust6/local_light")
    .query('width==0.21 and bg==0.52 and rot==0 and stack=="all" and dx==0 and dy==0')
    .pivot(index="filter", columns="site", values="MJy_sr")
)
print(
    "Host 606/814",
    old.loc[606] / old.loc[814],
    "common screen maximum",
    table("dust6/shared_screen").query('law=="ccm2"').predicted606.max(),
)
print(
    "Dust echo",
    table("dust6/echo").query('mode=="i2d-base" and site=="A" and opacity=="all" and Tmax==2000')[
        ["max210", "gap", "gap2"]
    ],
)
print("Dust mixtures", len(table("dust6/mixtures").query('law=="mixture"')))
rad = table("expansion6/moderate").query('config=="i2d-base"')
print("Thermal surface", rad[["TB", "TA", "growth", "v_kms"]].agg(["min", "max"]))
back = table("expansion6/backcast").query('config=="i2d-base" and case=="moderate"')
print("Matched both HST points within twice errors", sum(back.worst_H <= 2), "of", len(back))
color = 2.5 * np.log10(y[5] * y[6] / (y[2] * y[9]))
uncertainty = 2.5 / np.log(10) * np.linalg.norm((err / y)[[2, 5, 6, 9]])
tde = table("expansion6/analog").query('category=="TDE"')
print(
    "A minus B F150W-F444W and error",
    color,
    uncertainty,
    "TDE pairs/events/maximum",
    len(tde),
    tde.event.nunique(),
    tde.reddest.max(),
)
print(
    "Extraction spread",
    span(table("expansion6/colors").query('color=="f150w-f444w" and config.str.contains("-")').observed),
)
wind = table("expansion6/wind")
ok = wind.query(
    "converged and shift<.03 and penalty<5 and depth_A>1 and depth_B>1 and depth_HA>1 and (depth_HB>1 or ageHB<=0)"
)
fit = table("expansion6/ejecta").query('success and model=="uniform" and config=="i2d-base"')
for d in [fit, ok]:
    np.testing.assert_allclose(scores(d), d.score, rtol=1e-5)
print("Wind fits/converged/passed", len(wind), wind.converged.sum(), len(ok))
print(
    pd.concat(
        [
            fit.groupby("lens").score.min().rename("uniform"),
            ok.groupby(["lens", "gravity"]).score.min().unstack(),
        ],
        axis=1,
    )
)
example = ok.query("gravity==1").nsmallest(1, "score").iloc[0]
print(
    example[
        [
            "sim",
            "lens",
            "law",
            "AV",
            "RB_AU",
            "RA_AU",
            "ageB",
            "flow_B",
            "ageA",
            "flow_A",
            "Mej_total",
            "Erad",
            "score",
        ]
    ]
)

if "--tns" in sys.argv:
    import requests

    r = requests.get(
        "https://www.wis-tns.org/sites/default/files/tns_public_objects/tns_public_objects.csv.zip",
        headers={"User-Agent": 'tns_marker{"tns_id":0,"type":"guest","name":"Amp archival search"}'},
        timeout=100,
    )
    r.raise_for_status()
    with ZipFile(io.BytesIO(r.content)) as z:
        with z.open(z.namelist()[0]) as f:
            stamp = f.readline().decode().strip()
            d = pd.read_csv(f, usecols=["ra", "declination", "name"])
    print(stamp, len(d), sha256(r.content).hexdigest())
    assert len(d) > 210000
    c = SkyCoord(d.ra, d.declination, unit="deg")
    assert (
        c[d.name == "2024abst"].separation(SkyCoord(268.2379883, 64.6822668, unit="deg")).arcsec < 1
    ).any()
    for site in sky:
        dist = site.separation(c).arcsec
        assert np.isfinite(dist).all()
        print(
            "TNS nearest, separation arcsec and matches within 60 arcsec",
            d.name.iloc[dist.argmin()],
            dist.min(),
            d.name[dist < 60].tolist(),
        )
