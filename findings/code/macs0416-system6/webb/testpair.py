from native import *
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree

psf = pd.read_csv("psf.csv", dtype={"ref": str, "current": str})
cent = psf.groupby("id")[["ra", "dec"]].median()
d0 = SkyCoord(cent.ra, cent.dec, unit="deg")
print("Fitted ICRS median, separation arcsec", cent, d0[0].separation(d0[1]).arcsec)
cat = pd.read_csv("multi.txt", sep=r"\s+", header=None).set_index(0)
c = SkyCoord(cat[1], cat[2], unit="deg")
print("CAT", len(c))
for label, d in zip("AB", d0):
    dist = d.separation(c).arcsec
    print("nearest", label, dist.min(), cat.index[dist.argmin()])
    p = psf[psf.id == label]
    print("max displacement to median", d.separation(SkyCoord(p.ra, p.dec, unit="deg")).arcsec.max())
scan = pd.read_csv("scan/s02.csv", keep_default_na=False)
scan["near"] = ""
scan["sep"] = np.nan
for i, r in scan.iterrows():
    s = SkyCoord(r.ra, r.dec, unit="deg").separation(c).arcsec
    scan.loc[i, "near"] = cat.index[s.argmin()]
    scan.loc[i, "sep"] = s.min()
scan.to_csv("matched.csv", index=False)
print(scan[scan.sep < 0.2].to_string(index=False))
# Fixed-aperture on stacks, check split-half persistence on A/B and tails on the bright host.
x0, y0 = np.array([positions["s"][s][1] for s in "AB"]).mean(0)
rows = []
for o, p in [("s3150", "s2150"), ("s5210", "s2210"), ("s1300", "s2300"), ("s0444", "s2444")]:
    sw = int(o[2:]) < 250
    pix = 0.0315 if sw else 0.063
    radius = (0.077 if sw else 0.126) / pix
    d1, d2 = map(lambda q: dict(np.load("stack/" + q + ".npz")), [o, p])
    av = d2["avg"] - d1["avg"]
    control = d2["ctrl"] - d1["ctrl"]
    coords = np.array([positions["s"][s][int(sw)] for s in "AB"])
    x0, y0 = coords.mean(0)
    xg, yg = np.mgrid[-30:31, -30:31].reshape(2, -1) * 0.32 / pix
    xg += x0
    yg += y0
    use = np.logical_and.reduce([np.hypot(xg - x, yg - y) > 0.45 / pix for x, y in coords])
    x, y = np.vstack((coords, np.stack([xg[use], yg[use]], 1))).T

    def flux(im):
        return (
            1e15
            * (pix / 206264.806) ** 2
            * (
                sep.sum_circle(im, x, y, radius, subpix=0)[0]
                - sep.sum_circann(im, x, y, radius * 1.55, radius * 2.1, subpix=0)[0] / (2.1**2 - 1.55**2)
            )
        )

    v = flux(av)
    null = flux(control)
    bright = nd.map_coordinates(nd.gaussian_filter(d1["avg"], 1.2), [y, x], order=1)
    valid = (
        nd.map_coordinates(
            nd.uniform_filter((d1["split"] & d2["split"]).astype("f"), size=9), [y, x], order=1
        )
        > 0.94
    )
    for i, s in enumerate("AB"):
        mask = valid & (np.arange(len(x)) > 1) & (bright > 0.5 * bright[i]) & (bright < 2 * bright[i])
        vals = v[mask]
        mad = 1.4826 * np.median(abs(vals - np.median(vals)))
        rows.append(
            [
                s,
                o,
                p,
                bright[i],
                v[i],
                v[i] + null[i],
                v[i] - null[i],
                len(vals),
                mad,
                (vals >= v[i]).sum(),
                (abs(null[mask]) >= v[i]).sum(),
            ]
        )
table = pd.DataFrame(
    rows,
    columns="source old new surface_MJy_sr stack_njy even_approx odd_approx Nmatched MAD_njy higher absnullhigher".split(),
)
table.to_csv("split.csv", index=False)
print(table.round(3).to_string(index=False))
