from align import *
from short import points
import sep
from astropy.time import Time

positions = {
    "s": {
        "A": [(890, 1538), (1094.5, 1072)],
        "B": [(817, 1489), (950, 974)],
        "C": [(572.5, 1143.8), (460, 283)],
    }
}


def coord(f, sw, x, y):
    if not sw:
        return world(f, x, y)
    ra, de = points[f]
    return ra - (x - n) * 0.0315 / 3600 / np.cos(np.deg2rad(de)), de + (y - n) * 0.0315 / 3600


def work(row):
    f = row.tag[0]
    band = int(row.tag[2:])
    sw = band < 250
    scale = 0.0315 if sw else 0.063
    radius = 0.077 if sw else 0.126
    z = np.load("raw/" + row.tag + "_" + row.obs + ".npz")
    hdr = fits.Header.fromstring(str(z["header"]))
    w = WCS(hdr)
    area = hdr["PIXAR_SR"]
    native = np.sqrt(area) * 206264.806
    coords = np.array([pairs[int(sw)] for pairs in positions[f].values()])
    X, Y = coords[0]
    if f == "s":
        # Grid of independent sites enclosing A+B; avoid overlap of source aperture and background annuli
        X, Y = coords[:2].mean(0)
    dx, dy = np.mgrid[-22:23, -22:23].reshape(2, -1) * 0.35 / scale
    gx = X + dx
    gy = Y + dy
    incl = np.logical_and.reduce([np.hypot(gx - x, gy - y) > 0.46 / scale for x, y in coords])
    sites = np.vstack([coords, np.stack([gx[incl], gy[incl]], 1)])
    x, y = w.world_to_pixel_values(*coord(f, sw, sites[:, 0] + row.dx, sites[:, 1] + row.dy))
    a = z["im"].astype("f")
    q = z["dq"]
    clean = (q == 0) & np.isfinite(a) & (z["err"] > 0) & (z["err"] < 1)
    ix = np.rint(x).astype(int).clip(0, 2047)
    iy = np.rint(y).astype(int).clip(0, 2047)

    def measure(img):
        return [
            sep.sum_circle(img, x, y, radius / native, subpix=0)[0],
            sep.sum_circann(img, x, y, 1.55 * radius / native, 2.1 * radius / native, subpix=0)[0],
        ]

    total, ring = measure(np.where(clean, a, 0))
    u, v = measure(clean.astype("f"))
    size = np.pi * (radius / native) ** 2
    use = (
        clean[iy, ix]
        & (u > 0.85 * size)
        & (v > 0.8 * size * (2.1**2 - 1.55**2))
        & (x >= 8)
        & (y >= 8)
        & (x < 2040)
        & (y < 2040)
    )
    value = np.full(len(x), np.nan)
    value[use] = (total[use] / u[use] - ring[use] / v[use]) * size * area * 1e15
    return pd.DataFrame(
        dict(
            tag=row.tag,
            id=np.arange(len(x)),
            obs=row.obs,
            mid_mjd=row.mid_mjd,
            x=x,
            y=y,
            area_fraction=u / size,
            centerDQ=q[iy, ix],
            njy=value,
        )
    )


def run():
    meta = pd.read_csv("sources.csv").dropna()
    meta = meta[meta.tag.str[0].isin(list(positions))]
    with ProcessPoolExecutor(6) as pool:
        raw = pd.concat(pool.map(work, [SimpleNamespace(**r) for r in meta.to_dict("records")]))
    raw[raw.id < 3].to_csv("apertures.csv", index=False)
    med = raw.groupby(["tag", "id"]).njy.median().unstack(0)
    med.to_csv("controls.csv.gz")
    result = []
    for f, old, new in [("s", 0, 2), ("s", 3, 2), ("s", 0, 3), ("s", 5, 2), ("s", 4, 2), ("s", 1, 2)]:
        for tag in med.columns:
            if not tag.startswith(f + str(old)):
                continue
            newtag = f + str(new) + tag[2:]
            if newtag not in med.columns:
                continue
            diff = med[newtag] - med[tag]
            ct = diff.iloc[len(positions[f]) :].dropna()
            mad = 1.4826 * (ct - ct.median()).abs().median()
            for i, label in enumerate(positions[f]):
                oldvals = raw[(raw.tag == tag) & (raw.id == i)].njy.dropna()
                newvals = raw[(raw.tag == newtag) & (raw.id == i)].njy.dropna()
                t = newvals - med[tag][i]
                result.append(
                    [
                        label,
                        tag,
                        newtag,
                        med[tag][i],
                        med[newtag][i],
                        diff[i],
                        len(oldvals),
                        len(newvals),
                        (t > 0).sum(),
                        t.min(),
                        t.max(),
                        mad,
                        len(ct),
                        (ct >= diff[i]).sum() if np.isfinite(diff[i]) else None,
                    ]
                )
    table = pd.DataFrame(
        result,
        columns="source ref now ref_njy now_njy delta_njy Nref Nnow Npositive minimum maximum ctrl_MAD_njy Nctrl larger".split(),
    )
    table.to_csv("phot.csv", index=False)
    print(table.round(2).to_string(index=False))


if __name__ == "__main__":
    from types import SimpleNamespace

    run()
