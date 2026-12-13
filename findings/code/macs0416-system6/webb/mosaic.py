"""Independent STScI mosaics: register off-target and test fixed sky positions."""

from access import *
from scipy import ndimage as nd, signal
from scipy.optimize import least_squares
from astropy.coordinates import SkyCoord
from astropy.time import Time

products = pd.read_csv("mosaics.csv", dtype={"tag": str}).set_index("tag")
pairs = [("3150", "2150"), ("0150", "3150"), ("5210", "2210"), ("1300", "2300"), ("0444", "2444")]
center = np.array([64.04225, -24.06242])
metric = np.array([-3600 * np.cos(np.deg2rad(center[1])), 3600])
step = 0.03
sites = (pd.read_csv("psf.csv").groupby("id")[["ra", "dec"]].median().to_numpy() - center) * metric
Y, X = np.mgrid[-280:281, -280:281]
rr = np.minimum(*[np.hypot(X * step - u, Y * step - v) for u, v in sites])


def fetch(code):
    b = code[1:]
    mid = "m" if b in ["210", "300"] else "w"
    url = products.loc[code, "url"]
    out = Path("i2d") / (code + ".npz")
    if not out.exists():

        def part(start, n):
            r = requests.get(url, headers={"Range": f"bytes={start}-{start + n - 1}"}, timeout=90)
            r.raise_for_status()
            assert r.status_code == 206 and len(r.content) == n
            return r.content

        a = part(0, 69120)
        f = io.BytesIO(a)
        p = fits.Header.fromfile(f)
        h = fits.Header.fromfile(f)
        w = WCS(h)
        assert (
            h["BITPIX"] == -32
            and h["EXTNAME"] == "SCI"
            and h["BUNIT"] == "MJy/sr"
            and p["FILTER"].lower() == "f" + b + mid
        )
        wid = h["NAXIS1"]
        x, y = w.world_to_pixel_values(center[0] + X * step / metric[0], center[1] + Y * step / metric[1])
        v = int(y.min()) - 12
        length = int(y.max()) - v + 13
        assert v > 0 and v + length < h["NAXIS2"] and x.min() > 12 and x.max() < wid - 12
        start = f.tell() + 4 * wid * v
        n = 4 * wid * length
        raw = part(start, n)
        im = np.frombuffer(raw, dtype=">f4").reshape(-1, wid).astype("f")
        arr = nd.map_coordinates(np.nan_to_num(im), [y - v, x], order=3)
        valid = nd.map_coordinates(np.isfinite(im).astype("f"), [y - v, x], order=1) > 0.99
        print(code, p["DATE-BEG"], valid.mean(), flush=True)
        np.savez_compressed(
            out,
            img=arr,
            valid=valid,
            sha=hashlib.sha256(a + raw).hexdigest(),
            url=url,
            offset=start,
            length=n,
            date=p["DATE-BEG"],
        )
    with np.load(out) as z:
        assert str(z["sha"]) == products.loc[code, "sha_first69120_plus_range"], code
        return dict(z)


def register(d, ref, mask):
    def high(a):
        g = nd.gaussian_filter(np.clip(a, -0.2, 3.0), 1.6)
        return (g - nd.gaussian_filter(g, 5)) / np.maximum(0.55, g)

    a = high(d)
    r = high(ref)
    m = (rr > 1.3) & (abs(X) < 246) & (abs(Y) < 246) & mask & (abs(r) > 0.027)
    cross = signal.fftconvolve(a, (r * m)[::-1, ::-1], mode="same")[255:306, 255:306]
    start = np.array(np.unravel_index(cross.argmax(), cross.shape)) - 25

    def fun(p):
        return nd.map_coordinates(a, [Y[m] + 280 + p[0], X[m] + 280 + p[1]], order=1) - p[2] * r[m]

    p = least_squares(fun, [*start, 1.0], loss="soft_l1", f_scale=0.025).x
    return p, np.corrcoef(r[m], fun(p) + p[2] * r[m])[0, 1]


def run():
    Path("i2d").mkdir(exist_ok=True)
    cases = sorted({t for pair in pairs for t in pair})
    with ThreadPoolExecutor(4) as pool:
        inputs = dict(zip(cases, pool.map(fetch, cases)))
    records = []
    deltas = []
    images = {}
    coords = {}
    for k, z in inputs.items():
        base = {"150": "3150", "210": "5210", "300": "1300", "444": "0444"}[k[1:]]
        ref = inputs[base]
        p, corr = register(z["img"], ref["img"], ref["valid"])
        assert corr > 0.55
        img = nd.shift(z["img"], -p[:2], order=3)
        img[nd.shift(z["valid"].astype(float), -p[:2], order=1) < 0.99] = np.nan
        if base not in coords:
            sw = int(k[1:]) < 250
            zero = np.array([64.04225, -24.06242] if sw else [64.039, -24.071])
            scale = 0.0315 if sw else 0.063
            a = np.load("stack/s" + base + ".npz")["avg"]
            ax, ay = (center - zero) * [-3600 * np.cos(np.deg2rad(zero[1])), 3600] / scale + 1024
            old = nd.map_coordinates(a, [ay + Y * step / scale, ax + X * step / scale], order=3)
            tie, score = register(ref["img"], old, ref["valid"])
            print("tie", base, tie.round(3), round(score, 3))
            assert score > 0.55
            coords[base] = tie[:2]
        records.append(
            [k, *[str(z[q]) for q in ["url", "date", "offset", "length", "sha"]], *p, corr, *coords[base]]
        )
        images[k] = img
    pd.DataFrame(
        records,
        columns="tag url date byte_offset length sha_first69120_plus_range dy dx scale_check corr tie_y tie_x".split(),
    ).to_csv("mosaics.csv", index=False)
    stamps = {}
    for before, after in pairs:
        tie = coords["3150" if before == "0150" else before]
        diff = images[after] - images[before]
        stamps[after + "-" + before] = diff[185:376, 155:406]
        sw = int(before[1:]) < 250
        grid = np.mgrid[-12:13, -12:13].reshape(2, -1).T * 0.56
        grid = grid[np.linalg.norm(grid[:, None, :] - sites[None, :, :], axis=-1).min(1) > 0.7]
        for radius in [0.09, 0.135] if sw else [0.15, 0.195]:

            def measure(u, v):
                x, y = np.array([u, v]) / step + tie[::-1] + 280
                ix, iy = round(x), round(y)
                r = step * np.hypot(X[:23, :23] + 269 + ix - x, Y[:23, :23] + 269 + iy - y)
                arr = diff[iy - 11 : iy + 12, ix - 11 : ix + 12]
                return (
                    (arr[r < radius] - np.median(arr[(r > 0.235) & (r < 0.32)])).sum()
                    * 1e15
                    * (step / 206264.806) ** 2
                )

            v = np.array([measure(*p) for p in np.vstack([sites, grid])])
            m = np.nanmedian(v[2:])
            noise = 1.4826 * np.nanmedian(abs(v[2:] - m))
            deltas.append([before, after, radius, *(v[:2] - m), noise, np.isfinite(v[2:]).sum()])
    d = pd.DataFrame(deltas, columns="reference current aperture A_njy B_njy MAD_njy controls".split())
    print(d.round(2).to_string(index=False))
    d.to_csv("mosaic-change.csv", index=False)
    np.savez_compressed("mosaic-stamps.npz", **stamps)


if __name__ == "__main__":
    run()
