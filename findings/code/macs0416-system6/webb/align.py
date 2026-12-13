from access import *
from scipy import ndimage as nd, signal
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor

pix = 0.063
n = 1024


def world(f, x, y):
    _, ra, de, _ = centers[f]
    return ra - (x - n) * pix / 3600 / np.cos(np.deg2rad(de)), de + (y - n) * pix / 3600


def load(path):
    z = np.load(path)
    f = path.name[0]
    w = WCS(fits.Header.fromstring(str(z["header"])))
    y, x = np.mgrid[0 : 2 * n + 1 : 32, 0 : 2 * n + 1 : 32]
    X, Y = w.world_to_pixel_values(*world(f, x, y))
    base = [nd.zoom(c, 2049 / 65, order=3, mode="grid-mirror", output=np.float32) for c in (Y, X)]
    # correct cubic spline boundary effects near edges by masking outer 50 px
    a = z["im"].astype("f")
    q = z["dq"]
    e = z["err"]
    m = ((q == 0) | (q == 4)) & (e > 0) & (e < 1) & np.isfinite(a)
    a[~m] = 0
    a[~m] = (nd.gaussian_filter(a, 0.9) / np.maximum(0.01, nd.gaussian_filter(m.astype("f"), 0.9)))[~m]

    def get(v):
        shifted = (
            [c + v[0] * np.gradient(c, axis=0) + v[1] * np.gradient(c, axis=1) for c in base]
            if np.any(v)
            else base
        )
        g = nd.map_coordinates(a, shifted, order=3)
        ok = nd.map_coordinates(m.astype("f"), shifted, order=1) > 0.77
        return g, ok

    return get


def feature(g, m):
    im = nd.gaussian_filter(np.clip(g, -0.2, 5), 1.1)
    h = im - nd.gaussian_filter(im, 4)
    h /= np.maximum(0.4, im)
    h[nd.uniform_filter(m.astype("f"), 11) < 0.86] = 0
    return h


def reference(f):
    return sorted(Path("raw").glob({"m": "m1356", "g": "g3356", "s": "s0444", "a": "a0356"}[f] + "*"))[0]


@lru_cache(1)
def ref(f):
    h = feature(*load(reference(f))([0, 0]))
    gy, gx = np.gradient(h)
    return h, gy, gx


def register(path):
    out = Path("grid") / path.name
    if out.exists():
        return
    f = path.name[0]
    r, gy, gx = ref(f)
    get = load(path)
    g, m = get([0, 0])
    h = feature(g, m)
    c = signal.fftconvolve(h[::2, ::2], r[::-2, ::-2], mode="same")[500:525, 500:525]
    v = 2.0 * (np.array(np.unravel_index(c.argmax(), c.shape)) - 12)
    y, x = np.where((np.hypot(gy, gx) > 0.014) & (h != 0) & (r != 0))
    if len(x) < 400:
        print("skip", path, len(x), flush=True)
        return
    p = np.arange(0, len(x), max(1, len(x) // 50000))
    x = x[p]
    y = y[p]
    mat = np.stack([gy[y, x], gx[y, x], r[y, x]], 1)
    for j in range(6):
        t = nd.map_coordinates(h, [y + v[0], x + v[1]], order=1)
        wt = 1 / np.sqrt(1 + ((t - r[y, x]) / 0.045) ** 2)
        dv = np.linalg.lstsq(mat * wt[:, None], t * wt, rcond=None)[0]
        v -= dv[:2] / max(0.5, dv[2])
    corr = np.corrcoef(t, r[y, x])[0, 1]
    print(path.name, *v.round(3), round(corr, 3), len(x), flush=True)
    if np.max(abs(v)) > 18 or corr < 0.45:
        return
    g, m = get(v)
    g[~m] = np.nan
    np.savez(out, im=g, shift=v, corr=corr)


if __name__ == "__main__":
    Path("grid").mkdir(exist_ok=True)
    with ProcessPoolExecutor(8) as pool:
        list(pool.map(register, [p for f in sys.argv[1:] for p in sorted(Path("raw").glob(f + "*.npz"))]))
