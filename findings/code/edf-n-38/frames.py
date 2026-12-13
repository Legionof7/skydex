from mer import *
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as nd
from hashlib import sha256
import warnings

warnings.filterwarnings("ignore", category=Warning, module="astropy")


def get(r):
    row, band, i, x, y, mjd, url = r
    f = Path(f"frames/{row}-{band}-{i}.fits")
    if not f.exists():
        ans = requests.get(url, timeout=45)
        ans.raise_for_status()
        a, h = fits.getdata(io.BytesIO(ans.content), header=True)
        f.write_bytes(ans.content)
    a, h = fits.getdata(f, header=True)
    w = WCS(h)
    px, py = w.world_to_pixel_values(x, y)
    if min(px, py, a.shape[1] - px, a.shape[0] - py) < 12:
        return
    step = 0.1 if band == "VIS" else 0.2
    v, u = np.mgrid[-40:41, -40:41] * step
    sx, sy = w.world_to_pixel_values(x - u / 3600 / np.cos(np.deg2rad(y)), y + v / 3600)
    zeropt = float(h["MAGZEROP" if band == "VIS" else "ZPAB"])
    val = (
        nd.map_coordinates(np.nan_to_num(a), [sy, sx], order=3, cval=np.nan)
        * 10 ** ((23.9 - zeropt) / 2.5)
        * step**2
        / (abs(np.linalg.det(w.pixel_scale_matrix)) * 3600**2)
    )
    rad = np.hypot(u, v) / step

    def ap(m):
        return np.sum(m[rad < 2.45]) - np.median(m[(rad > 4) & (rad < 6)]) * (rad < 2.45).sum()

    noise = np.array(
        [
            ap(np.roll(val, (i, j), axis=(0, 1)))
            for i in range(-30, 31, 5)
            for j in range(-30, 31, 5)
            if np.hypot(i, j) > 8
        ]
    )
    rms = 1.4826 * np.nanmedian(abs(noise - np.nanmedian(noise)))
    if not np.isfinite(ap(val)) or rms <= 0 or not np.isfinite(rms) or np.any(val[rad < 3] == 0):
        return
    stamp = val - np.nanmedian(val)
    np.save(f.with_suffix(".npy"), stamp)
    return dict(
        row=row,
        band=band,
        obs=i,
        mjd=mjd,
        flux=ap(val),
        mad=rms,
        url=url,
        sha=sha256(f.read_bytes()).hexdigest(),
    )


def jobs(t):
    j, rr, filters = t
    try:
        inv = inventory(rr.ra, rr.dec, f"frames/{j}.inv")
        return [
            (
                j,
                r.filter,
                r.obs_id,
                rr.ra,
                rr.dec,
                r.t_min,
                r.cutout_access_url + f"&POS=CIRCLE,{rr.ra:.9f},{rr.dec:.9f},0.0032",
            )
            for r in inv[inv["filter"].isin(filters)].drop_duplicates(["obs_id", "filter"]).itertuples()
        ]
    except Exception as e:
        print("inventory fail", j, str(e)[:80], flush=True)
        return []


def safe(r):
    try:
        return get(r)
    except Exception as e:
        print("image fail", r[:3], str(e)[:80], flush=True)


if __name__ == "__main__":
    Path("frames").mkdir(exist_ok=True)
    t = pd.read_csv("sweep.csv").set_index("row")
    with ThreadPoolExecutor(5) as p:
        tasks = sum(
            list(p.map(jobs, [(int(i), t.loc[int(i)], sys.argv[1].split(",")) for i in sys.argv[2:]])),
            [],
        )
        print("tasks", len(tasks), flush=True)
        out = [v for v in p.map(safe, tasks) if v]
    d = pd.DataFrame(out).sort_values(["row", "band", "mjd"])
    d.to_csv("images-" + sys.argv[1] + "-" + sys.argv[2] + ".csv", index=False)
    for (j, b), s in d.groupby(["row", "band"]):
        print(
            j,
            b,
            len(s),
            np.round(s.flux.min(), 3),
            np.round(s.flux.max(), 3),
            np.round(s.mad.median(), 3),
            [(round(r.mjd), round(r.flux, 2)) for r in s.itertuples() if r.flux > 5 * r.mad],
            flush=True,
        )
