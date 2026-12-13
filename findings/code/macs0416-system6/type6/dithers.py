"""HST September detection: verify in four separate locations on the detector."""

from hubble import *


def getflt(key):
    url = f"https://stpubdata.s3.amazonaws.com/hst/public/{key[:4]}/{key}/{key}_flt.fits"
    path = Path(key + ".fits")
    if not path.exists():
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    with fits.open(path) as h:
        p = h[0].header
        w = WCS(h["SCI"].header, h)
        assert p["FILTER"] == "F140W" and h["SCI"].header["BUNIT"] == "ELECTRONS/S"
        u, v = w.world_to_pixel_values(
            ra - X * scale / 3600 / np.cos(np.deg2rad(dec)), dec + Y * scale / 3600
        )
        raw = h["SCI"].data.astype(float)
        dq = h["DQ"].data
        # Flat-fielded surface brightness, use the reference pixel area, not the local pixel area.
        factor = p["PHOTFLAM"] * p["PHOTPLAM"] ** 2 / 2.99792458e18 * 1e32 * (scale / 0.12825) ** 2
        value = nd.map_coordinates(np.nan_to_num(raw) - np.nanmedian(raw), [v, u], order=3) * factor
        shift, c = align(value)
        assert c > 0.8
        grid = [y[:2] + shift[0], x[:2] + shift[1]]
        fx, fy = (nd.map_coordinates(m, grid) for m in [u, v])
        bits = dq[np.rint(fy).astype(int), np.rint(fx).astype(int)]
        b = nd.shift(value, -shift, order=3)
        return [
            key,
            url,
            hashlib.sha256(path.read_bytes()).hexdigest(),
            p["EXPSTART"],
            p["EXPTIME"],
            *shift,
            c,
            *fx,
            *fy,
            *bits,
        ], b


if not Path("flt140.npz").exists():
    flts = []
    log = []
    for key in ["ifjz11noq", "ifjz11nqq", "ifjz11o2q", "ifjz11o6q"]:
        info, frame = getflt(key)
        log.append(info)
        flts.append(frame)
    pd.DataFrame(log, columns="key url sha256 mjd seconds dy dx corr xA xB yA yB dqA dqB".split()).to_csv(
        "flt_inputs.csv", index=False
    )
    np.savez_compressed("flt140.npz", frames=flts)
flts = np.load("flt140.npz")["frames"]
old = np.median(stack[:-1], axis=0)
images = dict(zip(pd.read_csv("flt_inputs.csv").key, flts))
images["visit"] = stack[-1]
images["2014null"] = np.median(stack[:-1:2], axis=0) - np.median(stack[1:-1:2], axis=0) + old
rows = []
for name, frame in images.items():
    diff = frame - old
    gx = (X + size - pos[0, 0]) * scale
    gy = (Y + size - pos[0, 1]) * scale
    use = np.hypot(gx, gy) < 0.36
    u, v = gx[use], gy[use]

    def residual(p):
        dx, dy, w, a, b, c, d = p
        return a * np.exp(-0.5 * ((u - dx) ** 2 + (v - dy) ** 2) / w**2) + b + c * u + d * v - diff[use]

    fit = least_squares(
        residual,
        [0, 0, 0.09, 7, 0, 0, 0],
        bounds=(
            [-0.18, -0.18, 0.045, 0, -np.inf, -np.inf, -np.inf],
            [0.18, 0.18, 0.2, 20, np.inf, np.inf, np.inf],
        ),
    ).x
    for r, ee in [(0.15, 0.562), (0.26, 0.764), (0.39, 0.837)]:
        # STScI WFC3/IR EE table, inner and outer sky radii 0.45 and 0.65 arcsec.
        eff = ee - (0.882 - 0.848) * r**2 / (0.65**2 - 0.45**2)
        counts = sep.sum_circle(
            np.ascontiguousarray(diff), x, y, r / scale, subpix=0, bkgann=(0.45 / scale, 0.65 / scale)
        )[0]
        for i, label in enumerate("AB"):
            ctrl = counts[2:][(sb[2:] > 0.35 * sb[i]) & (sb[2:] < 2.8 * sb[i]) & np.isfinite(counts[2:])]
            scat = 1.4826 * np.median(abs(ctrl - np.median(ctrl)))
            rows.append(
                [
                    name,
                    label,
                    r,
                    eff,
                    len(ctrl),
                    (counts[i] - np.median(ctrl)) / eff,
                    scat / eff,
                    *fit[:2],
                    np.hypot(*fit[:2]),
                    2.355 * fit[2],
                ]
            )
d = pd.DataFrame(
    rows, columns="name image radius ee nctrl nJy scatter_nJy A_dx A_dy A_offset A_FWHM".split()
)
print(d.query('radius==.26 or name=="visit"').round(3).to_string(index=False))
d.to_csv("sep140.csv", index=False)
