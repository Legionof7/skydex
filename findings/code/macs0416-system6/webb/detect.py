from combine import *


def openstack(tag):
    return dict(np.load("stack/" + tag + ".npz"))


def diff(a, b):
    old, new = map(openstack, [a, b])
    g = old["avg"]
    h = new["avg"]
    good = new["split"] & old["split"]
    good[:70] = good[-70:] = False
    good[:, :70] = good[:, -70:] = False
    m = good & (g > 0.08) & (g < 3) & (h > 0)
    x = g[m]
    y = h[m]
    off = np.median(y - x)
    gain = 1
    for _ in range(4):
        wt = 1 / (1 + ((y - x * gain - off) / 0.035) ** 2) ** 0.5
        gain, off = np.linalg.lstsq(np.stack([x * wt, wt], 1), y * wt, rcond=None)[0]
    delta = h / gain - g
    ctrl = new["ctrl"] / gain - old["ctrl"]
    s = max(0.88, int(a[2:]) / 415)
    valid = nd.uniform_filter(good.astype("f"), size=5) > 0.94
    depth = np.sqrt(1 / np.maximum(1, old["sw"]) + 1 / np.maximum(1, new["sw"]))
    depth = nd.gaussian_filter(np.minimum(depth, 0.07), s)
    bright = nd.gaussian_filter(np.clip(np.minimum(g, h / gain), 0, 10), 1.2)
    bins = np.digitize(bright, [0.05, 0.15, 0.3, 0.65, 1.2, 2.5])

    def filter(im):
        d = nd.gaussian_filter(im, s) - nd.gaussian_filter(im, 4 * s)
        score = d / depth
        for i in range(7):
            mask = (bins == i) & valid
            z = score[mask]
            med = np.median(z)
            scale = np.median(np.abs(z - med)) * 1.4826
            score[mask] = (z - med) / max(scale, 0.01)
        score[~valid] = 0
        return score, d

    sky, det = filter(delta)
    null, cz = filter(ctrl)
    print(
        a,
        b,
        "gain",
        gain,
        "area",
        round(valid.sum() * pix**2 / 3600, 4),
        "count",
        int((abs(sky) > 5).sum()),
        flush=True,
    )
    return sky, null, det, cz, bright


def compare(pair):
    f, i, j = pair
    bands = ["277", "356", "444"] if f in "gm" or pair == "a01" else ["277", "356"]
    if f == "s":
        bands = ["300", "444"]
    if j == "4" and f == "g" or pair in ("a02", "a21"):
        bands = ["444"]
    out = {
        band: diff(f + ("1" if f == "s" and band == "300" else i) + band, f + j + band) for band in bands
    }
    rows = []
    for k, kind in enumerate(("sky", "null")):
        scores = np.stack([o[k] for o in out.values()])
        joint = scores.sum(0) / np.sqrt(len(bands))
        strength = np.abs(joint)
        mask = (
            (strength > 6)
            & (strength == nd.maximum_filter(strength, 5))
            & (np.sum(np.sign(joint) * scores > 3.5, 0) >= min(len(bands), 2))
        )
        for y, x in np.argwhere(mask):
            ra, dec = world(f, x, y)
            row = dict(pair=pair, kind=kind, x=x, y=y, ra=ra, dec=dec, joint=joint[y, x])
            dips = []
            rat = []
            br = []
            for b, (sky, null, det, cz, bright) in out.items():
                sn = out[b][k][y, x]
                peak = out[b][k + 2][y, x]
                row["z" + b] = sn
                row["level" + b] = bright[y, x]
                row["pk" + b] = peak
                if sn * np.sign(joint[y, x]) > 3.5:
                    cut = out[b][k + 2][y - 4 : y + 5, x - 4 : x + 5] / peak
                    dips.append(-cut.min())
                    br.append(bright[y, x])
                    rat.append(abs(cz[y, x] / peak))
            row.update(dip=np.median(dips), bg=np.median(br), split=np.median(rat))
            rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv("scan/" + pair + ".csv", index=False)
    if len(df):
        print(
            pair,
            df.groupby("kind").size().to_dict(),
            "clean",
            df.query('dip<.52 and bg<2 and (split<.6 or kind=="null")').groupby("kind").size().to_dict(),
            flush=True,
        )


if __name__ == "__main__":
    Path("scan").mkdir(exist_ok=True)
    with ProcessPoolExecutor(5) as pool:
        list(pool.map(compare, sys.argv[1:]))
