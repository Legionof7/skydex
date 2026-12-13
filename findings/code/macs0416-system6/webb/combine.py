from align import *

warnings.simplefilter("ignore", RuntimeWarning)


def stack(tag):
    paths = sorted(Path("grid").glob(tag + "*"))
    cube = np.stack([np.load(p)["im"] for p in paths])
    weight = np.array([float(np.load("raw/" + p.name)["exp"]) for p in paths], "f")
    cube -= np.nanmedian(cube[:, ::5, ::5], axis=(1, 2))[:, None, None]
    median = np.sort(cube, axis=0)
    count = np.isfinite(cube).sum(0).astype("i")
    j = np.maximum(0, count - 1)
    median = (
        np.take_along_axis(median, (j // 2)[None], axis=0)
        + np.take_along_axis(median, (count // 2)[None], axis=0)
    ) * 0.5
    cube[np.abs(cube - median) > 0.3 + 0.35 * abs(median)] = np.nan
    wt = weight[:, None, None] * np.isfinite(cube)
    np.nan_to_num(cube, copy=False)

    def mean(sl):
        return (cube[sl] * wt[sl]).sum(0) / np.maximum(0.01, wt[sl].sum(0))

    even = mean(slice(None, None, 2))
    odd = mean(slice(1, None, 2))
    sw = wt.sum(0)
    split = (wt[::2].sum(0) > 0) & (wt[1::2].sum(0) > 0)
    avg = mean(slice(None))
    ctrl = (even - odd) * 0.5
    np.savez("stack/" + tag + ".npz", avg=avg, ctrl=ctrl, sw=sw, split=split)
    print(tag, len(paths), round(split.sum() * pix * pix / 3600, 3), flush=True)


def inventory():
    rows = []
    for p in sorted(Path("raw").glob("*.npz")):
        z = np.load(p)
        path = Path("grid") / p.name
        reg = np.load(path) if path.exists() else None
        rows.append(
            [
                p.name[:5],
                p.stem[6:],
                str(z["url"]),
                str(z["sha256"]),
                float(z["mid"]),
                float(z["exp"]),
                *(list(reg["shift"]) + [float(reg["corr"])] if reg else [None] * 3),
            ]
        )
    pd.DataFrame(
        rows, columns=["tag", "obs", "url", "first_50457600_sha256", "mid_mjd", "sec", "dy", "dx", "corr"]
    ).to_csv("sources.csv", index=False)


if __name__ == "__main__":
    Path("stack").mkdir(exist_ok=True)
    with ProcessPoolExecutor(5) as pool:
        list(
            pool.map(
                stack, sorted({q.name[:5] for f in sys.argv[1:] for q in Path("grid").glob(f + "*.npz")})
            )
        )
    inventory()
