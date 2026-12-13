"""Fit the local galaxy image mapping without 2026 pixels or a mass model."""

from access import *
from scipy import ndimage as nd
from scipy.optimize import least_squares

knots = pd.read_csv("multi.txt", sep=r"\s+", header=None).set_index(0)
c = knots.loc[["D6c.1", "D6c.2"], [1, 2]].to_numpy()
metric = np.array([-3600 * np.cos(np.deg2rad(-24.06242)), 3600])
u, v = np.mgrid[-32:33, -32:33].reshape(2, -1) * 0.025
theta = np.deg2rad(34)
rot = np.array([[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]])
tags = ("3150", "0150", "5210", "1300", "0444")


def centers_xy(tag):
    pix = 0.0315 if int(tag[1:]) < 250 else 0.063
    center = [64.04225, -24.06242] if pix == 0.0315 else [64.039, -24.071]
    a, b = (c - center) * [-3600 * np.cos(np.deg2rad(center[1])), 3600] / pix + 1024
    return pix, a, b


def cutouts():
    patches = {}
    for tag in tags:
        img = np.load("stack/s" + tag + ".npz")["avg"]
        patches[tag] = np.stack(
            [img[y - 64 : y + 65, x - 64 : x + 65] for x, y in np.round(centers_xy(tag)[1:]).astype(int)]
        )
    np.savez_compressed("host-patches.npz", **patches)


def match(tag, radius, parity):
    pix, a, b = centers_xy(tag)

    def sub(grid, p):
        x, y = np.round(p).astype(int)
        r = 64
        fine = nd.gaussian_filter(grid.astype(float), 0.65)
        band = fine - nd.gaussian_filter(fine, 0.24 / pix)
        coefficients = nd.spline_filter(band)

        def sample(xy):
            values = nd.map_coordinates(
                coefficients, (xy / pix + (p - [x, y] + r)[:, None])[::-1], order=3, prefilter=False
            )
            return values / np.linalg.norm(values)

        return sample

    with np.load("host-patches.npz") as patches:
        old_a, old_b = patches[tag]
    left, right = sub(old_a, a), sub(old_b, b)
    xy = np.stack([u, v])[:, np.hypot(u, v) < radius]
    base = rot @ np.diag([parity * 0.8, 1]) @ rot.T

    def residual(p):
        matrix = p[:4].reshape(2, 2)
        offset = p[4:, None]
        return np.r_[
            left(xy) - right(matrix @ xy + offset), right(xy) - left(np.linalg.solve(matrix, xy - offset))
        ]

    # Do not allow the fit to collapse the arc into one unresolved dimension.
    def fit(dx, dy):
        start = np.r_[base.flatten(), dx, dy]
        return least_squares(
            residual,
            start,
            bounds=(np.r_[base.flatten() - 0.38, -0.25, -0.25], np.r_[base.flatten() + 0.38, 0.25, 0.25]),
            max_nfev=65,
        )

    fits = [fit(x, y) for x, y in [(0, 0), (0.12, 0.12), (-0.12, -0.12)]]
    best = min(fits, key=lambda r: r.cost)
    p = best.x
    mat = p[:4].reshape(2, 2)
    return [tag, radius, parity, 1 - best.cost / 2, np.linalg.det(mat), np.any(abs(mat - base) > 0.379), *p]


if __name__ == "__main__":
    if not Path("host-patches.npz").exists():
        cutouts()
    results = [
        match(tag, radius, parity) for tag in tags for radius in (0.32, 0.50, 0.70) for parity in (-1, 1)
    ]
    # Only compare to the transient positions after fitting all transformations.
    a, b = (pd.read_csv("psf.csv").groupby("id")[["ra", "dec"]].median().to_numpy() - c) * metric
    for row in results:
        predicted = np.array(row[-6:-2]).reshape(2, 2) @ a + row[-2:]
        row.extend([*predicted, np.linalg.norm(predicted - b)])
    df = pd.DataFrame(
        results,
        columns="template radius parity similarity determinant at_matrix_bound xx xy yx yy dx dy predict_x predict_y residual_arcsec".split(),
    )
    print(df.iloc[:, [0, 1, 2, 3, 4, 5, -1]].round(4).to_string(index=False))
    df.to_csv("hostmap.csv", index=False)
