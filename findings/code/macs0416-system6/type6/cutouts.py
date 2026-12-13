"""8.4 arcsec square, centered between the sites. No markers on the pixels."""

import numpy as np
from PIL import Image
from scipy import ndimage as nd

z = np.load("local.npz")
h = np.load("hst140.npz")["stack"]
v, u = (np.mgrid[:512, :512] - 255.5) * 8.4 / 512


def render(name, data, positions, step, stretch, smooth):
    cx, cy = positions.mean(axis=0)
    blurred = nd.gaussian_filter(np.nan_to_num(data), smooth)
    stamp = nd.map_coordinates(blurred, [cy - v / step, cx + u / step], order=1)
    print(name, "A and B in frame", 0.5 + (positions - [cx, cy]) * [step, -step] / 8.4)
    intensity = np.clip(stretch(stamp) * 255, 0, 255).round().astype("uint8")
    Image.fromarray(intensity).convert("RGB").save(name + ".webp", quality=90, method=6)


render("webb", z["i2d210"][1] - z["i2d210"][0], z["i2d210pos"], 0.03, lambda x: 0.16 + x / 0.41, 0.8)
render(
    "arc",
    z["i2d150"][0],
    z["i2d150pos"],
    0.03,
    lambda x: (0.4 + np.arcsinh(22 * (x - np.median(x)))) / 3.6,
    0.65,
)
render(
    "hubble",
    h[-1] - np.median(h[:-1], axis=0),
    (z["i2d150pos"] - 280) / 2 + 130,
    0.06,
    lambda x: 0.16 + x / 5.6,
    0.88,
)
