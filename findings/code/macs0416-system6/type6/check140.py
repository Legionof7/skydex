"""Check a fixed-position core against a sloping background and individual templates."""

from dithers import *

rows = []
for j, k in enumerate(keys[:-1]):
    images[k] = stack[-1] - stack[j] + old
for name, frame in images.items():
    delta = frame - old
    for fwhm in [0.18, 0.22, 0.26]:
        vals = []
        for xx, yy in zip(x, y):
            i, j = round(xx), round(yy)
            v, u = np.mgrid[j - 7 : j + 8, i - 7 : i + 8]
            u = (u - xx) * scale
            v = (v - yy) * scale
            data = delta[j - 7 : j + 8, i - 7 : i + 8]
            use = (np.hypot(u, v) < 0.36) & np.isfinite(data)
            core = np.exp(-0.5 * (u**2 + v**2) / (fwhm / 2.355) ** 2)
            a = np.stack([core, np.ones_like(core), u, v], axis=-1)
            vals.append(np.linalg.lstsq(a[use], data[use], rcond=None)[0][0])
        for i, label in enumerate("AB"):
            controls = np.array(vals[2:])[(sb[2:] > 0.35 * sb[i]) & (sb[2:] < 2.8 * sb[i])]
            med = np.median(controls)
            mad = 1.4826 * np.median(abs(controls - med))
            rows.append(
                [
                    name,
                    label,
                    fwhm,
                    vals[i] - med,
                    mad,
                    (vals[i] - med) / mad,
                    len(controls),
                    sum(controls >= vals[i]),
                ]
            )
t = pd.DataFrame(
    rows, columns="frame site width core_amplitude scaled_mad ratio n_controls n_as_bright".split()
)
print(t.query("width==.22").round(2).to_string(index=False))
t.to_csv("fixed140.csv", index=False)
