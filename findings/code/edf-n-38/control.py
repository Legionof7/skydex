"""Retrospective check, not a false-positive rate. IDs link to the original sweep."""

import pandas as pd
import numpy as np

pool = pd.read_csv("controls.csv").set_index("row")
ims = pd.read_csv("control-phot.csv").drop_duplicates(["row", "obs"])
rows = []
for row, t in pool.iterrows():
    src = t.image_id
    g = ims[ims.row == src].copy().sort_values("mjd")
    peak = g.loc[g.flux.idxmax()]
    before = g[g.mjd < peak.mjd - 45]
    after = g[g.mjd > peak.mjd + 25]
    base = before.flux.median()
    scatter = 1.4826 * (before.flux - base).abs().median()
    delta = peak.flux - base
    excess = g.flux - base
    bright = g[(excess > 0.25) & (excess > 5 * np.maximum(scatter, g.mad))]
    enough = len(before) >= 5 and len(after) > 0
    repeats = ((bright.mjd - peak.mjd).abs() >= 2).any()
    declines = (after.flux.median() - base) < 0.7 * delta
    passed = enough and repeats and declines and peak.obs in set(bright.obs)
    rows.append(
        [
            row,
            src,
            t["sample"],
            len(g),
            peak.mjd,
            len(before),
            base,
            scatter,
            delta,
            len(bright),
            len(after),
            after.flux.median() - base,
            enough,
            passed,
        ]
    )
d = pd.DataFrame(
    rows,
    columns="row image_id sample n peak_mjd n_before baseline mad peak_delta n_bright n_after after_delta coverage pass_test".split(),
)
pd.testing.assert_frame_equal(d, pool.reset_index(), check_dtype=False, rtol=1e-7, atol=1e-9)
print(d.groupby(["sample", "coverage", "pass_test"]).size())
