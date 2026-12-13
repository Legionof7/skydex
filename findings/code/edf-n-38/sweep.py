"""Find temporary, compact sources in Euclid EDF North MER VIS catalogue visits."""

from mer import *
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord

# Nominal patch days only for discovery (use exact stack MJD during validation).
days = {
    38: 60474,
    39: 60476,
    44: 60484,
    49: 60510,
    57: 60527,
    64: 60544,
    99: 60643,
    114: 60674,
    130: 60707,
    151: 60756,
    171: 60806,
}
null = dict(zip(days, np.array(list(days.values()))[[0, 6, 2, 8, 4, 10, 1, 7, 3, 9, 5]]))


def search(k):
    x, y, r = fields[k]
    d = load(k)
    d["patch"] = d.patch.str.strip("()").astype(int)
    d = d[d.patch.isin(days)].sort_values("flux", ascending=False).reset_index(drop=True)
    xy = np.stack([(d.ra - x) * np.cos(np.deg2rad(y)), d.de - y], 1) * 3600
    tree = cKDTree(xy)
    a = d.flux.values
    b = d.wide.values
    p = d.patch.values
    high = np.where((a >= 0.32) & (a >= 10 * d.err.values) & (b / a > 1.12) & (b / a < 2.6))[0]
    # retain only brightest detection within .32 arcsec
    sets = tree.query_ball_point(xy[high], 0.32, return_sorted=True)
    maxima = np.array([j[0] == i for i, j in zip(high, sets)])
    idx = high[maxima]
    cnt = [k, len(d), len(high), len(idx)]
    out = []
    for scenario, time in [("data", days), ("shuffle", null)]:
        t = d.patch.map(time).values
        temporal = 0
        for i in idx:
            j = np.array(tree.query_ball_point(xy[i], 0.32))
            f = a[j] / a[i]
            dt = np.abs(t[j] - t[i])
            pos = np.linalg.norm(xy[j] - xy[i], axis=1)
            close = (pos <= 0.15) & (f >= 0.22) & (dt >= 12) & (dt <= 70) & (b[j] / a[j] < 2.8)
            if not close.any():
                continue
            temporal += 1
            if (f[dt >= 95] > 0.23).any():
                continue
            s = j[close][np.argmax(f[close])]
            # persistent, distinct potential host within 4 arcsec
            local = np.array(tree.query_ball_point(xy[i], 4))
            host = local[np.abs(t[local] - t[i]) >= 95]
            if len(host):
                m = min(host)
                sep = np.linalg.norm(xy[m] - xy[i])
                hf = a[m]
                hw = b[m] / a[m]
            else:
                sep = hf = hw = np.nan
            out.append(
                [
                    k,
                    scenario,
                    d.object_id.values[i],
                    d.ra.values[i],
                    d.de.values[i],
                    p[i],
                    a[i],
                    b[i] / a[i],
                    d.flag_vis.values[i],
                    p[s],
                    a[s],
                    np.linalg.norm(xy[s] - xy[i]),
                    len(j),
                    len(np.unique(p[j][f > 0.22])),
                    sep,
                    hf,
                    hw,
                ]
            )
        cnt += [temporal, len([v for v in out if v[1] == scenario])]
    return out, cnt


if __name__ == "__main__":
    groups, counts = zip(*(search(k) for k in fields))
    tb = pd.DataFrame(
        counts,
        columns="field input bright peaks pair temporary shuffled_pair shuffled_temporary".split(),
    )
    print(tb.to_string(index=False))
    tb.to_csv("cuts.csv", index=False)
    d = pd.DataFrame(
        [v for g in groups for v in g],
        columns="field scenario id ra dec peak flux concentration flag second f2 separation n visits host_sep host_flux host_ratio".split(),
    )
    t = pd.read_csv(
        "tns.zip", skiprows=1, usecols=["name", "ra", "declination", "discoverydate", "time_received"]
    )
    print("TNS latest:", t.time_received.max())
    tr = SkyCoord(t.ra, t.declination, unit="deg")
    dr = SkyCoord(d.ra, d.dec, unit="deg")
    ii, dist, _ = dr.match_to_catalog_sky(tr)
    d["tns"] = t.name.values[ii]
    d["tns_sep"] = dist.arcsec
    d = d.sort_values(["scenario", "flux"], ascending=[True, False]).reset_index(drop=True)
    d.to_csv("sweep.csv", index_label="row")
    real = d[d.scenario == "data"]
    print("Known matches", real[real.tns_sep < 3].round(3).to_string())
    print(real[real.id == 2678801335655381426].to_string())
    missed = t[t.name == "2025ixn"].iloc[0]
    print(
        "Nearest to SN 2025ixn (arcsec)",
        SkyCoord(real.ra, real.dec, unit="deg")
        .separation(SkyCoord(missed.ra, missed.declination, unit="deg"))
        .arcsec.min(),
    )
