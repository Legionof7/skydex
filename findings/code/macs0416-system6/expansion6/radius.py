"""Fit the January measurements only. No prior on age, light curve, cooling, or sign of expansion."""

from light import *
from scipy.optimize import least_squares
from multiprocessing import Pool


def fit(job):
    name, law, case, lname, q = job
    obs, err = [v[:8].reshape(2, 4) for v in configs[name]]
    lo, hi, avmin, avmax = {
        "clear": (3000, 50000, 0, 0),
        "moderate": (3000, 50000, 0.6, 0.6),
        "local": (3000, 50000, 1.75, 1.75),
        "light": (3000, 50000, 0, 0.8),
        "hot": (10000, 50000, 0, 3.5),
        "free": (3000, 50000, 0, 3.5),
    }[case]
    lens = (lenses | stress).get(lname)
    fixed = avmax == avmin

    def predict(p, func):
        f = func(np.exp(p[:2]), avmin if fixed else p[2], law)[:, :4]
        if q is None:
            area = np.sum(obs * f / err**2, axis=1) / np.sum((f / err) ** 2, axis=1)
        else:
            ratio = np.array([lens[1] * q * q, lens[2]])
            v = f * ratio[:, None]
            area = ratio * np.sum(obs * v / err**2) / np.sum((v / err) ** 2)
        return area, ((area[:, None] * f - obs) / err).ravel()

    def solve(a):
        tt = [4800, 6400] if a < 0.5 else ([6100, 8500] if a < 1.3 else [10500, 17000])
        start = np.log(np.clip(tt, lo + 10, hi - 10))
        lb = [np.log(lo)] * 2
        ub = [np.log(hi)] * 2
        if not fixed:
            start = np.r_[start, a]
            lb.append(avmin)
            ub.append(avmax)
        return least_squares(lambda p: predict(p, spec)[1], start, bounds=(lb, ub), max_nfev=200)

    seeds = (
        [avmin] if fixed else ([0.0, 1.9] if case == "free" else [0.5] if case == "light" else [1.9, 2.6])
    )
    s = min([solve(a) for a in seeds], key=lambda sol: sol.cost)
    assert s.success
    area, res = predict(s.x, full)
    assert max(abs(res - s.fun)) < 0.02
    ta, tb = np.exp(s.x[:2])
    out = []
    for label, values in ({lname: lens} if lens is not None else lenses | stress).items():
        dt, ma, mb = values
        ra, rb = np.sqrt(area / [ma, mb])
        d = properties(dt, ra, rb, ta, tb)
        out.append(
            dict(
                config=name,
                law=law,
                case=case,
                lens=label,
                primary=label in lenses,
                forced_growth=q,
                Av=avmin if fixed else s.x[2],
                score=res @ res,
                max_residual=max(abs(res)),
                mu_ratio=ma / mb,
                mu_ratio_for_equal_radii=area[0] / area[1],
                **d,
            )
        )
    return out


if __name__ == "__main__":
    jobs = []
    for name in configs:
        for case in ["clear", "moderate", "local", "light", "hot", "free"]:
            for law in ["ccm"] if case == "clear" else laws:
                jobs.append((name, law, case, None, None))
                if case not in ["light", "hot", "free"]:
                    continue
                if name != "i2d-base" and (case == "free" or law not in ["ccm2", "ccm", "mix"]):
                    continue
                for lens in lenses:
                    for q in [0.9, 1.0, 1.2, 1.5] if name == "i2d-base" else [1.0]:
                        jobs.append((name, law, case, lens, q))
    with Pool(6) as p:
        rows = sum(p.map(fit, jobs, chunksize=5), [])
    df = pd.DataFrame(rows)
    df.to_csv("rates.csv", index=False)
    main = df.query('primary and config=="i2d-base"')
    s = main[main.forced_growth.isna()]
    print(
        s.groupby(["case", "law"])[["TB", "TA", "RB_AU", "RA_AU", "growth", "v_kms", "score"]]
        .agg(["min", "max"])
        .round(2)
        .to_string()
    )
    for case in ["light", "hot", "free"]:
        b = main[main.case == case]
        print(case, "best residual scores for constrained ratios (last col unconstrained)")
        print(b.groupby(["lens", "forced_growth"], dropna=False).score.min().unstack().round(2))
    print("Aperture variation in inferred growth and speed for moderate dust:")
    print(
        df.query('primary and case=="moderate" and law=="ccm"')
        .groupby("config")[["growth", "v_kms", "score"]]
        .agg(["min", "max"])
        .round(2)
    )
