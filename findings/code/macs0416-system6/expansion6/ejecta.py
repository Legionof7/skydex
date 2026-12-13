"""Kinematic control: freely expanding ejecta seen down to slower layers over time."""

from light import *
from scipy.optimize import least_squares
from multiprocessing import Pool


def fit(args):
    lname, law, cfg, model = args
    lens = lenses[lname]
    obs, err = configs[cfg]
    t, mu = schedule(lens)

    def run(p, detail=False):
        tHA, TA, av = p[:3]
        age = t + gap + tHA
        alpha = p[4] if model == "receding" else 1.0
        beta = p[3] if model != "adiabatic" else 1.0
        # Near onset impose a finite temperature and a finite velocity. No pre-event light.
        ratio = np.maximum(1.0, age) / age[0]
        Rshape = ratio ** (alpha - 1) * np.maximum(age, 0) / age[0]
        T = TA * ratio ** (-beta)
        shape = (full if detail else spec).flux(Rshape, T, av, law, lens)
        area = np.sum(shape * obs / err**2) / np.sum((shape / err) ** 2)
        pred = area * shape
        rad = np.sqrt(area) * Rshape
        vA = np.sqrt(area) * 1e10 / age[0] / day
        top = vA * age[0] ** (1 - alpha)
        res = (pred - obs) / err
        if not detail:
            return np.r_[res, max(0.0, top - 30000.0) / 20.0]
        return dict(
            lens=lname,
            law=law,
            config=cfg,
            model=model,
            ageHB=age[3],
            ageHA=age[2],
            ageB=age[1],
            ageA=age[0],
            alpha=alpha,
            beta=beta,
            Av=av,
            velA=vA,
            velB=rad[1] * 1e10 / age[1] / day,
            vel1=top,
            T_HA=T[2],
            **properties(lens[0], *rad[:2], *T[:2]),
            score=res @ res,
            worst=max(abs(res)),
            **dict(zip(labels, pred)),
        )

    n = {"adiabatic": 3, "uniform": 4, "receding": 5}[model]
    seeds = [[f * lens[0], 5600, 0.5, 0.65, 0.65] for f in [0.4, 0.97, 1.2]]
    sol = min(
        (
            least_squares(
                run,
                p[:n],
                bounds=([1.0, 3500.0, 0.0, 0.1, 0.3][:n], [90.0, 10000.0, 0.8, 1.0, 1.0][:n]),
                x_scale=[20.0, 2000.0, 0.6, 0.5, 0.5][:n],
                max_nfev=180,
            )
            for p in seeds
        ),
        key=lambda u: u.cost,
    )
    a = run(sol.x, True)
    assert abs(a["score"] - sol.fun[:10] @ sol.fun[:10]) < 0.06
    return dict(success=sol.success, **a)


if __name__ == "__main__":
    jobs = [
        (l, law, cfg, model)
        for l in lenses
        for cfg in list(configs)[:8]
        for law in ["ccm", "ccm2", "mix"]
        for model in ["uniform", "receding", "adiabatic"]
    ]
    with Pool(6) as pool:
        df = pd.DataFrame(pool.map(fit, jobs, chunksize=2))
    df.to_csv("ejecta.csv", index=False)
    a = df.query("success and vel1<30001").sort_values("score")
    print("cases, converged, passed cuts", len(df), df.success.sum(), len(a))
    print(a.query('config=="i2d-base"').groupby(["model", "law"]).head(1).round(3).to_string(index=False))
    print(a.pivot_table(index="config", columns="model", values="score", aggfunc="min").round(2))
