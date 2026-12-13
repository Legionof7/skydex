"""Test the energetics of fallback and a growing wind. Not a fit with the MOSFiT package."""

from light import *
from scipy.optimize import least_squares
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import PchipInterpolator
from multiprocessing import Pool


class Debris:
    def __init__(self, file):
        self.file = file.stem
        self.beta = float(self.file.split("_")[1])
        self.star, self.rstar = (1.0, 1.0) if self.file.startswith("fb43") else (0.3, 0.3)
        E, m = np.loadtxt(file)
        keep = E < 0
        E = E[keep]
        m = m[keep]
        assert min(m) >= 0 and np.all(np.diff(E) > 0)
        time = 2 * np.pi * GM * 1.0e6 * (-2 * E) ** (-1.5)
        mdot = -2 * E * m / (3 * time)
        self.bound = self.star * np.trapezoid(m, E) / msun
        assert np.isclose(np.trapezoid(mdot, time) * self.star / msun, self.bound, rtol=0.0005)
        scale = self.rstar**1.5 / self.star
        self.rate_peak = mdot.max() * self.star / scale
        self.first = time[0] * scale / day
        t = (time - time[0]) * scale / day
        self.rise = t[mdot.argmax()]
        self.relative = PchipInterpolator(t, mdot / mdot.max(), extrapolate=False)
        self.mass = PchipInterpolator(
            t, cumulative_trapezoid(mdot, time, initial=0) * self.star / msun, extrapolate=False
        )
        self.duration = t[-1]

    def predict(self, p, lens, law, model, data, func=spec, detail=False):
        # Positive age counts from the first bound material returning. Time zero of schedule is Jan A.
        logmass, atH, TA, Av = p[:4]
        m6 = 10**logmass
        s = np.sqrt(m6)
        t, mu = schedule(lens)
        age = t + gap + atH * self.rise * s
        phase = age / s
        rel = np.where(age > 0, self.relative(np.maximum(phase, 0)), 0.0)
        # The fastest front moves at constant speed. Effective radius can stall behind it.
        if model == "coast":
            stop = age[0]
        elif model == "stall":
            stop = p[4] * age[1]
        elif model == "peak":
            stop = s * self.rise
        else:
            raise ValueError(model)
        rr = np.clip(age / stop, 0, 1)
        rr /= rr[0]
        temperature = TA * (rel / rel[0] / np.where(rr > 0, rr**2, 1.0)) ** 0.25
        m = func.flux(rr, temperature, Av, law, lens)
        v, w = data
        area = np.sum(v * m / w**2) / np.sum((m / w) ** 2)
        radius = np.sqrt(area) * rr
        Lpeak = 4 * np.pi * sigma * area * 1.0e30 * TA**4 / rel[0]
        eff = Lpeak * s / self.rate_peak / c**2
        edd = Lpeak / (4 * np.pi * GM * m6 * 1.0e6 * c / 0.34)
        vel = np.sqrt(area) * 1.0e10 / min(stop, age[0]) / day
        pred = m * area
        res = (pred - v) / w
        # Restrict the fit to hot January photospheres and plausible energy/velocity scales.
        penalties = np.maximum(
            0,
            [
                10000 - temperature[1],
                (edd - 1) * 1.0e4,
                (eff - 0.1) * 1.0e6,
                (0.0001 - eff) * 1.0e8,
                vel - 15000,
            ],
        )
        if not detail:
            return np.r_[res, penalties / 10.0]
        early_mass = self.mass(np.maximum(phase, 0))
        tau_mass = 4 * np.pi * (radius * 1.0e15) ** 2 / (0.34 * msun)
        ratio = np.divide(early_mass, tau_mass, out=np.full(4, np.inf), where=tau_mass > 0)
        rp = rsun * self.rstar * (m6 * 1.0e6 / self.star) ** (1.0 / 3.0) / self.beta
        props = properties(lens[0], *radius[:2], *temperature[:2])
        return dict(
            logMBH=6 + logmass,
            Av=Av,
            first=self.first * s,
            rise=self.rise * s,
            ageHA=age[2],
            ageHB=age[3],
            ageB=age[1],
            ageA=age[0],
            stall=stop,
            wind_kms=vel,
            T_HA=temperature[2],
            T_HB=temperature[3],
            R_HA=radius[2] * 1.0e15 / AU,
            R_HB=radius[3] * 1.0e15 / AU,
            **props,
            peak_L=Lpeak,
            eff=eff,
            L_Edd_ratio=edd,
            peri_in_Rs=rp * c * c / (2 * GM * m6 * 1.0e6),
            bound_Msun=self.bound,
            Erad=Lpeak / self.rate_peak * s * self.bound * msun,
            tau_massA=tau_mass[0],
            tau_massB=tau_mass[1],
            tau_massHA=tau_mass[2],
            massA=early_mass[0],
            massB=early_mass[1],
            massHA=early_mass[2],
            supply_min=ratio.min(),
            peak_mdot_gps=self.rate_peak / s,
            score=res @ res,
            worst=max(abs(res)),
            penalty=penalties.max(),
            **dict(zip(labels, pred)),
        )


sim = {f.stem: Debris(f) for f in sorted(Path(".").glob("fb*.dat"))}


def fit(job):
    key, lname, law, model, cfg = job
    lens = lenses[lname]
    obj = sim[key]
    data = configs[cfg]
    n = 5 if model == "stall" else 4

    def fun(p):
        return obj.predict(p, lens, law, model, data)

    lo = [-1.0, 0.25, 10000, 0.0, 0.35]
    hi = [1.0, 2.0, 30000, 4.0, 2.8]
    init = [[0.0, 0.90, 10500, 1.8, 1.3], [0.35, 1.05, 13000, 2.1, 0.9], [-0.25, 0.85, 11500, 1.9, 1.55]]
    results = [
        least_squares(
            fun,
            seed[:n],
            bounds=(lo[:n], hi[:n]),
            x_scale=[0.3, 1.0, 6000.0, 2.0, 0.5][:n],
            max_nfev=150,
            ftol=2.0e-7,
        )
        for seed in init
    ]
    sol = min(results, key=lambda p: p.cost)
    vals = obj.predict(sol.x, lens, law, model, data, full, True)
    check = np.array([vals[k] for k in labels])
    assert np.max(abs((check - data[0]) / data[1] - sol.fun[:10])) < 0.03
    return dict(config=cfg, sim=key, lens=lname, law=law, model=model, converged=sol.success, **vals)


if __name__ == "__main__":
    print("Simulations", len(sim), flush=True)
    jobs = [
        (k, l, law, mode, "i2d-base")
        for k in sim
        for l in lenses
        for law in ["ccm2", "mix"]
        for mode in ["coast", "stall", "peak"]
    ]
    with Pool(8) as pool:
        df = pd.DataFrame(pool.map(fit, jobs, chunksize=3))
    df.to_csv("dynamics.csv", index=False)
    ok = df.query("converged and penalty<1 and supply_min>1 and peri_in_Rs>3").sort_values("score")
    show = "sim lens model law logMBH Av rise ageHA ageB ageA stall wind_kms TB TA RB_AU RA_AU v_kms eff L_Edd_ratio supply_min score worst".split()
    print("total, converged, basic checks", len(df), df.converged.sum(), len(ok))
    print(ok.groupby(["model", "law"]).head(2)[show].round(4).to_string(index=False))
    print("best with supply >3; 0.001 to 0.1 efficiency")
    print(
        ok.query("supply_min>3 and eff>.001").groupby("model").head(3)[show].round(4).to_string(index=False)
    )
    print(ok.pivot_table(index="sim", columns="model", values="score", aggfunc="min").round(2))
