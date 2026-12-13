"""Finite-age grey wind. Solve a column integral instead of fitting a radius or stop time."""

from engine import *

# Invert dt=dr/sqrt(v_inf^2 + 2gM/r). Use a logarithmic grid for dynamic range.
x = np.geomspace(1e-9, 1e7, 12000)
F = lambda a: np.sqrt(a * (1 + a)) - np.arcsinh(np.sqrt(a))
inverse = PchipInterpolator(np.log(F(x)), np.log(x), extrapolate=False)


def shells(age, gm, v, r0):
    if gm == 0:
        return r0 + v * age
    scale = 2 * gm / v**2
    return scale * np.exp(inverse(np.log(F(r0 / scale) + age * v / scale)))


def photosphere(obj, age, s, fraction, gm, vel, r0, n, kap):
    # For each launch time take a spherical shell dM_ej from the fallback curve.
    # Place older shells outside younger ones and integrate inwards to tau=2/3.
    u = np.linspace(0.0, 1.0, n + 1)
    a = np.maximum(age, 0)[:, None]
    launch = a * (1 - (1 - u) ** 2)
    m = obj.mass(launch / s) * fraction * msun
    r = shells((a - launch) * day, gm, vel, r0)
    tau = np.cumsum(kap * np.diff(m) / (4 * np.pi * r[:, 1:] * r[:, :-1]), axis=1)
    jj = (tau < 2 / 3).sum(axis=1)
    i = np.arange(len(age))
    j = np.minimum(jj, n - 1)
    prev = np.where(j > 0, tau[i, j - 1], 0.0)
    q = np.clip((2 / 3 - prev) / np.maximum(tau[i, j] - prev, 1.0e-50), 0.0, 1.0)
    rad = 1.0 / ((1 - q) / r[i, j] + q / r[i, j + 1])
    lag = age - launch[i, j] * (1.0 - q) - launch[i, j + 1] * q
    return np.where(age > 0, rad, 0.0), tau[:, -1], r[:, 0], lag


def solve(job):
    key, lname, law, cfg, gravity, kap, floor, *extra = job
    emax = extra[0] if extra else 1.0
    obj = sim[key]
    lens = lenses[lname]
    t, mu = schedule(lens)
    obs, err = configs[cfg]

    def test(p, detail=False, n=280):
        logmass, relH, v3, fwind, TA, AV = p
        m6 = 10**logmass
        s = np.sqrt(m6)
        gm = GM * m6 * 1.0e6
        rp = rsun * obj.rstar * (m6 * 1.0e6 / obj.star) ** (1.0 / 3.0) / obj.beta
        age = t + gap + relH * obj.rise * s
        rad, depth, edge, lag = photosphere(obj, age, s, fwind, gm * gravity, v3 * 1.0e8, 2 * rp, n, kap)
        rr = rad / 1.0e15
        rel = np.where(age > 0, obj.relative(np.maximum(age / s, 0)), 0.0)
        T = TA * (rel / rel[0] / np.where(rr > 0, (rr / rr[0]) ** 2, 1.0)) ** 0.25
        Lpeak = 4 * np.pi * sigma * rad[0] ** 2 * TA**4 / rel[0]
        eff = Lpeak * s / obj.rate_peak / c**2
        edd = Lpeak / (4 * np.pi * gm * c / 0.34)
        # Cost even if launched from rest at twice pericenter, ignoring work by radiation.
        energy_load = (eff + fwind * (gm / (2 * rp) + 0.5 * (v3 * 1.0e8) ** 2) / c**2) / (1 - fwind)
        penalties = np.maximum(
            0,
            [
                floor - T[1],
                (edd - emax) * 1e4,
                (0.0001 - eff) * 1e8,
                (energy_load - 0.057) * 1e6,
                (3 - rp * c * c / (2 * gm)) * 1e4,
            ],
        )
        pred = (full if detail else spec).flux(rr, T, AV, law, lens)
        res = (pred - obs) / err
        if not detail:
            return np.r_[res, penalties / 10.0]
        props = properties(lens[0], *rr[:2], *T[:2])
        vlocal = np.sqrt((v3 * 1.0e8) ** 2 + 2 * gravity * gm / rad[:2]) / 1.0e5
        return dict(
            logMBH=logmass + 6.0,
            relH=relH,
            AV=AV,
            first=obj.first * s,
            peak_age=obj.rise * s,
            ageHA=age[2],
            ageHB=age[3],
            ageB=age[1],
            ageA=age[0],
            T_HA=T[2],
            T_HB=T[3],
            R_HA=rad[2] / AU,
            R_HB=rad[3] / AU,
            **props,
            peak_L=Lpeak,
            eff=eff,
            L_Edd_ratio=edd,
            peri_in_Rs=rp * c * c / (2 * gm),
            energy_load=energy_load,
            Erad=eff * obj.bound * msun * c**2,
            wind_fraction=fwind,
            Mej_total=obj.bound * fwind,
            vinf_kms=v3 * 1000,
            vlocal_A=vlocal[0],
            vlocal_B=vlocal[1],
            edge_A=edge[0] / AU,
            edge_B=edge[1] / AU,
            flow_A=lag[0],
            flow_B=lag[1],
            flow_HA=lag[2],
            depth_A=depth[0],
            depth_B=depth[1],
            depth_HA=depth[2],
            depth_HB=depth[3],
            score=res @ res,
            worst=max(abs(res)),
            penalty=max(penalties),
            **dict(zip(labels, pred)),
        )

    lo = [-1.0, 0.3, 0.3, 0.002, floor, 0.0]
    hi = [0.9, 2.25, 12.0, 0.8, 30000.0, 3.5]
    seeds = [
        [-0.18, 1.4, 2.0, 0.23, 10500, 1.8],
        [-0.42, 1.0, 4.5, 0.5, 11500, 2.0],
        [0.1, 1.15, 1.2, 0.12, 11500, 1.85],
    ]
    if gravity == 0:
        seeds[0][2] = 3.5
    results = []
    for p in seeds:
        p[4] = max(floor + 500, p[4])
        results.append(
            least_squares(
                test,
                p,
                bounds=(lo, hi),
                x_scale=[0.25, 0.6, 2.0, 0.15, 5000.0, 1.0],
                max_nfev=140,
                ftol=1.0e-7,
            )
        )
    sol = min(results, key=lambda p: p.cost)
    hi_res = test(sol.x, True, 5600)
    shift = max(abs((np.array([hi_res[k] for k in labels]) - obs) / err - sol.fun[:10]))
    return dict(
        config=cfg,
        sim=key,
        lens=lname,
        law=law,
        gravity=gravity,
        kap=kap,
        floor=floor,
        emax=emax,
        converged=sol.success,
        shift=shift,
        **hi_res,
    )


def good(df):
    return df.query(
        "converged and shift<.03 and penalty<5 and depth_A>1 and depth_B>1 and depth_HA>1 and (depth_HB>1 or ageHB<=0)"
    ).sort_values("score")


show = "sim lens law gravity logMBH AV peak_age ageHA ageB ageA vinf_kms wind_fraction TB TA RB_AU RA_AU v_kms L_Edd_ratio energy_load score worst".split()
if __name__ == "__main__":
    # Both zero net force and full point-mass gravity after launch.
    jobs = [
        (key, lname, law, "i2d-base", g, 0.34, 10000)
        for g in [1.0, 0.0]
        for key in sim
        for lname in lenses
        for law in ["mix", "ccm2"]
    ]
    with Pool(6) as pool:
        df = pd.DataFrame(pool.map(solve, jobs, chunksize=2))
    df.to_csv("wind.csv", index=False)
    ok = good(df)
    print("cases, converged, passed cuts", len(df), df.converged.sum(), len(ok))
    print(ok.groupby(["gravity", "law"]).head(4)[show].round(4).to_string(index=False))
    print(ok.pivot_table(index="sim", columns="gravity", values="score", aggfunc="min").round(2))
