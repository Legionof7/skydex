from wind import *

if __name__ == "__main__":
    default = "i2d-base"
    lens = "Bergamini20-fixed"
    jobs = []
    for key in ["fb43_1.000", "fb43_1.200", "fb43_1.500", "fb43_1.850", "fb43_2.500", "fb53_1.000"]:
        for gravity in [0.0, 1.0]:
            for cfg in configs:
                jobs.append((key, lens, "mix", cfg, gravity, 0.34, 10000, 1.0))
            for cap, floor in [(1.0, 7000), (1.0, 14000), (1.0, 20000), (3.0, 10000), (3.0, 14000)]:
                jobs.append((key, lens, "mix", default, gravity, 0.34, floor, cap))
            jobs.append((key, lens, "mix", default, gravity, 0.1, 10000, 1.0))
            if gravity == 1.0:
                jobs.append((key, lens, "mix", default, 0.5, 0.34, 10000, 1.0))
    with Pool(6) as pool:
        df = pd.DataFrame(pool.map(solve, jobs, chunksize=2))
    df.to_csv("stress.csv", index=False)
    ok = good(df)
    print("cases, converged, passed cuts", len(df), df.converged.sum(), len(ok))
    print(
        ok.query("config==@default")
        .groupby(["gravity", "floor", "kap", "emax"])
        .head(1)[["floor", "kap", "emax"] + show]
        .round(4)
        .to_string(index=False)
    )
    print(
        ok.query("floor==10000 and kap==.34 and emax==1")
        .pivot_table(index="config", columns="gravity", values="score", aggfunc="min")
        .round(2)
    )
