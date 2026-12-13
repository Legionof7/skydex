"""Fit shape, color and z, profiling out positive normalization. Observer fluxes in microJy."""

import numpy as np, pandas as pd, sncosmo as sn, extinction, sys
from scipy.optimize import least_squares
from astropy.cosmology import Planck18
from multiprocessing import Pool
from functools import lru_cache

names = dict(
    VIS="euclidvis",
    NIR_Y="euclidy",
    NIR_J="euclidj",
    NIR_H="euclidh",
    zg="ztfg",
    zr="ztfr",
    B="bessellb",
)
types = {m["name"]: m["type"] for m in sn.models._SOURCES.get_loaders_metadata()}
allnir = ["hsiao", "salt3-nir"] + [k for k in types if k.startswith(("nugent-", "snana-", "s11-"))]
v19 = [k for k in types if k.startswith("v19-") and not k.endswith("-corr")]


@lru_cache(None)
def band(b, step, mw):
    bp = sn.get_bandpass(names[b])
    l, h = bp.minwave(), bp.maxwave()
    edge = np.linspace(l, h, int(np.ceil((h - l) / step)) + 1)
    w = (edge[:-1] + edge[1:]) / 2
    # ratio of photon counts to a constant 1 microJy source, with Milky Way dust on the template
    wt = bp(w) * w / np.sum(bp(w) / w * 2.99792458e18 * 1.0e-29)
    return w, wt * 10 ** (-0.4 * extinction.ccm89(w, 3.1 * mw, 3.1)), l, h


def data(mode):
    d = pd.read_csv("flux.csv").query("60500<mjd<60600").copy()
    if mode == "matched_dates":
        times = pd.read_csv("flag_checks.csv").query("centered_clear").groupby("obs").mjd.median()
        d.mjd = d.obs.map(times).fillna(d.mjd)
    if mode == "wide":
        d.flux = d.alt
    if mode == "orig":
        d = d[d.old.notna()].copy()
        d.flux = d.old
    if mode == "noSep":
        d = d[d.obs != 4022]
    if mode == "noH":
        d = d[d.band != "NIR_H"]
    if mode == "noJ":
        d = d[d.band != "NIR_J"]
    if mode == "noVIS":
        d = d[d.band != "VIS"]
    if mode == "noY":
        d = d[d.band != "NIR_Y"]
    if mode in ["vy", "vyj", "grv", "grvy", "grvyj"]:
        d = d[d.band.isin({"v": "VIS", "j": "NIR_J", "y": "NIR_Y"}[c] for c in mode if c in "vjy")]
    if mode in ["grv", "grvy", "grvyj", "joint"]:
        p = pd.read_csv("pal.csv").query('60505<mjd<60580 and method=="Gaussian"')
        d = pd.concat([d, p], ignore_index=True)
    d = d.sort_values("mjd").reset_index(drop=True)
    d["time"] = d.mjd - 60500
    frac = {"floor08": 0.08, "floor20": 0.2}.get(mode, 0.12)
    d["sigma"] = np.hypot(d.err, frac * d.flux)
    if mode == "merge":
        for visits in [(2704, 2724), (3315, 3348)]:
            for _, g in d[d.obs.isin(visits)].groupby("band"):
                d.loc[g.index, "sigma"] *= np.sqrt(len(g))
    return d


class Template:
    def __init__(self, k, step=25, mw=0.041):
        self.k = k
        self.s = sn.get_source(k)
        self.salt = k == "salt3-nir"
        self.peak = 0 if self.salt else self.s.peakphase("bessellb")
        self.step = step
        self.mw = mw

    def prepare(self, t, bands):
        self.t = np.asarray(t)
        self.b = np.asarray(bands)
        self.parts = []
        self.zlo = 0.03
        self.zhi = 0.95
        for b in np.unique(self.b):
            idx = np.where(self.b == b)[0]
            w, wt, l, h = band(b, self.step, self.mw)
            self.parts.append((idx, w, wt))
            self.zlo = max(self.zlo, h / self.s.maxwave() - 1 + 1e-6)
            self.zhi = min(self.zhi, l / self.s.minwave() - 1 - 1e-6)

    def params(self, p):
        z, t0, w, c = p
        scale = (1 + z) * (1 if self.salt else w)
        if self.salt:
            self.s.set(x1=w, c=c)
        return z, t0, scale, c

    def raw(self, phase, w, wt, c):
        if not self.salt:
            wt = wt * 10 ** (-0.4 * extinction.ccm89(w, 3.1 * c, 3.1))
        return self.s.flux(phase, w) @ wt

    def predict(self, p, fitting=False):
        z, t0, scale, c = self.params(p)
        phase = (self.t - t0) / scale + self.peak
        lo, hi = self.s.minphase(), self.s.maxphase()
        pred = np.zeros(len(phase))
        phi = phase.clip(lo, hi)
        for idx, w, wt in self.parts:
            pred[idx] = self.raw(phi[idx], w / (1 + z), wt, c) / (1 + z)
        if fitting:
            return pred, np.array([max(0, lo - phase.min()), max(0, phase.max() - hi)])
        pred[(phase < lo - 1.0e-4) | (phase > hi + 1.0e-4)] = np.nan
        assert self.zlo <= z <= self.zhi
        return pred

    def absolute(self, p, a):
        z, t0, scale, c = self.params(p)
        w, wt, _, _ = band("B", 10, 0.0)
        phase = np.arange(self.s.minphase(), min(70, self.s.maxphase()), 0.1)
        y = self.raw(phase, w, wt, c) * a
        i = np.argmax(y)
        tb = t0 + (phase[i] - self.peak) * scale
        return 23.9 - 2.5 * np.log10(y[i]) - Planck18.distmod(z).value, tb + 60500

    def fit(self, d, mode):
        self.prepare(d.time, d.band)
        lo, hi = self.zlo, self.zhi
        if mode == "host":
            lo = max(0.32, lo)
            hi = min(0.74, hi)
        if mode.startswith("z="):
            lo = max(float(mode[2:]) - 1e-6, lo)
            hi = min(float(mode[2:]) + 1e-6, hi)
        if lo >= hi:
            return
        if (self.s.maxphase() - self.s.minphase()) * (1 + hi) * (1 if self.salt else 1.5) < np.ptp(
            self.t
        ):
            return
        bounds = (
            [
                lo,
                -4,
                -3 if self.salt else 0.65,
                -0.25 if self.salt else (-0.15 if mode != "dust" else 0.0),
            ],
            [hi, 40, 3 if self.salt else 1.5, 0.45 if self.salt else 0.6],
        )
        sig = d.sigma.values
        obs = d.flux.values / sig

        def objective(p, final=False):
            pred, gap = self.predict(p, True)
            v = pred / sig
            am = max((v @ obs) / max(v @ v, 1e-60), 0)
            res = np.concatenate([v * am - obs, 1e4 * gap])
            if final:
                return res, am
            return res

        best = None
        for z, t0, w in [
            (0.35, 19, 1),
            (0.52, 20, 1),
            (0.16, 15, 1.16),
            (0.71, 18, 0.92),
            (0.32, 25, 1.25),
            (0.48, 10, 0.8),
            (0.85, 23, 1.08),
        ]:
            z = np.clip(z, lo, hi)
            w = w if not self.salt else (w - 1) * 8
            scale = (1 + z) * (1 if self.salt else w)
            t0 = np.clip(
                t0,
                self.t.max() - (self.s.maxphase() - self.peak) * scale + 0.01,
                self.t.min() - (self.s.minphase() - self.peak) * scale - 0.01,
            )
            p = np.clip([z, t0, w, 0.01], *bounds)
            fit = least_squares(
                objective,
                p,
                bounds=bounds,
                max_nfev=65,
                x_scale=[0.25, 10, 1, 0.1],
                ftol=1.0e-7,
                diff_step=1.0e-5,
            )
            if fit.fun[-2:].max() > 1.0 or (best is not None and fit.cost >= best.cost):
                continue
            best = fit
        if best is None:
            return
        p = best.x
        res, amp = objective(p, True)
        z, t0, w, c = p
        if amp <= 0:
            return
        mb, tb = self.absolute(p, amp)
        return dict(
            mode=mode,
            model=self.k,
            kind=types[self.k],
            n=len(d),
            score=np.linalg.norm(res[:-2]) / np.sqrt(len(d)),
            z=z,
            t0=t0 + 60500,
            width=w,
            color=c,
            amp=amp,
            MB=mb,
            tB=tb,
        )


def predict(k, t, b, r, step=5):
    m = Template(k, step=step)
    m.prepare(t, b)
    p = [r.z, r.t0 - 60500, r.width, r.color]
    return m.predict(p) * r.amp


def run(job):
    k, mode = job
    d = data(mode)
    m = Template(k, mw=0.06319 if mode == "dustmap" else 0.041)
    if not np.isfinite(m.s.bandflux("bessellb", m.peak)):
        print("Nonfinite template:", k, flush=True)
        return
    return m.fit(d, mode)


def batch(modes, keys, name):
    jobs = [(k, mode) for mode in modes for k in keys]
    with Pool(10) as p:
        results = []
        for i, v in enumerate(p.imap_unordered(run, jobs)):
            if v is not None:
                results.append(v)
            if i % 50 == 0:
                print(i + 1, "of", len(jobs), v, flush=True)
    df = pd.DataFrame(results).sort_values(["mode", "score"])
    df.to_csv(name + ".csv", index=False)
    for title, t in df.groupby("mode"):
        print(
            title,
            len(t),
            t.drop(columns=["amp", "mode"]).head(9).round(3).to_string(index=False),
            flush=True,
        )


if __name__ == "__main__":
    if sys.argv[1] == "nir":
        batch(["nir"], allnir, "nir")
    if sys.argv[1] == "timing":
        batch(["matched_dates"], allnir, "timing")
    if sys.argv[1] == "profile":
        batch(
            [f"z={z / 100:.2f}" for z in range(15, 66)],
            ["hsiao", "salt3-nir", "snana-2007pg"],
            "profile",
        )
    if sys.argv[1] == "variants":
        batch(
            [
                "wide",
                "orig",
                "noSep",
                "noH",
                "noJ",
                "noVIS",
                "noY",
                "host",
                "floor08",
                "floor20",
                "merge",
                "dust",
                "dustmap",
                "z=0.48",
            ],
            allnir,
            "variants",
        )
    if sys.argv[1] == "joint":
        batch(["grv", "grvy", "grvyj", "joint"], allnir + v19, "joint")
