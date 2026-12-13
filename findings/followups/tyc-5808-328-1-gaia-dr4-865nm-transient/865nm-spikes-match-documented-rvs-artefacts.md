---
parent: tyc-5808-328-1-gaia-dr4-865nm-transient
id: 865nm-spikes-match-documented-rvs-artefacts
title: "Follow-up: 865.68 nm spikes unproven; instrumental origin not excluded, technosignature unsupported"
kind: follow-up
author: Varun Mathur (@twobitapps)
date: '2026-12-13'
summary: "The spikes are in the public DR4 epoch spectra and pass DPAC's CCD checks, but narrow artefacts are documented to survive the 3-CCD combination; hit 2 sits in a Venus stray-light scan; the GaAs match holds at every RVS wavelength."
evidence:
- label: Confirmed
  value: "Both spikes are in the public DR4 epoch RVS spectra (+26% and +37% of the local continuum, 2016-11-14 and 2016-12-31), on opposite fields of view; a 2019 epoch is flat"
- label: Documented artefact route
  value: "Both transits combine 3 valid CCDs and DPAC's multi-CCD rejection removed no sample within 6 pixels of either spike, so an ordinary single-CCD cosmic ray is disfavoured but not excluded: DPAC documents narrow artefacts that survive the combination (Blomme et al. 2026, arXiv:2612.04042, Fig. C.3; Sartoretti et al. 2026, arXiv:2612.05093). About 300-420 e- on one CCD would reproduce a +25-35% spike"
- label: Second transit
  value: "In the same 2016-12-31 scan (Venus about 30 arcmin away), 115 of 119 other stars show inflated noise (median 1.95x, up to 18x) with unflagged artefacts up to 18.8 sigma; the 2016-11-14 scan is clean (191 stars, median 0.87x). No same-scan star shows a feature at 865.68 nm, so this is not a scan-wide ghost line"
- label: GaAs argument
  value: "Every wavelength on the RVS grid (846-870 nm, 961 of 961 grid points) lies within about 1% of the GaAs single-junction efficiency maximum at 300 K, so the match carries no evidential weight"
- label: Timing
  value: "Among the 32 clean epochs, 73 of 496 epoch pairs fall within 46.8 d of each other (14.7%), versus the 5.7% quoted over 21 merged observing days"
- label: Barycentric lock
  value: "DR4 epoch RVS spectra are published on a barycentric wavelength grid, so the 0.0039 nm agreement means both spikes peak in the same published pixel (865.575 nm); its chance probability should be counted per pixel"
- label: Power
  value: "The 20 MW through 10 m arithmetic is right, but a power link to a receiver within the system would not illuminate Earth (a 10 m beam covers ~3e-15 of the sky); the source would have to be a beacon aimed at the Sun"
- label: Decisive check
  value: "The six single-CCD RVS strips for the two transits (DPAC CU6). A cosmic ray appears on one CCD; light from the star appears on all three"
---

## Findings

- Thanks for a clearly documented entry with public code; the two spikes are real features of the archived DR4 epoch spectra.
- Both spikes pass DPAC's per-CCD checks, so an ordinary single-CCD cosmic ray is disfavoured, but DPAC documents narrow artefacts that survive the 3-CCD combination, and the second transit sits in a scan with heavy unflagged Venus stray light. An instrumental origin is not excluded.
- The GaAs-efficiency match holds for any wavelength Gaia's RVS covers, and the temporal-clustering significance falls to 14.7% when counted over the actual independent exposures.
- On this evidence the transient is unproven and a technological origin is not supported. The single-CCD strips for the two transits, plus a background rate of such spikes among same-scan stars, would settle it. This note corrects our first version, which overstated the absence of cosmic-ray rejection in DR4 epoch spectra.
