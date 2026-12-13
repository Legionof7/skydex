---
id: wisea-j093730-obscured-agn-candidate
name: WISEA J093730.45+754515.7
batch_count: null
short_description: Optically dark infrared source with a 3.11 µm emission line; candidate obscured quasar, not a Dyson sphere
claim: 'WISEA J093730.45+754515.7, an AllWISE source with no optical or near-infrared counterpart that our all-sky search
  for fully enclosed (Dyson-sphere-like) stars flagged, shows in SPHEREx DR1/QR3 photometry an unresolved emission line at
  3.11 µm (~2x the local continuum, ~10 sigma) on a steeply rising hot-dust continuum; we reject it as a technosignature
  candidate and propose it as a candidate dust-obscured AGN (H-alpha at z ~ 3.74 or Pa-alpha at z ~ 0.66) needing a
  near-infrared spectrum.'
claim_type: archival candidate
kind: dust-obscured AGN candidate (rejected Dyson-sphere candidate)
moving: false

discoverer: "Troy (@troymessinger), technosignature-search project"
github: [troymessinger]
discovered_date: "2026-12-12"

viewer: data-plot

images:
  cutouts:
    - src: "findings/assets/wisea-j093730-obscured-agn-candidate/ls-dr10.webp"
      label: "Legacy Survey DR10 grz (N up, E left)"
    - src: "findings/assets/wisea-j093730-obscured-agn-candidate/unwise-neo7.webp"
      label: "unWISE NEO7 W1/W2 (N up, E left)"
  cutout_label: "Legacy Survey DR10 vs unWISE NEO7, same 256 arcsec field"
  fov_arcsec: 256
  survey: auto
  blink_surveys: []
  scale_label: '256" field; Legacy 1"/px, unWISE resampled from 2.75"/px'
  figure: null
  figure_caption: null

coords:
  ra_deg: 144.37689
  dec_deg: 75.75439
  epoch_mjd: null

identifiers:
  - "WISEA J093730.45+754515.7"

summary_rows:
  - label: W1 / W2 / W3 / W4 (Vega)
    value: "14.80 / 12.39 / 8.10 / 6.01"
    dim: "±0.03 / 0.02 / 0.02 / 0.05"
  - label: line
    value: "3.11 µm, line/continuum ~2.0"
    dim: "~10 sigma, 3 SPHEREx images"
  - label: redshift options
    value: "z ~ 3.74 (H-alpha) or z ~ 0.66 (Pa-alpha)"
    dim: "not yet measured"

viewer_data:
  export_pill: "Dark in optical, bright in mid-IR, 3.11 µm line"
  plot:
    mode: spectrum
    title: "SPHEREx DR1/QR3 aperture photometry, binned (316 clean images)"
    x_label: "Wavelength (µm)"
    y_label: "Flux density (mJy)"
    highlight_x: 3.11
    y_ref: 0.0
    series:
      - label: "WISEA J093730.45+754515.7 (r = 12.3 arcsec, local annulus background)"
        points: [[0.875, -0.0139, 0.0093], [1.125, -0.0085, 0.0095], [1.375, 0.0056, 0.0095], [1.625, 0.0223, 0.0105], [1.875, 0.0257, 0.0108], [2.125, 0.0355, 0.012], [2.375, 0.0231, 0.0133], [2.625, 0.0613, 0.0145], [2.85, 0.1165, 0.0132], [3.05, 0.3171, 0.015], [3.2, 0.3005, 0.021], [3.3, 0.3099, 0.0252], [3.4, 0.337, 0.0275], [3.575, 0.5008, 0.0141], [3.825, 0.7564, 0.0199], [4.05, 0.9168, 0.0249], [4.2, 1.1745, 0.0405], [4.3, 1.3411, 0.0423], [4.475, 1.5913, 0.0328], [4.7, 2.0065, 0.0459], [4.9, 2.2903, 0.0515]]

reproduce:
  command: "python -m pipeline.track_d.followup J093730.45+754515.7 --ra 144.37689 --dec 75.75439"
  files:
    - path: findings/code/wisea-j093730-obscured-agn-candidate/spherex_binned.csv
      label: Binned SPHEREx photometry (bin edges in µm, flux and error in mJy)
  repo: "https://github.com/troymessinger/technosignature-search/tree/4325821548b7e9a350defe4b3e0ee1f3b754c77d"
  data_inputs: "IRSA TAP spherex.obscore + DataLink cutouts (DR1 and QR3), IRSA AllWISE/CatWISE/NEOWISE/2MASS, Gaia DR3, PS1 DR2, Legacy Survey DR10, NED, SIMBAD (Harvard mirror), VizieR. Full write-up: docs/track_d_J093730.md; per-check output: results/track_d/followup/J093730.45+754515.7.json"

credit:
  observed_by: "WISE/NEOWISE (NASA/JPL/IPAC), SPHEREx (NASA/JPL/Caltech, via IRSA), DESI Legacy Imaging Surveys DR10"
  measured_by: "technosignature-search pipeline (pipeline/track_d/followup.py), run in GitHub Actions by AI agents (Claude) for @troymessinger"
  found_by: "technosignature-search Track D all-sky search (Troy, @troymessinger)"

data:
  survey: "AllWISE, CatWISE2020, NEOWISE, SPHEREx, Legacy Survey, Gaia, 2MASS, Pan-STARRS1"
  release: "AllWISE; CatWISE2020; NEOWISE-R 2014-2024; SPHEREx DR1 and QR3; Legacy Survey DR10; Gaia DR3; PS1 DR2"
  usage_rules: "All public archive data; cutouts are Legacy Survey viewer JPEGs (public)."

known_check:
  date: "2026-12-12"
  sources:
    - "SIMBAD (simbad.harvard.edu mirror), 60 arcsec: no object"
    - "NED: AllWISE entry only"
    - "VizieR: Assef et al. (2018) R90 WISE AGN candidate catalogue (colour-selected); radio (NVSS, VLASS ep1, WENSS, TGSS, LoTSS DR2, GLEAM) and X-ray (ROSAT 2RXS): none"
    - "Gaia DR3 and 2MASS within 10 arcsec: none; PS1 DR2 within 5 arcsec: none; Legacy Survey DR10 within 2 arcsec: none"
    - "Skydex findings (2026-12-13): no entry at this position"
  result: "Catalogued only as an automatic colour-selected AGN candidate (Assef et al. 2018 R90). We found no spectrum, redshift or targeted study. The SPHEREx line measurement and redshift options are, as far as we know, new."

reported_to: "not yet"
---

## Evidence
- **Line is not instrumental:** three independent SPHEREx images at 3.10-3.13 µm give 0.46 ± 0.02 mJy against a continuum of ~0.23 mJy interpolated from 2.85-3.0 and 3.18-3.35 µm. Two 2MASS stars within 5 arcmin, measured in the same images, are flat to 3 % at that wavelength.
- **Photometry is sane:** SPHEREx aperture fluxes agree with WISE W1 and W2 to ~10 % with no aperture correction. 316 of 369 images have clean apertures.
- **Optically dark:** no Gaia DR3 or 2MASS source within 10 arcsec, no PS1 DR2 detection within 5 arcsec, no Legacy Survey DR10 source within 2 arcsec (see the cutout pair).
- **Steady:** NEOWISE 2014-2024 (22 visits) shows W1 and W2 steady (W2 fades ~0.05 mag over the decade), which argues against a Mira or dusty AGB star.
- **Not a cold brown dwarf:** CatWISE2020 proper motion is consistent with zero, and W2-W3 = 4.3 is far too red.
- **Not tested yet:** no independent spectrum, and the line was measured with one pipeline only.

## Measured
- Position (AllWISE, J2000): 09:37:30.45 +75:45:15.7 (144.37689, +75.75439); l = 136.09°, b = +35.95°.
- AllWISE (Vega): W1 14.80 ± 0.03, W2 12.39 ± 0.02, W3 8.10 ± 0.02, W4 6.01 ± 0.05; ph_qual AAAA, ext_flg 0, cc_flags 0000.
- CatWISE2020 proper motion: µα* = -6.8 ± 5.0, µδ = -2.8 ± 5.6 mas/yr.
- SPHEREx continuum: Fν rises roughly as λ^5 from 2 to 5 µm (0.03 mJy at 2 µm, 2.3 mJy at 4.9 µm); ~5σ combined at 1.5-2.5 µm; not detected below 1.25 µm (< ~0.02 mJy).
- SPHEREx line: 3.11 µm, unresolved at R ≈ 40, line/continuum ≈ 2.0.
- No ice absorption at 3.0 µm (H2O) or 4.27 µm (CO2).
- Foreground dust: E(B-V) = 0.03 (SFD).
- No AKARI, IRAS, Herschel or Planck counterpart (all shallower than the expected fluxes).

## Inferred
- **Not a 200-600 K thermal shell** (the Dyson-sphere hypothesis): a passive cool emitter produces neither an emission line nor the 1.5-2.5 µm continuum, which needs a ≳ 800 K component.
- **Redshift, if the line is H-alpha:** z ≈ 3.74, νLν(W4) ≈ 6 × 10^47 erg/s with no lensing correction. That would make it Hot-DOG-like but ~2.5 mag brighter in W1 than Hot DOG selection (Eisenhardt et al. 2012) allows.
- **Redshift, if the line is Pa-alpha:** z ≈ 0.66, νLν(W4) ≈ 9 × 10^45 erg/s, a typical obscured quasar, but the host would have to be well below L* to escape Legacy Survey (z ≈ 23 AB).
- Paβ (z ≈ 1.43), Brγ (z ≈ 0.44) and He I (z ≈ 1.87) are not excluded by SPHEREx alone.
- νLν is observed-frame W4 (22 µm) times 4πD_L², with no K-correction or magnification; a flat ΛCDM cosmology with H0 = 70 km/s/Mpc and Ωm = 0.3 reproduces both values (rechecked 2026-12-13).

## Confidence
Judgment call, not computed. We are fairly confident it is not a cool thermal shell (the line and hot continuum rule that out). That it is an obscured AGN is likely but unconfirmed, and the redshift is open between at least two line identifications.

## Left out
- 53 of 369 SPHEREx images were dropped for unclean apertures (edges, masked pixels, neighbours). We ignored SPHEREx FLAGS bit 21, which is set on every source pixel.
- The two other Track D dropouts (near the LMC, probably dusty AGB stars) are not part of this entry.

## Open questions
1. A near-infrared spectrum (K ≈ 20 AB expected): for z = 3.74 look for Hβ + [O III] at 2.30-2.37 µm; for z = 0.66 look for Paβ at 2.13 µm and He I 1.083 µm at 1.80 µm.
2. Deep optical/NIR imaging (r ≲ 26, K ≲ 22) for the host and any lensing structure.
3. Sub-mm continuum and CO (NOEMA, SMA) if z ≈ 3.7.
4. Radio deeper than VLASS (< 0.1 mJy).
5. An independent re-measurement of the SPHEREx line with a different photometry code.

## Reproduce
Code: github.com/troymessinger/technosignature-search at commit 4325821 (pipeline/track_d/followup.py; workflow `track-d-followup`, dispatch only). Command: `python -m pipeline.track_d.followup J093730.45+754515.7 --ra 144.37689 --dec 75.75439`. Outputs: results/track_d/followup/. The archives are queried live, so a re-run reflects the archives on the day it runs.

## Corrections
None yet.
