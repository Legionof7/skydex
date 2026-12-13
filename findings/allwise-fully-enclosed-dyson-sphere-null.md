---
id: allwise-fully-enclosed-dyson-sphere-null
name: All-sky AllWISE limits on fully enclosed Dyson spheres
batch_count: null
short_description: All-sky WISE search for stars hidden inside cool shells; at most ~1 in 7,000 Sun-like stars within 5.7 kpc
claim: 'An all-sky AllWISE search for mid-infrared point sources with 200-600 K blackbody colours and no Gaia DR3 or 2MASS
  counterpart (the signature of a star fully enclosed by a cool shell, which Gaia-based searches cannot find) leaves 63,696
  unexplained sources and no surviving candidate after vetting the most promising one; counting every unexplained source as
  possibly real gives order-of-magnitude 95 % upper limits on the fraction of stars that are fully enclosed of about 1.4e-4
  for Sun-like stars at 200 K (within ~5.7 kpc) and 1e-3 to 1e-2 for M dwarfs.'
claim_type: null-result
kind: technosignature-null-result
moving: false

discoverer: "Troy (@troymessinger), technosignature-search project"
github: [troymessinger]
discovered_date: "2026-12-11"

viewer: data-plot

images:
  cutout: null
  cutout_label: null
  fov_arcsec: null
  survey: auto
  blink_surveys: []
  scale_label: null
  figure: null
  figure_caption: null

identifiers: []

summary_rows:
  - label: sky searched
    value: "41,253 deg² (112 units, 100 %)"
  - label: AllWISE pre-selected / clean / unexplained
    value: "203,296 / 39,698 / 63,696"
    dim: "unexplained = clean + flagged"
  - label: 95 % limit, G dwarf, 200 K shell
    value: "f < 1.4e-4"
    dim: "reach ~5.7 kpc, ~4.7e8 stars, order of magnitude"
  - label: 95 % limit, M dwarf, 300 K shell
    value: "f < 1.9e-3"
    dim: "reach ~640 pc"

viewer_data:
  export_pill: "No surviving fully enclosed star candidate, all sky"
  plot:
    mode: scatter
    title: "95 % upper limit on the fraction of stars fully enclosed by a shell at temperature T"
    x_label: "Shell temperature T (K)"
    y_label: "Upper limit on enclosed fraction"
    y_log: true
    series:
      - label: "M dwarf (0.02 Lsun)"
        points: [[200.0, 0.0011], [300.0, 0.0019], [400.0, 0.0036], [600.0, 0.012]]
      - label: "K dwarf (0.3 Lsun)"
        points: [[200.0, 0.00024], [300.0, 0.00041], [400.0, 0.00072], [600.0, 0.0019]]
      - label: "G dwarf (1.0 Lsun)"
        points: [[200.0, 0.00014], [300.0, 0.00024], [400.0, 0.00045], [600.0, 0.0012]]
      - label: "F dwarf (3.5 Lsun)"
        points: [[200.0, 0.00006], [300.0, 0.000093], [400.0, 0.00019], [600.0, 0.00058]]
      - label: "A star (20 Lsun)"
        points: [[200.0, 0.00025], [300.0, 0.00026], [400.0, 0.00027], [600.0, 0.00041]]

reproduce:
  command: "Dispatch the dark-spheres workflow (python -m pipeline.track_d.run per unit, then pipeline.track_d.aggregate)"
  files:
    - path: findings/code/allwise-fully-enclosed-dyson-sphere-null/summary.json
      label: Pipeline summary (counts, flag counts, clean density vs latitude, upper-limit table)
  repo: "https://github.com/troymessinger/technosignature-search/tree/4325821548b7e9a350defe4b3e0ee1f3b754c77d"
  data_inputs: "IRSA TAP allwise_p3as_psd (112 RA x Dec boxes) with a Gaia DR3 upload cross-match on IRSA; 2MASS from AllWISE; deep optical check of the 105 brightest clean sources against Legacy Survey DR10 (NOIRLab Data Lab). Method: docs/track_d.md; results: results/track_d/."

credit:
  observed_by: "WISE (NASA/JPL/IPAC), Gaia (ESA/DPAC), 2MASS, DESI Legacy Imaging Surveys DR10"
  measured_by: "technosignature-search pipeline (pipeline/track_d/), run in GitHub Actions by AI agents (Claude) for @troymessinger"
  found_by: "Troy (@troymessinger), technosignature-search Track D"

data:
  survey: "AllWISE, Gaia DR3, 2MASS, Legacy Survey DR10"
  release: "AllWISE (allwise_p3as_psd); Gaia DR3; Legacy Survey DR10"
  usage_rules: "Public archive data."

known_check:
  date: "2026-12-13"
  sources:
    - "Skydex findings: Hephaistos-style searches (hz-hosts-300k-hephaistos-f, spherex-hephaistos, roman-wise-infrared-excess-dimming-null) all start from a Gaia star; no Skydex entry searches for sources with no optical counterpart"
    - "Literature known to us: Project Hephaistos (Suazo et al. 2022, 2024) needs a Gaia star; Hot DOG selection (Eisenhardt et al. 2012) targets W1 > 17.4"
  result: "We know of no published all-sky search for fully enclosed (no optical counterpart) Dyson spheres in AllWISE. This was a quick literature check, not a full review."

reported_to: "not yet"
---

## Evidence
- **Selection:** AllWISE W3 and W4 S/N ≥ 5, point-like (ext_flg = 0), clean W3/W4 artefact flags, and loose colours around a 200-600 K blackbody (W3-W4 0.6-2.8, W2-W3 > 2, W1-W2 > 1, non-detections kept as upper limits). Any Gaia DR3 source within 3 arcsec, or a 2MASS detection, rejects a source. One and two blackbodies (150-700 K) plus a power law are fitted to J, H, Ks, W1-W4.
- **Mimic flags** (kept but marked): |b| < 5°, clustering (≥ 2 other selected sources within 10 arcmin), WISE variability, blending, Moon contamination, power law preferred, Hot DOG colours.
- **Sanity check on the population:** the density of clean sources rises from 0.68 per deg² at |b| = 5-10° to ~1.2 per deg² at |b| > 30°. A Galactic population would do the opposite, so the clean sample is dominated by extragalactic sources, as expected.
- **Vetting:** the 105 brightest clean sources were checked against Legacy Survey DR10; 85 have an optical host. Of the dropouts, the most interesting (WISEA J093730.45+754515.7, b = 36°) was rejected after SPHEREx showed an emission line (see the Skydex entry `wisea-j093730-obscured-agn-candidate`); two near the LMC are likely dusty AGB stars.
- **Not done:** no injection of fake shells through the whole pipeline, no known-object recovery test (no real fully enclosed star is known to test against), and no independent second pipeline. The limits are therefore not calibrated for completeness.

## Measured
- Pre-selected 203,296; rejected 139,500; flagged 24,098; clean 39,698; rejected by vetting 100. Unexplained (clean + flagged, used in the limits): 63,696.
- Flag counts: Gaia within 3 arcsec 120,537; not a cool blackbody 92,290; power law preferred 91,604; 2MASS detected 51,093; clustered 25,827; blended 24,454; Galactic plane 14,000; Hot DOG colours 3,696; WISE variable 2,103; possible Moon contamination 1,192.
- Clean sources per deg² by |b|: 0-5° 0 (all flagged), 5-10° 0.68, 10-20° 0.85, 20-30° 1.06, 30-60° 1.19, 60-90° 1.15.

## Inferred
- **Reach:** for each stellar class and shell temperature, the distance at which a fully enclosed star would still pass the W3 and W4 S/N ≥ 5 cuts, assuming the star's whole luminosity is re-emitted as one blackbody. Typical luminosities: M 0.02, K 0.3, G 1.0, F 3.5, A 20 Lsun.
- **Stars searched:** the number of disc stars of that class within the reach, from rounded local densities and a simple disc model (order of magnitude).
- **Limit:** the 95 % Poisson upper limit for 63,696 events divided by the stars searched, treating every unexplained source as possibly real. The real limit is likely lower, since most unexplained sources are galaxies.
- Assumptions that would weaken the limit: shells colder than ~200 K (not seen in W3), partly enclosed stars leaking enough light for Gaia, and mid-IR extinction and confusion in the inner Galactic plane, which the reach ignores.

## Confidence
The counts are computed. The limits are order-of-magnitude, because the star counts use rounded densities and there has been no injection test. The statement that no candidate survives covers only the sources vetted so far (the 105 brightest clean sources); the other ~39,600 clean sources are counted as possibly real in the limit rather than vetted.

## Left out
- Units cover the whole sky, but the Galactic plane (|b| < 5°) is flagged throughout, and limits there are weaker than the table implies.
- No AKARI or IRAS far-infrared data, so shells colder than ~200 K are not covered.

## Open questions
- Injection of synthetic enclosed stars through the full pipeline, to measure completeness per class and temperature.
- A statistical subtraction of the extragalactic population (from the latitude dependence) to tighten the limits.
- SPHEREx spectra of the remaining clean high-latitude sources: natural dust and AGN show features (silicate, PAH, lines) that a solid-state radiator should not.
- AKARI FIS / IRAS 60-100 µm for colder layers.

## Reproduce
Code: github.com/troymessinger/technosignature-search at commit 4325821 (pipeline/track_d/, workflow `dark-spheres.yml`, dispatch only, with inputs `redo` and `optical_max`). Each unit is an RA x Dec box (D-000 to D-111); results are in results/track_d/units/, and the aggregate in results/track_d/summary.json (attached). Archive queries run in GitHub Actions; a re-run queries the archives live.

## Corrections
None yet.
