---
id: macs0416-system6
name: "MACS J0416 System 6: A Possible Gravitationally Lensed Supernova"
short_description: "Hubble and Webb may have caught one stellar explosion at different stages as its light took two paths around a cluster."
claim: "Two brightenings on mirror images of the same galaxy behind MACS J0416.1−2403 may be two views of one gravitationally lensed outburst, possibly a supernova."
claim_type: link
kind: Multiply imaged transient candidate
status: candidate
moving: false
discoverer: "@Legionof7"
discovered_date: "2026-12-13"
viewer: data-plot
images:
  cutouts:
    - src: findings/assets/macs0416-system6/webb.webp
      label: "Webb F210M · Jan 2026 minus Aug 2023 · A and B"
    - src: findings/assets/macs0416-system6/hubble.webp
      label: "Hubble F140W · Sep 2025 minus Aug 2014 · A only"
    - src: findings/assets/macs0416-system6/arc.webp
      label: "Webb F150W · Jan 2025 · galaxy before the outburst"
  cutout_label: "A upper right, B lower left · north up, east left · separate stretches"
  fov_arcsec: 8.4
  crosshair: [0.77081874, 0.31638038]
  figure: findings/assets/macs0416-system6/sequence.webp
  figure_caption: "Hubble and Webb differences at fixed positions. Gold is excess light. Blue is a deficit. Each column has its own filter and scale."
coords:
  ra_deg: 64.04157498923894
  dec_deg: -24.06200376159276
  epoch_mjd: 61050.157475960645
identifiers:
  - "MACS J0416.1-2403 System 6 transient candidate"
  - "CANUCS MACS0416 D6c.1 and D6c.2 (host knots)"
  - "MUSE MACS0416 family 5 (host)"
summary_rows:
  - {label: Image separation, value: "5.50″", dim: "A upper right · B lower left"}
  - {label: Hubble, value: "A only", dim: "Sep 2, 2025 · F140W"}
  - {label: Webb, value: "Both in four bands", dim: "Jan 10, 2026 · one visit"}
  - {label: Host redshift, value: "1.895", dim: "No spectrum of the outburst"}
viewer_data:
  plot:
    mode: scatter
    x_label: "Webb nominal filter wavelength (µm)"
    y_label: "January 2026 excess (nJy)"
    legend_pos: top-right
    series:
      - label: "A · upper right"
        style: points
        points:
          - [1.50, 61.77064649577419, 7.332754020016428]
          - [2.10, 152.05952489867337, 13.988251269530648]
          - [3.00, 190.34831880614587, 17.910033865723744]
          - [4.44, 134.3177492919785, 11.833649118479032]
      - label: "B · lower left"
        style: points
        points:
          - [1.50, 83.14960013398235, 8.303654217532776]
          - [2.10, 143.8829696945123, 13.81043391846192]
          - [3.00, 110.2120060383536, 14.238992650621881]
          - [4.44, 74.50818720778364, 9.099931777850092]
reproduce:
  command: "python3 -B findings/code/macs0416-system6/run.py"
  data_inputs: "Public STScI products, program and exposure IDs, image byte ranges and SHA256 in webb/sources.csv, webb/mosaics.csv and type6/*inputs.csv. See README for CAL, I2D, Hubble, lens, dust and model replay."
  files:
    - {path: findings/code/macs0416-system6/README.md, label: "Start here: image comparison, methods, inputs and replay"}
    - {path: findings/code/macs0416-system6/type6/forecast.csv, label: "Ten measurements, errors and three illustrative fits"}
    - {path: findings/code/macs0416-system6/run.py, label: "Check the measurements, graph, controls and scores"}
    - {path: findings/code/macs0416-system6/rebuild.py, label: "Rebuild from public images, lens maps and model inputs"}
    - {path: findings/code/macs0416-system6/dust6/acs_inputs.csv, label: "dust6/acs_inputs.csv"}
    - {path: findings/code/macs0416-system6/dust6/bounds.csv, label: "dust6/bounds.csv"}
    - {path: findings/code/macs0416-system6/dust6/echo.csv, label: "dust6/echo.csv"}
    - {path: findings/code/macs0416-system6/dust6/echo.py, label: "dust6/echo.py"}
    - {path: findings/code/macs0416-system6/dust6/local_light.csv, label: "dust6/local_light.csv"}
    - {path: findings/code/macs0416-system6/dust6/mixture.py, label: "dust6/mixture.py"}
    - {path: findings/code/macs0416-system6/dust6/mixtures.csv, label: "dust6/mixtures.csv"}
    - {path: findings/code/macs0416-system6/dust6/screens.py, label: "dust6/screens.py"}
    - {path: findings/code/macs0416-system6/dust6/shared_screen.csv, label: "dust6/shared_screen.csv"}
    - {path: findings/code/macs0416-system6/dust6/survival.csv, label: "dust6/survival.csv"}
    - {path: findings/code/macs0416-system6/dust6/survival.py, label: "dust6/survival.py"}
    - {path: findings/code/macs0416-system6/expansion6/analog.csv, label: "expansion6/analog.csv"}
    - {path: findings/code/macs0416-system6/expansion6/analog.py, label: "expansion6/analog.py"}
    - {path: findings/code/macs0416-system6/expansion6/backcast.csv, label: "expansion6/backcast.csv"}
    - {path: findings/code/macs0416-system6/expansion6/check.py, label: "expansion6/check.py"}
    - {path: findings/code/macs0416-system6/expansion6/colors.csv, label: "expansion6/colors.csv"}
    - {path: findings/code/macs0416-system6/expansion6/ejecta.csv, label: "expansion6/ejecta.csv"}
    - {path: findings/code/macs0416-system6/expansion6/ejecta.py, label: "expansion6/ejecta.py"}
    - {path: findings/code/macs0416-system6/expansion6/engine.py, label: "expansion6/engine.py"}
    - {path: findings/code/macs0416-system6/expansion6/hinkle_meta.csv, label: "expansion6/hinkle_meta.csv"}
    - {path: findings/code/macs0416-system6/expansion6/light.py, label: "expansion6/light.py"}
    - {path: findings/code/macs0416-system6/expansion6/moderate.csv, label: "expansion6/moderate.csv"}
    - {path: findings/code/macs0416-system6/expansion6/radius.py, label: "expansion6/radius.py"}
    - {path: findings/code/macs0416-system6/expansion6/stress.csv, label: "expansion6/stress.csv"}
    - {path: findings/code/macs0416-system6/expansion6/stress.py, label: "expansion6/stress.py"}
    - {path: findings/code/macs0416-system6/expansion6/wind.csv, label: "expansion6/wind.csv"}
    - {path: findings/code/macs0416-system6/expansion6/wind.py, label: "expansion6/wind.py"}
    - {path: findings/code/macs0416-system6/host6/CAL-check.csv, label: "host6/CAL-check.csv"}
    - {path: findings/code/macs0416-system6/host6/VLA-map.csv, label: "host6/VLA-map.csv"}
    - {path: findings/code/macs0416-system6/host6/inputs.csv, label: "host6/inputs.csv"}
    - {path: findings/code/macs0416-system6/host6/xray.csv, label: "host6/xray.csv"}
    - {path: findings/code/macs0416-system6/lens6/controls.csv, label: "lens6/controls.csv"}
    - {path: findings/code/macs0416-system6/lens6/fetch.py, label: "lens6/fetch.py"}
    - {path: findings/code/macs0416-system6/lens6/inputs.csv, label: "lens6/inputs.csv"}
    - {path: findings/code/macs0416-system6/lens6/isolated.csv, label: "lens6/isolated.csv"}
    - {path: findings/code/macs0416-system6/lens6/isolated_sources.csv, label: "lens6/isolated_sources.csv"}
    - {path: findings/code/macs0416-system6/lens6/offsets.csv, label: "lens6/offsets.csv"}
    - {path: findings/code/macs0416-system6/lens6/predict.py, label: "lens6/predict.py"}
    - {path: findings/code/macs0416-system6/lens6/predictions.csv, label: "lens6/predictions.csv"}
    - {path: findings/code/macs0416-system6/models.sha256, label: "models.sha256"}
    - {path: findings/code/macs0416-system6/requirements.txt, label: "requirements.txt"}
    - {path: findings/code/macs0416-system6/type6/check140.py, label: "type6/check140.py"}
    - {path: findings/code/macs0416-system6/type6/colors.csv, label: "type6/colors.csv"}
    - {path: findings/code/macs0416-system6/type6/cutouts.py, label: "type6/cutouts.py"}
    - {path: findings/code/macs0416-system6/type6/dithers.py, label: "type6/dithers.py"}
    - {path: findings/code/macs0416-system6/type6/dust_limit.csv, label: "type6/dust_limit.csv"}
    - {path: findings/code/macs0416-system6/type6/dust_limit.py, label: "type6/dust_limit.py"}
    - {path: findings/code/macs0416-system6/type6/ee.csv, label: "type6/ee.csv"}
    - {path: findings/code/macs0416-system6/type6/fixed140.csv, label: "type6/fixed140.csv"}
    - {path: findings/code/macs0416-system6/type6/flare.py, label: "type6/flare.py"}
    - {path: findings/code/macs0416-system6/type6/flare_joint.csv, label: "type6/flare_joint.csv"}
    - {path: findings/code/macs0416-system6/type6/flare_sed.csv, label: "type6/flare_sed.csv"}
    - {path: findings/code/macs0416-system6/type6/flt_inputs.csv, label: "type6/flt_inputs.csv"}
    - {path: findings/code/macs0416-system6/type6/forecast.py, label: "type6/forecast.py"}
    - {path: findings/code/macs0416-system6/type6/history140-inputs.csv, label: "type6/history140-inputs.csv"}
    - {path: findings/code/macs0416-system6/type6/history140.csv, label: "type6/history140.csv"}
    - {path: findings/code/macs0416-system6/type6/hubble.py, label: "type6/hubble.py"}
    - {path: findings/code/macs0416-system6/type6/hubble_inputs.csv, label: "type6/hubble_inputs.csv"}
    - {path: findings/code/macs0416-system6/type6/joint.csv, label: "type6/joint.csv"}
    - {path: findings/code/macs0416-system6/type6/joint.py, label: "type6/joint.py"}
    - {path: findings/code/macs0416-system6/type6/measure.py, label: "type6/measure.py"}
    - {path: findings/code/macs0416-system6/type6/phot.csv, label: "type6/phot.csv"}
    - {path: findings/code/macs0416-system6/type6/sep140.csv, label: "type6/sep140.csv"}
    - {path: findings/code/macs0416-system6/type6/sequence.py, label: "type6/sequence.py"}
    - {path: findings/code/macs0416-system6/type6/supernova.py, label: "type6/supernova.py"}
    - {path: findings/code/macs0416-system6/webb/access.py, label: "webb/access.py"}
    - {path: findings/code/macs0416-system6/webb/align.py, label: "webb/align.py"}
    - {path: findings/code/macs0416-system6/webb/apertures.csv, label: "webb/apertures.csv"}
    - {path: findings/code/macs0416-system6/webb/combine.py, label: "webb/combine.py"}
    - {path: findings/code/macs0416-system6/webb/detect.py, label: "webb/detect.py"}
    - {path: findings/code/macs0416-system6/webb/evidence.py, label: "webb/evidence.py"}
    - {path: findings/code/macs0416-system6/webb/highres.py, label: "webb/highres.py"}
    - {path: findings/code/macs0416-system6/webb/history6-inputs.csv, label: "webb/history6-inputs.csv"}
    - {path: findings/code/macs0416-system6/webb/history6.csv, label: "webb/history6.csv"}
    - {path: findings/code/macs0416-system6/webb/hostmap.csv, label: "webb/hostmap.csv"}
    - {path: findings/code/macs0416-system6/webb/hostmap.py, label: "webb/hostmap.py"}
    - {path: findings/code/macs0416-system6/webb/lens-input.csv, label: "webb/lens-input.csv"}
    - {path: findings/code/macs0416-system6/webb/matched.csv, label: "webb/matched.csv"}
    - {path: findings/code/macs0416-system6/webb/medium6-inputs.csv, label: "webb/medium6-inputs.csv"}
    - {path: findings/code/macs0416-system6/webb/medium6.csv, label: "webb/medium6.csv"}
    - {path: findings/code/macs0416-system6/webb/mosaic.py, label: "webb/mosaic.py"}
    - {path: findings/code/macs0416-system6/webb/mosaics.csv, label: "webb/mosaics.csv"}
    - {path: findings/code/macs0416-system6/webb/native.py, label: "webb/native.py"}
    - {path: findings/code/macs0416-system6/webb/phot.csv, label: "webb/phot.csv"}
    - {path: findings/code/macs0416-system6/webb/psf.csv, label: "webb/psf.csv"}
    - {path: findings/code/macs0416-system6/webb/reload.py, label: "webb/reload.py"}
    - {path: findings/code/macs0416-system6/webb/short.py, label: "webb/short.py"}
    - {path: findings/code/macs0416-system6/webb/simbad.csv, label: "webb/simbad.csv"}
    - {path: findings/code/macs0416-system6/webb/sources.csv, label: "webb/sources.csv"}
    - {path: findings/code/macs0416-system6/webb/split.csv, label: "webb/split.csv"}
    - {path: findings/code/macs0416-system6/webb/testpair.py, label: "webb/testpair.py"}
credit:
  observed_by: "NASA/ESA Hubble WFC3/IR 17908 (M. Hayes), HFF 13496 (J. Lotz), checks 12459 (M. Postman), 13459 (T. Treu) and HFF ACS. NASA/ESA/CSA Webb NIRCam VENUS 6882 (S. Fujimoto), 1208 (C. Willott), 2883 (F. Sun), 3538 (E. Iani), 5890 (C. Withers), PEARLS 1176 (R. Windhorst). Public archive products via STScI/MAST."
  measured_by: "@Legionof7 with AI assistance, using calibrated HST and JWST products, CANUCS positions and published cluster models."
  found_by: "@Legionof7 (AI-assisted archival search and association). The galaxy, lens and host identification are prior work. No claim to priority over the observing teams."
data:
  survey: "HST WFC3/IR and ACS; JWST NIRCam, including VENUS and CANUCS"
  release: "STScI public CAL, I2D, DRZ and FLT products available by 2026-12-13 UTC; CANUCS DR1 lens catalog and CLASH-VLT/HFF models."
  usage_rules: "Public archival observations only. Derived measurements and small image cutouts credited to the programs above. No proprietary follow-up or bulk archive products included."
known_check:
  date: "2026-12-13"
  sources: ["TNS public object export dated 2026-12-12 00:00 UTC", "Skydex main and open PR text", "SIMBAD", "NED", "ALeRCE/ZTF", "VSX via VizieR", "CANUCS DR1", "PEARLS and VENUS literature", "STScI program records"]
  result: "The arc is known. No matching public outburst report located for either position. No TNS export entry within 60″ of either site. The live TNS cone required authentication. Unpublished, rejected or delayed reports cannot be ruled out."
reported_to: "not yet"
---

## Evidence

**Hubble and Webb may have caught the same distant supernova at different stages.** Hubble saw extra light at A alone in September 2025. In January 2026, Webb saw two bright spots, A and B, on mirror images of the same part of a galaxy. The gravity of the foreground cluster bends the galaxy’s light along different paths to Earth.

Four models of the cluster predict that light from the same moment in the outburst would reach us **66–92 days later at B than at A**. That would let Webb see an earlier stage at B and a later one at A in a single visit. A is redder, as expected if an expanding supernova cooled between those stages. The evidence for one outburst seen twice is stronger than the evidence for a supernova. A flare from a black hole tearing apart a star could also fit the data.

Supernovae with multiple distinct images are rare. For [Supernova Encore](https://doi.org/10.3847/1538-4357/ae3159), astronomers combined a measured delay with models of the foreground cluster to estimate how fast the universe is expanding today. **Here the delay is a prediction.** The two visits, 129 days apart, do not measure it or the expansion rate.

The viewer marks A at upper right. B lies at lower left. The third frame shows the galaxy before the event. Bright and dark lobes near other galaxies are subtraction residuals. The [close-ups at fixed positions](https://github.com/macrogrants/skydex/blob/main/findings/assets/macs0416-system6/sequence.webp) compare the two telescopes without shifting either spot to its brightest pixel.

### An independent Hubble visit tests the Webb positions

I selected both positions in Webb data before examining [Hubble visit 11](https://www.stsci.edu/hst-program-info/visits/?program=17908). I aligned it and five August 2014 visits to an older Webb reference, masking both positions. The September residual at A falls 0.018″ from the Webb position and has a fitted width of 0.222″ at half maximum. **All four constituent exposures** show a positive change at A on different detector pixels, with clean central flags and offsets of 0.030–0.045″. The combined visit is not a fifth independent detection. B is consistent with no change.

Using each 2014 reference separately preserves A. Six other Hubble reference images from 2012–2015 give changes of 152 and 18 nJy at A and B, with local scatter of 27 and 31 nJy. A split of the 2014 visits alone gives a smaller 15 nJy residual at A, about three local scatter units and displaced by 0.127″. Fitting a fixed 0.22″ core over a sloping background gives 1.1 scatter units for this control, 10.3 for September and 4.7–9.2 for the four exposures. These ratios are diagnostics, not Gaussian significances.

### The earlier galaxy images map A onto B

The [CANUCS catalog](https://canfar.net/storage/vault/list/canucs/CANUCS_DR1/lensing/macs0416) places the fitted positions about 0.10″ from D6c.1 and D6c.2, two images of the same knot. See [Rihtaršič et al.](https://www.aanda.org/articles/aa/full_html/2025/04/aa51117-24/aa51117-24.html), [Diego et al., System 6](https://www.aanda.org/articles/aa/full_html/2024/10/aa49119-23/aa49119-23.html) and [Vanzella et al., MUSE family 5](https://arxiv.org/abs/2009.08458).

I fit a local mapping between the two patches of galaxy using **pre-event light only**, then applied it to A. With mirror reversal, six F150W fits across two dates and three patch sizes put B within 0.003–0.019″. Without reversal all missed by at least 0.22″. The other filters gave less precise reflected matches, within 0.11″. This was a post-selection test. Those residuals are neither absolute astrometric errors nor odds against coincidence.

### The search also found many artifacts

The exploratory search compared 21 epoch pairs across four clusters. In MACS J0416 it scanned 2.86 and 3.25 square arcminutes in F300M and F444W respectively, requiring a joint absolute peak above 6 empirical units and both filters above 3.5 in the same direction. The same procedure on odd/even differences found **73 control peaks versus 47 sky peaks**. Peak height alone is unreliable.

I then compared all peaks with 303 CANUCS image positions within 0.2″. Two sky peaks matched, both positive and at D6c.1/.2. Two control peaks matched unrelated knots D4.1 and D1b.2. No control pair matched this system. That comparison was chosen after the scan. Brightness-matched local controls numbered 103–296 per site and band. None exceeded the corresponding change in either positive sky residual or absolute split residual. Less closely matched controls did exceed some signals.

Both spots persist in split stacks, on the native detectors, and in STScI mosaics of the same exposures. The two shorter filters were follow-up checks on another detector in the **same visit**. Each of the 27 usable site/exposure measurements exceeds its earlier median. The fitted centers vary by at most 0.017″ between filters and references. The F150W widths are about 0.054″ and 0.061″. These checks disfavor a single cosmic ray, hot pixel, moving object or simple shift of the galaxy. Correlated subtraction errors remain possible.

## Measured

ICRS in the Webb calibration frame: **A 64.041575°, −24.062004°; B 64.042959°, −24.062861°**. Separation 5.50″. Allow about 0.1″ absolute systematics. The page coordinate is A and the metadata epoch is the first January F150W exposure midpoint, not the explosion time. The Webb exposures span about an hour, with midpoints from 03:46 to 04:48 UTC. The Hubble and Webb visits are about 129 days apart.

| UTC date and filter | Reference | A excess (nJy) | B excess (nJy) |
| --- | --- | ---: | ---: |
| 2025-09-02 HST F140W | Aug 2014 | 152 ± 26 | 3 ± 16 |
| 2026-01-10 JWST F150W | Jan 2025 | 62 ± 7 | 83 ± 8 |
| 2026-01-10 JWST F210M | Aug 2023 | 152 ± 14 | 144 ± 14 |
| 2026-01-10 JWST F300M | Jan 2024 | 190 ± 18 | 110 ± 14 |
| 2026-01-10 JWST F444W | Jan 2023 | 134 ± 12 | 75 ± 9 |

These are aperture-corrected changes above older images, without extinction or lens corrections. The error scales combine local scatter with 12% (Hubble) or 7% (Webb) in quadrature. They are approximate and correlated. Hubble F140W and Webb F150W overlap but differ. The graph uses the January measurements alone, with nominal filter wavelengths. In 44 pre-event comparisons against January 2023, the largest absolute change was 2.19 local scatter units or less. Sparse coverage could miss other episodes.

The January F150W minus F444W color is **0.96 ± 0.23 mag redder at A** than at B, propagating errors without covariance. Eight related reductions and aperture choices give 0.65–0.96 mag. The F150W minus F300M contrast is 0.92 ± 0.24 mag, falling to 0.56 ± 0.39 with an alternate F300M template. These comparisons share data.

## Inferred

### A would show a later stage than B

If the outburst occurred in the proposed **host galaxy at redshift 1.895**, its light has traveled for about **10 billion years**. That estimate uses the same flat ΛCDM cosmology as the lens calculations (H₀ = 70 km/s/Mpc, Ωm = 0.3). The redshift comes from the galaxy. No spectrum isolates the outburst.

Four [published mass models](https://www.fe.infn.it/astro/lensing/) of the foreground cluster at redshift 0.396 give the following estimates without using the transient fluxes. The fixed case averages the two inferred source positions. The second case solves for a common source by minimizing image-position errors.

| Lens release | B after A, fixed (observer days) | B after A, re-solved (observer days) |
| --- | ---: | ---: |
| Caminha 2017 | 71.4 | 66.4 |
| Bergamini 2019 | 83.1 | 73.4 |
| Bergamini 2021 | 92.3 | 82.7 |
| Bergamini 2023 | 76.9 | 70.2 |

These related models share constraints, including the host. Even the re-solved positions miss by about 0.16–0.38″. Approximate isolated mass-map tests span 29–105 days and omit exterior mass. **No time delay was measured.** The main estimates correspond to 23–32 days between source phases in one photograph. The 129 days between visits are a different interval. A third host image, D6c.3, would lead A by years in the main models. No third flash is established.

### A supernova fits some features, but the subtype is open

I compared 50 supernova templates, 58 shape variants and 12 lens prescriptions to both dates, allowing a shared dust column and free luminosity. An unusually shaped Type Ia template ranked first for the default extraction. Its rescaled peak absolute B magnitude of −18.16 is too faint to claim the luminous class represented by that template. Changing apertures can favor Type II. Fits often missed filters withheld from the fit. There is no spectrum isolating the flash.

With a spherical blackbody, shared visual extinction of 0.6 mag and a standard CCM curve with Rv 3.1, the January colors imply cooling from about 8,000 K at B to 5,600 K at A. The corresponding radius grows 32–63% across the eight main lens calculations. The implied 1,300–2,600 km/s describes the **effective emitting surface**, not measured gas motion. Only three of those eight choices reproduce both September points within twice the estimated errors when extrapolating backward with linear growth and power-law cooling. That check was retrospective.

### A black hole flare remains viable

A change of this color is unusual in one comparison sample. I shifted published thermal fits for [18 tidal disruptions](https://doi.org/10.3847/1538-4357/abe4d8) through the Webb filters at the assumed redshift. Among 763 overlapping epoch pairs with matching rest-frame intervals, the largest modeled reddening was 0.42 mag across six shared dust prescriptions. The pairs are correlated, the temperatures uncertain and the infrared light extrapolated. This is not a population limit.

A hot blackbody at or above 10,000 K without host extinction plus the tested thermal dust emission up to 2,000 K supplies at most 86 nJy at F210M for the measured endpoints at A, versus 152 ± 14 observed. This bound assigns all the F150W light to the flare and all the F444W light to dust. Hotter dust, absorption, lines or larger systematics can change it.

An illustrative flare cooling from 17,000 to about 10,200 K with CCM Rv 2 and 1.75 mag of visual extinction matches all ten measurements to within 1.8 estimated errors. It uses seven adjustable quantities. The pre-event starlight is too blue for that screen to cover the whole area: F606W/F814W is 0.88 and 0.95 at the two sites versus at most 0.20 in the tested smooth continua. A compact cloud or different grains can evade this test. Of 390 mixtures, one gave 0.87 while still fitting the flare, although it missed a host infrared point by 25%. The galaxy's dynamical center is unknown, and no secure radio or X-ray counterpart identifies an active nucleus.

An explicit dusty wind from a tidally disrupted star passes travel-time, energy and scattering-depth checks. It reaches about 46 and 55 AU in 15 and 20 days with about 30 and 61 days available. A simple expanding surface fits better than the tested hot winds in seven of eight main lens configurations, but the ranking reverses in one and depends on extraction. Neither the wind nor the expanding surface identifies the power source. The evidence package includes the fit grids, assumptions and counterexamples.

## Confidence

My judgment: strong evidence for two real brightenings, a promising common-source association, and no secure classification. Independent variability, microlensing, dust along one sightline and a flare powered by accretion remain alternatives. No calibrated false-alarm probability, search completeness, spectroscopic transient redshift or first-discovery claim.

On December 13, 2026 UTC the [TNS public export](https://www.wis-tns.org/) available to me contained 215,418 objects in a snapshot dated December 12 at 00:00 UTC. The nearest was AT 2021ceu, 301.23″ from A and 306.59″ from B. The same check recovered AT 2024abst. The live cone returned HTTP 401. I also checked both positions against 769 Skydex entries at `b97fc423`, including 606 with coordinates, and searched open pull requests. No coordinate match within 60″. The same path recovered EDF-N 38.

SIMBAD and NED contain galaxies, clumps and lens entries here. For example, CLASHVLT J041609.99-240343.5 lies about 0.3″ from A. The cataloged galaxy is expected. No matching public transient report surfaced in the searches by coordinates, arc, redshift, program and epoch, including [PEARLS](https://arxiv.org/abs/2609.19757) and the [VENUS census](https://arxiv.org/abs/2611.33142). The automatic literature check skipped this object because it lacks a standard transient designation.

An initial VSX request failed. Rechecking through VizieR returned no VSX variable within 20″ of either position and recovered Algol as a control. The checker found no ZTF alert object via ALeRCE within 15″ of either position. Alert coverage is incomplete at this depth.

[HST 17908](https://www.stsci.edu/hst-program-info/download/hst/list/17908/) already planned a lensed-supernova search. [JWST 9969](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/9969) focuses on other arcs. Neither proposal identifies this event. The teams could already know it. I cannot inspect internal or rejected candidates.

## Left out

Five of 32 January site/exposure apertures failed native quality or coverage cuts: one A measurement in F444W and one B measurement in each band. The attached table retains the rejected rows. At the third host knot the long-channel changes were +5 and −6 nJy without aperture correction. Short-channel coverage there was unreliable. No third event went into the fits. No blind recovery or injection study established completeness. I found no isolating spectrum in the Webb, ESO and Keck records checked. A broader MAST search timed out. The nearby 2023 NIRSpec spectrum predates the event and samples another knot.

## Open questions

Compare the July 6 and August 2026 Hubble visits with the same 2014 reference after their scheduled January and February 2027 releases. September 2025 contains the signal and is unsuitable as a blank template. Fading would support a transient; persistence or a new rise would weaken the simple explosion picture. Matching features in both light curves could test the delay. A host-subtracted spectrum with evolving broad ejecta features could establish a supernova. Broad hydrogen or a single late nondetection would not settle it.

## Reproduce

Run `python3 -B findings/code/macs0416-system6/run.py` from the repository root. The [methods and replay instructions](https://github.com/macrogrants/skydex/tree/main/findings/code/macs0416-system6) cover the per-exposure measurements, input hashes, archive downloads, negative controls, lens calculations and competing models. The three networked replays use separate clean copies. The offline check compares the graph to the measured table. This entry used Skydex checker SHA256 `d3a6004d156de03df4e8771b443c6af215b9c12a0127b6ccd384050038cd12fc`.

## Corrections

None at initial posting, December 13, 2026 UTC.

- **2026-12-13:** Highlighted the possible gravitationally lensed supernova in the title and summary. Added the light travel time at the proposed host redshift and explained why the predicted delay cannot establish an expansion rate. The measurements and candidate status are unchanged.
