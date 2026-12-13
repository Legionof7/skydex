---
id: edf-n-38
name: EDF-N 38
short_description: "Euclid and Palomar caught a likely Type Ia supernova in 2024"
claim: "An archival transient at 17h51m31.23s +65°32′17.31″ in Euclid Deep Field North is a supernova candidate whose six-band light curve favors Type Ia."
claim_type: new discovery
kind: Supernova candidate (photometric Type Ia favored)
status: candidate
moving: false
discoverer: "@Legionof7"
discovered_date: "2026-12-12"
viewer: data-plot
images:
  cutouts:
    - src: findings/assets/edf-n-38/bright.webp
      label: "ZTF r · Jul 14 to Aug 22, 2024 · 61 exposures"
    - src: findings/assets/edf-n-38/late.webp
      label: "ZTF r · Oct 8 to Nov 1, 2024 · 16 exposures"
    - src: findings/assets/edf-n-38/before.webp
      label: "ZTF r · Mar 20 to Jun 20, 2024 · 50 exposures"
  cutout_label: "Palomar ZTF r · direct stacks · same scale · north up, east left"
  fov_arcsec: 22.5
coords:
  ra_deg: 267.8801335742594
  dec_deg: 65.53814260684344
  epoch_mjd: 60526.520500451385
identifiers: ["EDF-N 38", "Euclid DR1 J175131.232+653217.31", "Euclid DR1 MER visit 2678801335655381426"]
summary_rows:
  - {label: Brightest VIS visit, value: "6.70 µJy", dim: "Aug 4, 2024 · excess"}
  - {label: Sep 28 vs Aug 4, value: "13% VIS · 67% J", dim: "fraction of excess left"}
  - {label: Second telescope, value: "Palomar ZTF", dim: "403 g and r images"}
  - {label: Best fit, value: "Type Ia", dim: "photometry only · no spectrum"}
viewer_data:
  plot:
    mode: timeseries
    x_label: "2024 · Modified Julian Date"
    y_label: "Flux above baseline (µJy)"
    legend_pos: top-right
    series:
      - label: "Euclid VIS"
        style: points
        points:
          - [60480.39295042824, 0.00022376157688266187, 0.009159708488739128]
          - [60484.14065400463, -0.008857336844970197, 0.01908832568924963]
          - [60509.85155784722, 4.534228199773546, 0.01660753258787109]
          - [60510.8815712963, 5.060729003002783, 0.00916565892696291]
          - [60526.520500451385, 6.702926819456371, 0.01540729925884363]
          - [60543.51027699074, 3.6267353539081086, 0.018555570985548518]
          - [60545.2080462963, 3.1163834793826886, 0.009159708488739128]
          - [60581.60170103009, 0.8768364421469701, 0.025678505942350112]
          - [60642.69414057871, 0.32625441326895016, 0.013216719763515567]
          - [60644.31383107639, 0.3498466924083281, 0.0155489516408994]
      - label: "Euclid J"
        style: points
        points:
          - [60480.4000190625, -0.008489188163959969, 0.053871325946083154]
          - [60484.14773420138, -0.019187645979417384, 0.11498291186763214]
          - [60509.85863809028, 2.0362754309193134, 0.10159701988755433]
          - [60510.888639930556, 2.218564749919172, 0.08922994845171689]
          - [60526.52758065972, 2.0138823355641446, 0.11974778036430615]
          - [60543.517357199074, 1.9439068677926077, 0.11690979320512503]
          - [60545.215115196756, 1.839176304578071, 0.05908120484180701]
          - [60581.58416313658, 1.3563025579006764, 0.06577277198565647]
          - [60642.70122101852, 0.07726980297229609, 0.09494606050024358]
          - [60644.296293182866, 0.12677068897587848, 0.07554143807228347]
      - label: "ZTF r · binned"
        style: points
        points:
          - [60490.39716244713, 1.0932218627749302, 0.7812690638922711]
          - [60502.27440901869, 2.7889175432052093, 1.3059923880869349]
          - [60506.80063250995, -0.21035608275541012, 1.5667807560214537]
          - [60519.09557840636, 6.872600411687786, 0.9368101194460001]
          - [60527.33815999149, 7.10612217492109, 0.8145269177055091]
          - [60537.400041914734, 7.407623647409279, 1.481407573807011]
          - [60550.23808849107, 3.058760553853872, 0.8940319916430095]
          - [60558.17483349607, 0.5235611326137476, 1.0567529337447534]
          - [60572.644805574375, 1.9843619056793347, 1.0609562460674251]
          - [60601.148397255296, 0.8052666452872528, 1.177879616332377]
reproduce:
  command: "cd findings/code/edf-n-38 && OPENBLAS_NUM_THREADS=1 python3 -B run.py"
  files:
    - {path: findings/code/edf-n-38/README.md, label: "Start here: methods, commands, data dictionary and credits"}
    - {path: findings/code/edf-n-38/run.py, label: "Replay measurements and refit the 60 primary templates"}
    - {path: findings/code/edf-n-38/flux.csv, label: "Euclid: 115 measurements, scatter and input hashes"}
    - {path: findings/code/edf-n-38/pal.csv, label: "ZTF: time bins, both estimators and model predictions"}
    - {path: findings/code/edf-n-38/results.csv, label: "23 Euclid measurements compared with templates"}
    - {path: findings/code/edf-n-38/pixels.py, label: "Fetch pixels, repeat both measurements and build cutouts"}
    - findings/code/edf-n-38/requirements.txt
    - findings/code/edf-n-38/prior.py
    - findings/code/edf-n-38/spectra.py
    - findings/code/edf-n-38/desi.csv
    - findings/code/edf-n-38/sdss.csv
    - findings/code/edf-n-38/ssdf.csv
    - findings/code/edf-n-38/search.sha256
    - findings/code/edf-n-38/mer.py
    - findings/code/edf-n-38/sweep.py
    - findings/code/edf-n-38/cuts.csv
    - findings/code/edf-n-38/control.py
    - findings/code/edf-n-38/controls.csv
    - findings/code/edf-n-38/control-phot.csv
    - findings/code/edf-n-38/frames.py
    - findings/code/edf-n-38/inventory.csv
    - findings/code/edf-n-38/photometry.csv
    - findings/code/edf-n-38/detectors.csv
    - findings/code/edf-n-38/flag_checks.csv
    - findings/code/edf-n-38/offsets.csv
    - findings/code/edf-n-38/measure.py
    - findings/code/edf-n-38/stars.csv
    - findings/code/edf-n-38/starcheck.csv
    - findings/code/edf-n-38/ztf.py
    - findings/code/edf-n-38/palomar.csv
    - findings/code/edf-n-38/extend.csv
    - findings/code/edf-n-38/palomar_test.py
    - findings/code/edf-n-38/palomar-results.csv
    - findings/code/edf-n-38/holdout.py
    - findings/code/edf-n-38/cal-palomar.csv
    - findings/code/edf-n-38/window.csv
    - findings/code/edf-n-38/typing38.py
    - findings/code/edf-n-38/checks.py
    - findings/code/edf-n-38/nir.csv
    - findings/code/edf-n-38/direct.csv
    - findings/code/edf-n-38/hold-sep.csv
    - findings/code/edf-n-38/hold-nov.csv
    - findings/code/edf-n-38/variants.csv
    - findings/code/edf-n-38/timing.csv
    - findings/code/edf-n-38/joint.csv
    - findings/code/edf-n-38/profile.csv
    - findings/code/edf-n-38/blackbody.csv
  data_inputs: "ESA Euclid Science Archive DR1 MER visits, VIS calibrated exposures, VIS/NISP stacks and stellar calibrators; IRSA ZTF g/r science exposures; SNCosmo 2.13.2 spectral time series. See the manifests for URLs and SHA-256."
credit:
  observed_by: "ESA Euclid/Euclid Consortium/NASA/DR1-2026 (VIS and NISP); Zwicky Transient Facility, Samuel Oschin 48-inch telescope at Palomar Observatory, via NASA/IPAC IRSA"
  measured_by: "@Legionof7 with AI assistance, using Euclid and ZTF calibrated images, SEP and SNCosmo"
  found_by: "@Legionof7 (AI-assisted archival search and analysis). Euclid already cataloged the light. Priority for identifying the event is uncertain."
data:
  survey: "Euclid Deep Field North and Palomar ZTF"
  release: "Euclid DR1-Foundation, released 2026-11-12; public ZTF science images at IRSA, 2024 exposures, queried 2026-12-12."
  usage_rules: "Data from ESA Euclid/Euclid Consortium/NASA/DR1-2026 (CC BY-NC 3.0 IGO, doi:10.57780/esa-d079c51). Euclid pixels stay at ESA. The displayed images are new stacks of public ZTF r exposures. See README for credits."
known_check:
  date: "2026-12-13"
  sources: ["TNS public objects", "Skydex", "SIMBAD", "NED", "Gaia DR4", "AAVSO VSX via VizieR", "ALeRCE/ZTF", "Fink/ZTF", "Euclid DR1", "Duffy et al. Q1 and Euclid transient literature"]
  result: "No matching public identification of the outburst found in the sources checked. The nearest TNS object is AT 2019baf, 365.64″ away. Euclid lists a source here. This check cannot exclude prior survey detections, private reports or unindexed candidates."
reported_to: "not yet"
---

## Evidence

Euclid saw a bright point on July 18, 2024 where 23 earlier visible-light stacks showed no comparable source. It brightened through the August 4 visit, then faded much faster in visible light than in the infrared. **Palomar recorded the outburst independently in two filters.** The identification as a probable Type Ia supernova comes from the changing brightness and color. I found no confirming spectrum.

I selected the position from the Euclid visit catalog and measured it without recentering on brighter pixels in later images. In each of six July to September VIS visits, the difference from a median pre-event image exceeded all 112 nearby comparison apertures. A second measurement used SEP on native pixels with a different aperture, local sky subtraction and calibration against stars. Increasing the radius by 45% preserved the classification.

I also inspected science pixels and quality flags from ten individual calibrated VIS exposures. Seven had clear apertures and a peak within one pixel of the fixed position, on different detector quadrants over four visits. Three had flagged aperture pixels. These exposures contribute to the stacks, so they test detector artifacts without providing a second survey.

I fixed the position and time windows from Euclid before measuring ZTF. Of 254 usable images in the initial test, 103 preceded the event, 114 covered the bright window and 37 came later. Both odd and even nights brightened. In the original Gaussian measurement, none of 220 offset positions matched the increase in g or in r separately. Two did when combining filters. I used the filters separately for typing. A separate aperture measurement also recovered the rise. I then added 149 images in the intervening weeks and calibrated the Gaussian measurements against two nearby stars.

## Measured

The ICRS extraction center is **17h51m31.23s +65°32′17.31″** (Euclid DR1 visit source 2678801335655381426). The extra digits preserve the aperture center. Use about 0.2″ for a first positional check, not as a calibrated uncertainty. EDF-N 38 is a local search label, not a TNS name.

Flux above the pre-event median, in µJy. The uncertainties here and in the plot describe empirical scatter. They exclude calibration and model uncertainty. Dates are archive visit start dates, which may precede an individual exposure by hours. The plot shows VIS and J from June 19 through November 30 and the binned ZTF r measurements. The attached tables also include Y, H, g, earlier images and the tail through May 2025.

| 2024 | Visit | VIS | J |
|---|---:|---:|---:|
| Jun 23 | 2218 | −0.009 ± 0.019 | −0.019 ± 0.115 |
| Jul 18 | 2704 | 4.534 ± 0.017 | 2.036 ± 0.102 |
| Jul 19 | 2724 | 5.061 ± 0.009 | 2.219 ± 0.089 |
| Aug 4 | 2989 | 6.703 ± 0.015 | 2.014 ± 0.120 |
| Aug 21 | 3315 | 3.627 ± 0.019 | 1.944 ± 0.117 |
| Aug 23 | 3348 | 3.116 ± 0.009 | 1.839 ± 0.059 |
| Sep 28 | 4022 | 0.877 ± 0.026 | 1.356 ± 0.066 |
| Nov 28 | 4996 | 0.326 ± 0.013 | 0.077 ± 0.095 |
| Nov 30 | 5027 | 0.350 ± 0.016 | 0.127 ± 0.076 |

The September 28 visit retained **13% of the August 4 VIS excess but 67% in J**. The adjoining Y and H bands retained 31% and 26%. The July and August ZTF bright window (MJD 60505 to 60545) gave **g = 3.46 ± 0.62 and r = 6.45 ± 0.73 µJy** after calibration. The separate aperture estimates were 3.55 ± 0.66 and 5.75 ± 0.89 µJy.

## Inferred

I fit 23 Euclid measurements at six July to September visits with no luminosity or host-redshift prior. The three best of 60 usable templates were Type Ia. I held November and Palomar out of these fits. This is a retrospective test: I had already seen the outburst and knew its approximate brightness. I did not rescale predictions to the withheld data.

| Model | Euclid fit score ↓ | Nov 28 / 30 VIS, µJy | ZTF g / r, µJy |
|---|---:|---:|---:|
| Measured | | 0.326 / 0.350 | 3.46 / 6.45 |
| Hsiao, Ia | 0.45 | 0.351 / 0.343 | 4.02 / 6.59 |
| SALT3-NIR, Ia | 0.47 | outside time range | 3.24 / 6.20 |
| Nugent, Ia | 0.99 | outside time range | 2.74 / 5.72 |
| SNANA 2007pg, II-P | 1.39 | 0.069 / 0.065 | 7.53 / 6.16 |

Hsiao came within 8% of each November VIS measurement. The strongest competing II-P template hit the allowed stretch and blue-color limits, underpredicted November and overpredicted g. Across 16 ZTF bins containing 231 images, the RMS residuals in units of local scatter were 1.06 for Hsiao, 1.13 for SALT3-NIR and 2.75 for 2007pg. The first bright-week r bin disagreed with Hsiao by 2.23 scatter units.

Hsiao and SALT3-NIR put rest-frame B maximum near July 29 and redshift near 0.38 (0.373 and 0.384). With Planck18 these imply an absolute B magnitude around −19.8 AB and declines of 0.92 and 0.97 mag over 15 rest-frame days. This is a model comparison, not a distance measurement. There is a gap between August 23 and September 28. **We did not observe a second infrared maximum.**

## Confidence

I consider the outburst convincing and Type Ia probable. The score is the RMS residual in units of working error, with 12% of flux added in quadrature to the scatter. It is not a probability. Filters share errors and subtraction baselines. I fit positive amplitude, epoch, redshift (0.03 to 0.95 subject to coverage), stretch (0.65 to 1.50) and a CCM89 color tilt (−0.15 to 0.60, Rv 3.1), or the SALT3-NIR shape and color parameters. Negative tilt means bluer than the template. I used foreground E(B−V) = 0.041 from IRSA.

Optical data alone nearly tied the best Ia and broad-lined Ic (0.80 versus 0.84). Adding infrared data favored Ia: 0.74 versus 1.59 for the best non-Ia among 125 six-band fits. Ia ranked first in all 14 sensitivity runs and when substituting individual-exposure times where available. A fixed-color flare and an independently varying single blackbody at each epoch scored 1.63 and 1.58 in the primary Euclid comparison. Neither describes all possible flares. Some non-Ia templates use synthetic infrared extensions, and different classes have unequal coverage.

**Selection limits:** The catalog screen of 1,018,171 selected visit entries gave 281 hits versus 294 with shuffled dates. That screen alone shows no purity. It recovered AT 2024tsi and AT 2024zjh within 0.15″ without seeding their positions, and missed SN 2025ixn. I inspected the candidates and later tested all unflagged pairs closer than 0.02″ in both runs for a repeated excess and fading in the actual images. Six of 11 passed including a known transient, versus zero of four evaluable shuffled selections. Two more shuffled selections lacked coverage. The groups overlap, and the test was designed after inspection. I make no detection-rate or false-positive estimate and did not run injection recovery. This entry concerns only the event with the independent Palomar test and detailed typing.

## Left out

Of 124 unique Euclid observation/filter combinations, eight lacked usable cutouts or pixels. VIS 2213 had five masked pixels and was excluded from calibrated photometry, leaving 22 earlier VIS stacks. A retry recovered Y 2704. The final table contains 115 measurements. Seven of 84 stellar calibration measurements failed quality checks. At Palomar 38 pre-event requests failed with HTTP 503. None count as zero flux. Template snana-2007ny gave nonfinite flux. Predictions outside template coverage are blank.

## Open questions

**Was this event already identified?** The December 13 search found no match in the available public TNS export (December 12, 215,418 objects), Skydex entries or open PR descriptions. The nearest TNS object is [AT 2019baf](https://www.wis-tns.org/object/2019baf), 365.64″ away. SIMBAD (12″), Gaia DR4 (5″), VSX via VizieR (60″) and Fink/ZTF (10″) returned no matches. The NED source 8.78″ away and ALeRCE's single 2022 detection ZTF22abexvzs at 6.37″ are distinct. Both brokers recovered ZTF24abtkbhs nearby. These services miss faint events. [Euclid Q1 work](https://doi.org/10.1051/0004-6361/202554600) targeted known transients, and [Euclid has its own search](https://arxiv.org/abs/2602.18173). Skydex's automated literature lookup skipped the label. Unindexed reports, pending submissions and internal or rejected candidates remain possible. I claim no priority over them.

**Which galaxy hosted it?** Earlier light peaks about 0.3″ north in both halves of the pre-event VIS data. The nearest deep catalog source, 2678801463655381610, is 0.069″ away. Its photometric redshift is 0.48 (70% interval 0.32 to 0.74), but its light may include the outburst. Neither establishes a host. I found no spectrum within 2″ in the Euclid visit or deep spectral catalogs, DESI DR1 zpix, SDSS DR17 specobj or the [Spitzer ADF-N redshift compilation](https://zenodo.org/records/19928169). ESASky returned no Hubble or Webb spectroscopy centers within 0.2° in the five tables checked. That is not a footprint test. Direct MAST and ESA Hubble requests failed. A host spectrum could test the redshift. An archival spectrum during the event could confirm or overturn the type. A repeat outburst at the same location would reopen the variability question.

## Reproduce

See the attached README for installation, per-image queries, controls and independent reruns. The code uses Python 3.13 and SNCosmo 2.13.2. The Skydex checker version is the one at `615e0728`. Public data: [ESA Euclid DR1](https://doi.org/10.57780/esa-d079c51) and [ZTF at NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html). The images shown here are derived ZTF r stacks with identical processing and display limits. The code also regenerates the higher-resolution Euclid views locally under [ESA's terms](https://www.cosmos.esa.int/en/web/euclid/dr1-data-credits).

## Corrections

None at first posting.
