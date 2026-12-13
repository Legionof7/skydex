---
id: clarke-belt-limits-442-kepler-tess-planets
name: Clarke-belt limits for 442 transiting planets
batch_count: 442
short_description: No satellite-belt shoulders in Kepler and TESS transits of 442 planets; belts above ~4e8 km² ruled out
claim: 'A search of Kepler and TESS transit light curves of 779 transiting planets that are probably not tidally locked, for
  the pre-ingress and post-egress shoulders a dense geosynchronous satellite belt would add (Socas-Navarro 2018), finds no
  shoulder at 5 sigma or more that survives vetting; for the 442 planets with at least 6 transits and a passing
  injection test, no shoulder exceeds 3.9 sigma, and the 95 % upper limits on the belt''s total cross-section have a median
  of 4.4e8 km² and reach 4.9e7 km² (Kepler-62 e).'
claim_type: null-result
kind: technosignature-null-result
moving: false

discoverer: "Troy (@troymessinger), technosignature-search project"
github: [troymessinger]
discovered_date: "2026-12-12"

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
  - label: planets searched / with light curves fitted
    value: "852 / 779"
  - label: solid limits (>= 6 transits, injection passed)
    value: "442 (406 Kepler, 36 TESS)"
  - label: median / best 95 % limit on belt cross-section
    value: "4.4e8 km² / 4.9e7 km² (Kepler-62 e)"
  - label: flags at >= 5 sigma
    value: "3, all rejected in vetting"

viewer_data:
  export_pill: "No Clarke belts in 442 planets"
  plot:
    mode: scatter
    title: "95 % upper limit on belt cross-section vs number of transits (units with >= 6 transits, injection passed)"
    x_label: "Transits used"
    y_label: "95 % upper limit on belt cross-section (km²)"
    x_log: true
    y_log: true
    series:
      - label: "Kepler (406)"
        points: [[34, 64600000.0], [25, 52900000.0], [70, 151000000.0], [38, 116000000.0], [66, 194000000.0], [25, 160000000.0], [16, 68400000.0], [67, 108000000.0], [45, 158000000.0], [36, 154000000.0], [34, 140000000.0], [30, 248000000.0], [31, 153000000.0], [48, 142000000.0], [34, 454000000.0], [47, 129000000.0], [30, 557000000.0], [29, 666000000.0], [28, 194000000.0], [20, 130000000.0], [29, 81000000.0], [24, 243000000.0], [48, 458000000.0], [28, 332000000.0], [35, 272000000.0], [88, 132000000.0], [22, 185000000.0], [34, 194000000.0], [45, 215000000.0], [42, 459000000.0], [33, 188000000.0], [41, 275000000.0], [19, 121000000.0], [15, 158000000.0], [15, 471000000.0], [45, 145000000.0], [36, 287000000.0], [14, 175000000.0], [45, 281000000.0], [37, 215000000.0], [35, 578000000.0], [39, 135000000.0], [56, 270000000.0], [14, 141000000.0], [12, 48500000.0], [9, 89700000.0], [63, 258000000.0], [27, 370000000.0], [13, 1400000000.0], [37, 991000000.0], [11, 128000000.0], [35, 467000000.0], [43, 595000000.0], [28, 221000000.0], [26, 303000000.0], [18, 83400000.0], [48, 407000000.0], [15, 441000000.0], [37, 362000000.0], [29, 138000000.0], [19, 246000000.0], [22, 202000000.0], [46, 9650000000.0], [23, 82200000.0], [44, 544000000.0], [12, 49000000000.0], [34, 554000000.0], [33, 821000000.0], [37, 365000000.0], [32, 292000000.0], [26, 265000000.0], [27, 302000000.0], [49, 476000000.0], [9, 103000000.0], [18, 249000000.0], [32, 434000000.0], [10, 81500000.0], [139, 226000000.0], [68, 433000000.0], [26, 307000000.0], [16, 120000000.0], [34, 346000000.0], [17, 257000000.0], [8, 289000000.0], [34, 229000000.0], [37, 1940000000.0], [50, 429000000.0], [26, 528000000.0], [12, 226000000.0], [38, 763000000.0], [50, 272000000.0], [30, 671000000.0], [32, 384000000.0], [43, 425000000.0], [16, 366000000.0], [44, 1440000000.0], [33, 291000000.0], [23, 351000000.0], [59, 719000000.0], [16, 243000000.0], [15, 97400000.0], [7, 777000000.0], [27, 185000000.0], [14, 1020000000.0], [45, 240000000.0], [23, 148000000.0], [37, 320000000.0], [14, 273000000.0], [31, 962000000.0], [32, 301000000.0], [38, 585000000.0], [8, 108000000.0], [28, 415000000.0], [23, 231000000.0], [25, 352000000.0], [18, 507000000.0], [24, 229000000.0], [8, 532000000.0], [61, 291000000.0], [52, 211000000.0], [19, 527000000.0], [91, 205000000.0], [8, 275000000.0], [24, 595000000.0], [9, 172000000.0], [21, 223000000.0], [28, 545000000.0], [50, 598000000.0], [23, 475000000.0], [24, 5870000000.0], [15, 177000000.0], [16, 986000000.0], [17, 171000000.0], [9, 439000000.0], [8, 124000000.0], [42, 682000000.0], [35, 303000000.0], [56, 151000000.0], [27, 161000000.0], [24, 558000000.0], [34, 805000000.0], [55, 366000000.0], [15, 206000000.0], [26, 585000000.0], [30, 470000000.0], [28, 355000000.0], [19, 585000000.0], [31, 201000000.0], [37, 256000000.0], [24, 380000000.0], [18, 203000000.0], [22, 350000000.0], [42, 518000000.0], [70, 1540000000.0], [28, 601000000.0], [32, 499000000.0], [47, 438000000.0], [32, 247000000.0], [17, 276000000.0], [20, 506000000.0], [37, 706000000.0], [25, 270000000.0], [35, 584000000.0], [22, 219000000.0], [11, 504000000.0], [30, 18000000000.0], [17, 403000000.0], [46, 1190000000.0], [40, 571000000.0], [30, 336000000.0], [21, 510000000.0], [24, 420000000.0], [23, 1240000000.0], [24, 229000000.0], [42, 580000000.0], [16, 285000000.0], [19, 274000000.0], [21, 682000000.0], [7, 986000000.0], [38, 317000000.0], [17, 707000000.0], [13, 340000000.0], [36, 373000000.0], [31, 307000000.0], [42, 564000000.0], [32, 385000000.0], [51, 493000000.0], [19, 316000000.0], [27, 248000000.0], [25, 276000000.0], [35, 470000000.0], [31, 544000000.0], [29, 1850000000.0], [23, 703000000.0], [31, 582000000.0], [35, 401000000.0], [36, 641000000.0], [21, 919000000.0], [79, 592000000.0], [39, 342000000.0], [24, 266000000.0], [22, 349000000.0], [109, 1930000000.0], [42, 532000000.0], [40, 468000000.0], [32, 176000000.0], [33, 708000000.0], [33, 325000000.0], [38, 675000000.0], [23, 736000000.0], [48, 480000000.0], [20, 683000000.0], [46, 612000000.0], [10, 107000000.0], [35, 446000000.0], [38, 961000000.0], [27, 1040000000.0], [28, 263000000.0], [32, 515000000.0], [28, 306000000.0], [12, 167000000.0], [13, 213000000.0], [36, 939000000.0], [14, 382000000.0], [28, 419000000.0], [26, 528000000.0], [30, 283000000.0], [23, 244000000.0], [25, 441000000.0], [11, 168000000.0], [48, 1050000000.0], [34, 469000000.0], [28, 1280000000.0], [51, 4660000000.0], [18, 3930000000.0], [33, 1700000000.0], [22, 845000000.0], [35, 13600000000.0], [14, 360000000.0], [34, 1270000000.0], [16, 363000000.0], [27, 289000000.0], [11, 147000000.0], [19, 349000000.0], [10, 593000000.0], [11, 144000000.0], [11, 72200000000.0], [40, 381000000.0], [8, 361000000.0], [33, 327000000.0], [13, 358000000.0], [13, 2770000000.0], [30, 2030000000.0], [47, 793000000.0], [9, 950000000.0], [10, 267000000.0], [20, 580000000.0], [11, 273000000.0], [7, 262000000.0], [17, 824000000.0], [22, 797000000.0], [23, 2610000000.0], [9, 278000000.0], [29, 700000000.0], [15, 438000000.0], [6, 1550000000.0], [9, 219000000.0], [10, 524000000.0], [7, 678000000.0], [21, 451000000.0], [8, 899000000.0], [41, 1630000000.0], [7, 401000000.0], [15, 199000000.0], [9, 405000000.0], [16, 234000000.0], [24, 1530000000.0], [43, 1070000000.0], [23, 786000000.0], [22, 432000000.0], [15, 2120000000.0], [43, 969000000.0], [42, 572000000.0], [13, 267000000.0], [23, 666000000.0], [16, 425000000.0], [23, 202000000.0], [9, 334000000.0], [18, 711000000.0], [6, 160000000.0], [8, 346000000.0], [15, 1740000000.0], [26, 417000000.0], [11, 386000000.0], [16, 392000000.0], [36, 643000000.0], [35, 1030000000.0], [8, 340000000.0], [33, 629000000.0], [10, 4630000000.0], [25, 753000000.0], [28, 1110000000.0], [35, 1060000000.0], [15, 1080000000.0], [16, 1160000000.0], [40, 1930000000.0], [25, 941000000.0], [24, 555000000.0], [30, 1160000000.0], [17, 284000000.0], [22, 653000000.0], [8, 384000000.0], [31, 681000000.0], [20, 316000000.0], [15, 377000000.0], [12, 610000000.0], [16, 333000000.0], [10, 229000000.0], [7, 436000000.0], [6, 1260000000.0], [30, 963000000.0], [18, 1480000000.0], [7, 465000000.0], [7, 148000000.0], [12, 476000000.0], [23, 765000000.0], [22, 3050000000.0], [13, 348000000.0], [35, 831000000.0], [7, 658000000.0], [17, 427000000.0], [10, 876000000.0], [16, 547000000.0], [18, 372000000.0], [7, 215000000.0], [11, 723000000.0], [28, 357000000.0], [12, 438000000.0], [8, 717000000.0], [23, 845000000.0], [41, 1100000000.0], [7, 397000000.0], [9, 305000000.0], [16, 395000000.0], [7, 335000000.0], [11, 328000000.0], [19, 755000000.0], [11, 556000000.0], [31, 469000000.0], [8, 1540000000.0], [13, 7920000000.0], [7, 180000000.0], [20, 841000000.0], [12, 3520000000.0], [22, 544000000.0], [6, 410000000.0], [15, 727000000.0], [19, 933000000.0], [43, 1310000000.0], [28, 688000000.0], [14, 555000000.0], [9, 600000000.0], [17, 1150000000.0], [17, 783000000.0], [13, 371000000.0], [13, 356000000.0], [14, 633000000.0], [9, 215000000.0], [11, 429000000.0], [7, 219000000.0], [9, 1520000000.0], [32, 1970000000.0], [18, 572000000.0], [13, 1060000000.0], [10, 3380000000.0], [29, 669000000.0], [38, 1150000000.0], [32, 748000000.0], [18, 629000000.0], [7, 1460000000.0], [13, 784000000.0], [7, 722000000.0], [9, 607000000.0], [12, 640000000.0], [9, 679000000.0], [8, 871000000.0], [12, 657000000.0], [10, 712000000.0], [9, 276000000.0], [19, 1060000000.0], [63, 1560000000.0], [17, 2290000000.0], [14, 401000000.0], [19, 2550000000.0], [15, 731000000.0], [6, 430000000.0], [13, 702000000.0], [22, 1060000000.0], [7, 389000000.0], [20, 1100000000.0], [7, 1200000000.0], [11, 3390000000.0], [12, 940000000.0], [7, 2100000000.0], [10, 978000000.0], [26, 6780000000.0]]
      - label: "TESS (36)"
        points: [[16, 227000000.0], [11, 255000000.0], [44, 228000000.0], [7, 529000000.0], [22, 388000000.0], [6, 170000000.0], [16, 315000000.0], [22, 208000000.0], [6, 697000000.0], [12, 154000000.0], [8, 4920000000.0], [17, 337000000.0], [14, 486000000.0], [10, 1880000000.0], [24, 282000000.0], [7, 853000000.0], [18, 533000000.0], [23, 1520000000.0], [9, 761000000.0], [21, 2340000000.0], [16, 514000000.0], [18, 583000000.0], [22, 309000000.0], [12, 138000000.0], [31, 928000000.0], [7, 6530000000.0], [6, 1100000000.0], [6, 324000000.0], [8, 526000000.0], [9, 2560000000.0], [30, 768000000.0], [9, 1710000000.0], [14, 560000000.0], [20, 376000000.0], [9, 2450000000.0], [13, 2320000000.0]]

reproduce:
  command: "Dispatch the run-clarke workflow (python -m pipeline.track_b per unit, 8 shards); results in results/clarke/"
  files:
    - path: findings/code/clarke-belt-limits-442-kepler-tess-planets/catalog.csv
      label: "All 779 fitted units: n_transits, max S/N, best radius, 95 % limit, injection recovery, flag"
  repo: "https://github.com/troymessinger/technosignature-search/tree/4325821548b7e9a350defe4b3e0ee1f3b754c77d"
  data_inputs: "NASA Exoplanet Archive pscomppars (targets); MAST Kepler long-cadence and TESS SPOC 2-min PDCSAP light curves, looked up by KIC or TIC. Method: docs/clarke.md."

credit:
  observed_by: "Kepler and TESS (NASA), via MAST; planet parameters from the NASA Exoplanet Archive"
  measured_by: "technosignature-search pipeline (pipeline/track_b, version b0.2.0), run in GitHub Actions by AI agents (Claude) for @troymessinger"
  found_by: "Troy (@troymessinger), technosignature-search Track B"

data:
  survey: "Kepler, TESS"
  release: "Kepler DR25 long cadence; TESS SPOC 2-min PDCSAP (sectors available on 2026-12-12); NASA Exoplanet Archive pscomppars"
  usage_rules: "Public archive data."

known_check:
  date: "2026-12-13"
  sources:
    - "Skydex: clarke-exobelt-opacity-limits-kepler-tess (@pmcao, Anna Cao, Alex Cao, 2026-12-11) sets limits for 27 planets with shifted-phase controls; this entry is an independent, larger search with a different method"
    - "Literature: Socas-Navarro (2018, ApJ 855, 110) proposed the signature; we know of no earlier search of hundreds of planets"
  result: "Overlaps with the 27-planet Skydex entry for some planets (e.g. Kepler-438 b, LHS 1140 b); not a duplicate. This was a quick literature check, not a full review."

reported_to: "not yet"
---

## Evidence
- **Joint fit:** at each of 10 belt radii (2 planet radii up to the smaller of half the Hill radius and one day of orbital motion), the belt amplitude is fitted jointly with every planet parameter. Errors are scaled by sqrt(reduced chi²) and by the scatter of single-transit estimates.
- **Injection test:** a 5-sigma belt injected at the middle radius is recovered at 0.52-1.35 of its input in the 442 solid units (the test passes for recovery between 0.5 and 1.5). Units where it is not recovered (often because the belt is degenerate with the transit shape) are marked limits_reliable = false and left out of the headline numbers.
- **Vetting of the three flags** (technosignature-search PR #18, results/vetting.json and results/clarke/vet/): B-0085 TOI-2010 b (8.6 sigma) comes from one transit, and 5 of 28 fake transits reach its significance. B-0679 Kepler-511 b (5.4 sigma) drops to 2.9 sigma once Kepler quality flags are applied, and appears only before ingress. B-0390 TOI-791 c (5.3 sigma) has two transits that disagree, vanishes with a linear detrend, and the star is spotted. All three are rejected as noise, detrending or data artefacts.
- **Not done:** no shifted-phase or time-slide control across the whole sample (only in vetting), no second independent pipeline, and no recovery of a known shoulder-like signal (rings, moons).

## Measured
- 852 target planets; 779 fitted (69 had too little data, 3 had no light curve, 1 failed).
- Solid set (>= 6 transits, injection passed): 442 units, 406 Kepler and 36 TESS. Highest shoulder S/N in that set: 3.92 (TOI-199 b).
- 95 % upper limits on total belt cross-section in the solid set: median 4.4e8 km², best 4.9e7 km² (Kepler-62 e, 12 transits), then Kepler-37 e 5.3e7 and Kepler-37 d 6.5e7 km².
- Full per-unit table in the attached catalog.csv.

## Inferred
- **Belt cross-section limit:** s_up = max(s, 0) + 1.645 sigma, with s = S / (pi R*²) and S the belt's total geometric cross-section. Stellar radii from the NASA Exoplanet Archive.
- **For scale:** all of Earth's geostationary satellites add up to well under 0.1 km², so these limits only exclude belts many orders of magnitude denser than ours. 4.9e7 km² is about 5e12 satellites of 10 m².
- **Assumptions:** belt edge-on in the orbital plane, optically thin (no mutual shadowing), circular orbits, masses from the archive or Chen & Kipping (2017). Detrending leaves a floor of about 1e-5 in s.

## Confidence
Counts and limits are computed. Confidence that no belt is present is limited by the caveats below; it is a judgment call that the solid-set limits are within a factor of ~2 of right.

## Left out
- **93 units with fewer than 6 transits:** their significances and limits are too optimistic, because time slides in vetting put the true spread at 3-9x white noise and no matching red-noise correction is applied. They are in catalog.csv but not in the headline numbers.
- **Kepler quality flags:** vetting found they are not applied in the light-curve fetch (docs/clarke.md says QUALITY = 0). Not fixed yet; it affects every Kepler unit and could loosen or tighten individual limits.
- 244 units with >= 6 transits whose injection test failed (limits_reliable = false; 284 across all fitted units).
- Kepler-849 b (B-0848, 4 transits, 6.4 sigma), whose fit sits on a parameter bound and whose injection test failed, is marked fit_at_bound rather than flagged.

## Open questions
- Re-run with Kepler quality flags applied and a red-noise correction from time slides.
- A shifted-phase control over the whole sample.
- Comparison with the 27-planet Skydex search on the planets both cover.

## Reproduce
Code: github.com/troymessinger/technosignature-search at commit 4325821 (pipeline/track_b, track_b_version b0.2.0; workflow run-clarke.yml, dispatch only). One unit per planet (B-0000 to B-0851, ranked by expected sensitivity); per-unit JSON in results/clarke/, summary in results/clarke/SUMMARY.md. Vetting: technosignature-search PR #18.

## Corrections
None yet.
