# Did (7) Iris cause the apparent transit of TIC 27550937?

**Private research draft, 21 December 2026.** The apparent 1.90% dip is consistent with a moving error in the correction applied to two detector columns. The source passed more than 300 pixels from the star. The result concerns one event in TESS Sector 46.

[Read the research note](paper/iris.pdf) · [Edit the AASTeX source](paper/iris.tex) · [Figure data](paper/series.csv) · [Control windows](paper/controls.csv) · [Column comparisons](paper/sweep.csv)

The main test subtracts off-star rows separately in each detector column. It reduces the dip to 0.037%, while recovering 1.878 percentage points of an injected 1.90% stellar dip. [Pixel tests](pixel/analysis.md) · [Two-minute calibration data](paper/collateral.csv) · [Geometry audit](controls/NOTE.md) · [Prior work](literature/notes.md) · [Review of the earlier survey estimates](review/photometry.md)

![Left: excess in the raw smear rows moves across the two columns used for the star. Right: the measured loss and estimates from two other pixel sets agree near hour zero; little signal remains after subtracting the raw estimate.](paper/iris.jpg)

The plate scale, exposure and photometric evidence come from public data. The location of a source on the upper buffer comes from an extrapolation of the science-image WCS validated here against the raw peak. The exact path by which excess charge entered the smear measurement remains uncertain. Additional events recorded on this target require separate investigations.

## Reproduce the measurements

Run with Python 3.13 and `uv`. From the root of a checkout:

```sh
uv run --no-project --python 3.13 --with-requirements requirements.txt python archive.py
uv run --no-project --python 3.13 --with-requirements requirements.txt python replay.py
uv run --no-project --python 3.13 --with-requirements requirements.txt python pixel/contrast.py
uv run --no-project --python 3.13 --with-requirements requirements.txt python collateral.py --download
```

The archive command fetches approximately 292 MB, with SHA-256 checks on five complete two-minute target pixel files and 97 pairs of raw image headers and byte ranges. The last command checks two more ranges (31 MB) from the two-minute collateral product. No credentials are required. The offline ZIP and caches are kept locally, outside Git. After one successful run, skip the archive command, omit `--download` from the last command and use `uv run --offline` to regenerate the measurements, figure and five CSV files. The supplementary geometry audit also uses the original survey cache. To rebuild the principal extract from that cache:

```sh
uv run --offline --no-project --python 3.13 --with-requirements requirements.txt python archive.py --snapshot /Users/apoorvdarshan/planet-hunt-20261221
```

The [raw image inventory](inputs/iris.csv) and [target image inventory](inputs/iris_peers.csv) pin the public products. The local snapshot mode checks raw strip bytes and cached header identifiers. A separate public archive retrieval verified every header range and data checksum. Use normal Python mode so verification assertions remain enabled.

The [Horizons response](inputs/horizons.json) records JPL solution 144 for (7) Iris. The observer is TESS, `500@-95`, command `7;`, observer quantities `1,3`, ICRF astrometric coordinates in degrees, UTC Julian dates, extra precision and CSV output. The 19 epochs run hourly from JD 2459562.88775416 through 2459563.63775416. The saved coordinates preserve the orbit solution used here if Horizons updates it. Figure time is relative to 2021-12-14 18:18:21.263 UTC at TESS, the interpolated target time 0.696 seconds earlier than the central Horizons sample.

### What to check

- **Timing and position.** Remove the barycentric correction separately for both products. The strongest positive change across the 2,048 × 40 strip matches the narrower 50 × 40 search and falls within 0.70 pixel of Iris in 64 frames. The other 33 have predicted centers beyond row 2058.5. Only the first 64 peaks enter the positional comparison.
- **Depth.** The ten-minute grid gives a 1.9044% sky-subtracted aperture loss. The figure restores the sky for comparison with other pixels: 1.9272% measured, 2.0150% raw estimate, 1.9385% from three other stamps and a residual of −0.0879 percentage points. The earlier 1.9157% stamp estimate included the target sky change of −0.0228 points. All use the median sky-subtracted mean aperture pixel on the shoulders as the denominator. The fourth comparison stamp contributes only to the motion test.
- **Two-minute correction.** Of ten available row slots, the first two are missing for all 480 matched target samples. Use rows 2061–2068 for this product. The full-frame images retain all ten rows. Rates in the collateral CSV are electrons per second per pixel. The correction columns measure baseline changes in raw rates minus calibrated rates. The right-hand columns compare the net estimate with the measured pre-sky loss. The five reference rows are the same as in the pixel contrast. These checks share data; the gain-scaled difference includes other calibration operations. The three comparison stamps match 480, 479 and 480 cadences; a missing measurement is recorded as `nan`.
- **Sensitivity.** The earlier survey tables used a different order of detrending and averaging, yielding 1.9051%, 1.9929% and 1.9221% on their respective grids. The final note uses the common replay grid. The 6-hour and alternative row estimators are sensitivity checks. The 32 comparison windows estimate ordinary apparent depth scatter on this star. They do not determine the correct smear estimator.
- **Motion.** The sweep uses the 18 columns from 1397 to 1416 outside the aperture pair. Its correlation is calculated across the full time-by-column array. The same exposures enter both products. No independence or false-alarm probability is inferred from the shifts or reversals.
- **Independent methods.** The additional checks in this directory are internal robustness tests. The same spacecraft supplied the measurements. They provide neither independent observations nor peer review.

## Preparation and credit

The [NASA SciX publication check](literature/IRIS-SCIX.md) records the identifiers, search terms and results checked on 21 December 2026. Repeat the search before submission.

The earlier [Planet Hunters TESS comment by mase22](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2112/2327374?comment=3819828) identifies the detector symptom in January 2022. TESS documentation describes the general issue. The narrow contribution under consideration is the association with (7) Iris and the quantitative reconstruction of this specific dip. Priority remains unverified. The original search and its priority correction are preserved separately in `/Users/apoorvdarshan/planet-hunt-20261221` and `/Users/apoorvdarshan/planet-priority-20261221`.

The PDF uses [AASTeX 7.0.2](https://journals.aas.org/aastex-package-for-manuscript-preparation/). To rebuild, place the official class beside the source and run `tectonic iris.tex` from `/Users/apoorvdarshan/iris-review-20261221/paper`. The official [archive](https://journals.aas.org/wp-content/uploads/2026/06/aastex702.zip) used here had SHA-256 `008ed27b62a3b1689a256a53893df05080cd01b754b206f4833f864cb16fc25f`.

**Hold for human review.** No person is listed as an author yet. A human author needs to review the work, verify the claims and citations, accept responsibility, supply accurate authorship, affiliation and email, and confirm the disclosure covers the tools used across the study. Review the [AAS LLM policy](https://journals.aas.org/manuscript-preparation/) and [Research Note rules](https://journals.aas.org/research-note-preparation-guidelines/) at that time. The current rules allow 1,500 words including title, headings, references and caption, a maximum 150-word abstract and one figure or table. RNAAS is editorially moderated and has no formal peer review. Its [18 December notice](https://journals.aas.org/news/rnaas-to-pause-new-submissions-until-january-2027/) announced a pause until January 2027, with no fixed reopening date. No submission, public deposit or contact has been made.
