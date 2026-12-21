# Did (7) Iris cause the apparent transit of TIC 27550937?

**Private research draft, 21 December 2026.** The apparent 1.90% dip is consistent with a moving error in the correction applied to two detector columns. The source passed more than 300 pixels from the star. The result concerns one event in TESS Sector 46.

[Read the research note](paper/iris.pdf) · [Edit the AASTeX source](paper/iris.tex) · [Figure data](paper/series.csv) · [Control windows](paper/controls.csv) · [Column comparisons](paper/sweep.csv)

![Left: excess in the raw smear rows moves across the two columns used for the star. Right: the measured loss and estimates from two other pixel sets agree near hour zero; little signal remains after subtracting the raw estimate.](paper/iris.jpg)

The plate scale, exposure and photometric evidence come from public data. The location of a source on the upper buffer comes from an extrapolation of the science-image WCS validated here against the raw peak. The exact path by which excess charge entered the smear measurement remains uncertain. Additional events recorded on this target require separate investigations.

## Reproduce the measurements

Run with Python 3.13 and `uv`. From the private working directory:

```sh
cd /Users/apoorvdarshan/iris-review-20261221
uv run --no-project --python 3.13 --with-requirements requirements.txt python archive.py
uv run --no-project --python 3.13 --with-requirements requirements.txt python replay.py
```

The first command after `cd` fetches approximately 292 MB, with SHA-256 checks on five complete two-minute target pixel files and 97 pairs of raw image headers and byte ranges. Reruns reuse local downloads. No credentials are required. The second command rebuilds the chart and three CSV files. For a local, network-free re-extraction use:

```sh
uv run --offline --no-project --python 3.13 --with-requirements requirements.txt python archive.py --snapshot /Users/apoorvdarshan/planet-hunt-20261221
```

The [raw image inventory](inputs/iris.csv) and [target image inventory](inputs/iris_peers.csv) pin the public products. The local snapshot mode checks raw strip bytes and cached header identifiers. A separate public archive retrieval verified every header range and data checksum; all 44 arrays of the two derived extracts agreed exactly. Use normal Python mode so verification assertions remain enabled.

The [Horizons response](inputs/horizons.json) records JPL solution 144 for (7) Iris. The observer is TESS, `500@-95`, command `7;`, observer quantities `1,3`, ICRF astrometric coordinates in degrees, UTC Julian dates, extra precision and CSV output. The 19 epochs run hourly from JD 2459562.88775416 through 2459563.63775416. The saved coordinates preserve the orbit solution used here if Horizons updates it. The central epoch is 2021-12-14 18:18:21.959 UTC at the spacecraft. Time in the figure is relative to this epoch.

### What to check

- **Timing and position.** Remove the barycentric correction separately for both products. The largest positive change in the 50 × 40 strip should be within 0.70 pixel in 64 frames; the other 33 have predicted centers beyond row 2058.5. The predicted column continues beyond the buffer in the plot. Only the first 64 peaks enter the positional comparison.
- **Depth.** The public-product replay works directly on the ten-minute grid. It fits pixel baselines after time matching and measures a 1.9044% aperture loss, 2.0150% raw estimate and 1.9157% estimate from three comparison images. Positive numbers denote loss. The residual of −0.1106 percentage points uses unrounded values. The reference flux is the median sky-subtracted mean aperture pixel on the shoulders. The fourth comparison stamp contributes only to the motion test.
- **Sensitivity.** The earlier survey tables used a different order of detrending and averaging, yielding 1.9051%, 1.9929% and 1.9221% on their respective grids. The final note uses the common replay grid. The 6-hour and alternative row estimators are sensitivity checks. The 32 comparison windows estimate ordinary apparent depth scatter on this star. They do not determine the correct smear estimator.
- **Motion.** The sweep uses the 18 columns from 1397 to 1416 outside the aperture pair. Its correlation is calculated across the full time-by-column array. The same exposures enter both products. No independence or false-alarm probability is inferred from the shifts or reversals.
- **Independent methods.** The additional checks in this directory are internal robustness tests. The same spacecraft supplied the measurements. They provide neither independent observations nor peer review.

## Preparation and credit

The earlier [Planet Hunters TESS comment by mase22](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2112/2327374?comment=3819828) identifies the detector symptom in January 2022. TESS documentation describes the general issue. The narrow contribution under consideration is the association with (7) Iris and the quantitative reconstruction of this specific dip. Priority remains unverified. The original search and its priority correction are preserved separately in `/Users/apoorvdarshan/planet-hunt-20261221` and `/Users/apoorvdarshan/planet-priority-20261221`.

The PDF uses [AASTeX 7.0.2](https://journals.aas.org/aastex-package-for-manuscript-preparation/). To rebuild, place the official class beside the source and run `tectonic iris.tex` from `/Users/apoorvdarshan/iris-review-20261221/paper`. The official [archive](https://journals.aas.org/wp-content/uploads/2026/06/aastex702.zip) used here had SHA-256 `008ed27b62a3b1689a256a53893df05080cd01b754b206f4833f864cb16fc25f`.

**Hold for human review.** No person is listed as an author yet. A human author needs to review the work, verify the claims and citations, accept responsibility, supply accurate authorship, affiliation and email, and confirm the disclosure covers the tools used across the study. Review the [AAS LLM policy](https://journals.aas.org/manuscript-preparation/) and [Research Note rules](https://journals.aas.org/research-note-preparation-guidelines/) at that time. The current rules allow 1,500 words including title, headings, references and caption, a maximum 150-word abstract and one figure or table. RNAAS is editorially moderated and has no formal peer review. Its [18 December notice](https://journals.aas.org/news/rnaas-to-pause-new-submissions-until-january-2027/) announced a pause until January 2027, with no fixed reopening date. No submission, public deposit or contact has been made.
