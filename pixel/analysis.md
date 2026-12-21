# TIC 27550937 · TESS sector 46 · independent pixel check

The 18,918 ppm aperture dip disappears when the stellar image is measured relative to other rows in each detector column. Both contrasts retain a large injected stellar dip during the actual anomaly. This supports a column artifact and strongly disfavors an intrinsic 1.9% dip of comparable timing and duration. These pixels alone do not identify Iris as the cause.

All values below are ppm, positive for dimming. The last column is the **increase** in depth after injecting a 19,000 ppm stellar dip into the event pixels.

| Measurement | Event | Local 30 min block error | Control median | Control scatter | Injection increase |
|---|---:|---:|---:|---:|---:|
| Calibrated aperture (SAP) | 18,918 | 740 | 175 | 1,363 | 18,250 |
| Calibrated Gaussian + column offsets (PSF) | 78 | 1,692 | −320 | 1,570 | 16,227 |
| Calibrated row contrast (box) | 366 | 1,748 | −322 | 1,412 | 18,783 |
| Raw PSF | −7 | 1,686 | −324 | 1,515 | 16,227 |
| Raw box | 270 | 1,739 | −374 | 1,342 | 18,783 |

**Method.** Read only the SHA-256-checked two-minute target pixel FITS. Use quality zero, BTJD 2563.268, and the reported 3.8 h duration. Subtract the mean core flux (|t| < 1.368 h; 82 samples) from the linear trend fit to 2.47–8 h on both sides (332 samples), evaluated at the core mean time. Normalize SAP by the sum of the four pixel medians outside ±8 h (302.45 e⁻/s); using a sector reference explains the small difference from the reported local normalization. Convert raw counts approximately with gain C and integration time.

Fit a pixel-integrated Gaussian to the out-of-window median image in columns 1404–1407, rows 1740–1744. Subtract each column's row mean from the template and data, equivalent to fitting an arbitrary additive offset per column per cadence. The box check subtracts the mean of rows 1740 and 1745–1748 from rows 1742–1743 in columns 1405–1406, avoiding bright neighbors in 1738–1739. Both sets of weights sum to zero separately in every column. Scale their responses using the Gaussian normalized to the estimated stellar aperture flux (CROWDSAP × SAP reference, 290.51 e⁻/s).

**Controls and recovery.** Repeat at 32 nonoverlapping 16 h windows in the same sector, retaining ≥78 core samples and ≥155 per shoulder. Scatter is 1.4826 × median absolute deviation. Local errors sum the squared half-hour contributions of weighted residuals after removing trend and measured core step, then take the square root. For injection, subtract a 3.8 h trapezoid with 0.5 h ingress and egress from a separate stellar model: circular Moffat, β = 3, centered at the FITS target position with width set by FLFRCSAP. Leave the measured background, noise and column errors in place. Across controls, calibrated PSF depths range from −4,139 to 3,430 ppm before injection and 12,089 to 19,658 ppm afterward. The CSV's injected columns give total depths. The fixed linear weights make the paired increment constant.

**Limits.** Recovery depends on spatial shape (85% PSF, 99% box). The injection tests extraction, without repeating upstream calibration or simulating pointing changes. Raw and calibrated pixels share exposures; controls share the reference image. These are empirical noise scales, without a formal tail probability. Blending, departures from uniform offsets, or smaller or differently timed stellar signals remain possible.

Reproduce offline from the sector extract prepared by the archive script. The original direct FITS run and this extracted version gave identical CSV hashes:

```sh
uv run --offline --no-project --python 3.13 --with-requirements /Users/apoorvdarshan/iris-review-20261221/requirements.txt python /Users/apoorvdarshan/iris-review-20261221/pixel/contrast.py
```
