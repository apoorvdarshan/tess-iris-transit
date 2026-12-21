"""Trace the change applied to archived two-minute smear and science pixels."""
import argparse
import csv
import io

from astropy.io import fits
import numpy as np

from archive import CACHE, HOME, fetch
from replay import PEERS, T0, TARGET, excess

URL = ("https://stpubdata.s3.amazonaws.com/tess/public/ffi/s0046/2021/336/1-1/"
       "tess2021336043614-s0046-smrow-1-1-c-0217-s_col.fits")
HEAD = "b2e48f31af084a4b21728168e5f233a59e71d8e3add45100996f2868584ce64c"
BLOCK = "5f3d4707b7d5b842edd0fadb9345eff398ffa387fb6287b1689ce2338e7150c3"
EXTRACT = CACHE / "smear.npz"


def download():
    CACHE.mkdir(mode=0o700, exist_ok=True)
    f = io.BytesIO(fetch(URL, HEAD, 0, 28800))
    primary = fits.Header.fromfile(f)
    header = fits.Header.fromfile(f)
    assert primary["DATA_REL"] == 66 and header["EXTNAME"] == "SMROW_1_1_C"
    assert (header["SMROWS"], header["SMROWE"], header["SCCSC"]) == (2059, 2068, 1069)
    dtype = np.dtype([("time", ">f8"), ("cad", ">i4"), ("raw", ">i4", (10, 512)),
                      ("cal", ">f4", (10, 512)), ("err", ">f4", (10, 512))])
    assert dtype.itemsize == header["NAXIS1"] == 61452
    assert header["TDIM3"] == header["TDIM4"] == "(512,10)"
    start = f.tell() + 8170 * dtype.itemsize
    arr = np.frombuffer(fetch(URL, BLOCK, start, 510 * dtype.itemsize), dtype=dtype)
    assert np.array_equal(arr["cad"], np.arange(961526, 962036))
    c = 1405 - header["SCCSC"]
    gain = header["GAINC"] / (header["INT_TIME"] * header["NREADOUT"])
    np.savez_compressed(EXTRACT, time=arr["time"], cad=arr["cad"], gain=gain,
                        raw=arr["raw"][:, :, c:c+2], cal=arr["cal"][:, :, c:c+2])


def measure(d, sm):
    select = abs(d[TARGET + "_TIME"] - T0) < 8/24
    cad = d[TARGET + "_CADENCENO"][select]
    i = np.searchsorted(sm["cad"], cad)
    assert len(cad) == 480 and np.array_equal(sm["cad"][i], cad)
    t = d[TARGET + "_TIME"][select]
    np.testing.assert_allclose(sm["time"][i], t - d[TARGET + "_TIMECORR"][select],
                               atol=1e-9, rtol=0)
    h = (t - T0)*24
    core = abs(h) < 1.368
    raw, cal = sm["raw"][i], sm["cal"][i]
    assert np.all(raw[:, :2] == -1) and np.isnan(cal[:, :2]).all()
    assert np.all(raw[:, 2:] > 0) and np.isfinite(cal[:, 2:]).all()
    raw_rate = raw[:, 2:].astype(float) * sm["gain"]
    change = excess(h, (raw_rate - cal[:, 2:]).mean(1))
    print("Valid rows 2061–2068. Raw excess by row:", excess(h, raw_rate)[core].mean((0, 2)))
    print("Smear raw minus calibrated excess by column:", change[core].mean(0))
    for center in (-1, 1):
        inside = abs(h - center) < .5
        print("Hour, samples, 1405 minus 1406:", center, inside.sum(),
              np.mean(change[inside, 0] - change[inside, 1]))
    outputs = [cad, h, *change.T]
    names = ["cadence", "hours", "correction_1405", "correction_1406"]
    for tic, center in zip(PEERS, (1382.532, 1134.299, 791.987), strict=True):
        x, y, gain = d[tic + "_meta"]
        mask = d[tic + "_mask"]
        rows = (abs(y + np.arange(mask.shape[0]) - center) > 2.5) & ~mask.any(1)
        cols = np.isin(x + np.arange(mask.shape[1]), [1405, 1406])
        stamp_cad = d[tic + "_CADENCENO"]
        use = np.isin(stamp_cad, cad)
        matched = np.isin(cad, stamp_cad)
        assert np.array_equal(stamp_cad[use], cad[matched]) and cols.sum() == 2

        def read(key):
            return d[tic + "_" + key][use][:, rows][:, :, cols].astype(float).mean(1)

        obs = excess(h[matched], gain*read("RAW_CNTS") - read("FLUX") - read("FLUX_BKG"))
        delta = obs - change[matched]
        print(tic, len(obs), "RMS difference", np.sqrt(np.mean(delta**2)),
              "correlation", np.corrcoef(obs.ravel(), change[matched].ravel())[0, 1])
        result = np.full_like(change, np.nan)
        result[matched] = obs
        outputs.extend(result.T)
        names.extend([f"{tic}_1405", f"{tic}_1406"])

    # A changing sky or real transfer smear can also affect raw science counts.
    # Estimate their net change away from the star on the same two columns.
    mask = d[TARGET + "_mask"]
    gain = d[TARGET + "_meta"][2]
    u = d[TARGET + "_RAW_CNTS"][select].astype(float)
    reference = excess(h, gain * u[:, [2, 7, 8, 9, 10], 4:6].mean((1, 2)))
    f = d[TARGET + "_FLUX"][select].astype(float)[:, mask].mean(1)
    b = d[TARGET + "_FLUX_BKG"][select].astype(float)[:, mask].mean(1)
    measured = -excess(h, f + b)
    predicted = change.mean(1) - reference
    print("Per pixel: change, reference, estimate, observed before sky (e-/s):",
          [float(v[core].mean()) for v in (change.mean(1), reference, predicted, measured)])
    outputs.extend([reference, predicted, measured])
    names.extend(["reference_raw_excess", "estimated_loss", "observed_loss"])
    with (HOME / "paper/collateral.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(names)
        w.writerows(zip(*outputs, strict=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true")
    if parser.parse_args().download:
        download()
    with np.load(CACHE / "extract.npz") as target, np.load(EXTRACT) as smear:
        measure(target, smear)
