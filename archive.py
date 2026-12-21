"""Create an offline extract from public TESS files or a local survey cache."""
import argparse
import csv
import hashlib
import io
import time
from pathlib import Path
from urllib.request import Request, urlopen

from astropy.io import fits
import numpy as np

HOME = Path(__file__).resolve().parent
INPUT = HOME / "inputs"
CACHE = HOME / ".cache"


def fetch(url, sha, start=None, size=None):
    if not url.startswith("https://stpubdata.s3.amazonaws.com/tess/public/"):
        raise ValueError("Unexpected archive host")
    path = CACHE / sha
    if path.exists():
        data = path.read_bytes()
    else:
        request = Request(url)
        if start is not None:
            request.add_header("Range", f"bytes={start}-{start+size-1}")
        for attempt in range(3):
            try:
                with urlopen(request, timeout=90) as response:
                    if start is not None:
                        expected = f"bytes {start}-{start+size-1}/"
                        if response.status != 206 or not response.headers["Content-Range"].startswith(expected):
                            raise ValueError("Unexpected byte range")
                    data = response.read()
                break
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(2 ** attempt)
    if hashlib.sha256(data).hexdigest() != sha:
        raise ValueError(f"Archive checksum mismatch: {url}")
    if not path.exists():
        path.write_bytes(data)
    return data


def strip(row, snapshot):
    if snapshot:
        name = row["url"].split("/")[-1].split("-")[0]
        with np.load(snapshot / "iris" / f"{name}.npz") as data:
            h = fits.Header.fromstring(str(data["hdr"]))
            assert str(data["url"]) == row["url"] and str(data["head_sha"]) == row["head_sha"]
            block = data["counts"].astype(">i4").tobytes()
    else:
        header = io.BytesIO(fetch(row["url"], row["head_sha"], 0, 23040))
        fits.Header.fromfile(header)
        h = fits.Header.fromfile(header)
        start = header.tell() + 2018 * 2136 * 4
        assert start == int(row["start"])
        block = fetch(row["url"], row["sha"], start, int(row["length"]))
    assert hashlib.sha256(block).hexdigest() == row["sha"]
    assert [h[k] for k in ("CAMERA", "CCD", "DQUALITY", "BFROWS", "BFROWE", "SMROWS", "SMROWE")] == [
        1, 1, 0, 2049, 2058, 2059, 2068]
    return h.tostring(), np.frombuffer(block, dtype=">i4").reshape(60, 2136)


def extract(snapshot):
    CACHE.mkdir(mode=0o700, exist_ok=True)
    with (INPUT / "iris.csv").open() as f:
        frames = list(csv.DictReader(f))
    with (INPUT / "iris_peers.csv").open() as f:
        targets = list(csv.DictReader(f))
    assert len(frames) == 97 and len(targets) == 5
    headers, counts = zip(*(strip(row, snapshot) for row in frames))
    # Locate peaks before cropping for the photometric tests.
    full = np.stack(counts)
    edge = full[:, :40, 44:2092]
    changes = edge - np.median(edge, axis=0)
    peak = changes.reshape(len(full), -1).argmax(1)
    output = dict(headers=np.asarray(headers, dtype="S"), counts=full[:, :, 1380:1430],
                  edge_peaks=np.c_[peak % 2048 + 45, peak // 2048 + 2019])
    for row in targets:
        tid = row["tic"]
        content = ((snapshot / "follow" / f"tp{tid}_46.fits").read_bytes()
                   if snapshot else fetch(row["url"], row["sha"]))
        assert hashlib.sha256(content).hexdigest() == row["sha"]
        with fits.open(io.BytesIO(content)) as hd:
            assert hd[0].header["TICID"] == int(tid) and hd[0].header["SECTOR"] == 46
            tab, h = hd[1].data, hd[1].header
            select = (abs(tab["TIME"] - 2563.268) < .42) & (tab["QUALITY"] == 0)
            for key in ("FLUX", "FLUX_BKG", "RAW_CNTS", "TIME", "TIMECORR", "CADENCENO"):
                output[f"{tid}_{key}"] = tab[key][select]
            output[f"{tid}_mask"] = (hd[2].data & 2) > 0
            output[f"{tid}_meta"] = [h["1CRV5P"], h["2CRV5P"],
                                     h["GAINC"] / (h["INT_TIME"] * h["NREADOUT"])]
            # Retain full-sector pixels for the injection and reference image.
            if tid == "27550937":
                m = output[f"{tid}_mask"]
                good = (tab["QUALITY"] == 0) & np.isfinite(tab["TIME"])
                output["sector_t"] = tab["TIME"][good]
                output["sector_f"] = tab["FLUX"][good][:, m].astype(float).mean(1)
                output["sector_flux"] = tab["FLUX"][good]
                output["sector_raw"] = tab["RAW_CNTS"][good]
                assert h["1CRVL5"] == h["RA_OBJ"] and h["2CRVL5"] == h["DEC_OBJ"]
                output["stellar"] = [h["CROWDSAP"], h["FLFRCSAP"],
                                     h["1CRPX5"] - 1, h["2CRPX5"] - 1]
    np.savez_compressed(CACHE / "extract.npz", **output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, help="Use pre-existing survey cache instead of MAST")
    extract(parser.parse_args().snapshot)
