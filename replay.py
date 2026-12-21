"""Rebuild the note and Figure 1 measurements from the public archive extract."""
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

HOME = Path(__file__).resolve().parent
OUTPUT = HOME / "paper"
T0 = 2563.268
TARGET = "27550937"
PEERS = ["6860930", "7023421", "21183333"]
COL = np.arange(1381, 1431)
AP = np.isin(COL, [1405, 1406])
SIDE = (abs(COL - 1405.5) > 8) & (abs(COL - 1405.5) < 22)


def track(data):
    raw = (HOME / "inputs/horizons.json").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == "740106430ee6045aae03a1cd720cd4d7f509358cad71a085ce7b96df36b36bb7"
    text = json.loads(raw)["result"]
    assert "TESS (spacecraft)" in text and "7 Iris" in text
    rows = text.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    jd, ra, dec = np.array([[float(row.split(",")[i]) for i in (0, 3, 4)] for row in rows]).T
    headers = [fits.Header.fromstring(row.decode()) for row in data["headers"]]
    times = [(h["TSTART"] + h["TSTOP"]) / 2 - h["BARYCORR"] for h in headers]
    utc = Time(2457000 + np.array(times), format="jd", scale="tdb").utc.jd
    assert jd.min() < utc.min() < utc.max() < jd.max()
    coord = np.c_[np.interp(utc, jd, ra), np.interp(utc, jd, dec)]
    xy = np.array([WCS(h, naxis=2).all_world2pix([p], 1)[0] for h, p in zip(headers, coord)])
    gain = np.array([h["GAINC"] / (86400 * h["LIVETIME"]) for h in headers])
    t = data[TARGET + "_TIME"]
    center = Time(2457000 + T0 - np.interp(T0, t, data[TARGET + "_TIMECORR"]),
                  format="jd", scale="tdb").utc
    print("Spacecraft UTC at catalog center:", center.iso)
    return utc, 24 * (utc - center.jd), xy, gain


def excess(hour, values, span=8):
    """Per-pixel deviations above a line fitted on the two shoulders."""
    outer = (abs(hour) > 2.47) & (abs(hour) < span)
    design = np.c_[np.ones(len(hour)), hour]
    flat = values.reshape(len(hour), -1)
    fit = np.linalg.lstsq(design[outer], flat[outer], rcond=None)[0]
    return (flat - design @ fit).reshape(values.shape)


def differential(v):
    return v - np.median(v[:, SIDE], axis=1, keepdims=True)


def column_sweep(data, utc, raw):
    """Test motion in other images with the two target columns excluded."""
    columns = np.arange(1397, 1417)
    stamps = []
    for tic in PEERS + ["27550916"]:
        x, _, convert = data[tic + "_meta"]
        t = data[tic + "_TIME"] - data[tic + "_TIMECORR"].astype(float)
        times = Time(2457000 + t, format="jd", scale="tdb").utc.jd
        change = (data[tic + "_RAW_CNTS"].astype(float)*convert
                  - data[tic + "_FLUX"].astype(float) - data[tic + "_FLUX_BKG"])
        change -= np.median(change, axis=0)
        change[:, data[tic + "_mask"]] = np.nan
        by_column = np.nanmedian(change, axis=1)
        field = np.full((len(utc), len(columns)), np.nan)
        j = int(x) - columns[0]
        for i, mid in enumerate(utc):
            take = abs(times-mid) < 5/1440
            assert take.sum() in (4, 5)
            field[i, j:j+by_column.shape[1]] = by_column[take].mean(0)
        stamps.append(field)
    keep = ~np.isin(columns, [1405, 1406])

    def center(a):
        a = a - np.median(a, axis=0)
        return a - np.median(a, axis=1, keepdims=True)

    observed = center(np.nanmedian(stamps, axis=0)[:, keep])
    assert np.isfinite(observed).all()
    comparison = []
    for offset in range(-15, 15):
        expected = center(raw[:, columns[keep]-COL[0]+offset])
        for reverse in (False, True):
            y = expected[::-1] if reverse else expected
            r = np.corrcoef(observed.ravel(), y.ravel())[0, 1]
            rms = np.mean((observed-y)**2)**.5
            comparison.append((offset, reverse, float(r), float(rms)))
    with (OUTPUT / "sweep.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["offset", "reversed", "correlation", "rms_e_s_pix"])
        w.writerows(comparison)
    print("Sweep at zero offset:", [r for r in comparison if r[0] == 0])
    print("Best match:", min(comparison, key=lambda r: r[-1]))


def camera(data, utc, hour, gain):
    """Bin two-minute data in spacecraft time, omitting quality flags."""
    def get(tic):
        t = data[tic + "_TIME"] - data[tic + "_TIMECORR"].astype(float)
        times = Time(2457000 + t, format="jd", scale="tdb").utc.jd
        groups = abs(utc[:, None] - times) < 5 / 1440
        assert np.all(np.isin(groups.sum(1), [4, 5]))
        assert groups.sum(0).max() == 1
        def bin_field(key):
            z = data[tic + "_" + key].astype(float)
            return np.stack([z[g].mean(0) for g in groups])
        return bin_field, data[tic + "_mask"], data[tic + "_meta"]

    read, mask, (x, y, _) = get(TARGET)
    j, i = np.where(mask)
    assert set(x + i) == {1405, 1406} and set(y + j) == {1742, 1743} and mask.sum() == 4
    flux = read("FLUX")[:, mask].mean(1)
    sky = read("FLUX_BKG")[:, mask].mean(1)
    estimates = []
    for tic in PEERS:
        read, aperture, (x, y, _) = get(tic)
        # Fixed physical rows, more than 2.5 pixels from the other stars.
        col = np.arange(aperture.shape[1]) + x
        row = np.arange(aperture.shape[0]) + y
        center = {"6860930": 1382.532, "7023421": 1134.299, "21183333": 791.987}[tic]
        safe = (abs(row - center) > 2.5) & ~aperture.any(1)
        affected = np.isin(col, [1405, 1406])
        assert safe.sum() >= 3 and affected.sum() == 2
        delta = excess(hour, read("FLUX") + read("FLUX_BKG"))
        columns = np.median(delta[:, safe], axis=1)
        estimates.append(np.median(columns[:, abs(col - 1405.5) > 3], axis=1)
                         - columns[:, affected].mean(1))
    peer = np.mean(estimates, axis=0)
    z = data["counts"].astype(float) * gain[:, None, None]
    column_sweep(data, utc, np.median(z[:, 40:50], axis=1))
    smear = differential(excess(hour, np.median(z[:, 40:50], axis=1)))
    science = differential(np.median(excess(hour, z[:, :16]), axis=1))
    return flux, sky, peer, smear, science, z


def sector_controls(data):
    """Non-overlapping 16-hour windows; use the same depth contrast on the native grid."""
    hours = 24 * (data["sector_t"] - T0)
    v = data["sector_f"]
    results = []
    for k in range(-60, 61):
        t = hours - 16*k
        use = (abs(t) < 8) & np.isfinite(v)
        core = abs(t[use]) < 1.368
        side = abs(t[use]) > 2.47
        if core.sum() < 75 or (t[use] < -2.47).sum() < 150 or (t[use] > 2.47).sum() < 150:
            continue
        value = -100 * excess(t[use], v[use])[core].mean()/np.median(v[use][side])
        results.append((k, T0 + k * 16/24, core.sum(), side.sum(), value))
    with (OUTPUT / "controls.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["offset_windows", "center_btjd", "core_count", "baseline_count", "loss_pct"])
        w.writerows(results)
    loss = np.array([r[-1] for r in results if r[0] != 0])
    print("Native event:", [r for r in results if r[0] == 0])
    print("Native controls: count, median, SD, min, max", len(loss), np.median(loss),
          loss.std(ddof=1), loss.min(), loss.max())


def plot(h, xy, smear, target, model, peer):
    navy, rust, teal = "#142e48", "#b74416", "#006b68"
    plt.rcParams.update({"font.size": 9.4, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.labelcolor": navy, "text.color": navy, "axes.edgecolor": navy,
                         "xtick.color": navy, "ytick.color": navy, "axes.linewidth": .7})
    fig = plt.figure(figsize=(7.0, 5.2), layout="constrained")
    grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.85], height_ratios=[1.65, 1])
    a, b, c = fig.add_subplot(grid[:, 0]), fig.add_subplot(grid[0, 1]), fig.add_subplot(grid[1, 1])
    show = (COL >= 1399) & (COL <= 1413)
    image = a.imshow(smear[:, show], aspect="auto", origin="lower", interpolation="nearest",
                     extent=[1398.5, 1413.5, h[0]-1/12, h[-1]+1/12], cmap="magma", vmin=-.4, vmax=3.2)
    a.plot(xy[:, 0], h, "--", lw=1.2, color="cyan", label="7 Iris")
    for x in [1404.5, 1406.5]:
        a.axvline(x, lw=.75, color="white", alpha=.8)
    a.legend(loc="upper right", frameon=False, labelcolor="white")
    a.set(xlabel="Detector column", ylabel="Hours from catalog center", xticks=[1400, 1405, 1410])
    a.ticklabel_format(useOffset=False)
    a.set_title("(a) Smear-row excess", loc="left", size=10)
    cb = fig.colorbar(image, ax=a, location="bottom", pad=.025, aspect=20, ticks=[0, 1, 2, 3])
    cb.set_label(r"e$^{-}$ s$^{-1}$ pixel$^{-1}$")
    for ax in (b, c):
        ax.axvspan(-1.368, 1.368, color="#e5ebf0", zorder=-3)
        ax.axhline(0, color="#647882", lw=.8, zorder=-1)
        ax.set(xlim=(-8.2, 8.3), xticks=np.arange(-8, 9, 2))
    b.scatter(h, target, color=navy, s=9, label="TIC 27550937", zorder=3)
    b.plot(h, model, color=rust, lw=1.45, label="Raw estimate")
    b.plot(h, peer, color=teal, lw=1.3, ls="--", label="Other stamps")
    b.set_title("(b) Loss before sky subtraction", loc="left", size=10)
    b.set_ylabel("Loss (%)")
    b.set_ylim(min(-1.4, min(target)-.15), max(4.7, max(target)+.2))
    b.legend(loc="upper left", frameon=False, fontsize=8.2)
    c.scatter(h, target - model, color=navy, s=9)
    c.set(ylabel="Residual (%)", xlabel="Hours from catalog center")
    c.set_title("(c) Target minus raw estimate", loc="left", size=10)
    fig.savefig(OUTPUT / "iris.jpg", dpi=500, pil_kwargs={"quality": 97, "subsampling": 0})
    fig.savefig(HOME / ".cache" / "preview.png", dpi=145)


def main():
    with np.load(HOME / ".cache/extract.npz") as data:
        sector_controls(data)
        utc, h, xy, gain = track(data)
        flux, sky, peer, smear, science, z = camera(data, utc, h, gain)
        px = data["edge_peaks"]
    im = z[:, :40] - np.median(z[:, :40], axis=0)
    peak = im.reshape(len(h), -1).argmax(1)
    narrow = np.c_[peak % 50 + 1381, peak // 50 + 2019]
    on = xy[:, 1] <= 2058.5
    assert np.array_equal(px[on], narrow[on])
    dist = np.linalg.norm(px - xy, axis=1)
    assert on.sum() == 64 and dist[on].max() < .71
    print("On detector, buffer, max error:", on.sum(), (on & (xy[:, 1] > 2048.5)).sum(), dist[on].max())
    print("Nearest image:", h[np.argmin(abs(h))], xy[np.argmin(abs(h))], px[np.argmin(abs(h))])
    core = abs(h) < 1.368
    outer = (abs(h) > 2.47) & (abs(h) < 8)
    scale = 100 / np.median(flux[outer])
    sap = -excess(h, flux) * scale
    target = -excess(h, flux + sky) * scale
    print("Sky-subtracted target loss (%):", sap[core].mean())
    net = (smear - science) * scale
    model = net[:, AP].mean(1)
    peer *= scale
    print("Core, baseline, reference e-/s/pixel:", core.sum(), outer.sum(), 100 / scale)
    print("Target, estimate, residual, other stamps (%):",
          [float(v[core].mean()) for v in (target, model, target-model, peer)])
    rms = np.mean((target[:, None] - (net[:, :-1] + net[:, 1:])/2)**2, axis=0)**.5
    print("Best five pairs, left column and rms:", [(int(COL[i]), float(rms[i])) for i in rms.argsort()[:5]])
    for span in [6, 8]:
        for cut in [0, 1, 5]:
            zsm = np.sort(z[:, 40:50], axis=1)
            center = np.median(zsm, axis=1) if cut == 5 else zsm[:, cut:10-cut].mean(1)
            sm = differential(excess(h, center, span))
            sci = differential(np.median(excess(h, z[:, :16], span), axis=1))
            pred = (sm-sci)[:, AP].mean(1) * scale
            print("Span, trim, model, observed:", span, cut, pred[core].mean(),
                  -excess(h, flux + sky, span)[core].mean()*scale)
    with (OUTPUT / "series.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["jd_utc", "hours", "col", "row", "peak_col", "peak_row", "on_detector",
                    "sap_pct", "loss_pct", "raw_pct", "peer_pct", "residual_pct"] +
                   [f"smear_e_s_pix_{x}" for x in COL])
        w.writerows(np.c_[utc, h, xy, px, on, sap, target, model, peer, target-model, smear])
    plot(h, xy, smear, target, model, peer)


if __name__ == "__main__":
    main()
