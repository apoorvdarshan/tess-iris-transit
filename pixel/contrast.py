"""Offline TIC 27550937 S46 check. Positive depths indicate dimming."""
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.special import ndtr

src = Path(__file__).resolve().parents[1] / ".cache/extract.npz"
with np.load(src) as d:
    t = (d["sector_t"] - 2563.268) * 24
    flux = d["sector_flux"].astype(float)
    raw = d["sector_raw"].astype(float)
    assert np.isfinite(flux).all() and raw.min() > 0
    x0, y0, gain = d["27550937_meta"]
    raw *= gain
    crowd, fraction, xc, yc = d["stellar"]
    ap = d["27550937_mask"]
    y, x = np.indices(ap.shape)
    assert np.array_equal(ap, np.isin(y, [4, 5]) & np.isin(x, [4, 5]))
    assert (x0, y0) == (1401, 1738)

# Freeze both spatial models outside the event window. Fit a separable
# pixel-integrated Gaussian with a free constant in each column.
ref = np.median(flux[abs(t) > 8], axis=0)
roi = np.s_[2:7, 3:7]


def project(a):
    return a - a.mean(axis=0)


def profile(p):
    cx, cy, sx, sy, scale = p
    def pixel(r, s):
        return ndtr((r + .5) / s) - ndtr((r - .5) / s)
    return scale * pixel(x - cx, sx) * pixel(y - cy, sy)


fit = least_squares(lambda p: project((ref - profile(p))[roi]).ravel(),
                    [4.5, 4.2, .7, .7, 450],
                    bounds=([4, 4, .3, .3, 100], [5, 5, 1.3, 1.3, 1000]))
assert fit.success
print("Gaussian x,y,sx,sy,total (stamp, zero-based):", fit.x.round(4))
star = crowd * ref[ap].sum()
model = profile(fit.x)
model *= star / model[ap].sum()

# Independent spatial shape for injection: circular Moffat (beta=3) at the
# header position, width set by the header's predicted aperture throughput.
grid = (np.arange(24) + .5) / 24 - .5
r2 = (x[..., None, None] - xc + grid)**2 + (y[..., None, None] - yc + grid[:, None])**2


def moffat(alpha):
    return 2 / (np.pi * alpha**2) * ((1 + r2 / alpha**2)**-3).mean((-2, -1))


width = brentq(lambda a: moffat(a)[ap].sum() - fraction, .3, 3)
inj = star * moffat(width) / fraction
print("Moffat x,y,alpha,aperture e-/s:", np.round([xc, yc, width, inj[ap].sum()], 4))

psf = np.zeros_like(ref)
psf[roi] = project(model[roi])
box = ap.astype(float)
box[[2, 7, 8, 9, 10], 4:6] = -2 / 5
weights = np.stack([ap, psf, box])
assert np.allclose(weights[1:].sum(axis=1), 0)
norm = (weights * model).sum((1, 2))
norm[0] = ref[ap].sum()  # uncorrected SAP uses total aperture light
weights *= 1e6 / norm[:, None, None]
names = ["SAP", "PSF", "box", "raw_PSF", "raw_box"]


def extract(z, u):
    return np.column_stack([np.einsum("tyx,kyx->tk", z, weights),
                            np.einsum("tyx,kyx->tk", u, weights[1:])])


# Space controls 16 h apart. No shared cadences or overlap with event.
rows = []
for center in range(-240, 369, 16):
    sel = abs(t - center) < 8
    dt = t[sel] - center
    core = abs(dt) < .36 * 3.8
    side = abs(dt) > .65 * 3.8
    if core.sum() < 78 or min((side & (dt < 0)).sum(), (side & (dt > 0)).sum()) < 155:
        assert center != 0
        continue
    z, u = flux[sel], raw[sel]
    # Shoulder-only linear interpolation to core-mean time.
    A = np.column_stack([np.ones_like(dt), dt])
    w = -core.astype(float) / core.sum()
    w[side] = A[core].mean(0) @ np.linalg.pinv(A[side])
    series = extract(z, u)
    depth = w @ series
    loss = .019 * np.clip((1.9 - abs(dt)) / .5, 0, 1)[:, None, None] * inj
    recovered = w @ extract(z - loss, u - loss)
    row = dict(center_h=center, n_core=int(core.sum()), n_side=int(side.sum()))
    row.update(zip(names, depth))
    row.update(zip([k + "_injected" for k in names], recovered))
    rows.append(row)
    if center == 0:
        # Event-local uncertainty: cluster signed depth contributions by half hour.
        resid = series - A @ np.linalg.lstsq(A[side], series[side], rcond=None)[0]
        resid[core] += depth
        blocks = np.floor(dt * 2)
        block_err = np.linalg.norm([w[blocks == b] @ resid[blocks == b]
                                    for b in np.unique(blocks)], axis=0)

with Path(__file__).with_name("depths.csv").open("w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    for r in rows:
        writer.writerow({k: round(v, 2) for k, v in r.items()})

event, = [r for r in rows if r["center_h"] == 0]
controls = [r for r in rows if r["center_h"] != 0]
print(event["n_core"], event["n_side"], "core/side;", len(controls), "controls; ppm")
print("method event block_err injected delta | null median MAD*1.4826 min max | injected min median max")
for i, key in enumerate(names):
    null = np.array([r[key] for r in controls])
    added = [r[key + "_injected"] for r in controls]
    med = np.median(null)
    print(key, np.round([event[key], block_err[i], event[key + "_injected"],
                         event[key + "_injected"] - event[key], med,
                         1.4826 * np.median(abs(null - med)), min(null), max(null),
                         min(added), np.median(added), max(added)]).astype(int))
