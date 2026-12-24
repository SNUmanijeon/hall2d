"""Recover approximate binned fields from the supplied AIAA 2021-3412 PDF."""
import argparse
import csv
from pathlib import Path

import numpy as np
import pymupdf


# Pixel rectangles in the PDF's embedded image objects, not rendered page units.
# Each row specifies field, y range, x ranges, colorbar sample column, top and
# bottom of full-width bins, lower threshold, upper threshold and bin width.
X3 = [(212, 1050), (1146, 1986), (2073, 2913), (2993, 3845)]
X4 = [(l + 4, r + 4) for l, r in X3]
PANELS = [
    (4, (1359, 4086), "baseline", [10], [
        ("phi", (290, 1345), [(15, 1070)], 1146, 428, 1149, 2.5, 5, 0.25),
        ("ne", (290, 1345), [(1380, 2434)], 2507, 481, 1129, 0, 4.5, 0.5),
        ("Te", (290, 1345), [(2745, 3800)], 3878, 459, 1166, 0.4, 1.3, 0.1),
    ]),
    (5, (2940, 4078), "energy", [1, 3, 7, 15], [
        ("phi", (226, 1064), X3, 3908, 401, 973, 2.5, 5, 0.25),
        ("ne", (1133, 1973), X3, 3908, 1317, 1832, 0, 4.5, 0.5),
        ("Te", (2040, 2881), X3, 3908, 2261, 2635, 1, 1.6, 0.1),
    ]),
    (6, (2000, 4079), "isothermal", [1, 3, 7, 15], [
        ("phi", (227, 1065), X4, 3912, 402, 974, 3.5, 8.5, 0.5),
        ("ne", (1134, 1974), X4, 3912, 1319, 1834, 0, 4.5, 0.5),
    ]),
]


def read_bar(image, x, top, bottom, count):
    """Sample green at the centers of each color band, including end caps."""
    h = (bottom - top) / count
    ys = [bottom + h / 4, *np.linspace(bottom - h / 2, top + h / 2, count),
          top - h / 4]
    colors = np.array([np.median(image[round(y)-4:round(y)+5, x-8:x+9, 1])
                       for y in ys])
    if not (np.diff(colors) < -8).all():
        raise ValueError(f"Expected distinct descending green values, got {colors}")
    return (colors[1:] + colors[:-1]) / 2


def average_axis(a, size=64):
    """Average piecewise-constant pixels onto equal intervals, axis 0."""
    edges = np.linspace(0, len(a), size + 1)
    i = np.minimum(edges.astype(int), len(a) - 1)
    integral = np.vstack([np.zeros(a.shape[1]), a.cumsum(axis=0)])
    samples = integral[i] + (edges - i)[:, None] * a[i]
    return np.diff(samples, axis=0) * (size / len(a))


def summary(a):
    """Center, mean, peak, quarter-turn mismatch and m = 1 and 4 amplitudes."""
    n = len(a)
    r = n // 2
    c4 = np.linalg.norm(a - np.rot90(a)) / np.linalg.norm(a)
    theta = np.arange(256) * (2 * np.pi / 256)
    x, y = (n - 1) / 2 + 0.3 * n * np.array([np.cos(theta), np.sin(theta)])
    i, j = x.astype(int), y.astype(int)
    dx, dy = x - i, y - j
    ring = ((1 - dy) * ((1 - dx) * a[j, i] + dx * a[j, i + 1])
            + dy * ((1 - dx) * a[j + 1, i] + dx * a[j + 1, i + 1]))
    spec = abs(np.fft.rfft(ring)) / ring.sum()
    return a[r-1:r+1, r-1:r+1].mean(), a.mean(), a.max(), c4, spec[1], spec[4]


def density_bar(time):
    """Alternative calibration from the green-channel histogram peaks.

    Both magnetized figures have a different number of density bands
    at 1, 3 and 7 us from what their single shared legend suggests.
    """
    if time == 1:
        colors = np.array([240, 219, 199, 175, 141, 111, 74, 35, 0])
    elif time in (3, 7):
        colors = np.array([240, 225, 210, 196, 179, 153, 130, 108, 81, 53, 26, 0])
    else:
        colors = np.array([240, 223, 208, 192, 168, 141, 117, 91, 57, 29, 0])
    return (colors[1:] + colors[:-1]) / 2


def digitize(path, out, density_by_band=False):
    rows, maps = [], {}
    with pymupdf.open(path) as doc:
        for pg, shape, case, times, panels in PANELS:
            targets = [im for im in doc[pg - 1].get_images() if im[2:4] == shape[::-1]]
            if len(targets) != 1:
                raise ValueError(f"Expected one {shape} image on p. {pg}. Check PDF edition.")
            pix = pymupdf.Pixmap(doc, targets[0][0])
            image = np.frombuffer(pix.samples, dtype=np.uint8).reshape(*shape, 3)
            for field, (y0, y1), xs, x, top, bottom, lo, hi, step in panels:
                count = round((hi - lo) / step)
                bar = read_bar(image, x, top, bottom, count)
                for t, (left, right) in zip(times, xs, strict=True):
                    thresholds = density_bar(t) if density_by_band and field == "ne" else bar
                    count = len(thresholds) - 1
                    upper = lo + count * step
                    # End caps saturate; interior colors are intervals.
                    levels = np.r_[lo, lo + step * (0.5 + np.arange(count)), upper]
                    channel = image[y0:y1, left:right, 1]
                    idx = np.digitize(channel, thresholds)
                    values = levels[idx]
                    field_map = average_axis(average_axis(values[::-1]).T).T
                    maps[f"{case}_{t}_{field}"] = field_map.astype(np.float32)
                    metrics = [*summary(field_map), lo, upper, step,
                               (idx == 0).mean(), (idx == count + 1).mean()]
                    rows.append([case, t, field, *(f"{v:.6g}" for v in metrics)])
    out.mkdir(exist_ok=True, parents=True)
    with (out / "panels.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("case t_us field center mean peak c4 m1 m4 lo hi step f_lo f_hi".split())
        writer.writerows(rows)
    np.savez_compressed(out / "maps.npz", **maps)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--density-by-band", action="store_true",
                        help="sensitivity test using 0.5 per observed density band")
    args = parser.parse_args()
    if args.density_by_band and args.out is None:
        parser.error("choose a separate --out directory for this test")
    digitize(args.pdf, args.out or Path(__file__).parent, args.density_by_band)
