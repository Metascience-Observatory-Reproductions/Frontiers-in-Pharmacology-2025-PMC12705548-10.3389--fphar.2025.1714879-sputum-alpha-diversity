"""Draw the Table S3 values on the published Figure 1A (box plots of Shannon, Simpson, Pielou)
and Figure 1B (regression residuals against fitted Shannon), and count how well they agree.

Figure 1 is a raster image. It is read from the article PDF (sources/PMC12705548.1.pdf, from
the PMC Open Access bucket). The axis calibration comes from the labelled grid lines of each
panel (pixel rows and columns written below as constants); nothing is fitted to the data.

Writes overlays/figure_1A_overlay.png, overlays/figure_1B_overlay.png and figure_comparison.csv.
"""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pymupdf
from scipy import ndimage

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "PMC12705548.1.pdf"
OUT = HERE / "overlays"
FIG1_XREF = 480        # the Figure 1 image object on PDF page 4 (1799 x 1229 pixels)

# --- axis calibration: pixel position of two labelled grid lines per axis -----------------
# Each pair is (value, pixel) for the outermost labelled grid lines that are visible.
CAL = {
    "Shannon": ((3.8, 111.0), (2.4, 489.0)),      # grid lines at 3.8 and 2.4 (y)
    "Simpson": ((0.975, 86.0), (0.825, 450.5)),   # grid lines at 0.975 and 0.825 (y)
    "Pielou": ((0.975, 85.0), (0.800, 495.5)),    # grid lines at 0.975 and 0.800 (y)
    "1B_x": ((3.0, 277.0), (3.5, 846.5)),         # grid lines at 3.0 and 3.5 (x)
    "1B_y": ((0.8, 685.5), (-0.6, 1132.5)),       # grid lines at 0.8 and -0.6 (y)
}
# Box centres (x pixels): a quarter and three quarters of each panel's frame width
FRAME_X = {"Shannon": (89.0, 564.5), "Simpson": (703.5, 1179.0), "Pielou": (1317.5, 1793.0)}
TICKS = {"Shannon": [2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0],
         "Simpson": [0.825, 0.85, 0.875, 0.9, 0.925, 0.95, 0.975],
         "Pielou": [0.8, 0.825, 0.85, 0.875, 0.9, 0.925, 0.95, 0.975]}
LABELS = {"Shannon": ("normals 0-39: 3 + 0.25 z", "normals 40-52: 3.6 + 0.25 z"),
          "Simpson": ("min(1 - 0.2 u, 0.95), u 72-111", "min(1 - 0.12 u, 0.98), u 112-124"),
          "Pielou": ("min(Shannon / ln 20, 0.95)", "min(Shannon / ln 25, 0.98)")}
TOL_PX = 3.0           # agreement tolerance in pixels (converted to axis units in the output)
SHOW_TICK_MARKS = False  # True draws a mark at every labelled tick to check the calibration


def to_px(key, v):
    (v0, p0), (v1, p1) = CAL[key]
    return p0 + (np.asarray(v, float) - v0) * (p1 - p0) / (v1 - v0)


def px_per_unit(key):
    (v0, p0), (v1, p1) = CAL[key]
    return abs((p1 - p0) / (v1 - v0))


def load_figure():
    doc = pymupdf.open(PDF)
    img = doc.extract_image(FIG1_XREF)
    pix = pymupdf.Pixmap(img["image"])
    a = np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, pix.n)[..., :3]
    return a.copy()


def read_table():
    rows = list(csv.DictReader(open(HERE / "table_s3_alpha_per_sample.csv", encoding="utf-8")))
    cmp_rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
    return rows, cmp_rows


def box_stats(v):
    """Seaborn / matplotlib box plot: quartiles by linear interpolation, whiskers at the most
    extreme values within 1.5 IQR of the box."""
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    iqr = q3 - q1
    lo = v[v >= q1 - 1.5 * iqr].min()
    hi = v[v <= q3 + 1.5 * iqr].max()
    return {"Q1": q1, "median": med, "Q3": q3, "lower whisker": lo, "upper whisker": hi}


def published_lines(a, cx, y0=53, y1=508):
    """Pixel rows of the horizontal grey lines drawn across a box (box edges, median, caps)."""
    grey = a.max(2) < 130
    cnt = grey[y0:y1, int(cx - 90):int(cx + 90)].sum(1)
    rows = [i + y0 for i in range(len(cnt)) if cnt[i] > 60]
    runs = []
    for r in rows:
        if runs and r - runs[-1][-1] <= 1:
            runs[-1].append(r)
        else:
            runs.append([r])
    return [float(np.mean(r)) for r in runs]


def dark_blobs(a, cx, y0=53, y1=508, half=70):
    dark = a.max(2) < 50
    sub = dark[y0:y1, int(cx - half):int(cx + half)]
    lab, n = ndimage.label(sub)
    return [(o[0].start + y0, o[0].stop - 1 + y0) for o in ndimage.find_objects(lab)]


def main():
    OUT.mkdir(exist_ok=True)
    a = load_figure()
    rows, cmp_rows = read_table()
    ics = np.array([r["Group"] == "ICS" for r in rows])
    reproduced = {c: np.array([r[f"{c}_diff"] == "0" for r in cmp_rows]) for c in ("Shannon", "Simpson", "Pielou", "FEV1_percent", "CAT")}
    summary = []

    # ---------------- Figure 1A ----------------
    fig, axes = plt.subplots(2, 1, figsize=(13, 9.6), dpi=110)
    crop = a[0:560, 0:1799]
    for ax in axes:
        ax.imshow(crop)
        ax.set_xticks([]); ax.set_yticks([])
    axes[0].set_title("Figure 1A as published", fontsize=11)
    ax = axes[1]
    n_val = n_dot = n_blob = n_blob_ok = 0
    worst_box = 0.0
    for metric in ("Shannon", "Simpson", "Pielou"):
        v = np.array([float(r[metric]) for r in rows])
        L, R = FRAME_X[metric]
        tol = TOL_PX / px_per_unit(metric)
        if SHOW_TICK_MARKS:
            for t in TICKS[metric]:
                ax.plot([L - 12, L], [to_px(metric, t)] * 2, color="magenta", lw=1)
        for gi, (mask, cx) in enumerate([(ics, L + 0.25 * (R - L)), (~ics, L + 0.75 * (R - L))]):
            vals = v[mask]
            rep = reproduced[metric][mask]
            # file values: a dash at each value's height across the jitter band
            blobs = dark_blobs(a, cx)
            for val, ok in zip(vals, rep):
                y = to_px(metric, val)
                ax.plot([cx - 55, cx + 55], [y, y], color="red" if ok else "blue", lw=0.6, alpha=0.85)
                n_val += 1
                n_dot += any(b0 - TOL_PX <= y <= b1 + TOL_PX for b0, b1 in blobs)
            for b0, b1 in blobs:
                n_blob += 1
                n_blob_ok += any(b0 - TOL_PX <= to_px(metric, val) <= b1 + TOL_PX for val in vals)
            # box statistics recomputed from the file, against the published lines
            st = box_stats(vals)
            lines = published_lines(a, cx)
            for name, sv in st.items():
                y = to_px(metric, sv)
                ax.plot([cx - 100, cx + 100], [y, y], color="black", lw=1.1, ls=(0, (4, 3)))
                if lines:
                    worst_box = max(worst_box, min(abs(y - p) for p in lines) / px_per_unit(metric))
            ax.text(cx, 44, LABELS[metric][gi], ha="center", va="top", fontsize=6.5, color="red",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.5))
    ax.plot([], [], color="red", lw=1.2, label="Table S3 value reproduced by replay.py (dash at its height)")
    ax.plot([], [], color="black", lw=1.4, ls=(0, (4, 3)), label="Q1, median, Q3 and whisker ends recomputed from Table S3")
    ax.legend(loc="upper center", fontsize=8, framealpha=0.95, ncol=2, bbox_to_anchor=(0.5, -0.01))
    t1a = (f"Fig. 1A: {n_dot} of {n_val} Table S3 values have a plotted dot at their height (±{TOL_PX:.0f} px); "
           f"{n_blob_ok} of {n_blob} dot groups match a Table S3 value; box lines within {worst_box:.4f}")
    ax.set_title(t1a.replace("; dot", ";\ndot"), fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "figure_1A_overlay.png")
    plt.close(fig)
    summary.append({"panel": "1A", "plotted": n_blob, "file_values": n_val, "agree": n_dot,
                    "tolerance": f"{TOL_PX:.0f} px (Shannon ±{TOL_PX / px_per_unit('Shannon'):.3f}, Simpson ±"
                                 f"{TOL_PX / px_per_unit('Simpson'):.4f}, Pielou ±{TOL_PX / px_per_unit('Pielou'):.4f})",
                    "result": t1a.split(": ", 1)[1] + " axis units (largest gap between a recomputed box line and the nearest published line)."})

    # ---------------- Figure 1B ----------------
    sh = np.array([float(r["Shannon"]) for r in rows])
    X = np.c_[np.ones(len(sh)), ics.astype(float), [float(r["FEV1_percent"]) for r in rows], [float(r["CAT"]) for r in rows]]
    beta, *_ = np.linalg.lstsq(X, sh, rcond=None)
    fitted = X @ beta
    resid = sh - fitted
    rep_b = reproduced["Shannon"] & reproduced["FEV1_percent"] & reproduced["CAT"]
    px, py = to_px("1B_x", fitted), to_px("1B_y", resid)
    im = a.astype(int)
    blue = (np.abs(im - np.array([76, 114, 176])).sum(2) < 90)
    region = blue[662:1156, 182:928]
    lab, nb = ndimage.label(region)
    objs = ndimage.find_objects(lab)
    hit = 0
    for x, y in zip(px, py):
        xi, yi = int(round(x)), int(round(y))
        hit += blue[yi - 3:yi + 4, xi - 3:xi + 4].any()
    blob_ok = 0
    for o in objs:
        y0, y1 = o[0].start + 662, o[0].stop - 1 + 662
        x0, x1 = o[1].start + 182, o[1].stop - 1 + 182
        blob_ok += any(x0 - TOL_PX <= x <= x1 + TOL_PX and y0 - TOL_PX <= y <= y1 + TOL_PX for x, y in zip(px, py))
    fig, axes = plt.subplots(2, 1, figsize=(9, 12.5), dpi=110)
    crop = a[600:1229, 0:1000]
    for ax in axes:
        ax.imshow(crop, extent=(0, 1000, 1229, 600))
        ax.set_xticks([]); ax.set_yticks([])
    axes[0].set_title("Figure 1B as published", fontsize=11)
    ax = axes[1]
    if SHOW_TICK_MARKS:
        for t in [3.0, 3.1, 3.2, 3.3, 3.4, 3.5]:
            ax.plot([to_px("1B_x", t)] * 2, [1156, 1168], color="magenta")
    ax.scatter(px[rep_b], py[rep_b], s=60, facecolors="none", edgecolors="red", linewidths=1.0,
               label="(fitted, residual) recomputed from reproduced Table S3 values")
    if (~rep_b).any():
        ax.scatter(px[~rep_b], py[~rep_b], s=60, facecolors="none", edgecolors="blue", linewidths=1.0, label="other Table S3 rows")
    ax.text(to_px("1B_x", 3.25), 1105, "Shannon: normals 0-52; FEV1_percent and CAT: normals 53-158 (in order of use)\n(fit of Table S5: Shannon ~ ICS + FEV1_percent + CAT)",
            ha="center", fontsize=8, color="red", bbox=dict(facecolor="white", edgecolor="none", pad=1))
    ax.legend(loc="upper center", fontsize=8.5, framealpha=0.95, bbox_to_anchor=(0.5, -0.01))
    tx = TOL_PX / px_per_unit("1B_x")
    ty = TOL_PX / px_per_unit("1B_y")
    t1b = (f"Fig. 1B: {hit} of {len(px)} recomputed residuals have a plotted dot within ±{TOL_PX:.0f} px "
           f"(±{tx:.4f} fitted, ±{ty:.3f} residual); {blob_ok} of {nb} dot groups match")
    ax.set_title(t1b.replace("; ", ";\n"), fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "figure_1B_overlay.png")
    plt.close(fig)
    summary.append({"panel": "1B", "plotted": nb, "file_values": len(px), "agree": hit,
                    "tolerance": f"{TOL_PX:.0f} px (±{tx:.4f} fitted, ±{ty:.3f} residual)",
                    "result": t1b.split(": ", 1)[1] + " (OLS Shannon ~ ICS + FEV1_percent + CAT, as Table S5)."})

    with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    for s in summary:
        print(f"Figure {s['panel']}: {s['result']}")


if __name__ == "__main__":
    main()
