"""Print-ready plates from the released tables."""

from extraction import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize

plt.rcParams.update(
    {
        "font.size": 9.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.65,
        "axes.labelsize": 9.5,
        "axes.titlesize": 10,
        "axes.titleweight": "bold",
        "pdf.fonttype": 42,
        "font.family": "DejaVu Sans",
        "legend.frameon": False,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "lines.linewidth": 1.1,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
    }
)
s = read(out / "summary.csv")
c = read(out / "cells.csv")
w = read(root / "Stage51_Window_Results.csv")
z = read(root / "Stage51_Light_Curves.csv")
days = sorted(z.day.unique())[1:]
labels = ["March 21", "April 5", "April 7"]


def finish(f, name):
    f.savefig(
        root / "figures" / (name + ".pdf"),
        bbox_inches="tight",
        pad_inches=0.04,
        metadata={"CreationDate": None},
    )
    plt.close(f)


def get(d, sample="OA", k="A", cohort="outside", x="SW"):
    return s[
        (s.day == d) & (s["sample"] == sample) & (s.subset == cohort) & (s.x == x) & (s.y == k)
    ].iloc[0]


def main():
    f, axs = plt.subplots(1, 2, figsize=(7.3, 2.35), sharey=True, layout="constrained")
    for ax, co, title in zip(
        axs, ["outside", "out_faint"], ["Outside the 96-minute run", "Fainter windows outside"]
    ):
        for j, day in enumerate(days):
            for k, dy, marker, fc in [("O", -0.125, "o", "w"), ("A", 0.125, "s", "k")]:
                a = get(day, k=k, cohort=co)
                ax.errorbar(
                    a.r,
                    2 - j + dy,
                    xerr=[[a.r - a.r_lo], [a.r_hi - a.r]],
                    fmt=marker,
                    color="k",
                    mfc=fc,
                    ms=5,
                    capsize=2,
                )
        ax.axvline(0, color=".55", ls=":", zorder=-1)
        ax.set(
            yticks=[2, 1, 0],
            yticklabels=labels,
            xlim=(-0.12, 1.01),
            ylim=(-0.36, 2.36),
            xticks=[0, 0.25, 0.5, 0.75, 1],
            xlabel="Residual correlation",
            title=title,
        )
        ax.grid(axis="x", lw=0.4, color=".85")
        ax.set_axisbelow(True)
    finish(f, "summary")


def geom():
    m = read(out / "maps.csv")
    q = read(out / "response.csv")
    f, (ax, ab) = plt.subplots(
        1, 2, figsize=(7.2, 3.05), layout="constrained", gridspec_kw={"width_ratios": [1, 1.2]}
    )
    a = m[(m.day == days[-1]) & (m.object == "SgrA")]
    ax.scatter(a.x, a.y, c=".88", s=9)
    b = a[a.wing12]
    ax.scatter(b.x, b.y, s=115, facecolors="none", edgecolors=".6", marker="s", label="Earlier 12")
    for k, marker, face in [("O", "o", "w"), ("A", "s", "k"), ("B", "^", "w")]:
        b = a[a.footprint == k]
        ax.scatter(b.x, b.y, marker=marker, facecolors=face, edgecolors="k", s=47, label=k)
    ax.scatter(a.xc.iloc[0], a.yc.iloc[0], marker="+", color="k", s=100, lw=1.5)
    ax.set(
        xlim=(324, 332),
        ylim=(309, 316),
        xticks=[325, 327, 329, 331],
        yticks=[310, 312, 314, 316],
        xlabel="Subarray x (pixel)",
        ylabel="Subarray y (pixel)",
        title="Source footprints",
    )
    ax.set_aspect("equal")
    ax.legend(
        loc="upper left",
        fontsize=8,
        ncol=2,
        handletextpad=0.15,
        columnspacing=0.35,
        borderpad=0,
        facecolor="white",
        frameon=True,
        edgecolor="none",
    )
    for d, lab, sty, mk in zip(days, labels, ["-", "--", ":"], ["o", "s", "^"]):
        b = q[(q.day == d) & (q.channel == "A") & (q.hi - q.lo < 70000)]
        ab.plot(
            np.arange(4),
            100 * b.accepted / b.n,
            ls=sty,
            marker=mk,
            ms=5,
            mfc=("k" if mk == "s" else "white"),
            color="k",
            label=lab,
        )
    ab.set(
        ylim=(-5, 106),
        ylabel="Accepted integrations (%)",
        xticks=np.arange(4),
        xticklabels=["≤27", "27–30", "30–35", ">35"],
        xlabel="First-read proxy (thousand DN/s)",
        title="Pair A availability",
    )
    ab.legend(loc="upper right", fontsize=8.5)
    ab.grid(axis="y", color=".87", lw=0.45)
    finish(f, "geometry")


def levels():
    f, axes = plt.subplots(3, 1, figsize=(7.35, 4.7), layout="constrained", sharex=True)
    for ax, d, lab in zip(axes, days, labels):
        u = w[(w.day == d) & (w["sample"] == "OA") & (w.x == "SW") & (w.y == "A")]
        lo = u[u.dominant].window.min() * 12
        ax.axvspan(lo, lo + 96, color=".9")
        ax.plot(u.window * 12 + 6, u.level, "k.-", ms=3, lw=0.85)
        for j in u.loc[u.ok, "window"]:
            ax.plot(
                [j * 12 + 1, j * 12 + 11],
                [0.035, 0.035],
                color="k",
                lw=3,
                solid_capstyle="butt",
                transform=ax.get_xaxis_transform(),
            )
        ax.set_title(lab, loc="left", pad=1)
        ax.margins(y=0.16)
        ax.set_xlim(0, 555)
        ax.set_xticks(np.arange(0, 550, 60))
    axes[1].set_ylabel("Original long-wave level (aperture µJy)")
    axes[-1].set_xlabel("Minutes from first long-wave integration")
    finish(f, "coverage")


def scatter():
    f, axes = plt.subplots(2, 3, figsize=(7.25, 4.05), layout="constrained")
    for j, (d, lab) in enumerate(zip(days, labels)):
        v = c[(c.day == d) & (c["sample"] == "OA")]
        q = w[(w.day == d) & (w["sample"] == "OA") & (w.x == "SW") & (w.y == "A") & ~w.dominant]
        v = v[v.window.isin(q.window) & (v.n > 0)]
        for i, k in enumerate(["A", "O"]):
            ax = axes[i, j]
            a = get(d, k=k)
            ax.axhline(0, color=".8", lw=0.55)
            ax.axvline(0, color=".8", lw=0.55)
            for fl, m, fc in [(False, "o", "w"), (True, "^", "k")]:
                u = v[v.window.isin(q.loc[q.bright == fl, "window"])]
                ax.scatter(
                    u.SW_res, u[k + "_res"], s=10, marker=m, edgecolors="k", facecolors=fc, lw=0.55
                )
            x = np.array([v.SW_res.min(), v.SW_res.max()])
            ax.plot(x, x * a.slope_med, "k--", lw=1)
            ax.text(
                0.045,
                0.93,
                "r = %.3f" % a.r,
                ha="left",
                va="top",
                transform=ax.transAxes,
                fontsize=8.5,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.2),
            )
            if not i:
                ax.set_title(lab)
            if j == 0:
                ax.set_ylabel(k + " residual (µJy)")
            if i:
                ax.set_xlabel("Short residual (µJy)")
            ax.margins(y=0.19)
    finish(f, "scatter")


def spatial():
    h = read(out / "localization.csv")
    f, axes = plt.subplots(
        2, 3, figsize=(7.2, 4.05), layout="constrained", sharex=True, sharey=True
    )
    for j, (day, title) in enumerate(zip(days, labels)):
        for i, k in enumerate(["SW", "star"]):
            a = axes[i, j]
            q = h[(h.day == day) & (h.windows >= 8)]
            vals = (
                q.pivot(index="y", columns="x", values=k + "_r")
                .reindex(index=range(308, 321), columns=range(324, 337))
                .values
            )
            im = a.imshow(
                vals,
                origin="lower",
                extent=[323.5, 336.5, 307.5, 320.5],
                cmap="Greys",
                vmin=-0.5,
                vmax=1,
                interpolation="nearest",
            )
            yy, xx = np.where(~np.isfinite(vals))
            a.scatter(xx + 324, yy + 308, marker="x", color=".55", s=7, lw=0.5)
            a.set(xticks=[325, 330, 335], yticks=[309, 314, 319])
            if i == 0:
                a.set_title(title, pad=3)
            if j == 0:
                a.set_ylabel(["Source  /  y", "Field star  /  y"][i])
            if i:
                a.set_xlabel("Long detector x")
    f.colorbar(im, ax=axes, shrink=0.87, label="Residual correlation", ticks=[-0.5, 0, 0.5, 1])
    finish(f, "local")


def finer():
    v = read(out / "finer.csv")
    f, axs = plt.subplots(1, 3, figsize=(7.25, 2.3), layout="constrained", sharey=True)
    for ax, d, title in zip(axs, days, labels):
        for i, k in enumerate(["cell_line", "same", "next"]):
            for j, (x, y, m, fc) in enumerate(
                [("SW", "A", "s", "k"), ("star", "A", "o", "w"), ("SW", "D", "^", "w")]
            ):
                q = v[
                    (v.day == d)
                    & (v.subset == "outside")
                    & (v["mode"] == k)
                    & (v.x == x)
                    & (v.y == y)
                ].iloc[0]
                ax.errorbar(
                    q.r,
                    2 - i + 0.19 * (1 - j),
                    xerr=[[q.r - q.r_lo], [q.r_hi - q.r]],
                    fmt=m,
                    color="k",
                    mfc=fc,
                    ms=4,
                    lw=0.75,
                    capsize=1.4,
                )
        ax.axvline(0, color=".65", ls=":", lw=1)
        ax.set(
            xlim=(-0.41, 0.67),
            xticks=[-0.3, 0, 0.3, 0.6],
            yticks=[2, 1, 0],
            yticklabels=["Within cell", "Same ID", "Next ID"],
            ylim=(-0.45, 2.45),
            xlabel="Correlation",
            title=title,
        )
    finish(f, "finer")


def september():
    v = c[(c["sample"] == "Sep") & (c.n > 0)]
    f, axes = plt.subplots(2, 3, figsize=(7.2, 3.4), sharex=True, sharey=True, layout="constrained")
    for ax, (i, h) in zip(axes.flat, v.groupby("window")):
        t = w[(w["sample"] == "Sep") & (w.x == "SW") & (w.y == "L23") & (w.window == i)].iloc[0]
        ax.axhline(0, color=".75", lw=0.6)
        for k, m, ls, fc in [("SW_res", "o", "-", "k"), ("L23_res", "s", "--", "w")]:
            a = h[k].values
            ax.plot(
                np.arange(6) * 2 + 1,
                a / np.sqrt((a * a).mean()),
                marker=m,
                color="k",
                ls=ls,
                mfc=fc,
                ms=3.7,
                lw=1,
            )
        ax.set(xticks=[1, 5, 9, 11], ylim=(-2.4, 2.4), yticks=[-2, 0, 2])
        ax.set_title("E%d   /   P%d     r = %.2f" % (i + 1, t.position, t.r), fontsize=9, pad=3)
    f.supxlabel("Minutes into exposure", fontsize=9)
    f.supylabel("Residual / rms", fontsize=9)
    finish(f, "september")


def gallery():
    for d, lab in zip(days + ["2023-09-22"], labels + ["September 22"]):
        a = z[z.day == d]
        sep = d.startswith("2023")
        ks = ["SW", "L23", "star", "R4"] if sep else ["SW", "O", "A", "B", "star", "C1", "D"]
        f, axs = plt.subplots(
            len(ks), 1, figsize=(8, 1.2 * len(ks)), sharex=True, layout="constrained"
        )
        for ax, k in zip(axs, ks):
            ok = a.use_SepField.eq(True) if sep else a.use_OAfield.eq(True)
            if k == "B":
                ok = a.use_OBfield.eq(True)
            t = a.sw_mid_s if k in ("SW", "star") else a.lw_mid_s
            ax.scatter(t / 60, a[k], s=2, color=".65", edgecolors="none")
            ax.scatter(t[ok] / 60, a.loc[ok, k], s=3, color="k", edgecolors="none")
            ax.set_ylabel(k)
        axs[-1].set_xlabel("Minutes after first integration")
        f.suptitle(
            d
            + "     /     "
            + ("Position-relative DN/s" if sep else "Aperture changes in µJy")
            + "     /     Black shows matched field sample",
            fontsize=11,
        )
        finish(f, "series_" + d)


if __name__ == "__main__":
    for func in [main, geom, levels, scatter, spatial, finer, september, gallery]:
        func()
