"""Monochrome figures from measured rows, matched residuals and conditional fits."""

from detector import *
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.5,
        "axes.titlesize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "xtick.direction": "out",
        "pdf.fonttype": 42,
        "font.family": "DejaVu Sans",
        "lines.linewidth": 1.1,
        "legend.frameon": False,
    }
)
day = "2024-04-07"
days = ["2024-03-21", "2024-04-05", day]
names = ["Mar 21", "Apr 5", "Apr 7"]
z = read(root / "Stage52_Light_Curves.csv")
s = read(root / "Stage52_Results.csv")
w = read(out / "windows.csv")
c = read(out / "cells.csv")
a = z[z.day == day]
m = w.query('day==@day and sample=="main" and y=="H"')


def fig(n=1, t=1, h=3.3, **kw):
    return plt.subplots(n, t, figsize=(6.76, h), layout="constrained", **kw)


def savefig(name):
    plt.savefig(root / "figures" / (name + ".pdf"), metadata={"CreationDate": None})
    plt.close()


def zer(ax):
    ax.axhline(0, color=".72", lw=0.65, zorder=-1)


def timeplot():
    f, axs = fig(3, h=4, sharex=True)
    for ax, d, name in zip(axs, days, names):
        b = z[z.day == d]
        h = w.query('day==@d and sample=="main" and y=="H"')
        for rec in h.itertuples():
            if rec.high_test:
                ax.axvspan(rec.window / 5, (rec.window + 1) / 5, color=".89", ec="none")
            if not rec.used:
                ax.axvspan(
                    rec.window / 5,
                    (rec.window + 1) / 5,
                    facecolor="none",
                    edgecolor=".45",
                    hatch="///",
                    lw=0,
                )
        ax.plot(b.sw_mid_s / 3600, b.S, "k-", lw=1.05, label="S   2.1 µm")
        ax.plot(
            b.H_mid / 3600, b.H / 3, ls=(0, (3, 1.4)), color=".3", lw=1.35, label="H / 3   4.8 µm"
        )
        ax.text(0.065, 0.87, name, va="top", transform=ax.transAxes, fontweight="bold")
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
        ax.set_xlim(0, 9.3)
    axs[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    axs[1].set_ylabel("Aperture change (µJy)")
    axs[-1].set_xlabel("Hours since first long-camera integration on each date (2024)")
    savefig("01_visits")


def footprints():
    f, (p, b) = fig(1, 2, 2.79, width_ratios=[1, 1.4])
    for name, key, marker in [
        ("O", "pixel_ids", "s"),
        ("V", "V_pixels", "^"),
        ("U", "U_pixels", "o"),
        ("H", "H_pixels", "s"),
    ]:
        x, y = np.array([q.split(",") for q in a.iloc[0][key].split("|")], int).T
        p.plot(x, y, marker, mec="k", mfc="k" if name in ["O", "U"] else "w", ms=8)
        p.text(
            x.max() + 0.6,
            y.max() if name != "O" else 311.12,
            {"O": "O", "H": "H, J", "U": "U, A", "V": "V, B"}[name],
            va="center",
            fontsize=8.2,
        )
    p.plot(329.783, 314.219, "kx", ms=6)
    p.set(
        xlim=(324, 333),
        ylim=(309.4, 315.2),
        xlabel="Subarray x",
        ylabel="y",
        title="April 7  /  long detector",
        aspect="equal",
    )
    p.set_xticks([325, 327, 329, 331])
    p.set_yticks([310, 312, 314])
    p.grid(color=".87", lw=0.55)
    p.set_axisbelow(True)
    h = (
        read(out / "support.csv")
        .query("day==@day and definition=='proxy'")
        .set_index("band")
        .loc[["low", "mid", "high", "peak"]]
    )
    for i, (k, grey, hatch) in enumerate(
        [("H", ".2", ""), ("A", "white", "///"), ("B", ".60", ""), ("J", "white", "xx")]
    ):
        b.bar(
            np.arange(4) + (i - 1.5) * 0.195,
            100 * h[k] / h.n,
            width=0.176,
            label=k,
            edgecolor="k",
            linewidth=0.65,
            color=grey,
            hatch=hatch,
        )
    b.set_xticks(range(4), ["≤27", "27–30", "30–35", ">35"])
    b.set(
        yticks=[0, 25, 50, 75, 100],
        ylim=(0, 119),
        ylabel="Retained IDs (%)",
        xlabel="First-read proxy (10³ DN/s)",
    )
    b.legend(loc="upper center", ncol=4, handlelength=1.2, columnspacing=1.2)
    savefig("02_support")


def errorbar(ax, x, y, t, mk, col, shift=0, lab=None):
    ax.errorbar(
        x + shift,
        y[t],
        yerr=[y[t] - y[t + "_lo"], y[t + "_hi"] - y[t]],
        fmt=mk,
        color="k",
        mfc=col,
        ms=5,
        capsize=2,
        label=lab,
    )


def states():
    f, (p, b) = fig(1, 2, 2.94)
    d = s.query('sample=="main" and y=="H"')
    for label, sgn, style, cc in [("low", -1, "o", "w"), ("high", 1, "s", "k")]:
        k = d[d.subset == label]
        errorbar(p, np.arange(3), k, "ratio", style, cc, 0.09 * sgn, label.capitalize())
        for j, t in enumerate(["slow", "fast"]):
            errorbar(
                b,
                np.arange(3),
                k,
                t,
                "s" if j == 0 else "o",
                cc,
                sgn * 0.19 + (j - 0.5) * 0.15,
                ("Smooth" if j == 0 else "Residual") if sgn == 1 else None,
            )
    for ax in [p, b]:
        ax.set_xticks(np.arange(3), names)
        ax.set_xlim(-0.43, 2.45)
        ax.grid(axis="y", color=".9", lw=0.6)
        ax.set_axisbelow(True)
        ax.legend(
            ncol=2,
            loc="lower center",
            bbox_to_anchor=(0.5, 1.0),
            columnspacing=1.3,
            handlelength=1.2,
        )
    p.axhline(1, ls="--", color=".2", lw=0.9)
    p.set(ylim=(0.2, 1.05), ylabel="Measured / transferred slope")
    b.set(ylim=(1.5, 6.6), ylabel="H per unit S")
    savefig("03_states")


def trace():
    f, ax = fig(2, h=3.72, sharex=True, height_ratios=[1.6, 1])
    for j in [0, 1]:
        p = ax[j]
        p.axvspan(33 * 12, 41 * 12, color=".92")
        p.axvspan(41 * 12, 42 * 12, facecolor="none", edgecolor=".5", hatch="///", lw=0.5)
        zer(p)
    t = a.sw_mid_s / 60
    ax[0].plot(t, a.S, "k-", label="S")
    ax[0].plot(a.H_mid / 60, a.H / 5.376, "--", color=".35", lw=1.45, label="H / 5.376")
    ax[0].set(ylabel="Change (µJy)", ylim=(-100, 900), xlim=(276, 554))
    ax[0].legend(loc="upper left", ncol=2)
    p = ax[1]
    for k, mk, ls, lab, cc in [
        ("T", "o", "-", "T   short star", "k"),
        ("F", "s", "--", "F / 5   long star", "w"),
    ]:
        v = c.query("day==@day and sample=='field'")
        p.plot(
            2 * v.cell + 1,
            v[k] / (5 if k == "F" else 1),
            ls=ls,
            color="k" if k == "T" else ".4",
            marker=mk,
            ms=2.4,
            mfc=cc,
            lw=0.7,
            label=lab,
        )
    p.set(ylabel="Change (µJy)", xlabel="Minutes since visit start on April 7", ylim=(-3.6, 5))
    p.legend(ncol=2, loc="upper left")
    savefig("04_curves")


def case():
    f, (ax, b) = fig(1, 2, 2.88)
    for p, num, lab, chs in [
        (ax, 41, "early", [("B", 1, "B"), ("S", 0.770, "0.770 S"), ("Q", 0.770, "0.770 Q")]),
        (
            b,
            36,
            "same",
            [
                ("H", 1, "H"),
                ("S", float(m[m.window == 36].beta.iloc[0]), "5.38 S"),
                ("Q", 5.214, "5.21 Q"),
            ],
        ),
    ]:
        r = c[(c.day == day) & (c["sample"] == lab) & (c.window == num)]
        zer(p)
        for j, (k, beta, title) in enumerate(chs):
            p.plot(
                np.arange(6) * 2 + 1,
                r[k + "_r"] * beta,
                marker=["o", "s", "^"][j],
                ls=["-", "--", ":"][j],
                color=["k", ".20", ".4"][j],
                ms=4,
                lw=[1.6, 1, 1.25][j],
                mfc=["k", "white", "white"][j],
                label=title,
            )
        p.set(
            xlabel="Minutes into window " + str(num),
            xticks=[1, 3, 5, 7, 9, 11],
            ylabel="Residual (µJy)",
        )
        p.legend(
            loc="lower center",
            bbox_to_anchor=(0.5, 1.0),
            ncol=3,
            handlelength=1.7,
            columnspacing=0.75,
            handletextpad=0.45,
            fontsize=8.1,
        )
    savefig("05_windows")


def scatter():
    f, (p, q) = fig(1, 2, 2.96)
    for ax, k in [(p, "H"), (q, "O")]:
        r = c.query("day==@day and sample=='main'").merge(
            m[["window", "low_train", "high_test"]], on="window"
        )
        for lab, mk, fill in [("low_train", "o", "white"), ("high_test", "^", "k")]:
            u = r[r[lab]]
            ax.plot(u.S_r, u[k + "_r"], marker=mk, ls="none", mfc=fill, mec="k", ms=3.7, mew=0.65)
        slopes = s.query("day==@day and sample=='main' and y==@k and subset=='high'").iloc[0]
        x = np.array([-85, 85])
        ax.plot(x, slopes.fast * x, "k-", label="High residual")
        ax.set_xlim(-85, 85)
        ax.set_ylim((-182, 182) if k == "H" else (-9.8, 9.8))
        ax.plot(x, slopes.effective_b * x, "k--", label="Low calibration")
        ax.set(xlabel="S residual (µJy)", ylabel=k + " residual (µJy)")
        ax.legend(
            loc="lower center",
            bbox_to_anchor=(0.5, 1),
            ncol=2,
            columnspacing=1,
            handlelength=2,
            fontsize=8,
        )
    savefig("06_scatter")


def dwell():
    f, (p, q) = fig(2, h=3.64)
    d = z[z.day == "2023-04-13"]
    for rec in d.itertuples():
        if rec.integration_number == 1 and rec.higher23:
            p.axvspan(rec.t0_s / 3600, (rec.t0_s + 872) / 3600, color=".89")
    for i, g in d.groupby("segment"):
        p.plot(g.sw_mid_s / 3600, g.S, "k-", lw=1, label="S" if i == 1 else None)
        p.plot(
            g.L1_mid / 3600,
            g.L1 / 10,
            ls="--",
            color=".35",
            lw=1.3,
            label="L1 / 10" if i == 1 else None,
        )
    p.set(
        xlim=(0, 6.5),
        ylabel="Change (DN/s)",
        xlabel="Hours since first integration on April 13, 2023",
    )
    p.legend(loc="upper center", ncol=2)
    v = read(out / "windows23.csv").query('sample=="dither" and x=="S" and y=="L1"')
    for high, g in v.groupby("higher23"):
        q.bar(
            g.segment,
            g.K.abs() / v.K.abs().sum() * 100,
            facecolor="k" if high else "white",
            edgecolor="k",
            linewidth=0.7,
            label="Higher" if high else "Lower",
        )
    q.set(xlim=(0.4, 24.6), xticks=range(1, 25), ylabel="Share of |K| (%)", xlabel="Dwell number")
    q.legend(ncol=2, loc="upper right")
    savefig("07_dither")


if __name__ == "__main__":
    for run in [timeplot, footprints, states, trace, case, scatter, dwell]:
        run()


def simultaneous():
    f, axs = fig(1, 2, 2.72)
    v = read(out / "cells23.csv").query("sample=='rawpair'")
    w23 = read(out / "windows23.csv").query(
        "sample=='rawpair' and x=='P2' and y=='L2' and higher23"
    )
    for p, subset, title in zip(
        axs,
        [w23[w23.segment == 6], w23[w23.segment != 6]],
        ["Dwell 6", "Other seven higher dwells"],
    ):
        zer(p)
        p.axvline(0, color=".8", lw=0.6)
        b = v.merge(subset[["window", "beta"]], on="window")
        x = b.P2_r * b.beta
        l = max(abs(x).max(), abs(b.L2_r).max()) * 1.11
        p.plot([-l, l], [-l, l], ls="--", color=".45", lw=1)
        p.plot(x, b.L2_r, "ko", ms=4, label="Target")
        p.plot(b.W2_r * b.beta, b.L2_r, "ks", mfc="white", mew=0.9, ms=3.6, label="Short star")
        p.set(
            title=title,
            xlim=(-l, l),
            ylim=(-l, l),
            xlabel="Scaled short residual (DN/s)",
            ylabel="L2 residual (DN/s)",
        )
        p.xaxis.set_major_locator(MaxNLocator(nbins=5))
        p.yaxis.set_major_locator(MaxNLocator(nbins=5))
    axs[0].legend(loc="upper left", handletextpad=0.3)
    savefig("08_matched")


if __name__ == "__main__":
    simultaneous()
