"""All plotted data come from the included measured and calculated tables."""

from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np
import pandas as pd

P = Path(__file__).resolve().parents[1]
R = P / "results"
F = P / "paper" / "figures"
F.mkdir(parents=True, exist_ok=True)
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.labelsize": 9.5,
        "axes.titlesize": 10,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8,
        "legend.frameon": False,
        "axes.linewidth": 0.75,
        "lines.linewidth": 1.3,
        "lines.markersize": 5,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42,
    }
)


def data(n):
    return pd.read_csv(R / (n + ".csv"))


def page(height=2.95):
    return plt.subplots(1, 2, figsize=(7.15, height), layout="constrained")


def stop(fig, key):
    fig.savefig(
        F / (key + ".pdf"),
        bbox_inches="tight",
        pad_inches=0.02,
        metadata=dict(CreationDate=None, ModDate=None),
    )
    plt.close(fig)


def title(ax, txt):
    ax.set_title(txt, loc="left", pad=6)


def optics():
    fig, (a, b) = page()
    s = data("scales").iloc[0]
    z = data("metric")
    r = z.r
    a.axvspan(4, s.outer, color=".87")
    a.plot(r, z.barrier * s.bo**2, "k-")
    u = np.linspace(2 * s.adm, 8, 400)
    a.plot(u, (1 - 2 * s.adm / u) * s.bo**2 / u**2, "k--", lw=1.05)
    a.axhline((s.bo / 8.89137) ** 2, color=".25", ls=":", lw=1)
    a.text(6.04, 1.143, "return ray", ha="center", fontsize=8)
    a.annotate(
        "inner",
        xy=(3, 1.143),
        xytext=(2.42, 1.27),
        arrowprops=dict(arrowstyle="-", lw=0.7),
        fontsize=8,
    )
    a.annotate(
        "outer",
        xy=(3 * s.adm, 1.00),
        xytext=(5.87, 0.66),
        arrowprops=dict(arrowstyle="-", lw=0.7),
        fontsize=8,
    )
    a.text(4.48, 0.36, "shell", rotation=90, ha="center", fontsize=8)
    a.set(
        xlabel=r"Radius  $r/M_c$",
        ylabel=r"Optical potential  $b_o^2 A/r^2$",
        xlim=(2, 8),
        ylim=(0, 1.38),
    )
    title(a, "(a) Two unstable light rings")
    t = data("images").query("radius==9 and angle==90 and order<=6")
    for j, (nm, f) in enumerate(
        [("Shared paths", t.branch != "return"), ("Shell returns", t.branch == "return")]
    ):
        v = t[f]
        b.vlines(v.delay_s / 60, 1e-8, v.rel, color=".45", linewidth=0.8, linestyle=["-", "--"][j])
        b.plot(v.delay_s / 60, v.rel, ["ko", "k^"][j], mfc=["k", "white"][j], label=nm)
    b.annotate(
        "20.9 min",
        xy=(20.86, 0.007),
        xytext=(23, 0.08),
        arrowprops=dict(arrowstyle="-", lw=0.8),
        fontsize=8,
    )
    b.set(
        yscale="log",
        ylim=(1e-8, 2.3),
        xlim=(-1, 40),
        xlabel="Delay from direct image (min)",
        ylabel="Fluence / direct fluence",
    )
    b.legend(loc="lower left", borderaxespad=0.2)
    title(b, "(b) Face-on point flash")
    stop(fig, "optics")


def light():
    fig, axs = plt.subplots(
        3, 2, figsize=(7.15, 4.22), layout="constrained", width_ratios=[1.72, 1]
    )
    obs = data("constructed_drivers")
    ac = data("acf")
    for j, ((day, g), lab) in enumerate(zip(obs.groupby("day"), ["Mar 21", "Apr 5", "Apr 7"])):
        a, b = axs[j]
        v = g.S_filled.where(g.available)
        a.plot(g.t_s / 60, v, "k-", lw=0.58)
        a.axhline(0, color=".5", lw=0.5)
        a.set(xlim=(-6, 560))
        a.text(
            0.025,
            0.83,
            lab,
            transform=a.transAxes,
            fontsize=8.5,
            bbox=dict(facecolor="white", edgecolor="none", pad=1),
        )
        u = ac[(ac.day == day) & (ac.key == "S")]
        b.axhline(0, color=".5", lw=0.5)
        b.plot(u.seconds / 60, u.value, "k-", lw=0.98)
        b.axvline(1252 / 60, color="k", lw=0.85, ls="--")
        b.set(xlim=(14, 28), ylim=(-0.30, 0.30), xticks=[15, 18, 21, 24, 27], yticks=[-0.2, 0, 0.2])
        if not j:
            title(a, "(a) Measured F210M light curves")
            title(b, "(b) Curvature correlation")
        if j == 1:
            a.set_ylabel(r"Aperture change ($\mu$Jy)")
            b.set_ylabel("Paired correlation")
        if j == 2:
            a.set_xlabel("Minutes since visit start")
            b.set_xlabel("Lag (min)")
        if j != 2:
            a.tick_params(labelbottom=False)
            b.tick_params(labelbottom=False)
    stop(fig, "light")


def limits():
    fig, (a, b) = page(3.20)
    s = data("scale_check")
    h = data("half").query("day!='all'").copy()
    x = np.arange(3)
    for r, label, fmt, off in [
        (s.query("scenario=='local_M32'"), "Smooth", "o", -0.21),
        (h, "Equal mix", "s", 0),
        (s.query("scenario=='local_OU'"), "Rough", "^", 0.21),
    ]:
        a.errorbar(
            x + off,
            r["median"],
            yerr=[r["median"] - r.lower, r.upper - r["median"]],
            ls="none",
            marker=fmt,
            mfc="white",
            color="k",
            capsize=2,
            lw=1.0,
            label=label,
        )
    for i, y in enumerate(h.observed):
        a.plot([i - 0.34, i + 0.34], [y, y], "k-", lw=1.8, label="Observed" if i == 0 else None)
    a.set(
        xticks=x,
        xticklabels=["Mar 21", "Apr 5", "Apr 7"],
        ylim=(0.7, 10.9),
        xlim=(-0.5, 2.5),
        ylabel=r"Curvature energy ratio  $V_8/V_4$",
        xlabel="JWST visit in 2024",
    )
    a.legend(ncols=2, fontsize=7.8, loc="upper left", columnspacing=1)
    title(a, "(a) Checking a second time scale")
    d = data("power_curve")
    for key, ls, label, marker in [
        ("separate", "-", "Both separately", "D"),
        ("local_OU", "--", "Rough", "^"),
        ("local_M32", "-.", "Smooth", "o"),
        ("flat_M32", ":", "Stationary", "s"),
    ]:
        z = d[d.scenario == key]
        b.plot(z.copies, z.power, color="k", ls=ls, label=label)
        b.plot(
            z.copies.iloc[[0, -1]],
            z.power.iloc[[0, -1]],
            color="k",
            marker=marker,
            mfc="white",
            ms=4,
            ls="none",
        )
    b.axhline(0.80, color=".55", lw=0.8)
    b.set(
        xticks=[1, 10, 20, 30, 40],
        ylim=(0, 0.92),
        xlim=(0, 40),
        ylabel="Optimal power at 5% size",
        xlabel="Independent three-visit campaigns",
    )
    b.legend(loc="lower right", fontsize=7.7)
    title(b, "(b) Known covariance, simulated design")
    stop(fig, "sensitivity")


def experiment():
    fig, (a, b) = page()
    d = data("flare_profiles").query("day=='2024-03-21' and block==0")
    t = (d.local_s - 240) / 60
    a.plot(t, d.vacuum, "k-", label="Vacuum only", lw=1.2)
    a.plot(t, d.shell, "k--", label="With shell", dashes=[4, 2])
    a.set(
        yscale="log",
        ylim=(0.002, 200),
        xlim=(-4, 37),
        xlabel="Minutes from direct maximum",
        ylabel=r"Added aperture signal ($\mu$Jy)",
    )
    a.legend(loc="upper right", fontsize=8)
    a.annotate(
        "First extra pair",
        xy=(20.87, 1.02),
        xytext=(30, 0.08),
        ha="center",
        arrowprops={"arrowstyle": "-", "lw": 0.8},
        fontsize=8,
    )
    title(a, "(a) Artificial flare, same direct peak")
    f = data("flare_blocks")
    for key, nm, m in [("S", "Source", "ko"), ("T", "Field star", "k^")]:
        v = f[f.key == key]
        # A positive offset must be less than margin0. A negative one must exceed -margin1.
        mag = np.abs(v.base) / np.where(v.base >= 0, v.margin0, v.margin1)
        b.plot(np.arange(len(v)) + 1, mag, m, mfc="white" if key == "T" else "k", label=nm, ms=4.5)
    b.axhspan(0.02, 1, color=".91", zorder=-2)
    b.axhline(1, color="k", lw=0.9, ls="--")
    for xx in (6.5, 15.5):
        b.axvline(xx, color=".45", lw=0.8, ls=":")
    b.set(
        yscale="log",
        ylim=(0.022, 2200),
        xlim=(0.2, 24.8),
        xticks=[3.5, 11, 20],
        xticklabels=["Mar 21", "Apr 5", "Apr 7"],
        xlabel="Consecutive blocks by visit",
        ylabel="Absolute background / margin",
    )
    b.legend(loc="upper left", fontsize=8, ncols=2, columnspacing=0.9)
    title(b, "(b) Which blocks resolve the pair?")
    stop(fig, "pulse")


if __name__ == "__main__":
    optics()
    light()
    limits()
    experiment()
