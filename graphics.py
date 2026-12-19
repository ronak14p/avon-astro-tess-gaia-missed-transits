"""Paper panels. All values are computed from the cached observations or trial results."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import ScalarFormatter
from scipy.stats import binned_statistic

import search as se

A, B = 278683844, 349275562
navy, teal, coral, pale = "#16354D", "#007D79", "#C34A24", "#93B1BB"
plt.rcParams.update(
    {
        "font.size": 9.5,
        "text.color": navy,
        "axes.labelcolor": navy,
        "axes.edgecolor": "#95A6AB",
        "xtick.color": navy,
        "ytick.color": navy,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
        "axes.titlesize": 10,
        "axes.titlepad": 7,
        "legend.frameon": False,
        "legend.fontsize": 8.4,
        "axes.axisbelow": True,
        "grid.color": "#E0E9EB",
        "grid.linewidth": 0.6,
    }
)


def draw(folder, T):
    def save(name):
        plt.savefig(
            folder / (name + ".png"),
            dpi=210,
            facecolor="white",
            metadata={"Software": "Matplotlib"},
        )
        plt.close()

    def row(n=2, height=3):
        return plt.subplots(1, n, figsize=(7.2, height), layout="constrained")[1]

    s, a, near, fu = (
        T["sample"].set_index("tic"),
        T["vetting"],
        T["neighbors"],
        T["followup"],
    )
    ax, bx = row()
    for g, col, title in [
        (s[~s.selected], pale, "Excluded"),
        (s[s.selected & (s.population == "blind")], teal, "Blind"),
        (s[s.selected & (s.population != "blind")], coral, "Catalogued"),
    ]:
        ax.scatter(
            g.bp_rp,
            g.phot_g_mean_mag + 5 * np.log10(g.parallax) - 10,
            c=col,
            s=10,
            label=title,
        )
        bx.scatter(g.Tmag, g.ruwe, c=col, s=9)
    ax.invert_yaxis()
    ax.legend(loc="lower left")
    ax.set(
        xlabel="Gaia BP − RP (mag)",
        ylabel="Absolute G (mag)",
        title="A   Colour–magnitude diagram",
    )
    bx.axhline(1.4, color=navy, lw=1, ls="--")
    bx.set(
        xlabel="TESS magnitude",
        ylabel="RUWE",
        yscale="log",
        title="B   Astrometric screening",
    )
    bx.set_yticks([1, 1.4, 3, 10], ["1", "1.4", "3", "10"])
    save("sample")
    ax, bx = row(height=2.65)
    for i, axis, c in [(A, ax, teal), (B, bx, coral)]:
        for k in (1, 2):
            with np.load(se.RAW / f"lc/{i}_{k}.npz") as d:
                y = d["PDCSAP_FLUX"]
                good = (d["QUALITY"] == 0) & np.isfinite(y)
                t = d["TIME"][good]
                y = 1000 * (y[good] / np.median(y[good]) - 1)
                axis.scatter(t, y, c=pale, s=0.08, alpha=0.35)
                edges = np.arange(t.min(), t.max(), 0.12)
                avg = binned_statistic(t, y, statistic="median", bins=edges).statistic
                axis.plot(edges[:-1] + 0.06, avg, color=c, lw=0.95)
        axis.set(
            title=f"TIC {i}",
            xlabel="BTJD (days)",
            ylim=(-3.5, 3.5) if i == A else (-15, 15),
        )
        axis.grid(axis="y")
    ax.set_ylabel("Relative PDCSAP (ppt)")
    save("lightcurves")
    sets = {}
    for i in (A, B, 231840927, 142149242):
        lc, c = se.prepare(s.loc[i])
        for _, r in a[a.tic == i].iterrows():
            sets[i, r.iteration] = (lc, r)
            lc = lc[
                :, np.abs(se.phase(lc[0], r.period, r.t0)) > 0.8 * r.duration_h / 24
            ]
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 3.95), layout="constrained")
    for rowno, i in enumerate([A, B]):
        for j in (1, 2):
            ax = axes[rowno, j - 1]
            lc, r = sets[i, j]
            _, y = se.peak(lc)
            col = teal if i == A else coral
            ax.plot(se.PERIODS, y, c=navy, lw=0.45)
            ax.scatter(r.period, y.max(), color=col, s=22, zorder=4)
            ax.set(
                xscale="log",
                xlim=(0.62, 15.8),
                title=f"TIC {i}   /   pass {j}   ·   {r.period:.3f} d",
            )
            ax.set_xticks([0.7, 1, 2, 4, 8, 15], ["0.7", "1", "2", "4", "8", "15"])
            if j == 1:
                ax.set_ylabel("Box S/N")
            if rowno == 1:
                ax.set_xlabel("Period (days)")
    save("periodograms")

    def fold(ax, i, j, parity=False):
        lc, r = sets[i, j]
        t, y = lc[:2]
        dx = se.phase(t, r.period, r.t0) * 24
        width = min(2 * r.duration_h, 0.47 * r.period * 24)
        mask = np.abs(dx) < width
        group = np.rint((t - r.t0) / r.period).astype(int) % 2 if parity else lc[5] - 1
        edges = np.linspace(-width, width, 26)
        for k, col in enumerate([teal, coral]):
            ok = mask & (group == k)
            mean = binned_statistic(dx[ok], y[ok], bins=edges).statistic
            label = (["Even", "Odd"] if parity else ["Sector 1", "Sector 2"])[k]
            ax.plot(
                (edges[1:] + edges[:-1]) / 2,
                mean,
                "o-",
                ms=3.1,
                lw=1.05,
                color=col,
                label=label,
            )
        ax.axvspan(-r.duration_h / 2, r.duration_h / 2, color=pale, alpha=0.18)
        ax.axhline(0, lw=0.6, c=navy)
        ax.set(xlabel="Hours from centre", title=f"TIC {i}   /   {r.period:.4f} d")

    ax, bx = row(height=2.8)
    fold(ax, A, 1)
    fold(bx, A, 2)
    ax.set_ylabel("Relative flux (ppm)")
    ax.legend(loc="lower left", fontsize=7)
    save("controls")
    ax, bx = row(height=2.85)
    fold(ax, B, 1, True)
    fold(bx, 231840927, 1, True)
    ax.set_ylabel("Relative flux (ppm)")
    bx.legend(loc="lower left", fontsize=7)
    save("parity")
    axes = row(height=3.35)
    for ax, i in zip(axes, [A, B]):
        h = near[near.tic == i]
        depth = sets[i, 1][1].depth_ppm
        capable = h.ratio / (1 + h.ratio) * 1e6 >= depth
        ax.add_patch(plt.Circle((0, 0), 60, fill=False, color=pale))
        for pick, col in [(~capable, pale), (capable, coral)]:
            ax.scatter(
                h.east[pick], h.north[pick], s=14 + 800 * h.ratio[pick] ** 0.5, c=col
            )
        ax.scatter(0, 0, c=navy, marker="*", s=135)
        ax.set(
            aspect="equal",
            xlim=(65, -65),
            ylim=(-65, 65),
            xlabel="East offset (arcsec)",
            title=f"TIC {i}   /   {capable.sum()} flux matches",
        )
        ax.grid()
    axes[0].set_ylabel("North offset (arcsec)")
    save("neighbors")
    axes = row(height=2.9)
    for ax, i in zip(axes, [A, B]):
        for j, col in [(1, teal), (2, coral)]:
            q = fu[(fu.tic == i) & (fu.iteration == j) & (fu.sector > 0)]
            ax.errorbar(
                q.sector + 0.12 * (j - 1.5),
                q.depth,
                q.noise,
                fmt="o-",
                ms=4.4,
                lw=1.1,
                c=col,
                label=f"{q.period.iloc[0]:.3f} d",
            )
        ax.axvspan(0.6, 2.5, color=pale, alpha=0.17)
        ax.axhline(0, c=navy, lw=0.65)
        ax.set(xlabel="Sector", title=f"TIC {i}", xticks=range(1, 7), ylim=(-265, 840))
        ax.legend(loc="upper left", ncol=2)
    axes[0].set_ylabel("Fixed-window depth (ppm)")
    save("holdout")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.15), layout="constrained")
    for ax, k, title in zip(
        axes,
        ["detected", "vetted"],
        ["A   Matched threshold peak", "B   All cuts passed"],
    ):
        m = T["recovery"].pivot(index="radius", columns="period", values=k)
        im = ax.imshow(m.values / 80, vmin=0, vmax=1, cmap="viridis", origin="lower")
        ax.set_xticks(range(3), ["1.25", "3.60", "9.70"])
        ax.set_yticks(range(3), ["2", "4", "8"])
        ax.set(xlabel="Injected period (days)", title=title)
        for (u, v), val in np.ndenumerate(m.values):
            ax.text(
                v,
                u,
                f"{val}/80",
                ha="center",
                va="center",
                weight="bold",
                c=navy if val >= 45 else "white",
            )
    axes[0].set_ylabel("Injected radius (Earth radii)")
    fig.colorbar(im, ax=axes, shrink=0.87, label="Recovery fraction")
    save("recovery")
    ax, bx = row(height=2.7)
    points = a[(a.iteration == 1) & (a.population == "blind")]
    ax.scatter(points.snr, points.sde, s=11, c=pale)
    q = points[points.first_fail != "threshold"]
    ax.scatter(q.snr, q.sde, s=14, c=teal)
    ax.axhline(6, lw=0.9, color=navy, ls="--")
    ax.axvline(9, lw=0.9, color=navy, ls="--")
    ax.set(
        title="A   First pass on blind stars",
        xlabel="Box S/N",
        xscale="log",
        ylabel="Robust SDE",
    )
    ax.xaxis.set_major_formatter(ScalarFormatter())
    q = a[(a.population == "blind") & (a.first_fail != "threshold")]
    bx.scatter(q.snr, q.red_snr, s=22, c=teal)
    bx.axhline(7, lw=0.9, color=navy, ls="--")
    bx.set(
        title="B   Both passes above threshold",
        xlabel="Box S/N",
        ylabel="Phase-control S/N",
    )
    save("diagnostics")
