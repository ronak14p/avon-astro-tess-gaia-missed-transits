"""Expand measured quantities from the freshly built survey tables."""

import re
from pathlib import Path

import numpy as np


def write(out, T):
    s = T["sample"].set_index("tic")
    a = T["signals"]
    p = T["vetting"]
    inj = T["synthetic_injections"]
    cell = inj[(inj.period_in == 3.6) & (inj.radius_in == 8)]
    matched = cell[cell.detected]
    cat = T["catalog"]
    f = T["funnel"]
    m = T["modulation"]
    b = s[s.selected & (s.population == "blind")]
    blind = a[a.population == "blind"]
    ctrl = a[a.tic == 278683844]
    rej = a[a.tic == 349275562]
    z = m[m.tic == 349275562].set_index("sector")
    q = m[m.sector <= 2].merge(blind[blind.iteration == 1][["tic", "period"]], on="tic")
    follow = T["followup"]
    counts = T["selection"].set_index("stage").stars.to_dict()
    counts.update(
        blind=len(b),
        drawblind=(~s.toi & ~s.ctoi).sum(),
        known=(s.toi | s.ctoi).sum(),
        nTOI=(s.selected & s.toi).sum(),
        nCTOI=(s.selected & s.ctoi).sum(),
        passone=blind.tic.nunique(),
        matches=a.ephemeris_match.sum(),
        toimat=ctrl.ephemeris_match.sum(),
        ctoimat=a[a.population == "CTOI"].ephemeris_match.sum(),
        toiden=len(cat[cat.selected & cat.in_band & (cat.kind == "TOI")]),
        ctoiden=len(cat[cat.selected & cat.in_band & (cat.kind == "CTOI")]),
        peakn=len(blind),
        null=len(T["candidates"]),
        ebs=s[s.selected].eb.sum(),
        knownpeaks=len(a) - len(blind),
        trials=len(inj),
        nstars=inj.tic.nunique(),
        detect=inj.detected.sum(),
        vetted=inj.vetted.sum(),
        veto=(inj.detected & (inj.first_fail == "blend")).sum(),
        cell_matches=len(matched),
        cell_veto=(matched.first_fail == "blend").sum(),
        nearLS=q[abs(q.period / q.ls_period - 1) < 0.05].tic.nunique(),
        offset=f"{s.offset.max():.4f}",
        distance=f"{s.ps_arcsec.min():.1f}",
        scatter=round(
            p[(p.population == "blind") & (p.iteration == 1)].scatter.median()
        ),
        tall=round(b.Tmag.median(), 2),
        rmed=f"{b.rad.median():.2f}",
        variable=(b.phot_variable_flag == "VARIABLE").sum(),
        lo1=f"{z.loc[1].ls_period:.3f}",
        lo2=f"{z.loc[2].ls_period:.3f}",
        pow1=f"{z.loc[1].ls_power:.2f}",
        pow2=f"{z.loc[2].ls_power:.2f}",
        span=f"{z.loc[1].width_ppt:.1f}",
    )

    def lines(seq):
        return "\n".join(x + r" \\" for x in seq)

    v = f[f.iteration == 0].set_index(["group", "after"])
    names = [
        "All fits",
        "Box thresholds",
        "Repeated events",
        "Phase noise",
        "Duration and size",
        "Odd and even",
        "Secondary scan",
        "Centroids",
        "Aperture flux",
        "Neighbour veto",
    ]
    counts["loss"] = lines(
        f"{label} & {u.peaks} & {u.stars} & {w.peaks} & {w.stars}"
        for label, (_, u), (_, w) in zip(
            names, v.loc["blind"].iterrows(), v.loc["comparison"].iterrows()
        )
    )
    counts["limits"] = lines(
        f"{x.period:.2f} & {int(x.radius)} & {int(x.detected)} & {int(x.vetted)} & {100 * x.efficiency:.2f} & {100 * x.lower:.2f} & {x.effective:.2f} & "
        + (f"{100 * x.f95:.2f}" if x.f95 < 1 else "--")
        for _, x in T["recovery"].iterrows()
    )
    counts["cases"] = lines(
        f"{x.tic} & {x.iteration} & {x.period:.5f} & {x.t0:.4f} & {x.duration_h:.1f} & {x.depth_ppm:.0f} & {x.snr:.1f} & {x.rp_earth:.2f}"
        for _, x in a[a.tic.isin([278683844, 349275562])].iterrows()
    )
    counts["test"] = lines(
        f"{x.tic} & {x.iteration} & {x.period:.5f} & {x.n_in:.0f} & {x.depth:.1f} & {x.noise:.1f}"
        for x in follow[follow.sector == 0].itertuples()
    )
    for name, df in [
        ("a", ctrl),
        ("b", rej),
        ("c", a[a.tic == 231840927]),
        ("d", a[a.tic == 142149242]),
    ]:
        for x in df.itertuples():
            for k, num in [
                ("period", 4),
                ("depth_ppm", 0),
                ("snr", 1),
                ("epoch_offset_h", 2),
                ("odd_ppm", 0),
                ("even_ppm", 0),
                ("odd_z", 1),
                ("secondary_z", 1),
                ("max_secondary_z", 1),
                ("centroid_z", 2),
                ("events", 0),
                ("neighbor_ppm", 0),
                ("ruwe", 2),
                ("red_snr", 1),
                ("best_class_score", 2),
            ]:
                counts[name + str(x.iteration) + k] = f"{getattr(x, k):.{num}f}"
    counts["bound"] = f"{100 * T['recovery'].f95.min():.2f}"
    counts["best"] = cell.vetted.sum()
    counts["removed"] = counts["clean"] - counts["no_ps"]
    counts["psdiff"] = int(s.toi.ne(s.exofop).sum())
    counts["nr"] = int((s.selected & s.gaia_eb).sum())
    counts["neighbor"] = lines(
        f"{i} & {x.source_id} & {x.arcsec:.1f} & {x.phot_g_mean_mag:.2f} & {1e6 * x.ratio / (1 + x.ratio):.0f}"
        for i, case in [(278683844, ctrl), (349275562, rej)]
        for x in T["neighbors"][T["neighbors"].tic == i].itertuples()
        if x.ratio / (1 + x.ratio) * 1e6 >= case.iloc[0].depth_ppm
    )
    source = Path("paper/template.tex").read_text()

    def value(match):
        v = counts[match[1]]
        return str(int(v)) if isinstance(v, (int, np.integer)) else str(v)

    (out / "main.tex").write_text(re.sub(r"@@(\w+)@@", value, source))
