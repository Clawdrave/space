#!/usr/bin/env python3
"""Redraw every chart and banner from the files in data/. Works offline.

python scripts/make_figures.py
"""

from datetime import datetime, timedelta
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import gaussian_filter

from space import distant, moonquakes, passes

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / "data", ROOT / "assets"
THEMES = {
    "light": {
        "bg": "#ffffff",
        "ink": "#1f2328",
        "soft": "#59636e",
        "grid": "#d1d9e0",
        "blue": "#0969da",
        "accent": "#b07d00",
    },
    "dark": {
        "bg": "#0d1117",
        "ink": "#e6edf3",
        "soft": "#8b949e",
        "grid": "#30363d",
        "blue": "#58a6ff",
        "accent": "#f2cc60",
    },
}
plt.rcParams.update({"font.family": ["Segoe UI", "Arial", "DejaVu Sans"], "font.size": 12, "axes.titlesize": 14})


def style(ax, c, title, xlabel="", ylabel=""):
    ax.set_facecolor(c["bg"])
    ax.grid(color=c["grid"], lw=0.8)
    ax.set_axisbelow(True)
    for side, spine in ax.spines.items():
        spine.set_visible(side in ("left", "bottom"))
        spine.set_color(c["grid"])
    ax.tick_params(colors=c["soft"], length=0, pad=6)
    ax.set_title(title, loc="left", color=c["ink"], weight="semibold", pad=14)
    ax.set_xlabel(xlabel, color=c["soft"], labelpad=8)
    ax.set_ylabel(ylabel, color=c["soft"], labelpad=8)


def save(fig, name, mode):
    fig.savefig(OUT / f"{name}-{mode}.png", dpi=160, facecolor=THEMES[mode]["bg"])
    plt.close(fig)


def funnel(mode):
    c, table = THEMES[mode], pd.read_csv(DATA / "plots/funnel.csv")
    fig, ax = plt.subplots(figsize=(11, 4.3), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.2, h_pad=0.2)
    y = np.arange(len(table))[::-1]
    # Log scale, so the bars start at 0.6 to keep a single star visible.
    ax.barh(y, table.stars - 0.6, left=0.6, height=0.56, color=[c["blue"]] * (len(table) - 1) + [c["accent"]])
    for yy, stars in zip(y, table.stars):
        ax.text(stars * 1.13, yy, f"{stars:,}", va="center", color=c["ink"], weight="semibold")
    ax.set_xscale("log")
    ax.set_xlim(0.6, 30000)
    style(ax, c, "Every step throws candidates away")
    ax.grid(False)
    ax.set_yticks(y, table.stage, color=c["ink"])
    ax.set_xticks([])
    ax.minorticks_off()
    ax.spines["bottom"].set_visible(False)
    save(fig, "funnel", mode)


def candidate(mode):
    c, table = THEMES[mode], pd.read_csv(DATA / "plots/tic4809705_folded.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.2, h_pad=0.2, wspace=0.05)
    panels = (
        ("measured", "Folded every 1.4645 days (this work)"),
        ("published", "Folded every 4.461 days (published)"),
    )
    for ax, (key, title) in zip(axes, panels):
        part = table[table.ephemeris == key]
        ax.errorbar(part.hours, part.change_percent, part.error_percent, fmt="o", ms=7, lw=1.4, color=c["blue"])
        style(ax, c, title, "Hours from predicted dip", "Brightness change (%)" if key == "measured" else "")
        ax.set_xlim(-4.2, 4.2)
    save(fig, "candidate", mode)


def eclipses(mode):
    """HD 31412 B: which pixels dim, the two eclipses, and why it takes two stars."""
    c = THEMES[mode]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.9), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.2, h_pad=0.2, wspace=0.05)

    pixels = pd.read_csv(DATA / "plots/hd31412_pixels.csv")
    dimming = pixels.pivot(index="row", columns="column", values="dimming").to_numpy()
    ramp = LinearSegmentedColormap.from_list("dimming", [c["bg"], c["blue"]])
    axes[0].pcolormesh(np.clip(dimming, 0, None), cmap=ramp, edgecolor=c["grid"], lw=0.6)
    # Star positions in pixels, from catalogue positions moved to the date of the data.
    for name, x, y, height in (("A, the bright star", 5.094, 7.087, 12.2), ("B, the red dwarf", 5.606, 6.196, 1.6)):
        axes[0].plot(x + 0.5, y + 0.5, "o", ms=11, mfc="none", mec=c["accent"], mew=2.2)
        axes[0].annotate(
            name, (x + 0.5, y + 0.5), xytext=(5.5, height), color=c["ink"], weight="semibold", ha="center",
            arrowprops={"arrowstyle": "-", "color": c["soft"], "shrinkB": 8},
        )  # fmt: skip
    style(axes[0], c, "The light goes missing at star B")
    axes[0].grid(False)
    axes[0].set_xticks([])
    axes[0].set_yticks([])
    axes[0].set_aspect("equal")

    folded = pd.read_csv(DATA / "plots/eclipses_folded.csv").query("star == 'HD 31412 B'")
    table = pd.read_csv(DATA / "eclipses/hd31412b.csv").query("used")
    left = 1440 * (table.time - np.polyval(np.polyfit(table.dip, table.time, 1), table.dip))
    looks = (("even", c["blue"], "o", "First eclipse"), ("odd", c["accent"], "D", "Second eclipse"))
    for odd, (dips, colour, marker, label) in enumerate(looks):
        part = folded[folded.dips == dips]
        axes[1].plot(part.hours, part.change_percent, marker, ms=5, color=colour, label=label)
        part = table.dip % 2 == odd
        axes[2].errorbar(table.dip[part], left[part], 1440 * table.time_error[part], fmt=marker, ms=8, color=colour)
    axes[1].set_xlim(-3.2, 3.2)
    style(axes[1], c, "Two eclipses, equally deep", "Hours from the middle", "Brightness change (%)")
    axes[1].legend(frameon=False, labelcolor=c["ink"], loc="lower left", handletextpad=0.2)
    axes[2].axhline(0, color=c["soft"], lw=1.2, ls="--")
    style(axes[2], c, "They alternate late and early", "Dip number", "Minutes from an even rhythm")
    save(fig, "eclipses", mode)


def long_orbit(mode):
    """TIC 35349987: six eclipses, half of them missing from the listed orbit."""
    c = THEMES[mode]
    table = pd.read_csv(DATA / "eclipses/tic35349987.csv")
    points = pd.read_csv(DATA / "plots/tic35349987_eclipses.csv")
    fig, axes = plt.subplots(1, len(table), figsize=(15, 4.1), sharey=True, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.1, h_pad=0.2, wspace=0.02)
    for ax, row in zip(axes, table.itertuples()):
        part = points[points.orbit == row.orbit]
        listed = row.listed_orbit_has_it
        ax.plot(part.hours, part.change_percent, "o", ms=3.5, color=c["blue"] if listed else c["accent"])
        day = pd.Timestamp("2014-12-08 12:00") + pd.Timedelta(days=row.time)
        style(ax, c, f"{day.day} {day:%b %Y}", "Listed" if listed else "Not listed")
        ax.set_xlim(-3.4, 3.4)
        ax.set_xticks([-2, 0, 2])
    axes[0].set_ylabel("Brightness change (%)", color=c["soft"])
    save(fig, "long-orbit", mode)


def hogmanay(mode):
    c, table = THEMES[mode], pd.read_csv(DATA / "distant/hogmanay.csv")
    error = (table.ra_error_arcsec + table.dec_error_arcsec) / 2
    orbit = distant.fit(table.mjd_utc, table.ra_deg, table.dec_deg, error)
    tilt = np.radians(23.4392911)
    level = np.array([[1, 0, 0], [0, np.cos(tilt), np.sin(tilt)], [0, -np.sin(tilt), np.cos(tilt)]])
    x, v = (level @ part for part in orbit.state())
    gm = distant.GM_SUN * sum(distant.MASSES.values())
    size, shape, _ = orbit.elements()
    near = np.cross(v, np.cross(x, v)) / gm - x / np.linalg.norm(x)
    near /= np.linalg.norm(near)
    side = np.cross(np.cross(x, v), near)
    side /= np.linalg.norm(side)
    turn = np.linspace(0, 2 * np.pi, 400)[:, None]
    path = size * ((np.cos(turn) - shape) * near + np.sqrt(1 - shape**2) * np.sin(turn) * side)
    planet = Time(orbit.epoch, format="mjd", scale="tdb")
    neptune = level @ get_body_barycentric("neptune", planet).xyz.to_value(u.au)

    fig = plt.figure(figsize=(12, 5.4), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.15, h_pad=0.12)
    left, right = fig.subfigures(1, 2, width_ratios=(1, 1.02))
    for part in (fig, left, right):
        part.set_facecolor(c["bg"])
    ax = left.subplots()
    style(ax, c, "Its orbit from above, in September 2020")
    ax.grid(False)
    ax.plot(30.07 * np.cos(turn), 30.07 * np.sin(turn), color=c["blue"], lw=1.6)
    ax.plot(path[:, 0], path[:, 1], color=c["accent"], lw=2.2)
    ax.scatter(0, 0, s=60, color=c["ink"])
    ax.scatter(*neptune[:2], s=70, color=c["blue"], zorder=3)
    ax.scatter(*x[:2], s=70, color=c["accent"], zorder=3)
    ax.annotate("Sun", (0, 0), (0, 9), textcoords="offset points", ha="center", color=c["ink"])
    ax.annotate("Neptune", neptune[:2], (-12, 8), textcoords="offset points", ha="right", color=c["blue"])
    ax.annotate("Hogmanay", x[:2], (12, 4), textcoords="offset points", color=c["accent"], weight="semibold")
    ax.text(0, -22, "Neptune's orbit", ha="center", color=c["blue"])
    ax.set_aspect("equal")
    ax.set_xlim(-56, 66)
    ax.set_ylim(-56, 56)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)

    right.suptitle("Hogmanay on four nights", color=c["ink"], weight="semibold", fontsize=14)
    nights = ("1 Sep 2019", "2 Sep 2019", "10 Sep 2021", "28 Aug 2022")
    with np.load(DATA / "plots/hogmanay.npz") as spots:
        for ax, name, night in zip(right.subplots(2, 2).flat, spots.files, nights):
            spot = spots[name]
            top = spot.max()
            ax.imshow(spot, cmap="gray", vmin=-0.08 * top, vmax=0.95 * top, origin="lower", interpolation="nearest")
            ax.set_title(night, color=c["ink"], fontsize=12)
            ax.set_xlabel(f"{top:.0f} times the noise", color=c["soft"])
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_color(c["grid"])
    save(fig, "hogmanay", mode)


def other_worlds(mode):
    """One column for each world, one row for each year: a night's pictures added up, following the world."""
    c, table = THEMES[mode], pd.read_csv(DATA / "distant/other_worlds.csv")
    nights = ("Sep 2019", "Sep 2021", "Aug 2022")
    fig, axes = plt.subplots(len(nights), table.world.nunique(), figsize=(13, 7.4), layout="constrained")
    fig.set_facecolor(c["bg"])
    fig.get_layout_engine().set(w_pad=0.08, h_pad=0.08)
    with np.load(DATA / "plots/other_worlds.npz") as spots:
        for column, (world, part) in zip(axes.T, table.groupby("world")):
            orbit = distant.fit(part.mjd_utc, part.ra_deg, part.dec_deg, part.error_arcsec)
            years = orbit.elements()[0] ** 1.5
            column[0].set_title(f"{distant.NICKNAMES[world]}\n", color=c["ink"], fontsize=14, weight="semibold")
            column[0].text(
                0.5, 1.05, f"{years:.0f}-year orbit", ha="center", color=c["soft"], transform=column[0].transAxes
            )
            for row, (ax, night) in enumerate(zip(column, nights)):
                spot = spots[f"w{world}_{row}"]
                top = spot[7:12, 7:12].max()
                ax.imshow(spot, cmap="gray", vmin=-0.08 * top, vmax=0.95 * top, origin="lower", interpolation="nearest")
                ax.set_xlabel(f"{top:.0f} times the noise", color=c["soft"])
                if world == table.world.min():
                    ax.set_ylabel(night, color=c["ink"], fontsize=12)
                ax.set_xticks([])
                ax.set_yticks([])
                for spine in ax.spines.values():
                    spine.set_color(c["grid"])
    save(fig, "other-worlds", mode)


def galaxy_spin(mode):
    """Share of spirals turning clockwise in seven deep Webb fields, beside the 2025 claim."""
    c, table = THEMES[mode], pd.read_csv(ROOT / "galaxy-spin/tables/deep_fields.csv")
    fig, ax = plt.subplots(figsize=(11, 4.9), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.2, h_pad=0.2)
    share, n = 158 / 263, 263
    rows = [("2025 study, GOODS-S", 100 * share, 100 * np.sqrt(share * (1 - share) / n), n)]
    names = {"GOODS-S": "GOODS-S, every clear spiral"}
    rows += [(names.get(r.field, r.field), r.clockwise_percent, r.error, r.spirals) for r in table.itertuples()]
    y = np.r_[len(rows) + 0.6, np.arange(len(rows) - 1, 1, -1), 0.4]
    ax.axvline(50, color=c["soft"], lw=1.4)
    for yy, (name, value, error, count) in zip(y, rows):
        color = c["accent"] if name.startswith("2025") else c["blue"]
        ax.errorbar(value, yy, xerr=error, fmt="D" if name.startswith("2025") else "o", ms=8, color=color, lw=2.4)
        ax.text(65.2, yy, f"{value:.1f} ± {error:.1f}%", va="center", color=c["ink"], weight="semibold")
        ax.text(70.6, yy, f"{count:,}", va="center", ha="right", color=c["soft"])
    ax.text(70.6, y[0] + 0.95, "galaxies", ha="right", va="center", color=c["soft"], fontsize=10.5)
    style(ax, c, "Spiral galaxies turning clockwise, in deep James Webb images", "Share turning clockwise (%)")
    ax.grid(axis="y", visible=False)
    ax.spines["left"].set_visible(False)
    ax.set_yticks(y, [r[0] for r in rows])
    ax.tick_params(axis="y", labelcolor=c["ink"])
    ax.set_xlim(44, 71)
    ax.set_xticks([45, 50, 55, 60])
    ax.set_ylim(-0.3, y[0] + 1.3)
    save(fig, "galaxy-spin", mode)


def forces(mode):
    """The three ways something can push an asteroid: away from the Sun, along its path, and out of its plane."""
    c = THEMES[mode]
    fig, ax = plt.subplots(figsize=(11, 3.3), layout="constrained")
    fig.set_facecolor(c["bg"])
    ax.set_facecolor(c["bg"])
    turn = np.linspace(0, 2 * np.pi, 300)
    ax.fill(4 * np.cos(turn), 1.15 * np.sin(turn), color=c["blue"], alpha=0.1, lw=0)
    ax.plot(4 * np.cos(turn), 1.15 * np.sin(turn), color=c["soft"], lw=1.6)
    ax.plot(0, 0, "o", ms=26, color=c["accent"])
    ax.text(0, -0.52, "Sun", ha="center", color=c["ink"])
    ax.text(-1.55, 0.1, "the flat plane\nof its orbit", ha="center", va="center", color=c["soft"])
    at = np.array([4 * np.cos(-0.5), 1.15 * np.sin(-0.5)])
    arrows = (
        ((1.75, -0.28), c["soft"], "sunlight pushes outward", (1.95, -0.33), "left"),
        ((0.98, 0.52), c["soft"], "its own heat speeds it up or slows it down", (1.15, 0.58), "left"),
        ((0, 1.75), c["blue"], "sideways push: what we looked for", (0.2, 1.62), "left"),
    )
    for step, color, label, place, side in arrows:
        ax.annotate("", at + step, at, arrowprops={"arrowstyle": "-|>", "lw": 3, "color": color, "mutation_scale": 22})
        strong = color == c["blue"]
        ax.text(
            *(at + place), label, ha=side, va="center", color=c["ink"] if strong else c["soft"],
            weight="semibold" if strong else "normal",
        )  # fmt: skip
    ax.plot(*at, "o", ms=13, color=c["ink"], zorder=5)
    ax.text(at[0] - 0.15, at[1] - 0.42, "asteroid", ha="center", color=c["ink"])
    ax.set_xlim(-4.3, 9.3)
    ax.set_ylim(-1.45, 1.5)
    ax.set_aspect("equal")
    ax.axis("off")
    save(fig, "sideways-forces", mode)


def sideways_rank(mode):
    """How hard each asteroid is being pushed out of its plane, beside the ones NASA lists."""
    c, table = THEMES[mode], pd.read_csv(DATA / "sideways/pushes.csv")
    table["speed"] = table.A3_1e12.abs() * 0.0632  # cm per second gained in a year at 1 au
    table["error"] = table.error_1e12 * 0.0632
    table = table.sort_values("speed", ignore_index=True)
    fig, ax = plt.subplots(figsize=(11, 6.8), layout="constrained")
    for y, row in table.iterrows():
        color = c["soft"] if row.status == "known" else c["blue"]
        fill = c["bg"] if row.status == "candidate" else color
        ax.errorbar(row.speed, y, xerr=row.error, fmt="o", ms=9, color=color, mfc=fill, mew=2, lw=2.2)
        digits = 1 if row.speed >= 1 else 2
        ax.text(row.speed + row.error + 0.14, y, f"{row.speed:.{digits}f}", va="center", color=c["soft"])
    labels = {"found here": (c["blue"], c["blue"]), "candidate": (c["blue"], c["bg"]), "known": (c["soft"], c["soft"])}
    words = {"found here": "found here", "candidate": "candidate", "known": "already listed by NASA"}
    for status, (edge, fill) in labels.items():
        ax.plot([], [], "o", ms=9, color=edge, mfc=fill, mew=2, label=words[status])
    style(
        ax,
        c,
        "How hard each one is pushed sideways",
        "Speed gained in a year, at Earth's distance from the Sun (cm per second)",
    )
    ax.grid(axis="y", visible=False)
    ax.spines["left"].set_visible(False)
    ax.set_yticks(range(len(table)), table.name)
    for tick, status in zip(ax.get_yticklabels(), table.status):
        tick.set_color(c["soft"] if status == "known" else c["ink"])
        tick.set_weight("normal" if status == "known" else "semibold")
    ax.set_xlim(0, 7.4)
    ax.legend(frameon=False, loc="lower right", labelcolor=c["ink"])
    save(fig, "sideways-rank", mode)


def sideways_blind(mode):
    """2021 ER in photos from two telescopes, with the places two orbits said it would be."""
    c, table = THEMES[mode], pd.read_csv(DATA / "plots/sideways_blind.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11, 6.3), layout="constrained")
    fig.set_facecolor(c["bg"])
    fig.get_layout_engine().set(w_pad=0.12, h_pad=0.08)
    with np.load(DATA / "plots/sideways_photos.npz") as photos:
        for ax, (photo, part) in zip(axes, table.groupby("photo", sort=False)):
            picture, half = photos[photo], photos[photo].shape[0] // 2 * photos["step_arcsec"]
            edge = half + photos["step_arcsec"] / 2
            top = picture[42:49, 42:49].max()
            ax.imshow(
                picture,
                cmap="gray",
                vmin=-0.05 * top,
                vmax=0.9 * top,
                origin="lower",
                extent=(edge, -edge, -edge, edge),
                interpolation="bilinear",
            )
            marks = {"push": ("#58a6ff", "with a sideways push"), "no push": ("#f2cc60", "without one")}
            for row in part.itertuples():
                color, label = marks[row.model]
                ax.plot(-row.east_arcsec, -row.north_arcsec, "o", ms=30, mfc="none", mec=color, mew=2.4)
                below = row.model == "push"
                end = -row.north_arcsec + (-3.9 if below else 2.0)
                ax.plot(
                    [-row.east_arcsec] * 2, [-row.north_arcsec + (-0.62 if below else 0.62), end], color=color, lw=1.4
                )
                ax.text(
                    -row.east_arcsec, end + (-0.2 if below else 0.2), f"{label}: {row.miss_arcsec:.1f}″ off",
                    color=color, ha="center", va="top" if below else "bottom", weight="semibold", fontsize=12.5,
                )  # fmt: skip
            first = part.iloc[0]
            when = f"{pd.Timestamp(first.date_utc):%d %B %Y}".lstrip("0")
            ax.set_title(when, color=c["ink"], weight="semibold", loc="left", pad=30)
            note = f"{first.telescope}, {first.photos} photos added"
            ax.text(0, 1.025, note, color=c["soft"], transform=ax.transAxes, fontsize=11.5)
            ax.plot([6.6, 1.6 + 2], [-7.2, -7.2], color="#e6edf3", lw=2)
            ax.text(5.1, -7.0, "3 arcseconds", color="#e6edf3", ha="center", va="bottom", fontsize=10.5)
            ax.set_xlim(7.4, -7.4)
            ax.set_ylim(-7.9, 6.9)
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_color(c["grid"])
    save(fig, "sideways-blind", mode)


def sideways_old_photos(mode):
    """2013 KS1 in two photos nobody had reported, and where it was compared with two predictions."""
    c, table = THEMES[mode], pd.read_csv(DATA / "plots/sideways_ks1.csv", index_col="what")
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 5.9), layout="constrained")
    fig.set_facecolor(c["bg"])
    fig.get_layout_engine().set(w_pad=0.12, h_pad=0.08)
    with np.load(DATA / "plots/sideways_ks1.npz") as held:
        picture, step = gaussian_filter(held["photo"].astype(float), 1.6), float(held["step_arcsec"])
    edge = picture.shape[0] / 2 * step
    top = picture[30:51, 30:51].max()
    left.imshow(
        picture, cmap="gray", vmin=-0.1 * top, vmax=0.95 * top, origin="lower", extent=(-edge, edge, -edge, edge),
        interpolation="bilinear",
    )  # fmt: skip
    left.plot([5, 8], [-8.6, -8.6], color="#e6edf3", lw=2)
    left.text(6.5, -8.4, "3 arcseconds", color="#e6edf3", ha="center", va="bottom", fontsize=10.5)
    left.plot(0, 0, "o", ms=62, mfc="none", mec="#58a6ff", mew=2)
    left.text(0, -3.1, "2013 KS1", color="#58a6ff", ha="center", va="top", weight="semibold", fontsize=12.5)
    left.set_xlim(-9.4, 9.4)
    left.set_ylim(-9.4, 9.4)
    left.set_xticks([])
    left.set_yticks([])
    for spine in left.spines.values():
        spine.set_color(c["grid"])
    left.set_title("18 May 2022", color=c["ink"], weight="semibold", loc="left", pad=30)
    note = "Dark Energy Camera, Chile, 2 photos added"
    left.text(0, 1.025, note, color=c["soft"], transform=left.transAxes, fontsize=11.5)
    style(right, c, "Where it was, against two predictions", "Along its path (arcseconds)", "Across it (arcseconds)")
    looks = {
        "no push": (c["accent"], "o", "without a push", (0, 0.16), "bottom"),
        "push": (c["blue"], "o", "with a sideways push", (0, -0.16), "top"),
        "photos": (c["ink"], "s", "in the photos", (0, 0.16), "bottom"),
    }
    for what, (color, shape, label, shift, side) in looks.items():
        row = table.loc[what]
        right.errorbar(
            row.along_arcsec, row.across_arcsec, xerr=row.along_error, yerr=row.across_error, fmt=shape, ms=10,
            color=color, lw=2, capsize=0,
        )  # fmt: skip
        right.text(
            row.along_arcsec + shift[0], row.across_arcsec + shift[1], label, color=c["ink"], ha="center", va=side,
            weight="semibold", fontsize=12,
        )  # fmt: skip
    right.set_aspect("equal")
    right.set_xlim(-1.05, 0.55)
    right.set_ylim(-0.75, 0.75)
    save(fig, "sideways-old-photos", mode)


def sideways_break(mode):
    """What is left of each push when its best night or observatory is taken away."""
    c = THEMES[mode]
    others = pd.read_csv(DATA / "sideways/ordinary.csv")
    ours = pd.read_csv(DATA / "sideways/pushes.csv").query("status != 'known'")
    others = others[(others.strength_sigma.abs() > 5) & ~others.name.isin(ours.name)].assign(status="other")
    table = pd.concat([others, ours])
    table["start"] = table.strength_sigma.abs()
    table["left"] = table[["weakest_without_one_night", "weakest_without_one_observatory"]].min(axis=1).clip(lower=0)
    table = table.sort_values(["left", "start"], ignore_index=True)
    fig, ax = plt.subplots(figsize=(11, 6.2), layout="constrained")
    for y, row in table.iterrows():
        color = c["soft"] if row.status == "other" else c["blue"]
        ax.plot([row.left, row.start], [y, y], color=color, lw=2, alpha=0.55)
        ax.plot(row.start, y, "o", ms=9, color=color, mfc=c["bg"], mew=2)
        ax.plot(row.left, y, "o", ms=10, color=color)
        if row["name"] == "2021 ER":
            note = "leans on one observatory, but two others agree"
            ax.text(row.start + 0.35, y, note, va="center", color=c["soft"], fontsize=10.5)
    ax.plot([], [], "o", ms=9, color=c["ink"], mfc=c["bg"], mew=2, label="with every sighting")
    ax.plot([], [], "o", ms=10, color=c["ink"], label="without its best night or observatory")
    style(
        ax, c, "What is left when the best night or observatory is taken away", "Strength of the sideways push (sigma)"
    )
    ax.grid(axis="y", visible=False)
    ax.spines["left"].set_visible(False)
    ax.set_yticks(range(len(table)), table["name"])
    for tick, status in zip(ax.get_yticklabels(), table.status):
        tick.set_color(c["soft"] if status == "other" else c["ink"])
        tick.set_weight("normal" if status == "other" else "semibold")
    ax.set_xlim(-0.3, 27.5)
    ax.set_xticks(range(0, 21, 5))
    ax.legend(frameon=False, loc="lower right", labelcolor=c["ink"])
    save(fig, "sideways-break", mode)


def eclipse_shaking(mode):
    c, table = THEMES[mode], pd.read_csv(DATA / "plots/eclipse_shaking.csv")
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.8), sharey=True, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.2, h_pad=0.2, wspace=0.03)
    for ax, station in zip(axes, (14, 15, 16)):
        part = table[table.station == station]
        shook, plain = part[part.total_eclipse], part[~part.total_eclipse]
        shadow = shook.hours[shook.sun_hidden > 0.01]
        ax.axvspan(shadow.min(), shadow.max(), color=c["grid"], alpha=0.45, lw=0)
        ax.plot(plain.hours, plain.shaking, color=c["soft"], lw=2, label="Ordinary months")
        ax.plot(shook.hours, shook.shaking, color=c["blue"], lw=2.4, label="Total eclipses")
        style(ax, c, f"Apollo {station}", "Hours from mid-eclipse", "Shaking (1 = usual)" if station == 14 else "")
        ax.set_xlim(-4.5, 4.5)
        ax.set_ylim(0, 14)
    axes[0].legend(frameon=False, loc="upper left", labelcolor=c["ink"])
    axes[1].text(0, 13.2, "Site in shadow", ha="center", va="center", color=c["soft"])
    save(fig, "eclipse-shaking", mode)


def apollo17(mode):
    c, table = THEMES[mode], pd.read_csv(DATA / "plots/apollo17_shaking.csv", parse_dates=["time_utc"])
    fig, axes = plt.subplots(
        2, 2, figsize=(12, 6), sharey="row", sharex="col", layout="constrained", height_ratios=[1, 2.4]
    )
    fig.get_layout_engine().set(w_pad=0.2, h_pad=0.1, wspace=0.03)
    for (top, bottom), (half, title) in zip(axes.T, ((0, "6 November 1976"), (1, "4 April 1977"))):
        part = table.iloc[156 * half + 18 : 156 * half + 121]
        top.fill_between(part.time_utc, 100 * part.sun_hidden, color=c["soft"], alpha=0.5, lw=0)
        style(top, c, title, ylabel="" if half else "Sun hidden (%)")
        top.set_ylim(0, 100)
        for month in range(1, 7):
            name = "Six other months" if month == 1 else None
            bottom.plot(part.time_utc, part[f"month_{month}"], color=c["soft"], lw=1, alpha=0.5, label=name)
        bottom.plot(part.time_utc, part.shaking, color=c["blue"], lw=2.4, label="Eclipse day")
        style(bottom, c, "", "Time (UTC)", "" if half else "Shaking (1 = usual)")
        bottom.set_ylim(0, 7)
        bottom.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%H:%M"))
    axes[1, 1].legend(frameon=False, loc="upper right", labelcolor=c["ink"])
    save(fig, "apollo17-shaking", mode)


def repeating(mode):
    c, waves = THEMES[mode], pd.read_csv(DATA / "plots/repeat_waves.csv")
    times = pd.read_csv(DATA / "plots/repeat_times.csv")
    fig, (left, right) = plt.subplots(1, 2, figsize=(13, 6), layout="constrained", width_ratios=[1.5, 1])
    fig.get_layout_engine().set(w_pad=0.2, h_pad=0.2, wspace=0.03)
    rows = np.arange(len(waves.columns))[::-1]
    for row, day in zip(rows, waves):
        left.plot(np.arange(len(waves)) / moonquakes.RATE, 0.47 * waves[day] + row, color=c["blue"], lw=1.1)
        hours = np.arange(-3.5, 3.5, 1 / 60)
        hidden = moonquakes.sun_hidden(14, moonquakes.full_moon(day) + hours * u.hour)
        for level, alpha in ((0.001, 0.45), (0.99, 0.9)):
            inside = hours[hidden >= level]
            right.barh(row, np.ptp(inside), left=inside[0], height=0.62, color=c["grid"], alpha=alpha, lw=0)
        struck = times[times.eclipse == day].hours_from_full_moon
        right.plot(struck, np.full(len(struck), row), "o", ms=8, color=c["blue"], mec=c["bg"])
    style(left, c, "The same quake in seven eclipses", "Seconds")
    style(right, c, "When it struck", "Hours from full moon")
    names = [f"{day:%d %b %Y}".lstrip("0") for day in pd.to_datetime(waves.columns)]
    left.set_yticks(rows, names, color=c["ink"])
    right.set_yticks([])
    right.text(0, 6.4, "full shadow", ha="center", va="bottom", color=c["soft"], fontsize=11)
    for ax in (left, right):
        ax.grid(False)
        ax.spines[["left", "bottom"]].set_visible(False)
        ax.set_ylim(-0.6, 6.8)
    right.set_xlim(-3.6, 3.6)
    save(fig, "repeating-quakes", mode)


def arrival(mode):
    c, shape = THEMES[mode], pd.read_csv(DATA / "plots/arrival_by_pitch.csv")
    table = pd.read_csv(DATA / "moonquakes/arrival_by_pitch.csv")
    fig, (left, right) = plt.subplots(1, 2, figsize=(13, 5.4), layout="constrained", width_ratios=[1.15, 1])
    fig.get_layout_engine().set(w_pad=0.2, h_pad=0.2, wspace=0.05)
    names = [f"{low:g} to {high:g} Hz" for low, high in moonquakes.PITCHES]
    for row, (low, high) in enumerate(moonquakes.PITCHES):
        creak, quake = (0.85 * shape[f"{kind}_{low}_{high}_hz"] + row for kind in ("creak", "quake"))
        left.plot(shape.seconds, creak, color=c["soft"], lw=1.4, label=None if row else "Made-up creak")
        left.plot(shape.seconds, quake, color=c["blue"], lw=2.2, label=None if row else "Real quake")
    style(left, c, "One quake at Apollo 15, by pitch", "Seconds")
    left.set_yticks(np.arange(4) + 0.1, names, color=c["ink"])
    left.set_xlim(-1.5, 5)
    left.set_ylim(-0.1, 4.75)
    left.grid(False, axis="y")
    left.legend(frameon=False, loc="upper left", labelcolor=c["ink"], ncols=2)
    part = table[table.level == 0.25].sort_values(["station", "delay"], ascending=[False, True]).reset_index()
    rows = part.index + 0.8 * (16 - part.station)
    right.barh(rows, part.creak_high - part.creak_low, left=part.creak_low, height=0.5, color=c["grid"], lw=0)
    right.plot(part.delay, rows, "o", ms=9, color=c["blue"], mec=c["bg"])
    style(right, c, "Every quake that could be timed", "Delay per step up in pitch (seconds)")
    middle = rows.groupby(part.station).mean()
    right.set_yticks(middle, [f"Apollo {station}" for station in middle.index], color=c["ink"])
    right.grid(False, axis="y")
    right.text(part.creak_low.min(), rows.max() + 0.75, "Grey: made-up creaks", color=c["soft"], fontsize=11)
    right.set_ylim(-0.7, rows.max() + 1.4)
    save(fig, "arrival-by-pitch", mode)


def keck(mode):
    """How wide the lines of HD 31412 B are next to an ordinary red dwarf's."""
    c, table = THEMES[mode], pd.read_csv(DATA / "eclipses/hd31412b_keck_curves.csv")
    fig, ax = plt.subplots(figsize=(9, 4.8), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.2, h_pad=0.2)
    looks = (("HD 233153", c["accent"], "--", "An ordinary red dwarf"), ("HD 31412 B", c["blue"], "-", "HD 31412 B"))
    for star, colour, dash, label in looks:
        part = table[table.star == star]
        ax.plot(part.km_s, part.match, dash, lw=2.4, color=colour, label=label)
    ax.set_xlim(-60, 60)
    style(
        ax,
        c,
        "Its lines are twice as wide as normal",
        "Speed from the middle (km/s)",
        "Match with a normal star",
    )
    ax.legend(frameon=False, labelcolor=c["ink"], loc="upper right")
    save(fig, "keck", mode)


def audit(mode):
    c, table = THEMES[mode], pd.read_csv(DATA / "audit_salinas2025.csv")
    fig, ax = plt.subplots(figsize=(9, 6.6), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.2, h_pad=0.2)
    line = np.array([350, 40000])
    ax.plot(line, line, color=c["soft"], lw=1.2, ls="--")
    for status, colour, marker in (("reproduced", c["blue"], "o"), ("needs review", c["accent"], "D")):
        part = table[table.status == status]
        ax.scatter(
            part.depth_ppm, part.measured_ppm.clip(lower=50), s=62, marker=marker, color=colour, edgecolor=c["bg"], lw=1.2,
            label=f"{status.capitalize()} ({len(part)})", zorder=3,
        )  # fmt: skip
    star = table[table.tic == 4809705].iloc[0]
    ax.annotate(
        "TIC 4809705", (star.depth_ppm, star.measured_ppm), xytext=(3600, 78), color=c["ink"], weight="semibold", va="center",
        arrowprops={"arrowstyle": "-", "color": c["soft"], "shrinkB": 6},
    )  # fmt: skip
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([1000, 3000, 10000, 30000], ["1,000", "3,000", "10,000", "30,000"])
    ax.set_yticks([100, 1000, 10000], ["100", "1,000", "10,000"])
    ax.minorticks_off()
    style(
        ax,
        c,
        "Do published dips appear where they should?",
        "Published depth (ppm)",
        "Depth measured here (ppm, floor at 50)",
    )
    ax.legend(frameon=False, labelcolor=c["ink"], loc="upper left", handletextpad=0.3)
    save(fig, "audit", mode)


def pulsators(mode):
    c, table = THEMES[mode], pd.read_csv(DATA / "plots/pulsators.csv")
    fig, axes = plt.subplots(2, 3, figsize=(13, 5.6), sharex=True, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.15, h_pad=0.15, wspace=0.04, hspace=0.06)
    for n, (ax, (tic, part)) in enumerate(zip(axes.flat, table.groupby("tic", sort=False))):
        ax.plot(part.hours, part.change_percent, "-", lw=1.8, color=c["blue"])
        minutes = 1440 / part.cycles_per_day.iloc[0]
        beat = f"{minutes / 60:.1f} hours" if minutes > 90 else f"{minutes:.0f} minutes"
        style(
            ax, c, f"TIC {tic}: every {beat}", "Hours" if n > 2 else "", "Brightness change (%)" if n % 3 == 0 else ""
        )
        ax.title.set_fontsize(12)
    save(fig, "pulsators", mode)


LAUNCH = datetime(1966, 7, 18, 22, 20, 26)


def tamoure():
    table = pd.read_csv(DATA / "coldwar/tests.csv").merge(pd.read_csv(DATA / "coldwar/orbits.csv"))
    row = table[table.test == "Tamouré"].iloc[0]
    return passes.load_orbit(row.line1, row.line2), row


def gemini10(mode):
    c, (sat, row) = THEMES[mode], tamoure()
    minute = np.arange(17 * 60 + 40, 18 * 60 + 12, 0.1)
    height = np.array(
        [passes.look(sat, LAUNCH + timedelta(minutes=float(m)), row.lat, row.lon)["elevation"] for m in minute]
    )
    fig, ax = plt.subplots(figsize=(11, 4.8), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.2, h_pad=0.2)
    ax.axvspan(1065, 1075, color=c["accent"], alpha=0.22, lw=0)
    seen = height > 0
    ax.fill_between(minute[seen], height[seen], color=c["blue"], alpha=0.14, lw=0)
    ax.plot(minute[seen], height[seen], color=c["blue"], lw=2)
    best = np.argmax(height)
    ax.plot(minute[best], height[best], "o", ms=9, color=c["blue"], mec=c["bg"], mew=2)
    ax.text(1070, 90, "Ordered not to look", ha="center", va="center", color=c["ink"], weight="semibold")
    ax.annotate(
        "Closest approach: 800 km,\n73 minutes after the bomb", (minute[best], height[best]), xytext=(1080.6, 71),
        color=c["ink"], va="center", arrowprops={"arrowstyle": "-", "color": c["soft"], "shrinkB": 7},
    )  # fmt: skip
    ax.text(1078.8, 10, "Site still in view,\norder already over", ha="center", va="center", color=c["ink"])
    style(
        ax,
        c,
        "Gemini 10 passes the French test site, 19 July 1966",
        "Mission time (hours:minutes)",
        "Height above the site's horizon (°)",
    )
    ax.set_ylim(0, 98)
    ax.set_xlim(1062, 1090)
    ticks = np.arange(1065, 1091, 5)
    ax.set_xticks(ticks, [f"{t // 60}:{t % 60:02d}" for t in ticks])
    save(fig, "gemini10", mode)


def globe(cx, cy, r, lat0=-8.0, lon0=-145.0):
    """Skylab's real path when it took the dated photo, on a globe, with a dot where it was at that moment."""

    def project(lat, lon, scale=1.0):
        a, b, a0 = np.radians(lat), np.radians(np.asarray(lon) - lon0), np.radians(lat0)
        depth = np.sin(a0) * np.sin(a) + np.cos(a0) * np.cos(a) * np.cos(b)
        x = np.cos(a) * np.sin(b)
        y = np.cos(a0) * np.sin(a) - np.sin(a0) * np.cos(a) * np.cos(b)
        return cx + r * scale * x, cy - r * scale * y, (depth > 0) | (scale * np.hypot(x, y) > 1)

    def line(lat, lon, scale=1.0):
        x, y, shown = project(lat, lon, scale)
        path, pen = "", False
        for px, py, ok in zip(x, y, shown):
            path += f"{'L' if pen else 'M'}{px:.1f} {py:.1f}" if ok else ""
            pen = ok
        return path

    span = np.arange(-180, 181, 4.0)
    grid = "".join(line(np.full_like(span, lat), span + lon0) for lat in range(-60, 61, 20))
    grid += "".join(line(span[(span >= -80) & (span <= 80)], np.full(41, lon)) for lon in range(0, 360, 20))
    when = datetime(1973, 9, 2, 22, 27, 30)
    orbits = pd.read_csv(DATA / "coldwar/skylab_orbits.csv").itertuples(index=False)
    sat = passes.load_orbit(*min(orbits, key=lambda o: abs(passes.epoch(o.line1) - when)))
    track = [passes.look(sat, when + timedelta(seconds=30 * k), 0, 0) for k in range(-48, 48)]
    path = line(np.array([t["lat"] for t in track]), np.array([t["lon"] for t in track]), 1.12)
    px, py, _ = project(np.array([track[48]["lat"]]), np.array([track[48]["lon"]]), 1.12)
    return (
        f'<circle cx="{cx}" cy="{cy}" r="{r * 1.28:.0f}" fill="url(#air)"/>'
        f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="url(#ball)"/>'
        f'<path d="{grid}" fill="none" stroke="#8ab8f0" stroke-opacity="0.2" stroke-width="{max(1, r / 165):.1f}"/>'
        f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="none" stroke="url(#rim)" stroke-width="{r / 83:.1f}"/>'
        f'<path d="{path}" fill="none" stroke="url(#trail)" stroke-width="{r / 50:.1f}" stroke-linecap="round"/>'
        f'<circle cx="{px[0]:.1f}" cy="{py[0]:.1f}" r="{r / 7.3:.1f}" fill="#f2cc60" opacity="0.2"/>'
        f'<circle cx="{px[0]:.1f}" cy="{py[0]:.1f}" r="{r / 19:.1f}" fill="#ffffff" stroke="#f2cc60" stroke-width="{r / 41:.1f}"/>'
    )


def stars(x0, y0, w, h, limit=11.2):
    """The middle of the searched band, cropped so real stars fill the frame."""
    table = pd.read_csv(DATA / "plots/sector110_stars.csv").query("tmag < @limit")
    x = 1 - (table.ra - table.ra.min()) / np.ptp(table.ra)
    y = 1 - (table.dec - table.dec.min()) / np.ptp(table.dec)
    x, y = (x - 0.36) / 0.28, (y - 0.36) / 0.28
    keep = x.between(0, 1) & y.between(0, 1)
    size = np.clip((limit + 0.5 - table.tmag) * 0.32, 0.5, 2.4)
    dots = "".join(
        f'<circle cx="{x0 + w * a:.1f}" cy="{y0 + h * b:.1f}" r="{s:.2f}"/>'
        for a, b, s in zip(x[keep], y[keep], size[keep])
    )
    return f'<g fill="#58a6ff" opacity="0.7">{dots}</g>'


SANS = "ui-sans-serif, -apple-system, 'Segoe UI', Helvetica, Arial, sans-serif"
LABEL = "space: discovering things in public space data"
DEFS = (
    '<defs><linearGradient id="g" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#0d1117"/>'
    '<stop offset="1" stop-color="#161b2e"/></linearGradient><radialGradient id="glow"><stop offset="0" '
    'stop-color="#58a6ff" stop-opacity="0.18"/><stop offset="1" stop-color="#58a6ff" stop-opacity="0"/></radialGradient></defs>'
)


def words(x, y, size, text, fill, font=SANS, extra=""):
    return f'<text x="{x}" y="{y}" font-family="{font}" font-size="{size}" fill="{fill}" {extra}>{text}</text>'


def shades(cx, cy, r):
    """Light on the globe, a fading orbit, and stars that thin out behind the words."""
    return (
        '<defs><radialGradient id="ball" cx="0.32" cy="0.26" r="0.85"><stop offset="0" stop-color="#23467a"/>'
        '<stop offset="0.5" stop-color="#132440"/><stop offset="1" stop-color="#0a0f1a"/></radialGradient>'
        '<radialGradient id="air"><stop offset="0.74" stop-color="#58a6ff" stop-opacity="0.34"/>'
        '<stop offset="1" stop-color="#58a6ff" stop-opacity="0"/></radialGradient>'
        '<linearGradient id="rim" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#a5d0ff"/>'
        '<stop offset="0.6" stop-color="#58a6ff" stop-opacity="0.15"/></linearGradient>'
        f'<linearGradient id="trail" gradientUnits="userSpaceOnUse" x1="{cx - 0.8 * r}" y1="{cy + 0.9 * r}" '
        f'x2="{cx + 0.8 * r}" y2="{cy - 0.9 * r}"><stop offset="0.06" stop-color="#f2cc60" stop-opacity="0"/>'
        '<stop offset="0.3" stop-color="#f2cc60"/><stop offset="0.7" stop-color="#f2cc60"/>'
        '<stop offset="0.94" stop-color="#f2cc60" stop-opacity="0"/></linearGradient>'
        '<linearGradient id="fade"><stop offset="0.1" stop-color="#000"/><stop offset="0.5" stop-color="#fff"/>'
        '</linearGradient><mask id="quiet"><rect width="1280" height="640" fill="url(#fade)"/></mask>'
        '<clipPath id="card"><rect width="1280" height="360" rx="20"/></clipPath></defs>'
    )


def banner():
    """The picture at the top of the README, in the same style as the link preview."""
    cx, cy, r = 1040, 180, 138
    art = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="1280" height="360" viewBox="0 0 1280 360" role="img" aria-label="{LABEL}">'
        f'<title>{LABEL}</title>{DEFS}{shades(cx, cy, r)}<g clip-path="url(#card)">'
        '<rect width="1280" height="360" fill="url(#g)"/>'
        + f'<g mask="url(#quiet)">{stars(-20, -140, 1320, 640)}</g>'
        + globe(cx, cy, r)
        + words(76, 180, 124, "space", "#ffffff", extra='font-weight="700" letter-spacing="-4"')
        + words(82, 250, 29, "Discovering things in public space data,", "#c9d1d9")
        + words(82, 288, 29, "from Cold War missions to distant stars.", "#c9d1d9")
        + "</g></svg>\n"
    )
    (OUT / "banner.svg").write_text(art, encoding="utf-8", newline="\n")


def social():
    """GitHub's link preview must be a PNG, so this one is drawn as SVG and converted."""
    import resvg_py

    cx, cy, r = 960, 320, 248
    art = (
        '<svg xmlns="http://www.w3.org/2000/svg" width="1280" height="640" viewBox="0 0 1280 640">'
        f'{DEFS}{shades(cx, cy, r)}<rect width="1280" height="640" fill="url(#g)"/>'
        + f'<g mask="url(#quiet)">{stars(-20, -20, 1320, 680)}</g>'
        + globe(cx, cy, r)
        + words(76, 306, 184, "space", "#ffffff", "Segoe UI", 'font-weight="700" letter-spacing="-6"')
        + words(84, 412, 42, "Discovering things in", "#c9d1d9", "Segoe UI")
        + words(84, 466, 42, "public space data", "#c9d1d9", "Segoe UI")
        + "</svg>"
    )
    (OUT / "social-preview.png").write_bytes(bytes(resvg_py.svg_to_bytes(svg_string=art)))


def main():
    OUT.mkdir(exist_ok=True)
    for mode in THEMES:
        for draw in (
            gemini10,
            funnel,
            candidate,
            eclipses,
            long_orbit,
            hogmanay,
            other_worlds,
            galaxy_spin,
            forces,
            sideways_rank,
            sideways_blind,
            sideways_old_photos,
            sideways_break,
            eclipse_shaking,
            apollo17,
            repeating,
            arrival,
            keck,
            audit,
            pulsators,
        ):
            draw(mode)
    banner()
    social()


if __name__ == "__main__":
    main()
