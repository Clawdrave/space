#!/usr/bin/env python3
"""Redraw every figure in the README from the files in data/. Works offline.

python scripts/make_figures.py
python scripts/make_figures.py --name "New Name"    # redraws the banner title
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / "data", ROOT / "assets"
THEMES = {
    "light": {
        "bg": "#ffffff",
        "ink": "#191919",
        "soft": "#666666",
        "grid": "#e8e8e6",
        "blue": "#257de0",
        "orange": "#f47230",
    },
    "dark": {
        "bg": "#0d1117",
        "ink": "#efefef",
        "soft": "#9c9c9c",
        "grid": "#23292f",
        "blue": "#338ced",
        "orange": "#e76624",
    },
}
plt.rcParams.update({"font.family": ["Inter", "DejaVu Sans"], "font.size": 12, "axes.titlesize": 14})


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
    ax.barh(y, table.stars - 0.6, left=0.6, height=0.56, color=[c["blue"]] * (len(table) - 1) + [c["orange"]])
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


def imposters(mode):
    c, table = THEMES[mode], pd.read_csv(DATA / "plots/imposters.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.2, h_pad=0.2, wspace=0.05)
    for ax, key, title in (
        (axes[0], "rosalia", "An asteroid drifts past (TIC 319367605)"),
        (axes[1], "hd36815", "A camera artefact (HD 36815)"),
    ):
        part = table[table.object == key]
        ax.plot(part.hours, part.change_percent, "o", ms=4.5, color=c["blue"])
        style(ax, c, title, "Hours from the event", "Brightness change (%)" if key == "rosalia" else "")
    axes[0].axvline(-0.4, color=c["orange"], lw=2)
    axes[0].text(-1.0, 0.95, "314 Rosalia\nat its closest", ha="right", va="top", color=c["ink"])
    axes[1].text(3.4, -0.24, "missing light is centred\nnearly 2 pixels off the star", color=c["ink"], va="center")
    save(fig, "imposters", mode)


def audit(mode):
    c, table = THEMES[mode], pd.read_csv(DATA / "audit_salinas2025.csv")
    fig, ax = plt.subplots(figsize=(9, 6.6), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.2, h_pad=0.2)
    line = np.array([350, 40000])
    ax.plot(line, line, color=c["soft"], lw=1.2, ls="--")
    for status, colour, marker in (("reproduced", c["blue"], "o"), ("needs review", c["orange"], "D")):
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


def banner(name, tagline, filename, size, title_size):
    """Real data only: the stars searched, at their sky positions, over the folded dip."""
    stars = pd.read_csv(DATA / "plots/sector110_stars.csv")
    dip = pd.read_csv(DATA / "plots/tic4809705_folded.csv").query("ephemeris == 'measured'")
    scale = size[0] / 15
    fig = plt.figure(figsize=size, facecolor="#060914")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off()
    glow = np.linspace(-1, 1, 400)
    xx, yy = np.meshgrid(glow, glow)
    haze = np.exp(-((xx - 0.45) ** 2 / 0.5 + (yy - 0.15) ** 2 / 0.7))
    night = LinearSegmentedColormap.from_list("night", ["#060914", "#0d1a38", "#17305f"])
    ax.imshow(haze, extent=[0, 1, 0, 1], aspect="auto", cmap=night, origin="lower", vmin=0, vmax=1.35)
    x = 1 - (stars.ra - stars.ra.min()) / np.ptp(stars.ra)
    y = (stars.dec - stars.dec.min()) / np.ptp(stars.dec)
    bright = np.clip((14.5 - stars.tmag) / 10, 0.04, 1)
    warm = np.clip((stars.teff.fillna(6500) - 3000) / 7000, 0, 1).to_numpy()[:, None]
    colour = (1 - warm) * np.array([1.0, 0.74, 0.5]) + warm * np.array([0.72, 0.84, 1.0])
    fade = np.clip((x - 0.12) / 0.45, 0.18, 1)
    ax.scatter(
        x, y, s=(0.35 + 15 * bright**2.8) * scale, c=np.column_stack([colour, (0.35 + 0.65 * bright) * fade]), lw=0
    )
    top = stars.assign(x=x, y=y, fade=fade)[stars.tmag < 5]
    ax.scatter(
        top.x,
        top.y,
        s=110 * scale,
        c=np.column_stack([np.tile([0.6, 0.78, 1.0], (len(top), 1)), 0.13 * top.fade]),
        lw=0,
    )
    dx = 0.50 + (dip.hours + 4) / 8 * 0.46
    dy = 0.44 + dip.change_percent * 0.95
    for width, alpha in ((16, 0.05), (9, 0.09), (4.5, 0.18)):
        ax.plot(dx, dy, color="#5fb0ff", lw=width * scale, alpha=alpha, solid_capstyle="round")
    ax.plot(dx, dy, "o-", color="#e4f2ff", lw=1.8 * scale, ms=5 * scale)
    ax.text(0.05, 0.76, name, color="white", fontsize=title_size, weight="bold", va="center")
    ax.text(0.052, 0.575, tagline, color="#b9c8e2", fontsize=title_size * 0.32, va="center", linespacing=1.5)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    fig.savefig(OUT / filename, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--name", default="Second Light")
    parser.add_argument("--tagline", default="A skeptical second look at public space data")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    for mode in THEMES:
        for draw in (funnel, candidate, imposters, audit, pulsators):
            draw(mode)
    banner(args.name, args.tagline, "banner.png", (15, 5), 50)
    banner(args.name, args.tagline.replace(" at ", "\nat "), "social-preview.png", (8, 4), 30)


if __name__ == "__main__":
    main()
