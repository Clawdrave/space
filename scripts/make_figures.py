#!/usr/bin/env python3
"""Redraw every figure in the README from the files in data/. Works offline.

python scripts/make_figures.py
"""

from datetime import datetime, timedelta
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from space import passes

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
    axes[0].axvline(-0.4, color=c["accent"], lw=2)
    axes[0].text(-1.0, 0.95, "314 Rosalia\nat its closest", ha="right", va="top", color=c["ink"])
    axes[1].text(3.4, -0.24, "missing light is centred\nnearly 2 pixels off the star", color=c["ink"], va="center")
    save(fig, "imposters", mode)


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


def globe(cx, cy, r, lat0=-8.0, lon0=-138.0):
    """Gemini 10's real path over the Pacific, on a plain globe, in front of the real stars searched."""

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
    sat, row = tamoure()
    track = [passes.look(sat, datetime(1966, 7, 19, 15, 58) + timedelta(seconds=30 * k), 0, 0) for k in range(96)]
    path = line(np.array([t["lat"] for t in track]), np.array([t["lon"] for t in track]), 1.12)
    sx, sy, _ = project(np.array([row.lat]), np.array([row.lon]))
    return (
        f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="#0d1117" stroke="#30363d"/>'
        f'<path d="{grid}" fill="none" stroke="#30363d" stroke-width="1"/>'
        f'<path d="{path}" fill="none" stroke="#f2cc60" stroke-width="2.5" stroke-linecap="round"/>'
        f'<circle cx="{sx[0]:.1f}" cy="{sy[0]:.1f}" r="16" fill="#ff7b72" opacity="0.18"/>'
        f'<circle cx="{sx[0]:.1f}" cy="{sy[0]:.1f}" r="5" fill="#ff7b72"/>'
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
MONO = "ui-monospace, SFMono-Regular, 'Cascadia Code', Menlo, monospace"
LABEL = "space: hunting for discoveries in public space data"
DEFS = (
    '<defs><linearGradient id="g" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#0d1117"/>'
    '<stop offset="1" stop-color="#161b2e"/></linearGradient><radialGradient id="glow"><stop offset="0" '
    'stop-color="#58a6ff" stop-opacity="0.18"/><stop offset="1" stop-color="#58a6ff" stop-opacity="0"/></radialGradient></defs>'
)


def words(x, y, size, text, fill, font=SANS, extra=""):
    return f'<text x="{x}" y="{y}" font-family="{font}" font-size="{size}" fill="{fill}" {extra}>{text}</text>'


def banner():
    """Same layout and colours as the math repo's banner, so the two sit together."""
    art = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="1280" height="360" viewBox="0 0 1280 360" role="img" aria-label="{LABEL}">'
        f'<title>{LABEL}</title>{DEFS}<rect width="1280" height="360" rx="20" fill="url(#g)"/>'
        '<circle cx="1055" cy="169" r="202" fill="url(#glow)"/>'
        '<rect x="910" y="24" width="290" height="290" rx="10" fill="none" stroke="#30363d"/>'
        + stars(918, 32, 274, 274)
        + globe(1055, 169, 100)
        + words(80, 178, 96, "space", "#e6edf3", extra='font-weight="700" letter-spacing="-3"')
        + words(84, 230, 26, "Looking for what everyone missed in public space data.", "#8b949e")
        + words(84, 266, 26, "Every find gets attacked before it gets believed.", "#8b949e")
        + words(1055, 340, 13, "Gemini 10 over a French test site, 1966", "#8b949e", MONO, 'text-anchor="middle"')
        + "</svg>\n"
    )
    (OUT / "banner.svg").write_text(art, encoding="utf-8", newline="\n")


def social():
    """GitHub's link preview must be a PNG, so this one is drawn as SVG and converted."""
    import resvg_py

    art = (
        '<svg xmlns="http://www.w3.org/2000/svg" width="1280" height="640" viewBox="0 0 1280 640">'
        f'{DEFS}<rect width="1280" height="640" fill="url(#g)"/><circle cx="960" cy="320" r="340" fill="url(#glow)"/>'
        + stars(690, 40, 550, 560)
        + globe(965, 320, 200)
        + words(80, 300, 132, "space", "#e6edf3", "Segoe UI", 'font-weight="700" letter-spacing="-4"')
        + words(86, 366, 30, "Looking for what everyone", "#8b949e", "Segoe UI")
        + words(86, 408, 30, "missed in public space data.", "#8b949e", "Segoe UI")
        + "</svg>"
    )
    (OUT / "social-preview.png").write_bytes(bytes(resvg_py.svg_to_bytes(svg_string=art)))


def main():
    OUT.mkdir(exist_ok=True)
    for mode in THEMES:
        for draw in (gemini10, funnel, candidate, imposters, audit, pulsators):
            draw(mode)
    banner()
    social()


if __name__ == "__main__":
    main()
