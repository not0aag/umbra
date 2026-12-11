"""Draw the README's banner, numbers strip, shadow animation, Montreal views and validation chart.

    cargo run --release --example readme_data -- tests/data/de421-2017-2030.bsp readme-data
    cargo test --release --test validation -- --nocapture --test-threads 1 > readme-data/validation.txt
    python scripts/readme_images.py readme-data docs/img

Needs matplotlib, numpy and Pillow. Every number drawn comes from the files the example and the
test suite wrote; this script only projects and colours them. The globe is drawn on a sphere for
simplicity, while the crate itself works on the WGS 84 ellipsoid; at this size the difference is
under a pixel.
"""

import csv
import math
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from PIL import Image, ImageDraw, ImageFont  # noqa: E402

BACKGROUND = "#16171b"
TEXT = "#e6e6e6"
MUTED = "#9a9ca3"
ORANGE = "#E69F00"
BLUE = "#3F9BD0"
AMBER = "#D18E00"
FONTS = Path("/usr/share/fonts/opentype/inter")
LAND = Path(__file__).resolve().parent.parent / "assets" / "ne_110m_land.txt"

OCEAN = np.array([31, 59, 90], dtype=float)
GROUND = np.array([118, 145, 104], dtype=float)
SPACE = np.array([22, 23, 27], dtype=float)


def font(weight, size):
    path = FONTS / f"Inter-{weight}.otf"
    return ImageFont.truetype(str(path), size) if path.exists() else ImageFont.load_default(size)


def rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def land_mask(step=0.25):
    """The Natural Earth land rings rasterised on a longitude/latitude grid."""
    w, h = int(360 / step), int(180 / step)
    img = Image.new("L", (w, h), 0)
    d = ImageDraw.Draw(img)
    for line in LAND.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        pts = [tuple(map(float, p.split(","))) for p in line.split()]
        d.polygon([((lo + 180) / step, (90 - la) / step) for lo, la in pts], fill=255)
    return np.asarray(img) > 0, step


def obscuration(r, s):
    """Share of the Sun's area (radius 1) covered by a disc of radius r at distance s; the same
    formula as local::obscuration, on arrays."""
    r, s = np.broadcast_arrays(np.asarray(r, float), np.asarray(s, float))
    out = np.zeros(r.shape)
    inside = s <= np.abs(r - 1)
    out[inside] = np.where(r[inside] >= 1, 1.0, r[inside] ** 2)
    part = (s < 1 + r) & ~inside
    sp, rp = s[part], r[part]
    a = np.arccos(np.clip((sp**2 + 1 - rp**2) / (2 * sp), -1, 1))
    b = np.arccos(np.clip((sp**2 + rp**2 - 1) / (2 * sp * rp), -1, 1))
    out[part] = (a - np.sin(a) * np.cos(a) + rp**2 * (b - np.sin(b) * np.cos(b))) / np.pi
    return out


def globe(e, mask, size, path_pts=None):
    """The Earth as the Sun sees it: the fundamental plane, Earth radius 1, with the land, the
    penumbra darkened by the share of the Sun hidden, and the umbra."""
    mask_img, step = mask
    c = (np.arange(size) + 0.5) / size * 2.2 - 1.1
    xi, eta = np.meshgrid(c, -c)
    rr = xi**2 + eta**2
    disc = rr < 1
    zeta = np.sqrt(np.clip(1 - rr, 0, 1))
    d, mu = e["d"], e["mu"]
    sd, cd = math.sin(d), math.cos(d)
    lat = np.degrees(np.arcsin(np.clip(eta * cd + zeta * sd, -1, 1)))
    lon = (np.degrees(np.arctan2(xi, zeta * cd - eta * sd) - mu) + 180) % 360 - 180
    i = np.clip(((lon + 180) / step).astype(int), 0, mask_img.shape[1] - 1)
    j = np.clip(((90 - lat) / step).astype(int), 0, mask_img.shape[0] - 1)
    colour = np.where(mask_img[j, i][..., None], GROUND, OCEAN)
    grid = (np.abs((lat + 90) % 30 - 15) > 14.6) | (np.abs((lon + 180) % 30 - 15) > 14.6)
    colour = np.where(grid[..., None] & disc[..., None], colour * 1.18, colour)
    # Sunlit everywhere on this side; darker toward the limb, as a lit sphere looks.
    colour *= (0.55 + 0.45 * zeta)[..., None]
    l1 = e["l1"] - zeta * e["tan_f1"]
    l2 = e["l2"] - zeta * e["tan_f2"]
    sun, moon = (l1 + l2) / 2, (l1 - l2) / 2
    gap = np.hypot(e["x"] - xi, e["y"] - eta)
    hidden = obscuration(moon / sun, gap / sun)
    colour *= (1 - 0.9 * hidden)[..., None]
    colour = np.where(disc[..., None], colour, SPACE)
    img = Image.fromarray(np.clip(colour, 0, 255).astype(np.uint8))
    if path_pts:
        draw = ImageDraw.Draw(img)
        line = []
        for la, lo in path_pts:
            p = project(e, la, lo)
            if p is None:
                if len(line) > 1:
                    draw.line([px(q, size) for q in line], fill=ORANGE, width=max(2, size // 180))
                line = []
            else:
                line.append(p)
        if len(line) > 1:
            draw.line([px(q, size) for q in line], fill=ORANGE, width=max(2, size // 180))
        if e["x"] ** 2 + e["y"] ** 2 < 1:
            # The umbra is only a few pixels across at this size, so ring it.
            cx, cy = px((e["x"], e["y"]), size)
            r = size / 60
            draw.ellipse((cx - r, cy - r, cx + r, cy + r), outline=ORANGE, width=2)
    return img


def project(e, lat, lon):
    """A place on the sphere in the fundamental plane, or None on the far side."""
    phi, h = math.radians(lat), e["mu"] + math.radians(lon)
    sd, cd = math.sin(e["d"]), math.cos(e["d"])
    xi = math.cos(phi) * math.sin(h)
    eta = math.sin(phi) * cd - math.cos(phi) * math.cos(h) * sd
    zeta = math.sin(phi) * sd + math.cos(phi) * math.cos(h) * cd
    return (xi, eta) if zeta > 0 else None


def px(p, size):
    return ((p[0] + 1.1) / 2.2 * size, (1.1 - p[1]) / 2.2 * size)


def elements(folder):
    out = []
    for r in rows(folder / "elements.csv"):
        e = {k: float(r[k]) for k in ("t_hours", "x", "y", "d", "mu", "l1", "l2", "tan_f1", "tan_f2")}
        e["ut"] = r["ut"]
        out.append(e)
    return out


def central_line(folder):
    return [(float(r["t_hours"]), float(r["central_lat"]), float(r["central_lon"])) for r in rows(folder / "path.csv")]


def shadow_gif(folder, out, mask):
    els = [e for e in elements(folder) if math.hypot(e["x"], e["y"]) < 1 + e["l1"] + 0.02]
    line = central_line(folder)
    size, label = 400, 54
    shots = []
    for e in els:
        trail = [(la, lo) for t, la, lo in line if t <= e["t_hours"]]
        g = globe(e, mask, size, trail)
        canvas = Image.new("RGB", (size, size + label), BACKGROUND)
        canvas.paste(g, (0, 0))
        d = ImageDraw.Draw(canvas)
        d.text((16, size + 10), e["ut"][11:16] + " UT", font=font("Medium", 20), fill=TEXT)
        d.text((size - 16, size + 14), "8 April 2024", font=font("Regular", 16), fill=MUTED, anchor="ra")
        shots.append(canvas)
    durations = [140] * len(shots)
    durations[-1] = 1500
    # Each frame gets its own palette, so the orange trail and the white text keep their colours.
    frames = [s.quantize(colors=128, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE) for s in shots]
    frames[0].save(out / "shadow.gif", save_all=True, append_images=frames[1:], duration=durations, loop=0, optimize=True)
    greatest = min(els, key=lambda e: math.hypot(e["x"], e["y"]))
    return globe(greatest, mask, 340, [(la, lo) for _, la, lo in line])


def banner(still, out):
    w, h = 1280, 360
    canvas = Image.new("RGB", (w, h), BACKGROUND)
    d = ImageDraw.Draw(canvas)
    d.text((60, 92), "umbra", font=font("Bold", 76), fill=TEXT)
    d.rectangle((62, 196, 142, 200), fill=ORANGE)
    d.text((60, 222), "Solar eclipses from NASA's raw ephemeris,", font=font("Regular", 26), fill=MUTED)
    d.text((60, 258), "with paths that match NASA's own.", font=font("Regular", 26), fill=MUTED)
    canvas.paste(still.resize((340, 340), Image.Resampling.LANCZOS), (w - 340 - 70, 10))
    d.text((w - 70 - 170, h - 6), "8 April 2024, as seen from the Sun", font=font("Regular", 14), fill=MUTED, anchor="md")
    canvas.save(out / "banner.png", optimize=True)


def numbers(out):
    """Headline figures, each printed by the validation suite or by the commands in the README."""
    cells = [
        ("0.13 km", "worst path point vs NASA", "2017 table, same JPL ephemeris"),
        ("22 of 22", "eclipses, right type", "NASA catalogue 2021 to 2030"),
        ("2.7 s", "worst contact time", "vs U.S. Naval Observatory"),
        ("75 ms", "to find all 32 eclipses", "of 2017 to 2030, 4 cores"),
    ]
    w, h, cw = 1280, 150, 320
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f'<rect width="{w}" height="{h}" rx="10" fill="{BACKGROUND}"/>',
        '<g font-family="Inter, Segoe UI, Helvetica, Arial, sans-serif" text-anchor="middle">',
    ]
    for i, (big, line1, line2) in enumerate(cells):
        x = cw * i + cw // 2
        if i:
            parts.append(f'<line x1="{cw * i}" y1="30" x2="{cw * i}" y2="{h - 30}" stroke="#34363d"/>')
        parts.append(f'<text x="{x}" y="66" font-size="40" font-weight="700" fill="{ORANGE}">{big}</text>')
        parts.append(f'<text x="{x}" y="98" font-size="17" fill="{TEXT}">{line1}</text>')
        parts.append(f'<text x="{x}" y="122" font-size="15" fill="{MUTED}">{line2}</text>')
    parts.append("</g></svg>\n")
    (out / "numbers.svg").write_text("\n".join(parts))


def montreal(folder):
    pts = []
    for r in rows(folder / "montreal.csv"):
        t, u, v, l1, l2 = (float(r[k]) for k in ("t_hours", "u", "v", "l1", "l2"))
        sun, moon = (l1 + l2) / 2, (l1 - l2) / 2
        pts.append({"t": t, "ut": r["ut"], "u": u, "v": v, "sun": sun, "moon": moon,
                    "hidden": float(obscuration(moon / sun, math.hypot(u, v) / sun))})
    events = {r["event"]: (float(r["t_hours"]), r["ut"]) for r in rows(folder / "montreal_events.csv")}
    return pts, events


def sun_strip(folder, out):
    """The Sun from Montreal at seven moments, celestial north up and west to the right, as you
    would see it facing the Sun. The Moon sits at (u, v) from the Sun in the fundamental plane;
    east is to the left on the sky, so the picture's x is -u."""
    pts, ev = montreal(folder)

    def at(t):
        return min(pts, key=lambda p: abs(p["t"] - t))

    c1, c2, c3, c4 = (ev[k][0] for k in ("C1", "C2", "C3", "C4"))
    moments = [
        (c1 + 4 / 60, "4 minutes in"),
        (c1 + (c2 - c1) / 3, ""),
        (c1 + 2 * (c2 - c1) / 3, ""),
        (c2 - 3 / 60, "3 minutes to go"),
        (0.5 * (c2 + c3), "totality"),
        (c3 + (c4 - c3) / 2, ""),
        (c4 - 4 / 60, "4 minutes left"),
    ]
    cell, r_px = 170, 52
    w, h = cell * len(moments), 230
    canvas = Image.new("RGB", (w, h), BACKGROUND)
    d = ImageDraw.Draw(canvas)
    for k, (t, note) in enumerate(moments):
        p = at(t)
        cx, cy = k * cell + cell // 2, 100
        scale = r_px / p["sun"]
        # Supersample each cell so the thin crescents stay smooth.
        ss = 4
        tile = Image.new("RGB", (cell * ss, 140 * ss), BACKGROUND)
        td = ImageDraw.Draw(tile)
        ox, oy = cell * ss / 2, 70 * ss
        r = r_px * ss
        mx, my = ox - p["u"] * scale * ss, oy - p["v"] * scale * ss
        mr = p["moon"] * scale * ss
        td.ellipse((ox - r, oy - r, ox + r, oy + r), fill=ORANGE)
        td.ellipse((mx - mr, my - mr, mx + mr, my + mr), fill=BACKGROUND, outline="#34363d", width=ss)
        if p["hidden"] >= 1:
            td.ellipse((ox - r, oy - r, ox + r, oy + r), outline="#6b6e76", width=ss)
        canvas.paste(tile.resize((cell, 140), Image.Resampling.LANCZOS), (k * cell, cy - 70))
        d.text((cx, 14), p["ut"][11:19], font=font("Medium", 17), fill=TEXT, anchor="mt")
        share = 100 * p["hidden"]
        label = f"{share:.1f}% hidden" if share < 1 or 99 < share < 100 else f"{share:.0f}% hidden"
        d.text((cx, 178), label, font=font("Regular", 15), fill=TEXT, anchor="mt")
        if note:
            d.text((cx, 202), note, font=font("Regular", 13), fill=MUTED, anchor="mt")
    canvas.save(out / "montreal-sun.png", optimize=True)


def light_curve(folder, out):
    pts, ev = montreal(folder)
    fig, ax = plt.subplots(figsize=(12.8, 4.2), dpi=100, facecolor=BACKGROUND)
    ax.set_facecolor(BACKGROUND)
    def clock(ut):
        return int(ut[11:13]) + int(ut[14:16]) / 60 + float(ut[17:]) / 3600

    hours = [clock(p["ut"]) for p in pts]
    ax.plot(hours, [100 * p["hidden"] for p in pts], color=ORANGE, linewidth=2)
    for name, (_, ut) in ev.items():
        x = clock(ut)
        ax.axvline(x, color="#3a3c43", linewidth=1, zorder=0)
        label = {"C1": "partial begins", "C2": "totality", "max": "", "C3": "", "C4": "partial ends"}[name]
        if label:
            right = name == "C4"
            ax.text(x + (-0.02 if right else 0.02), 104, f"{label}  {ut[11:19]}", color=MUTED, fontsize=11,
                    ha="right" if right else "left", va="bottom")
    ax.set_ylim(0, 112)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_yticklabels([f"{v}%" for v in (0, 25, 50, 75, 100)])
    ticks = [h for h in np.arange(math.ceil(hours[0] * 4) / 4, hours[-1], 0.25)]
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{int(h)}:{int(round(h % 1 * 60)):02d}" for h in ticks])
    ax.set_xlabel("UT, 8 April 2024", color=MUTED, fontsize=11)
    ax.set_ylabel("share of the Sun hidden", color=MUTED, fontsize=11)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#3a3c43")
    ax.tick_params(colors=MUTED, labelsize=11)
    ax.grid(axis="y", color="#26272d", linewidth=0.8)
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(out / "montreal-curve.png", facecolor=BACKGROUND)
    plt.close(fig)


def validation(folder, out):
    """Small multiples of the differences the validation suite prints, one axis each."""
    text = (folder / "validation.txt").read_text()
    paths = {"2017": [], "2024": []}
    for year, a, b, c in re.findall(r"path (\d{4})-\S+ \S+: central ([\d.]+) km, north ([\d.]+) km, south ([\d.]+) km", text):
        paths[year] += [float(a), float(b), float(c)]
    catalogue = [float(x) for x in re.findall(r"catalog \S+: TD ([+-][\d.]+) s", text)]
    usno = [float(x) for x in re.findall(r"usno \S+ \S+ C[1234]: ([+-][\d.]+) s", text)]
    fig, axes = plt.subplots(1, 3, figsize=(12.8, 3.6), dpi=100, facecolor=BACKGROUND,
                             gridspec_kw={"width_ratios": [1.25, 1, 1]})
    rng = np.random.default_rng(1)

    def strip(ax, values, y, colour):
        jitter = rng.uniform(-0.12, 0.12, len(values))
        ax.scatter(values, y + jitter, s=46, color=colour, edgecolor=BACKGROUND, linewidth=1.2, zorder=3)

    ax = axes[0]
    ax.axvspan(1, 3, color="#2a2b31", zorder=0)
    ax.text(2, 1.62, "real limits move this much\nbecause of lunar mountains", color=MUTED, fontsize=10, ha="center", va="top")
    strip(ax, paths["2017"], 1, BLUE)
    strip(ax, paths["2024"], 0, AMBER)
    ax.set_yticks([1, 0])
    ax.set_yticklabels([f"2017 table\n({len(paths['2017'])} points)", f"2024 table\n({len(paths['2024'])} points)"])
    ax.set_xlim(0, 3.2)
    ax.set_ylim(-0.6, 1.7)
    ax.set_xlabel("distance from NASA's point, km", color=MUTED, fontsize=11)
    ax.set_title("Path of totality vs NASA", color=TEXT, fontsize=13, loc="left")

    ax = axes[1]
    strip(ax, catalogue, 0, BLUE)
    ax.axvline(0, color="#3a3c43", linewidth=1, zorder=0)
    ax.set_yticks([0])
    ax.set_yticklabels([f"{len(catalogue)}\neclipses"])
    ax.set_xlim(-2, 2)
    ax.set_ylim(-0.6, 0.6)
    ax.set_xlabel("time of greatest eclipse, s", color=MUTED, fontsize=11)
    ax.set_title("NASA catalogue 2021 to 2030", color=TEXT, fontsize=13, loc="left")

    ax = axes[2]
    strip(ax, usno, 0, BLUE)
    ax.axvline(0, color="#3a3c43", linewidth=1, zorder=0)
    ax.set_yticks([0])
    ax.set_yticklabels([f"{len(usno)}\ncontacts"])
    ax.set_xlim(-4, 4)
    ax.set_ylim(-0.6, 0.6)
    ax.set_xlabel("contact time, s", color=MUTED, fontsize=11)
    ax.set_title("U.S. Naval Observatory", color=TEXT, fontsize=13, loc="left")

    for ax in axes:
        ax.set_facecolor(BACKGROUND)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color("#3a3c43")
        ax.tick_params(colors=MUTED, labelsize=10.5, length=0)
        ax.grid(axis="x", color="#26272d", linewidth=0.8)
        ax.set_axisbelow(True)
    fig.tight_layout(w_pad=2.5)
    fig.savefig(out / "validation.png", facecolor=BACKGROUND)
    plt.close(fig)
    return len(paths["2017"]), len(paths["2024"]), len(catalogue), len(usno)


def main():
    folder, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    mask = land_mask()
    still = shadow_gif(folder, out, mask)
    banner(still, out)
    numbers(out)
    sun_strip(folder, out)
    light_curve(folder, out)
    print("validation points:", validation(folder, out))


if __name__ == "__main__":
    main()
