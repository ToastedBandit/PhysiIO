#!/usr/bin/env python3
"""Run and verify the 5-day physiological preset (PhysiCell_settings_physiological.xml)
and generate docs/assets/physiological.png.
"""

import glob
import shutil
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_DIR = SCRIPT_DIR.parent
PHYSICELL_ROOT = PROJECT_DIR.parents[1]

sys.path.insert(0, str(PROJECT_DIR / "tests"))
from verify_physi_io import parse_multicellds_snapshot, summarize_snapshot  # noqa: E402


def render_physiological_svg(days, series, out_png: Path):
    W, H = 1220, 480

    def map_x(val, x0, x1, vmin, vmax):
        return x0 + (val - vmin) / max(1e-9, vmax - vmin) * (x1 - x0)

    def map_y(val, y0, y1, vmin, vmax):
        return y0 - (val - vmin) / max(1e-9, vmax - vmin) * (y0 - y1)

    def polyline(xs, ys, x0, x1, y0, y1, xmin, xmax, ymin, ymax, color, width=2.6, dash="", marker="circle"):
        pts = [(map_x(x, x0, x1, xmin, xmax), map_y(y, y0, y1, ymin, ymax)) for x, y in zip(xs, ys)]
        pt_str = " ".join(f"{px:.1f},{py:.1f}" for px, py in pts)
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        parts = [f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{dash_attr} points="{pt_str}"/>']
        for px, py in pts:
            if marker == "circle":
                parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.4" fill="{color}" stroke="white" stroke-width="0.9"/>')
            elif marker == "triangle":
                parts.append(f'<polygon points="{px:.1f},{py-4.0:.1f} {px-3.6:.1f},{py+3.0:.1f} {px+3.6:.1f},{py+3.0:.1f}" fill="{color}" stroke="white" stroke-width="0.9"/>')
            elif marker == "square":
                parts.append(f'<rect x="{px-2.8:.1f}" y="{py-2.8:.1f}" width="5.6" height="5.6" fill="{color}" stroke="white" stroke-width="0.9"/>')
            elif marker == "diamond":
                parts.append(f'<polygon points="{px:.1f},{py-4.0:.1f} {px+3.6:.1f},{py:.1f} {px:.1f},{py+4.0:.1f} {px-3.6:.1f},{py:.1f}" fill="{color}" stroke="white" stroke-width="0.9"/>')
        return "\n".join(parts)

    def nice_ymax(vals, step=50, floor=100):
        m = max(vals) if vals else floor
        return float(max(floor, int((m // step + 1) * step)))

    def panel_axes(x0, x1, y0, y1, title, xlabel, ylabel_l, ylabel_r, color_l, color_r,
                   xmin, xmax, xticks, ymin_l, ymax_l, yticks_l, ymin_r, ymax_r, yticks_r,
                   fmt_l="{:.0f}", fmt_r="{:.2f}"):
        elems = [f'<rect x="{x0}" y="{y1}" width="{x1-x0}" height="{y0-y1}" fill="#fbfcfe" stroke="#d0d7de" stroke-width="1.2"/>']
        for yv in yticks_l:
            py = map_y(yv, y0, y1, ymin_l, ymax_l)
            elems.append(f'<line x1="{x0}" y1="{py:.1f}" x2="{x1}" y2="{py:.1f}" stroke="#e6ebf1" stroke-width="1"/>')
            elems.append(f'<text x="{x0-8}" y="{py+4:.1f}" text-anchor="end" font-size="11.5" fill="{color_l}">{fmt_l.format(yv)}</text>')
        for yv in yticks_r:
            py = map_y(yv, y0, y1, ymin_r, ymax_r)
            elems.append(f'<text x="{x1+8}" y="{py+4:.1f}" text-anchor="start" font-size="11.5" fill="{color_r}">{fmt_r.format(yv)}</text>')
        for xv in xticks:
            px = map_x(xv, x0, x1, xmin, xmax)
            elems.append(f'<line x1="{px:.1f}" y1="{y1}" x2="{px:.1f}" y2="{y0}" stroke="#eef2f6" stroke-width="1"/>')
            elems.append(f'<text x="{px:.1f}" y="{y0+19}" text-anchor="middle" font-size="11.5" fill="#333">{xv:.0f}</text>')
        cx = (x0 + x1) / 2
        cy = (y0 + y1) / 2
        elems.append(f'<text x="{cx:.1f}" y="{y1-14}" text-anchor="middle" font-size="14.5" font-weight="bold" fill="#1f2328">{title}</text>')
        elems.append(f'<text x="{cx:.1f}" y="{y0+42}" text-anchor="middle" font-size="12.5" fill="#24292f">{xlabel}</text>')
        elems.append(f'<text x="{x0-48}" y="{cy:.1f}" text-anchor="middle" font-size="12.5" font-weight="600" fill="{color_l}" transform="rotate(-90 {x0-48} {cy:.1f})">{ylabel_l}</text>')
        elems.append(f'<text x="{x1+52}" y="{cy:.1f}" text-anchor="middle" font-size="12.5" font-weight="600" fill="{color_r}" transform="rotate(90 {x1+52} {cy:.1f})">{ylabel_r}</text>')
        return "\n".join(elems)

    tumor = [s["live_tumor_count"] for s in series]
    antigen = [s["mean_tumor_antigen"] for s in series]
    pdl1 = [s["mean_tumor_pd_l1"] for s in series]
    cart = [s["live_car_t_count"] for s in series]
    exh = [s["mean_car_t_exhaustion"] for s in series]

    dmax = max(days)
    xticks = [0, 1, 2, 3, 4, 5]
    ymax_t = nice_ymax(tumor, step=50, floor=250)
    yticks_t = [ymax_t * k / 5.0 for k in range(6)]
    ymax_c = nice_ymax(cart, step=20, floor=100)
    yticks_c = [ymax_c * k / 5.0 for k in range(6)]

    ax0, ax1, ay0, ay1 = 80, 535, 405, 68
    bx0, bx1, by0, by1 = 685, 1140, 405, 68

    svg_parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="DejaVu Sans, Arial, sans-serif">',
        f'<rect width="{W}" height="{H}" fill="white"/>',
        f'<text x="{W/2:.0f}" y="27" text-anchor="middle" font-size="16" font-weight="bold" fill="#111827">PhysiIO (v0.4) - 5-Day Physiological Myeloma / CAR-T Preset (checkpoint + cytokines + AICD)</text>',
        panel_axes(
            ax0, ax1, ay0, ay1,
            "A. Tumor Burden, Antigen &amp; Adaptive PD-L1", "Time (days)",
            "Live tumor count", "Mean antigen / PD-L1",
            "#1f77b4", "#d62728",
            0.0, dmax, xticks,
            0.0, ymax_t, yticks_t,
            0.0, 1.0, [0.0, 0.25, 0.50, 0.75, 1.0],
        ),
        polyline(days, tumor, ax0, ax1, ay0, ay1, 0.0, dmax, 0.0, ymax_t, "#1f77b4", width=2.6, marker="circle"),
        polyline(days, antigen, ax0, ax1, ay0, ay1, 0.0, dmax, 0.0, 1.0, "#d62728", width=2.5, marker="triangle"),
        polyline(days, pdl1, ax0, ax1, ay0, ay1, 0.0, dmax, 0.0, 1.0, "#9333ea", width=2.2, dash="5,4", marker="square"),
        f'<rect x="{ax1-206}" y="{ay1+8}" width="198" height="62" rx="4" fill="white" fill-opacity="0.92" stroke="#d0d7de"/>',
        f'<line x1="{ax1-198}" y1="{ay1+23}" x2="{ax1-178}" y2="{ay1+23}" stroke="#1f77b4" stroke-width="2.6"/>',
        f'<text x="{ax1-171}" y="{ay1+27}" font-size="11" fill="#24292f">Live tumor count</text>',
        f'<line x1="{ax1-198}" y1="{ay1+41}" x2="{ax1-178}" y2="{ay1+41}" stroke="#d62728" stroke-width="2.5"/>',
        f'<text x="{ax1-171}" y="{ay1+45}" font-size="11" fill="#24292f">Mean antigen_level (right)</text>',
        f'<line x1="{ax1-198}" y1="{ay1+59}" x2="{ax1-178}" y2="{ay1+59}" stroke="#9333ea" stroke-width="2.2" stroke-dasharray="5,4"/>',
        f'<text x="{ax1-171}" y="{ay1+63}" font-size="11" fill="#24292f">Mean pd_l1_level (right)</text>',
        # Panel B
        panel_axes(
            bx0, bx1, by0, by1,
            "B. CAR-T Expansion &amp; Exhaustion", "Time (days)",
            "Live CAR-T count", "Mean exhaustion",
            "#7c3aed", "#d97706",
            0.0, dmax, xticks,
            0.0, ymax_c, yticks_c,
            0.0, 1.0, [0.0, 0.25, 0.50, 0.75, 1.0],
        ),
        polyline(days, cart, bx0, bx1, by0, by1, 0.0, dmax, 0.0, ymax_c, "#7c3aed", width=2.6, marker="circle"),
        polyline(days, exh, bx0, bx1, by0, by1, 0.0, dmax, 0.0, 1.0, "#d97706", width=2.6, marker="diamond"),
        f'<rect x="{bx1-196}" y="{by0-52}" width="188" height="44" rx="4" fill="white" fill-opacity="0.92" stroke="#d0d7de"/>',
        f'<line x1="{bx1-188}" y1="{by0-36}" x2="{bx1-168}" y2="{by0-36}" stroke="#7c3aed" stroke-width="2.6"/>',
        f'<text x="{bx1-161}" y="{by0-32}" font-size="11" fill="#24292f">Live CAR-T count</text>',
        f'<line x1="{bx1-188}" y1="{by0-18}" x2="{bx1-168}" y2="{by0-18}" stroke="#d97706" stroke-width="2.6"/>',
        f'<text x="{bx1-161}" y="{by0-14}" font-size="11" fill="#24292f">Mean exhaustion (right)</text>',
        "</svg>",
    ]

    out_png.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(suffix=".svg", mode="w", encoding="utf-8", delete=False) as tf:
        tf.write("\n".join(svg_parts))
        svg_path = Path(tf.name)
    try:
        rsvg = shutil.which("rsvg-convert")
        if rsvg:
            subprocess.run([rsvg, "-w", "1400", "-o", str(out_png), str(svg_path)], check=True)
        else:
            magick = shutil.which("magick") or shutil.which("convert")
            subprocess.run([magick, "-density", "150", str(svg_path), str(out_png)], check=True)
    finally:
        svg_path.unlink(missing_ok=True)


def main():
    phys_xml = PROJECT_DIR / "config" / "PhysiCell_settings_physiological.xml"
    out_png = PROJECT_DIR / "docs" / "assets" / "physiological.png"
    exe = PHYSICELL_ROOT / "project"
    if not exe.exists():
        raise FileNotFoundError(f"Compiled executable not found at {exe}. Run 'make load PROJ=PhysiIO && make' first.")

    with tempfile.TemporaryDirectory(prefix="pc_phys5d_") as tmp:
        tp = Path(tmp)
        out_dir = tp / "output"
        out_dir.mkdir(parents=True, exist_ok=True)

        tree = ET.parse(phys_xml)
        root = tree.getroot()
        root.find("./save/folder").text = str(out_dir)
        # Sample every 6 hours for a crisp 21-point plot
        root.find("./save/full_data/interval").text = "360"
        cfg_path = tp / "PhysiCell_settings_physiological.xml"
        tree.write(cfg_path, encoding="utf-8")

        t0 = time.monotonic()
        proc = subprocess.run([str(exe), str(cfg_path)], cwd=str(PHYSICELL_ROOT), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        elapsed = time.monotonic() - t0
        if proc.returncode != 0:
            raise RuntimeError(f"Physiological run failed (exit {proc.returncode}):\n{proc.stderr[-1500:]}")

        series = [summarize_snapshot(parse_multicellds_snapshot(Path(f))) for f in sorted(glob.glob(str(out_dir / "output*.xml")))]

    any_invalid = any(s["has_invalid_values"] for s in series)
    init_s = series[0]
    mid_s = series[len(series) // 2]
    final_s = series[-1]

    print(f"5-day physiological run completed in {elapsed:.2f}s ({len(series)} snapshots)")
    print(f"Invalid/NaN/out-of-range states: {'YES' if any_invalid else 'none'}")
    for label, s in [("t = 0.0 d", init_s), (f"t = {mid_s['time']/1440.0:.1f} d", mid_s), (f"t = {final_s['time']/1440.0:.1f} d", final_s)]:
        print(
            f"  {label}: live_tumor={s['live_tumor_count']}, antigen={s['mean_tumor_antigen']:.4f}, "
            f"pd_l1={s['mean_tumor_pd_l1']:.4f}, live_car_t={s['live_car_t_count']}, "
            f"kills={int(round(s['total_car_t_kills']))}, exhaustion={s['mean_car_t_exhaustion']:.4f}"
        )

    days = [s["time"] / 1440.0 for s in series]
    render_physiological_svg(days, series, out_png)
    print(f"Saved physiological plot to {out_png}")
    sys.exit(1 if any_invalid else 0)


if __name__ == "__main__":
    main()
