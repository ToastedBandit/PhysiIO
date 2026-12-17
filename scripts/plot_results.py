#!/usr/bin/env python3
"""Generate the 2-panel summary figure (docs/assets/v0.1_summary.png) for README.md.

Runs the deterministic baseline (treatment) and antigen-negative control scenarios
using the compiled ./project executable, then renders:
  - Panel A: Live tumor count (treatment vs control) & mean tumor antigen_level over time
  - Panel B: Mean CAR-T exhaustion & mean effective_attack_rate over time

Uses matplotlib if available; otherwise generates a crisp SVG and rasterizes via rsvg-convert.
"""

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_DIR = SCRIPT_DIR.parent
PHYSICELL_ROOT = PROJECT_DIR.parents[1]

sys.path.insert(0, str(PROJECT_DIR / "tests"))
from verify_immunotherapy import run_simulation  # noqa: E402


def render_with_matplotlib(times_h, treat_tumor, ctrl_tumor, treat_antigen, treat_exh, treat_eff, out_png: Path):
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=180)
    fig.patch.set_facecolor("white")

    # Panel A
    ax1.set_title("A. Tumor Clearance & Antigen Escape", fontsize=11.5, fontweight="bold", pad=10)
    l1, = ax1.plot(times_h, treat_tumor, color="#1f77b4", lw=2.4, marker="o", ms=4, label="Live tumor (treatment)")
    l2, = ax1.plot(times_h, ctrl_tumor, color="#6c757d", lw=2.0, ls="--", marker="s", ms=3.5, label="Live tumor (antigen=0 control)")
    ax1.set_xlabel("Time (hours)")
    ax1.set_ylabel("Live tumor cell count", color="#1f77b4")
    ax1.tick_params(axis="y", labelcolor="#1f77b4")
    ax1.grid(True, alpha=0.25)

    ax1r = ax1.twinx()
    l3, = ax1r.plot(times_h, treat_antigen, color="#d62728", lw=2.4, marker="^", ms=4, label="Mean antigen_level (treatment)")
    ax1r.set_ylabel("Mean tumor antigen_level", color="#d62728")
    ax1r.set_ylim(0.0, 0.65)
    ax1r.tick_params(axis="y", labelcolor="#d62728")
    ax1.legend([l1, l2, l3], [l.get_label() for l in (l1, l2, l3)], loc="upper left", fontsize=8.5, frameon=True)

    # Panel B
    ax2.set_title("B. CAR-T Exhaustion & Potency Loss", fontsize=11.5, fontweight="bold", pad=10)
    b1, = ax2.plot(times_h, treat_exh, color="#e67e22", lw=2.4, marker="o", ms=4, label="Mean exhaustion")
    ax2.set_xlabel("Time (hours)")
    ax2.set_ylabel("Mean CAR-T exhaustion", color="#e67e22")
    ax2.set_ylim(0.0, 0.80)
    ax2.tick_params(axis="y", labelcolor="#e67e22")
    ax2.grid(True, alpha=0.25)

    ax2r = ax2.twinx()
    b2, = ax2r.plot(times_h, treat_eff, color="#16a085", lw=2.4, marker="D", ms=4, label="Mean effective_attack_rate (1/min)")
    ax2r.set_ylabel("Effective attack rate (1/min)", color="#16a085")
    ax2r.set_ylim(0.0, 0.30)
    ax2r.tick_params(axis="y", labelcolor="#16a085")
    ax2.legend([b1, b2], [b.get_label() for b in (b1, b2)], loc="center right", fontsize=8.5, frameon=True)

    fig.tight_layout(pad=1.6)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=180)
    plt.close(fig)


def render_with_svg(times_h, treat_tumor, ctrl_tumor, treat_antigen, treat_exh, treat_eff, out_png: Path):
    W, H = 1200, 480

    def map_x(val, x0, x1, vmin, vmax):
        return x0 + (val - vmin) / max(1e-9, vmax - vmin) * (x1 - x0)

    def map_y(val, y0, y1, vmin, vmax):
        # y0 = bottom, y1 = top
        return y0 - (val - vmin) / max(1e-9, vmax - vmin) * (y0 - y1)

    def polyline(xs, ys, x0, x1, y0, y1, xmin, xmax, ymin, ymax, color, width=2.8, dash="", marker="circle"):
        pts = [(map_x(x, x0, x1, xmin, xmax), map_y(y, y0, y1, ymin, ymax)) for x, y in zip(xs, ys)]
        pt_str = " ".join(f"{px:.1f},{py:.1f}" for px, py in pts)
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        parts = [f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{dash_attr} points="{pt_str}"/>']
        for px, py in pts:
            if marker == "circle":
                parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="4.0" fill="{color}" stroke="white" stroke-width="1"/>')
            elif marker == "square":
                parts.append(f'<rect x="{px-3.3:.1f}" y="{py-3.3:.1f}" width="6.6" height="6.6" fill="{color}" stroke="white" stroke-width="1"/>')
            elif marker == "triangle":
                parts.append(f'<polygon points="{px:.1f},{py-4.5:.1f} {px-4.2:.1f},{py+3.5:.1f} {px+4.2:.1f},{py+3.5:.1f}" fill="{color}" stroke="white" stroke-width="1"/>')
            elif marker == "diamond":
                parts.append(f'<polygon points="{px:.1f},{py-4.5:.1f} {px+4.2:.1f},{py:.1f} {px:.1f},{py+4.5:.1f} {px-4.2:.1f},{py:.1f}" fill="{color}" stroke="white" stroke-width="1"/>')
        return "\n".join(parts)

    def panel_axes(x0, x1, y0, y1, title, xlabel, ylabel_l, ylabel_r, color_l, color_r,
                   xmin, xmax, xticks, ymin_l, ymax_l, yticks_l, ymin_r, ymax_r, yticks_r, fmt_l="{:.0f}", fmt_r="{:.2f}"):
        elems = []
        elems.append(f'<rect x="{x0}" y="{y1}" width="{x1-x0}" height="{y0-y1}" fill="#fbfcfe" stroke="#d0d7de" stroke-width="1.2"/>')
        # Grid & Y-left ticks
        for yv in yticks_l:
            py = map_y(yv, y0, y1, ymin_l, ymax_l)
            elems.append(f'<line x1="{x0}" y1="{py:.1f}" x2="{x1}" y2="{py:.1f}" stroke="#e6ebf1" stroke-width="1"/>')
            elems.append(f'<text x="{x0-8}" y="{py+4:.1f}" text-anchor="end" font-size="12" fill="{color_l}">{fmt_l.format(yv)}</text>')
        # Y-right ticks
        for yv in yticks_r:
            py = map_y(yv, y0, y1, ymin_r, ymax_r)
            elems.append(f'<text x="{x1+8}" y="{py+4:.1f}" text-anchor="start" font-size="12" fill="{color_r}">{fmt_r.format(yv)}</text>')
        # X ticks
        for xv in xticks:
            px = map_x(xv, x0, x1, xmin, xmax)
            elems.append(f'<line x1="{px:.1f}" y1="{y1}" x2="{px:.1f}" y2="{y0}" stroke="#eef2f6" stroke-width="1"/>')
            elems.append(f'<text x="{px:.1f}" y="{y0+20}" text-anchor="middle" font-size="12" fill="#333">{xv:.0f}</text>')
        # Titles & labels
        cx = (x0 + x1) / 2
        cy = (y0 + y1) / 2
        elems.append(f'<text x="{cx:.1f}" y="{y1-16}" text-anchor="middle" font-size="15" font-weight="bold" fill="#1f2328">{title}</text>')
        elems.append(f'<text x="{cx:.1f}" y="{y0+44}" text-anchor="middle" font-size="13" fill="#24292f">{xlabel}</text>')
        elems.append(f'<text x="{x0-48}" y="{cy:.1f}" text-anchor="middle" font-size="13" font-weight="600" fill="{color_l}" transform="rotate(-90 {x0-48} {cy:.1f})">{ylabel_l}</text>')
        elems.append(f'<text x="{x1+54}" y="{cy:.1f}" text-anchor="middle" font-size="13" font-weight="600" fill="{color_r}" transform="rotate(90 {x1+54} {cy:.1f})">{ylabel_r}</text>')
        return "\n".join(elems)

    tmax = max(times_h)
    xticks = [0, 2, 4, 6, 8, 10, 12]
    ymax_tumor = max(300, int((max(max(ctrl_tumor), max(treat_tumor)) // 50 + 1) * 50))
    yticks_tumor = [0, 60, 120, 180, 240, 300] if ymax_tumor <= 300 else [0, 100, 200, 300, 400]

    # Panel A bounds
    ax0, ax1, ay0, ay1 = 80, 520, 405, 65
    # Panel B bounds
    bx0, bx1, by0, by1 = 680, 1120, 405, 65

    svg_parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="DejaVu Sans, Arial, sans-serif">',
        f'<rect width="{W}" height="{H}" fill="white"/>',
        f'<text x="{W/2:.0f}" y="26" text-anchor="middle" font-size="16" font-weight="bold" fill="#111827">PhysiCell Modern Immunotherapy (v0.1.1) — Accelerated Verification Regime (seed = 42)</text>',
        panel_axes(
            ax0, ax1, ay0, ay1,
            "A. Tumor Clearance &amp; Antigen Escape", "Time (hours)",
            "Live tumor cell count", "Mean tumor antigen_level",
            "#1f77b4", "#d62728",
            0.0, tmax, xticks,
            0.0, float(yticks_tumor[-1]), yticks_tumor,
            0.0, 0.60, [0.0, 0.15, 0.30, 0.45, 0.60],
            fmt_l="{:.0f}", fmt_r="{:.2f}",
        ),
        polyline(times_h, ctrl_tumor, ax0, ax1, ay0, ay1, 0.0, tmax, 0.0, float(yticks_tumor[-1]), "#6e7781", width=2.2, dash="7,5", marker="square"),
        polyline(times_h, treat_tumor, ax0, ax1, ay0, ay1, 0.0, tmax, 0.0, float(yticks_tumor[-1]), "#1f77b4", width=2.8, marker="circle"),
        polyline(times_h, treat_antigen, ax0, ax1, ay0, ay1, 0.0, tmax, 0.0, 0.60, "#d62728", width=2.8, marker="triangle"),
        # Panel A legend
        f'<rect x="{ax0+12}" y="{ay1+10}" width="222" height="68" rx="5" fill="white" fill-opacity="0.92" stroke="#d0d7de"/>',
        f'<line x1="{ax0+22}" y1="{ay1+27}" x2="{ax0+44}" y2="{ay1+27}" stroke="#1f77b4" stroke-width="2.8"/>',
        f'<text x="{ax0+52}" y="{ay1+31}" font-size="11.5" fill="#24292f">Live tumor (treatment)</text>',
        f'<line x1="{ax0+22}" y1="{ay1+46}" x2="{ax0+44}" y2="{ay1+46}" stroke="#6e7781" stroke-width="2.2" stroke-dasharray="6,4"/>',
        f'<text x="{ax0+52}" y="{ay1+50}" font-size="11.5" fill="#24292f">Live tumor (antigen=0 control)</text>',
        f'<line x1="{ax0+22}" y1="{ay1+65}" x2="{ax0+44}" y2="{ay1+65}" stroke="#d62728" stroke-width="2.8"/>',
        f'<text x="{ax0+52}" y="{ay1+69}" font-size="11.5" fill="#24292f">Mean antigen_level (treatment)</text>',
        # Panel B
        panel_axes(
            bx0, bx1, by0, by1,
            "B. CAR-T Exhaustion &amp; Potency Loss", "Time (hours)",
            "Mean CAR-T exhaustion", "Effective attack rate (1/min)",
            "#d97706", "#0d9488",
            0.0, tmax, xticks,
            0.0, 0.80, [0.0, 0.20, 0.40, 0.60, 0.80],
            0.0, 0.30, [0.0, 0.06, 0.12, 0.18, 0.24, 0.30],
            fmt_l="{:.2f}", fmt_r="{:.2f}",
        ),
        polyline(times_h, treat_exh, bx0, bx1, by0, by1, 0.0, tmax, 0.0, 0.80, "#d97706", width=2.8, marker="circle"),
        polyline(times_h, treat_eff, bx0, bx1, by0, by1, 0.0, tmax, 0.0, 0.30, "#0d9488", width=2.8, marker="diamond"),
        # Panel B legend
        f'<rect x="{bx1-238}" y="{by0-62}" width="226" height="50" rx="5" fill="white" fill-opacity="0.92" stroke="#d0d7de"/>',
        f'<line x1="{bx1-228}" y1="{by0-44}" x2="{bx1-206}" y2="{by0-44}" stroke="#d97706" stroke-width="2.8"/>',
        f'<text x="{bx1-198}" y="{by0-40}" font-size="11.5" fill="#24292f">Mean CAR-T exhaustion</text>',
        f'<line x1="{bx1-228}" y1="{by0-24}" x2="{bx1-206}" y2="{by0-24}" stroke="#0d9488" stroke-width="2.8"/>',
        f'<text x="{bx1-198}" y="{by0-20}" font-size="11.5" fill="#24292f">Effective attack rate (1/min)</text>',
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
            if not magick:
                raise RuntimeError("Neither matplotlib, rsvg-convert, nor ImageMagick found.")
            subprocess.run([magick, "-density", "150", str(svg_path), str(out_png)], check=True)
    finally:
        svg_path.unlink(missing_ok=True)


def main():
    base_xml = PROJECT_DIR / "config" / "PhysiCell_settings.xml"
    out_png = PROJECT_DIR / "docs" / "assets" / "v0.1_summary.png"

    with tempfile.TemporaryDirectory(prefix="pc_plot_") as tmp:
        tmp_path = Path(tmp)
        _, treat_series, _ = run_simulation(PHYSICELL_ROOT, base_xml, overrides={}, work_dir=tmp_path / "treat", omp_threads=1)
        _, ctrl_series, _ = run_simulation(
            PHYSICELL_ROOT,
            base_xml,
            overrides={
                "tumor_antigen_mean": 0.0,
                "tumor_antigen_std": 0.0,
                "tumor_antigen_min": 0.0,
                "tumor_antigen_max": 0.0,
            },
            work_dir=tmp_path / "ctrl",
            omp_threads=1,
        )

    times_h = [s["time"] / 60.0 for s in treat_series]
    treat_tumor = [s["live_tumor_count"] for s in treat_series]
    ctrl_tumor = [s["live_tumor_count"] for s in ctrl_series]
    treat_antigen = [s["mean_tumor_antigen"] for s in treat_series]
    treat_exh = [s["mean_car_t_exhaustion"] for s in treat_series]
    treat_eff = [s["mean_car_t_effective_attack_rate"] for s in treat_series]

    try:
        import matplotlib  # noqa: F401
        render_with_matplotlib(times_h, treat_tumor, ctrl_tumor, treat_antigen, treat_exh, treat_eff, out_png)
        print(f"Saved plot (matplotlib) to {out_png}")
    except ImportError:
        render_with_svg(times_h, treat_tumor, ctrl_tumor, treat_antigen, treat_exh, treat_eff, out_png)
        print(f"Saved plot (SVG -> PNG) to {out_png}")


if __name__ == "__main__":
    main()
