#!/usr/bin/env python3
"""Generate the 4-panel PhysiIO summary figure (docs/assets/summary.png).

Runs deterministic scenarios via ./project and renders a 2x2 grid:
  - Panel A: Tumor clearance (treatment vs antigen=0 control) & mean antigen_level
  - Panel B: CAR-T clonal expansion wave (treatment vs control) & mean exhaustion
  - Panel C: Dual-target OR-gate escape resistance & anti-PD-1 checkpoint rescue
  - Panel D: Multi-pair AND-gate bystander sparing & delayed BiTE dosing window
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
from verify_physi_io import run_simulation  # noqa: E402


def render_with_svg(times_h, data, out_png: Path):
    W, H = 1280, 880

    def map_x(val, x0, x1, vmin, vmax):
        return x0 + (val - vmin) / max(1e-9, vmax - vmin) * (x1 - x0)

    def map_y(val, y0, y1, vmin, vmax):
        return y0 - (val - vmin) / max(1e-9, vmax - vmin) * (y0 - y1)

    def polyline(xs, ys, x0, x1, y0, y1, xmin, xmax, ymin, ymax, color, width=2.6, dash="", marker="circle", opacity=1.0, open_marker=False):
        pts = [(map_x(x, x0, x1, xmin, xmax), map_y(y, y0, y1, ymin, ymax)) for x, y in zip(xs, ys)]
        pt_str = " ".join(f"{px:.1f},{py:.1f}" for px, py in pts)
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        op_attr = f' stroke-opacity="{opacity:.2f}"' if opacity < 1.0 else ""
        parts = [f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{dash_attr}{op_attr} stroke-linecap="round" points="{pt_str}"/>']
        fill_c = "white" if open_marker else color
        stroke_c = color if open_marker else "white"
        stroke_w = "1.8" if open_marker else "0.9"
        for px, py in pts:
            if marker == "circle":
                parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.7" fill="{fill_c}" stroke="{stroke_c}" stroke-width="{stroke_w}"/>')
            elif marker == "square":
                parts.append(f'<rect x="{px-3.0:.1f}" y="{py-3.0:.1f}" width="6.0" height="6.0" fill="{fill_c}" stroke="{stroke_c}" stroke-width="{stroke_w}"/>')
            elif marker == "triangle":
                parts.append(f'<polygon points="{px:.1f},{py-4.2:.1f} {px-3.8:.1f},{py+3.2:.1f} {px+3.8:.1f},{py+3.2:.1f}" fill="{fill_c}" stroke="{stroke_c}" stroke-width="{stroke_w}"/>')
            elif marker == "diamond":
                parts.append(f'<polygon points="{px:.1f},{py-4.4:.1f} {px+4.0:.1f},{py:.1f} {px:.1f},{py+4.4:.1f} {px-4.0:.1f},{py:.1f}" fill="{fill_c}" stroke="{stroke_c}" stroke-width="{stroke_w}"/>')
        return "\n".join(parts)

    def panel_axes(x0, x1, y0, y1, title, xlabel, ylabel_l, ylabel_r, color_l, color_r,
                   xmin, xmax, xticks, ymin_l, ymax_l, yticks_l, ymin_r=None, ymax_r=None, yticks_r=None,
                   fmt_l="{:.0f}", fmt_r="{:.2f}"):
        elems = [f'<rect x="{x0}" y="{y1}" width="{x1-x0}" height="{y0-y1}" fill="#fbfcfe" stroke="#d0d7de" stroke-width="1.2"/>']
        for yv in yticks_l:
            py = map_y(yv, y0, y1, ymin_l, ymax_l)
            elems.append(f'<line x1="{x0}" y1="{py:.1f}" x2="{x1}" y2="{py:.1f}" stroke="#e6ebf1" stroke-width="1"/>')
            elems.append(f'<text x="{x0-8}" y="{py+4:.1f}" text-anchor="end" font-size="11.5" fill="{color_l}">{fmt_l.format(yv)}</text>')
        if yticks_r is not None:
            for yv in yticks_r:
                py = map_y(yv, y0, y1, ymin_r, ymax_r)
                elems.append(f'<text x="{x1+8}" y="{py+4:.1f}" text-anchor="start" font-size="11.5" fill="{color_r}">{fmt_r.format(yv)}</text>')
        for xv in xticks:
            px = map_x(xv, x0, x1, xmin, xmax)
            elems.append(f'<line x1="{px:.1f}" y1="{y1}" x2="{px:.1f}" y2="{y0}" stroke="#eef2f6" stroke-width="1"/>')
            elems.append(f'<text x="{px:.1f}" y="{y0+18}" text-anchor="middle" font-size="11.5" fill="#333">{xv:.0f}</text>')
        cx = (x0 + x1) / 2
        cy = (y0 + y1) / 2
        elems.append(f'<text x="{cx:.1f}" y="{y1-14}" text-anchor="middle" font-size="14.5" font-weight="bold" fill="#1f2328">{title}</text>')
        elems.append(f'<text x="{cx:.1f}" y="{y0+38}" text-anchor="middle" font-size="12.5" fill="#24292f">{xlabel}</text>')
        elems.append(f'<text x="{x0-48}" y="{cy:.1f}" text-anchor="middle" font-size="12.5" font-weight="600" fill="{color_l}" transform="rotate(-90 {x0-48} {cy:.1f})">{ylabel_l}</text>')
        if ylabel_r:
            elems.append(f'<text x="{x1+52}" y="{cy:.1f}" text-anchor="middle" font-size="12.5" font-weight="600" fill="{color_r}" transform="rotate(90 {x1+52} {cy:.1f})">{ylabel_r}</text>')
        return "\n".join(elems)

    tmax = max(times_h)
    xticks = [0, 2, 4, 6, 8, 10, 12]

    # 2x2 grid coordinates
    ax0, ax1, ay0, ay1 = 80, 560, 395, 75
    bx0, bx1, by0, by1 = 710, 1190, 395, 75
    cx0, cx1, cy0, cy1 = 80, 560, 815, 495
    dx0, dx1, dy0, dy1 = 710, 1190, 815, 495

    bite_x = map_x(6.0, dx0, dx1, 0.0, tmax)
    ymax_d_bite = 240.0

    svg_parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="DejaVu Sans, Arial, sans-serif">',
        f'<rect width="{W}" height="{H}" fill="white"/>',
        f'<text x="{W/2:.0f}" y="30" text-anchor="middle" font-size="17" font-weight="bold" fill="#111827">PhysiIO (v0.4) - Emergent Immuno-Oncology Dynamics (seed = 42)</text>',
        # Panel A
        panel_axes(
            ax0, ax1, ay0, ay1,
            "A. Tumor Clearance &amp; Antigen Escape", "Time (hours)",
            "Live tumor count", "Mean antigen_level",
            "#1f77b4", "#d62728",
            0.0, tmax, xticks,
            0.0, 300.0, [0, 60, 120, 180, 240, 300],
            0.0, 0.60, [0.0, 0.15, 0.30, 0.45, 0.60],
        ),
        polyline(times_h, data["ctrl_tumor"], ax0, ax1, ay0, ay1, 0.0, tmax, 0.0, 300.0, "#6e7781", width=2.0, dash="6,4", marker="square"),
        polyline(times_h, data["treat_tumor"], ax0, ax1, ay0, ay1, 0.0, tmax, 0.0, 300.0, "#1f77b4", width=2.6, marker="circle"),
        polyline(times_h, data["treat_antigen"], ax0, ax1, ay0, ay1, 0.0, tmax, 0.0, 0.60, "#d62728", width=2.6, marker="triangle"),
        f'<rect x="{ax0+10}" y="{ay1+8}" width="218" height="62" rx="4" fill="white" fill-opacity="0.92" stroke="#d0d7de"/>',
        f'<line x1="{ax0+18}" y1="{ay1+23}" x2="{ax0+38}" y2="{ay1+23}" stroke="#1f77b4" stroke-width="2.6"/>',
        f'<text x="{ax0+45}" y="{ay1+27}" font-size="11.5" fill="#24292f">Live tumor (treatment)</text>',
        f'<line x1="{ax0+18}" y1="{ay1+41}" x2="{ax0+38}" y2="{ay1+41}" stroke="#6e7781" stroke-width="2.0" stroke-dasharray="6,4"/>',
        f'<text x="{ax0+45}" y="{ay1+45}" font-size="11.5" fill="#24292f">Live tumor (antigen=0 ctrl)</text>',
        f'<line x1="{ax0+18}" y1="{ay1+59}" x2="{ax0+38}" y2="{ay1+59}" stroke="#d62728" stroke-width="2.6"/>',
        f'<text x="{ax0+45}" y="{ay1+63}" font-size="11.5" fill="#24292f">Mean antigen_level (right)</text>',
        # Panel B
        panel_axes(
            bx0, bx1, by0, by1,
            "B. CAR-T Clonal Expansion &amp; Exhaustion", "Time (hours)",
            "Live CAR-T count", "Mean exhaustion",
            "#7c3aed", "#d97706",
            0.0, tmax, xticks,
            0.0, 100.0, [0, 20, 40, 60, 80, 100],
            0.0, 0.50, [0.0, 0.10, 0.20, 0.30, 0.40, 0.50],
        ),
        polyline(times_h, data["ctrl_cart"], bx0, bx1, by0, by1, 0.0, tmax, 0.0, 100.0, "#6e7781", width=2.0, dash="6,4", marker="square"),
        polyline(times_h, data["treat_cart"], bx0, bx1, by0, by1, 0.0, tmax, 0.0, 100.0, "#7c3aed", width=2.6, marker="circle"),
        polyline(times_h, data["treat_exh"], bx0, bx1, by0, by1, 0.0, tmax, 0.0, 0.50, "#d97706", width=2.6, marker="diamond"),
        f'<rect x="{bx1-214}" y="{by0-68}" width="206" height="62" rx="4" fill="white" fill-opacity="0.92" stroke="#d0d7de"/>',
        f'<line x1="{bx1-206}" y1="{by0-53}" x2="{bx1-186}" y2="{by0-53}" stroke="#7c3aed" stroke-width="2.6"/>',
        f'<text x="{bx1-179}" y="{by0-49}" font-size="11.5" fill="#24292f">CAR-T count (treatment)</text>',
        f'<line x1="{bx1-206}" y1="{by0-35}" x2="{bx1-186}" y2="{by0-35}" stroke="#6e7781" stroke-width="2.0" stroke-dasharray="6,4"/>',
        f'<text x="{bx1-179}" y="{by0-31}" font-size="11.5" fill="#24292f">CAR-T count (antigen=0 ctrl)</text>',
        f'<line x1="{bx1-206}" y1="{by0-17}" x2="{bx1-186}" y2="{by0-17}" stroke="#d97706" stroke-width="2.6"/>',
        f'<text x="{bx1-179}" y="{by0-13}" font-size="11.5" fill="#24292f">Mean exhaustion (right)</text>',
        # Panel C
        panel_axes(
            cx0, cx1, cy0, cy1,
            "C. Dual-Target OR-Gate &amp; Anti-PD-1 Rescue", "Time (hours)",
            "Live tumor count", "",
            "#1f2328", "#1f2328",
            0.0, tmax, xticks,
            0.0, 240.0, [0, 40, 80, 120, 160, 200, 240],
        ),
        polyline(times_h, data["single_esc_tumor"], cx0, cx1, cy0, cy1, 0.0, tmax, 0.0, 240.0, "#64748b", width=2.2, dash="6,4", marker="square"),
        polyline(times_h, data["tandem_tumor"], cx0, cx1, cy0, cy1, 0.0, tmax, 0.0, 240.0, "#0d9488", width=6.0, marker="circle", opacity=0.45),
        polyline(times_h, data["pdl1_untreated_tumor"], cx0, cx1, cy0, cy1, 0.0, tmax, 0.0, 240.0, "#c026d3", width=2.2, dash="5,4", marker="triangle"),
        polyline(times_h, data["pdl1_rescue_tumor"], cx0, cx1, cy0, cy1, 0.0, tmax, 0.0, 240.0, "#15803d", width=2.4, dash="4,3", marker="diamond", open_marker=True),
        f'<rect x="{cx0+10}" y="{cy1+8}" width="268" height="80" rx="4" fill="white" fill-opacity="0.92" stroke="#d0d7de"/>',
        f'<line x1="{cx0+18}" y1="{cy1+23}" x2="{cx0+38}" y2="{cy1+23}" stroke="#64748b" stroke-width="2.2" stroke-dasharray="6,4"/>',
        f'<text x="{cx0+45}" y="{cy1+27}" font-size="11.5" fill="#24292f">Single-target (AgA-low escape)</text>',
        f'<line x1="{cx0+18}" y1="{cy1+41}" x2="{cx0+38}" y2="{cy1+41}" stroke="#0d9488" stroke-width="5.5" stroke-opacity="0.45"/>',
        f'<text x="{cx0+45}" y="{cy1+45}" font-size="11.5" fill="#24292f">Tandem OR-gate (AgA OR AgB)</text>',
        f'<line x1="{cx0+18}" y1="{cy1+59}" x2="{cx0+38}" y2="{cy1+59}" stroke="#c026d3" stroke-width="2.2" stroke-dasharray="5,4"/>',
        f'<text x="{cx0+45}" y="{cy1+63}" font-size="11.5" fill="#24292f">PD-L1-high (untreated, exh=0.98)</text>',
        f'<line x1="{cx0+18}" y1="{cy1+77}" x2="{cx0+38}" y2="{cy1+77}" stroke="#15803d" stroke-width="2.4" stroke-dasharray="4,3"/>',
        f'<polygon points="{cx0+28},{cy1+73} {cx0+32},{cy1+77} {cx0+28},{cy1+81} {cx0+24},{cy1+77}" fill="white" stroke="#15803d" stroke-width="1.6"/>',
        f'<text x="{cx0+45}" y="{cy1+81}" font-size="11.5" fill="#24292f">PD-L1-high + anti-PD-1 (exh=0.32)</text>',
        # Panel D: Multi-pair bystander sparing & delayed BiTE dosing
        panel_axes(
            dx0, dx1, dy0, dy1,
            "D. AND-Gate Bystander Sparing &amp; Delayed BiTE", "Time (hours)",
            "Healthy bystander count", "Delayed BiTE tumor count",
            "#2563eb", "#b45309",
            0.0, tmax, xticks,
            0.0, 80.0, [0, 20, 40, 60, 80],
            0.0, ymax_d_bite, [0, 60, 120, 180, 240],
            fmt_l="{:.0f}", fmt_r="{:.0f}",
        ),
        f'<line x1="{bite_x:.1f}" y1="{dy1}" x2="{bite_x:.1f}" y2="{dy0}" stroke="#b45309" stroke-width="1.5" stroke-dasharray="4,4" stroke-opacity="0.7"/>',
        f'<text x="{bite_x+5:.1f}" y="{dy1+16}" font-size="10.5" font-weight="600" fill="#b45309">BiTE ON (6 h)</text>',
        polyline(times_h, data["bys_single"], dx0, dx1, dy0, dy1, 0.0, tmax, 0.0, 80.0, "#dc2626", width=2.4, dash="6,4", marker="square"),
        polyline(times_h, data["bys_and"], dx0, dx1, dy0, dy1, 0.0, tmax, 0.0, 80.0, "#2563eb", width=2.6, marker="circle"),
        polyline(times_h, data["timed_bite_tumor"], dx0, dx1, dy0, dy1, 0.0, tmax, 0.0, ymax_d_bite, "#b45309", width=2.6, marker="diamond"),
        f'<rect x="{dx0+10}" y="{dy0-68}" width="256" height="62" rx="4" fill="white" fill-opacity="0.92" stroke="#d0d7de"/>',
        f'<line x1="{dx0+18}" y1="{dy0-53}" x2="{dx0+38}" y2="{dy0-53}" stroke="#2563eb" stroke-width="2.6"/>',
        f'<text x="{dx0+45}" y="{dy0-49}" font-size="11.5" fill="#24292f">Healthy bystander (AND-gate spared)</text>',
        f'<line x1="{dx0+18}" y1="{dy0-35}" x2="{dx0+38}" y2="{dy0-35}" stroke="#dc2626" stroke-width="2.4" stroke-dasharray="6,4"/>',
        f'<text x="{dx0+45}" y="{dy0-31}" font-size="11.5" fill="#24292f">Healthy bystander (single-target)</text>',
        f'<line x1="{dx0+18}" y1="{dy0-17}" x2="{dx0+38}" y2="{dy0-17}" stroke="#b45309" stroke-width="2.6"/>',
        f'<text x="{dx0+45}" y="{dy0-13}" font-size="11.5" fill="#24292f">Tumor under delayed BiTE (right)</text>',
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
                raise RuntimeError("Neither rsvg-convert nor ImageMagick found.")
            subprocess.run([magick, "-density", "150", str(svg_path), str(out_png)], check=True)
    finally:
        svg_path.unlink(missing_ok=True)


def main():
    base_xml = PROJECT_DIR / "config" / "PhysiCell_settings.xml"
    bystander_xml = PROJECT_DIR / "config" / "PhysiCell_settings_bystander.xml"
    out_png = PROJECT_DIR / "docs" / "assets" / "summary.png"

    dt_common = {
        "tumor_antigen_mean": 0.05,
        "tumor_antigen_std": 0.05,
        "tumor_antigen_b_mean": 0.80,
        "tumor_antigen_b_std": 0.10,
        "antigen_b_mutation_probability": 0.05,
    }
    cp_common = {
        "checkpoint_enabled": True,
        "cytokine_feedback_enabled": True,
        "tumor_antigen_mean": 0.75,
        "tumor_antigen_std": 0.10,
        "antigen_mutation_probability": 0.05,
        "tumor_pd_l1_mean": 0.85,
        "tumor_pd_l1_std": 0.05,
    }

    with tempfile.TemporaryDirectory(prefix="pc_plot_v04_") as tmp:
        tp = Path(tmp)
        _, treat, _ = run_simulation(PHYSICELL_ROOT, base_xml, {}, tp / "treat", 1)
        _, ctrl, _ = run_simulation(
            PHYSICELL_ROOT,
            base_xml,
            {"tumor_antigen_mean": 0.0, "tumor_antigen_std": 0.0, "tumor_antigen_min": 0.0, "tumor_antigen_max": 0.0},
            tp / "ctrl",
            1,
        )
        _, single_esc, _ = run_simulation(PHYSICELL_ROOT, base_xml, {**dt_common, "dual_target_enabled": False}, tp / "se", 1)
        _, tandem, _ = run_simulation(PHYSICELL_ROOT, base_xml, {**dt_common, "dual_target_enabled": True}, tp / "td", 1)
        _, pdl1_un, _ = run_simulation(PHYSICELL_ROOT, base_xml, {**cp_common, "anti_pd1_global_concentration": 0.0}, tp / "pu", 1)
        _, pdl1_res, _ = run_simulation(PHYSICELL_ROOT, base_xml, {**cp_common, "anti_pd1_global_concentration": 3.0}, tp / "pr", 1)
        _, bys_single, _ = run_simulation(PHYSICELL_ROOT, bystander_xml, {"dual_target_enabled": False}, tp / "bs", 1)
        _, bys_and, _ = run_simulation(PHYSICELL_ROOT, bystander_xml, {"dual_target_enabled": True, "dual_target_logic": "and_min"}, tp / "ba", 1)
        _, timed_bite, _ = run_simulation(
            PHYSICELL_ROOT,
            base_xml,
            {
                "bite_enabled": True,
                "bite_global_concentration": 2.0,
                "bite_dose_start_min": 360.0,
                "tumor_antigen_mean": 0.85,
                "tumor_antigen_std": 0.05,
                "antigen_mutation_probability": 0.0,
            },
            tp / "tb",
            1,
        )

    times_h = [s["time"] / 60.0 for s in treat]
    data = {
        "treat_tumor": [s["live_tumor_count"] for s in treat],
        "ctrl_tumor": [s["live_tumor_count"] for s in ctrl],
        "treat_antigen": [s["mean_tumor_antigen"] for s in treat],
        "treat_cart": [s["live_car_t_count"] for s in treat],
        "ctrl_cart": [s["live_car_t_count"] for s in ctrl],
        "treat_exh": [s["mean_car_t_exhaustion"] for s in treat],
        "single_esc_tumor": [s["live_tumor_count"] for s in single_esc],
        "tandem_tumor": [s["live_tumor_count"] for s in tandem],
        "pdl1_untreated_tumor": [s["live_tumor_count"] for s in pdl1_un],
        "pdl1_rescue_tumor": [s["live_tumor_count"] for s in pdl1_res],
        "bys_single": [s["live_bystander_count"] for s in bys_single],
        "bys_and": [s["live_bystander_count"] for s in bys_and],
        "timed_bite_tumor": [s["live_tumor_count"] for s in timed_bite],
    }

    render_with_svg(times_h, data, out_png)
    print(f"Saved 4-panel plot to {out_png}")


if __name__ == "__main__":
    main()
