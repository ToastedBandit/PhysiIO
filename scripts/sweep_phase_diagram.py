#!/usr/bin/env python3
"""Parallel 2D parameter sweep and therapeutic phase-diagram generator for PhysiIO (v0.7).

Stdlib-only (uses ProcessPoolExecutor + SVG -> PNG via rsvg-convert / ImageMagick).
Default sweep maps the clearance-vs-relapse boundary across:
  - X-axis: anti_pd1_global_concentration (0.0 -> 4.0)
  - Y-axis: number_of_car_t_cells (10 -> 60 against 120 PD-L1-high tumor cells)

Researchers can sweep any two <user_parameters> via CLI flags, e.g.:
  python3 user_projects/PhysiIO/scripts/sweep_phase_diagram.py \
      --x-param anti_pd1_global_concentration --x-values 0,0.25,0.5,1,2,4 \
      --y-param number_of_car_t_cells --y-values 10,20,30,45,60 \
      --out-csv sweep_results.csv --out-png docs/assets/phase_diagram.png
"""

import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_DIR = SCRIPT_DIR.parent
PHYSICELL_ROOT = PROJECT_DIR.parents[1]

sys.path.insert(0, str(PROJECT_DIR / "tests"))
from verify_physi_io import run_simulation  # noqa: E402


def _run_point(args):
    """Worker function executed in a separate process for one (y, x) grid point."""
    yi, xi, base_xml_str, overrides = args
    with tempfile.TemporaryDirectory(prefix=f"pc_sweep_{yi}_{xi}_") as tmp:
        init_s, _, final_s = run_simulation(
            PHYSICELL_ROOT,
            Path(base_xml_str),
            overrides=overrides,
            work_dir=Path(tmp),
            omp_threads=1,
        )
    return yi, xi, init_s, final_s


def lerp_rgb(c0, c1, t):
    t = max(0.0, min(1.0, t))
    r = int(round(c0[0] + (c1[0] - c0[0]) * t))
    g = int(round(c0[1] + (c1[1] - c0[1]) * t))
    b = int(round(c0[2] + (c1[2] - c0[2]) * t))
    return f"rgb({r},{g},{b})"


def tumor_color(val, vmax):
    # Green (clearance=0) -> Warm yellow (mid) -> Crimson (relapse/escape)
    t = max(0.0, min(1.0, val / max(1.0, vmax)))
    if t < 0.5:
        return lerp_rgb((22, 163, 74), (250, 204, 21), t * 2.0)
    return lerp_rgb((250, 204, 21), (220, 38, 38), (t - 0.5) * 2.0)


def exhaustion_color(val):
    # Teal (fit=0.0) -> Amber (0.5) -> Dark crimson (1.0)
    t = max(0.0, min(1.0, val))
    if t < 0.5:
        return lerp_rgb((13, 148, 136), (245, 158, 11), t * 2.0)
    return lerp_rgb((245, 158, 11), (185, 28, 28), (t - 0.5) * 2.0)


def render_phase_diagram_svg(x_label, y_label, x_vals, y_vals, tumor_grid, exh_grid, out_png: Path):
    W, H = 1240, 520
    nx, ny = len(x_vals), len(y_vals)

    def draw_heatmap(x0, y0, gw, gh, title, grid, color_fn, fmt_fn, colorbar_label, lo_lbl, hi_lbl):
        cw = gw / nx
        ch = gh / ny
        elems = [
            f'<text x="{x0 + gw/2:.1f}" y="{y0 - 16}" text-anchor="middle" font-size="15" font-weight="bold" fill="#1f2328">{title}</text>'
        ]
        # Draw rows bottom-to-top so y_vals[0] is at bottom and y_vals[-1] is at top
        for yi in range(ny):
            row_top = y0 + (ny - 1 - yi) * ch
            for xi in range(nx):
                col_left = x0 + xi * cw
                v = grid[yi][xi]
                fill = color_fn(v)
                elems.append(
                    f'<rect x="{col_left:.1f}" y="{row_top:.1f}" width="{cw:.1f}" height="{ch:.1f}" '
                    f'fill="{fill}" stroke="white" stroke-width="2"/>'
                )
                txt = fmt_fn(v)
                elems.append(
                    f'<text x="{col_left + cw/2:.1f}" y="{row_top + ch/2 + 5:.1f}" '
                    f'text-anchor="middle" font-size="13" font-weight="bold" fill="#111827">{txt}</text>'
                )
            # Y-axis tick label
            elems.append(
                f'<text x="{x0 - 10}" y="{row_top + ch/2 + 4:.1f}" text-anchor="end" font-size="12" fill="#374151">{y_vals[yi]}</text>'
            )
        for xi in range(nx):
            col_cx = x0 + (xi + 0.5) * cw
            elems.append(
                f'<text x="{col_cx:.1f}" y="{y0 + gh + 20}" text-anchor="middle" font-size="12" fill="#374151">{x_vals[xi]}</text>'
            )
        elems.append(
            f'<rect x="{x0}" y="{y0}" width="{gw}" height="{gh}" fill="none" stroke="#9ca3af" stroke-width="1.2"/>'
        )
        elems.append(
            f'<text x="{x0 + gw/2:.1f}" y="{y0 + gh + 44}" text-anchor="middle" font-size="13" font-weight="600" fill="#1f2328">{x_label}</text>'
        )
        cy = y0 + gh / 2
        elems.append(
            f'<text x="{x0 - 52}" y="{cy:.1f}" text-anchor="middle" font-size="13" font-weight="600" fill="#1f2328" transform="rotate(-90 {x0 - 52} {cy:.1f})">{y_label}</text>'
        )
        # Mini legend strip below axis
        elems.append(
            f'<text x="{x0 + gw/2:.1f}" y="{y0 + gh + 64}" text-anchor="middle" font-size="11" fill="#4b5563">{colorbar_label} ({lo_lbl} -> {hi_lbl})</text>'
        )
        return "\n".join(elems)

    vmax_t = max(max(row) for row in tumor_grid)
    vmax_t = max(vmax_t, 120.0)

    svg_parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="DejaVu Sans, Arial, sans-serif">',
        f'<rect width="{W}" height="{H}" fill="white"/>',
        f'<text x="{W/2:.0f}" y="28" text-anchor="middle" font-size="16.5" font-weight="bold" fill="#111827">PhysiIO (v0.7) - Therapeutic Phase Diagram (PD-L1-High Tumor + AICD, seed = 42)</text>',
        draw_heatmap(
            95, 78, 470, 355,
            "A. Final Live Tumor Count (12 h)",
            tumor_grid,
            lambda v: tumor_color(v, vmax_t),
            lambda v: f"{int(round(v))}",
            "Color scale: green = clearance, yellow = partial, red = relapse",
            "0", f"{int(round(vmax_t))}+",
        ),
        draw_heatmap(
            695, 78, 470, 355,
            "B. Mean Final CAR-T Exhaustion (12 h)",
            exh_grid,
            exhaustion_color,
            lambda v: f"{v:.2f}" if v == v else "N/A",
            "Color scale: teal = fit, amber = moderate, crimson = exhausted",
            "0.00", "1.00",
        ),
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


def parse_value(raw: str):
    s = raw.strip()
    try:
        if "." not in s and "e" not in s.lower():
            return int(s)
        return float(s)
    except ValueError:
        return s


def main():
    parser = argparse.ArgumentParser(description="Run a parallel 2D parameter sweep and generate a PhysiIO phase diagram.")
    parser.add_argument("--xml", default=str(PROJECT_DIR / "config" / "PhysiCell_settings.xml"), help="Base XML config path")
    parser.add_argument("--x-param", default="anti_pd1_global_concentration", help="X-axis <user_parameters> name")
    parser.add_argument("--x-values", default="0.0,0.25,0.5,1.0,2.0,4.0", help="Comma-separated X-axis values")
    parser.add_argument("--y-param", default="number_of_car_t_cells", help="Y-axis <user_parameters> name")
    parser.add_argument("--y-values", default="10,20,30,45,60", help="Comma-separated Y-axis values")
    parser.add_argument("--workers", type=int, default=min(6, os.cpu_count() or 2), help="Parallel worker processes")
    parser.add_argument("--out-png", default=str(PROJECT_DIR / "docs" / "assets" / "phase_diagram.png"), help="Output heatmap PNG path")
    parser.add_argument("--out-csv", default="", help="Optional CSV path for raw sweep results")
    args = parser.parse_args()

    x_vals = [parse_value(v) for v in args.x_values.split(",")]
    y_vals = [parse_value(v) for v in args.y_values.split(",")]

    base_overrides = {
        "checkpoint_enabled": True,
        "tumor_pd_l1_mean": 0.85,
        "tumor_pd_l1_std": 0.05,
        "tumor_antigen_mean": 0.75,
        "tumor_antigen_std": 0.10,
        "antigen_mutation_probability": 0.05,
        "car_t_aicd_rate": 0.002,
    }

    jobs = []
    for yi, yv in enumerate(y_vals):
        for xi, xv in enumerate(x_vals):
            ov = dict(base_overrides)
            ov[args.x_param] = xv
            ov[args.y_param] = yv
            jobs.append((yi, xi, args.xml, ov))

    tumor_grid = [[0.0] * len(x_vals) for _ in y_vals]
    exh_grid = [[0.0] * len(x_vals) for _ in y_vals]
    rows = []

    print(f"Running {len(jobs)} simulations across {args.workers} parallel workers...")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(_run_point, job) for job in jobs]
        done = 0
        for fut in as_completed(futures):
            yi, xi, init_s, final_s = fut.result()
            tumor_grid[yi][xi] = float(final_s["live_tumor_count"])
            exh_grid[yi][xi] = float(final_s["mean_car_t_exhaustion"])
            rows.append({
                args.y_param: y_vals[yi],
                args.x_param: x_vals[xi],
                "initial_tumor": init_s["live_tumor_count"],
                "final_tumor": final_s["live_tumor_count"],
                "final_car_t": final_s["live_car_t_count"],
                "total_kills": int(round(final_s["total_car_t_kills"])),
                "mean_exhaustion": round(final_s["mean_car_t_exhaustion"], 4),
            })
            done += 1
            if done % 6 == 0 or done == len(jobs):
                print(f"  Completed {done}/{len(jobs)} runs...")

    if args.out_csv:
        csv_path = Path(args.out_csv)
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        rows.sort(key=lambda r: (r[args.y_param], r[args.x_param]))
        with csv_path.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
        print(f"Saved sweep CSV to {csv_path}")

    out_png = Path(args.out_png)
    render_phase_diagram_svg(args.x_param, args.y_param, x_vals, y_vals, tumor_grid, exh_grid, out_png)
    print(f"Saved phase diagram to {out_png}")


if __name__ == "__main__":
    main()
