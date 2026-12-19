#!/usr/bin/env python3
"""Parallel in silico clinical trial / virtual patient cohort runner for PhysiIO (v0.9).

Stdlib-only (uses ProcessPoolExecutor + SVG -> PNG via rsvg-convert / ImageMagick).
Samples N virtual patients with inter-patient heterogeneity in BCMA (Antigen A),
GPRC5D (Antigen B), PD-L1 baseline, and antigen escape propensity, then evaluates
every virtual patient across 4 paired immunotherapy arms:
  1. Mono BCMA CAR-T
  2. BCMA + anti-PD-1 (PK bolus-decay)
  3. Sequential BCMA -> GPRC5D switch (Wave 2 at 6 h)
  4. Tandem OR-Gate + anti-PD-1 (PK bolus-decay)

Usage (from root PhysiCell/ directory after `make load PROJ=PhysiIO && make -j4`):
  python3 user_projects/PhysiIO/scripts/virtual_cohort.py --n-patients 16 \
      --out-csv cohort_results.csv --out-png user_projects/PhysiIO/docs/assets/virtual_cohort.png
"""

import argparse
import csv
import html
import os
import random
import shutil
import statistics
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_DIR = SCRIPT_DIR.parent
PHYSICELL_ROOT = PROJECT_DIR.parents[1]

sys.path.insert(0, str(PROJECT_DIR / "tests"))
from verify_physi_io import parse_multicellds_snapshot, summarize_snapshot  # noqa: E402


def _run_patient_arm(args):
    """Run one (patient, arm) simulation in an isolated temporary directory."""
    patient_id, arm_name, base_xml_str, seed, overrides = args
    with tempfile.TemporaryDirectory(prefix=f"pc_cohort_p{patient_id}_") as tmp:
        tmp_path = Path(tmp)
        out_dir = tmp_path / "output"
        out_dir.mkdir(parents=True, exist_ok=True)

        tree = ET.parse(base_xml_str)
        root = tree.getroot()
        root.find("./save/folder").text = str(out_dir)
        root.find("./save/SVG/enable").text = "false"
        root.find("./save/full_data/interval").text = "720"
        root.find("./parallel/omp_num_threads").text = "1"
        root.find("./options/random_seed").text = str(seed)

        user_params = root.find("./user_parameters")
        for key, val in overrides.items():
            node = user_params.find(key)
            if node is not None:
                if isinstance(val, bool):
                    node.text = "true" if val else "false"
                else:
                    node.text = str(val)

        cfg_path = tmp_path / "config.xml"
        tree.write(cfg_path, encoding="utf-8")

        res = subprocess.run(
            [str(PHYSICELL_ROOT / "project"), str(cfg_path)],
            cwd=str(PHYSICELL_ROOT),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        if res.returncode != 0:
            raise RuntimeError(f"Patient {patient_id} ({arm_name}) failed:\n{res.stderr}")

        init_s = summarize_snapshot(parse_multicellds_snapshot(out_dir / "initial.xml"))
        final_s = summarize_snapshot(parse_multicellds_snapshot(out_dir / "final.xml"))
    return patient_id, arm_name, init_s, final_s


def classify_response(init_tumor, final_tumor):
    if final_tumor == 0:
        return "CR"
    if final_tumor <= 0.5 * init_tumor:
        return "PR"
    return "SD/PD"


def render_cohort_svg(arms, rows_by_arm, n_patients, out_png: Path):
    W, H = 1260, 520

    # Colors: CR (emerald), PR (amber), SD/PD (crimson)
    c_cr = "#16a34a"
    c_pr = "#f59e0b"
    c_pd = "#dc2626"
    arm_colors = ["#64748b", "#2563eb", "#0d9488", "#7c3aed"]

    elems = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="DejaVu Sans, Arial, sans-serif">',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        f'<text x="{W/2:.1f}" y="30" text-anchor="middle" font-size="18" font-weight="bold" fill="#111827">'
        f'PhysiIO Virtual Patient Cohort (N = {n_patients} Paired Patients Across 4 Regimens)</text>',
        f'<text x="{W/2:.1f}" y="50" text-anchor="middle" font-size="12" fill="#4b5563">'
        f'Inter-patient heterogeneity in BCMA/GPRC5D expression, PD-L1 checkpoint level, and antigen escape propensity</text>',
    ]

    # --- Panel A: Stacked Response Rates (CR / PR / SD-PD) ---
    ax0, ay0, aw, ah = 80, 102, 500, 315
    elems.append(f'<text x="{ax0 + aw/2:.1f}" y="{ay0 - 22}" text-anchor="middle" font-size="14" font-weight="bold" fill="#1f2328">A. Objective Response Rates (CR / PR / SD-PD)</text>')

    # Y-axis gridlines (0% to 100%)
    for pct in (0, 25, 50, 75, 100):
        yy = ay0 + ah - (pct / 100.0) * ah
        elems.append(f'<line x1="{ax0}" y1="{yy:.1f}" x2="{ax0 + aw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
        elems.append(f'<text x="{ax0 - 8}" y="{yy + 4:.1f}" text-anchor="end" font-size="11" fill="#4b5563">{pct}%</text>')

    slot_w = aw / len(arms)
    bar_w = slot_w * 0.56
    for i, arm in enumerate(arms):
        rows = rows_by_arm[arm]
        n = max(1, len(rows))
        n_cr = sum(1 for r in rows if r["response"] == "CR")
        n_pr = sum(1 for r in rows if r["response"] == "PR")
        n_pd = n - n_cr - n_pr

        bx = ax0 + i * slot_w + (slot_w - bar_w) / 2.0
        h_cr = (n_cr / n) * ah
        h_pr = (n_pr / n) * ah
        h_pd = (n_pd / n) * ah

        y_cr = ay0 + ah - h_cr
        y_pr = y_cr - h_pr
        y_pd = y_pr - h_pd

        if h_cr > 0:
            elems.append(f'<rect x="{bx:.1f}" y="{y_cr:.1f}" width="{bar_w:.1f}" height="{h_cr:.1f}" fill="{c_cr}"/>')
        if h_pr > 0:
            elems.append(f'<rect x="{bx:.1f}" y="{y_pr:.1f}" width="{bar_w:.1f}" height="{h_pr:.1f}" fill="{c_pr}"/>')
        if h_pd > 0:
            elems.append(f'<rect x="{bx:.1f}" y="{y_pd:.1f}" width="{bar_w:.1f}" height="{h_pd:.1f}" fill="{c_pd}"/>')

        orr = 100.0 * (n_cr + n_pr) / n
        cr_pct = 100.0 * n_cr / n
        elems.append(
            f'<text x="{bx + bar_w/2:.1f}" y="{ay0 - 5}" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#111827">'
            f'CR {cr_pct:.0f}% | ORR {orr:.0f}%</text>'
        )

        # Two-line arm label
        parts = arm.split(" | ")
        cx = bx + bar_w / 2.0
        for li, part in enumerate(parts):
            elems.append(f'<text x="{cx:.1f}" y="{ay0 + ah + 18 + li * 14}" text-anchor="middle" font-size="11" fill="#1f2328">{html.escape(part)}</text>')

    elems.append(f'<rect x="{ax0}" y="{ay0}" width="{aw}" height="{ah}" fill="none" stroke="#9ca3af" stroke-width="1.2"/>')

    # Legend for Panel A
    ly = ay0 + ah + 56
    for idx, (col, lbl) in enumerate([(c_cr, "CR (0 tumor)"), (c_pr, "PR (<=50% baseline)"), (c_pd, "Relapse / PD (>50%)")]):
        lx = ax0 + idx * 165
        elems.append(f'<rect x="{lx}" y="{ly - 9}" width="12" height="12" fill="{col}" rx="2"/>')
        elems.append(f'<text x="{lx + 17}" y="{ly + 1}" font-size="11" fill="#374151">{html.escape(lbl)}</text>')

    # --- Panel B: Per-Patient Tumor Burden Change Distribution ---
    bx0, by0, bw, bh = 690, 102, 520, 315
    elems.append(f'<text x="{bx0 + bw/2:.1f}" y="{by0 - 22}" text-anchor="middle" font-size="14" font-weight="bold" fill="#1f2328">B. Per-Patient Tumor Burden Change (% from Baseline)</text>')

    all_pcts = [r["pct_change"] for arm in arms for r in rows_by_arm[arm]]
    y_min = -105.0
    y_max = max(60.0, min(200.0, max(all_pcts) + 20.0))

    def y_map(val):
        clamped = max(y_min, min(y_max, val))
        return by0 + bh - ((clamped - y_min) / (y_max - y_min)) * bh

    for tick in (-100, -50, 0, 50, 100, 150):
        if y_min <= tick <= y_max:
            yy = y_map(tick)
            stroke = "#6b7280" if tick == 0 else "#e5e7eb"
            dash = ' stroke-dasharray="4,3"' if tick == -50 else ""
            elems.append(f'<line x1="{bx0}" y1="{yy:.1f}" x2="{bx0 + bw}" y2="{yy:.1f}" stroke="{stroke}" stroke-width="1"{dash}/>')
            elems.append(f'<text x="{bx0 - 8}" y="{yy + 4:.1f}" text-anchor="end" font-size="11" fill="#4b5563">{tick:+d}%</text>')

    bslot = bw / len(arms)
    for i, arm in enumerate(arms):
        rows = sorted(rows_by_arm[arm], key=lambda r: r["pct_change"])
        cx = bx0 + (i + 0.5) * bslot
        col = arm_colors[i % len(arm_colors)]
        med = statistics.median([r["pct_change"] for r in rows])

        # Spread points horizontally deterministically across slot
        n = len(rows)
        for j, r in enumerate(rows):
            dx = ((j - (n - 1) / 2.0) / max(1, n)) * (bslot * 0.62)
            px = cx + dx
            py = y_map(r["pct_change"])
            elems.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="4.2" fill="{col}" fill-opacity="0.75" stroke="#ffffff" stroke-width="0.8"/>')

        # Median bar
        my = y_map(med)
        elems.append(f'<line x1="{cx - bslot*0.30:.1f}" y1="{my:.1f}" x2="{cx + bslot*0.30:.1f}" y2="{my:.1f}" stroke="#111827" stroke-width="2.6"/>')
        elems.append(
            f'<text x="{cx:.1f}" y="{by0 - 3}" text-anchor="middle" font-size="11" font-weight="bold" fill="#111827">'
            f'med {med:+.0f}%</text>'
        )

        parts = arm.split(" | ")
        for li, part in enumerate(parts):
            elems.append(f'<text x="{cx:.1f}" y="{by0 + bh + 18 + li * 14}" text-anchor="middle" font-size="11" fill="#1f2328">{html.escape(part)}</text>')

    elems.append(f'<rect x="{bx0}" y="{by0}" width="{bw}" height="{bh}" fill="none" stroke="#9ca3af" stroke-width="1.2"/>')
    elems.append(f'<text x="{bx0 + bw/2:.1f}" y="{by0 + bh + 56}" text-anchor="middle" font-size="11" fill="#4b5563">Each dot = 1 virtual patient; horizontal bar = cohort median; dashed line = -50% PR threshold</text>')
    elems.append("</svg>")

    svg_text = "\n".join(elems)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="pc_cohort_svg_") as tmp:
        svg_path = Path(tmp) / "cohort.svg"
        svg_path.write_text(svg_text, encoding="utf-8")
        rsvg = shutil.which("rsvg-convert")
        magick = shutil.which("magick") or shutil.which("convert")
        if rsvg:
            subprocess.run([rsvg, "-o", str(out_png), str(svg_path)], check=True)
        elif magick:
            subprocess.run([magick, str(svg_path), str(out_png)], check=True)
        else:
            fallback = out_png.with_suffix(".svg")
            fallback.write_text(svg_text, encoding="utf-8")
            print(f"Warning: neither rsvg-convert nor ImageMagick found; saved SVG to {fallback}")
            return
    print(f"Saved cohort figure: {out_png}")


def main():
    parser = argparse.ArgumentParser(description="Parallel virtual patient cohort runner for PhysiIO.")
    parser.add_argument("--n-patients", type=int, default=16, help="Number of virtual patients (default: 16)")
    parser.add_argument("--seed", type=int, default=42, help="Master RNG seed for patient generation (default: 42)")
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 4), help="Parallel worker count")
    parser.add_argument("--out-csv", default="", help="Optional CSV output path")
    parser.add_argument(
        "--out-png",
        default=str(PROJECT_DIR / "docs" / "assets" / "virtual_cohort.png"),
        help="Output PNG figure path",
    )
    args = parser.parse_args()

    exe = PHYSICELL_ROOT / "project"
    if not exe.exists():
        print(f"ERROR: {exe} not found. Run `make load PROJ=PhysiIO && make -j4` from {PHYSICELL_ROOT} first.")
        sys.exit(1)

    base_xml = PROJECT_DIR / "config" / "PhysiCell_settings_sequential_switch.xml"
    rng = random.Random(args.seed)

    # Generate virtual patient cohort
    patients = []
    for pid in range(1, args.n_patients + 1):
        patients.append({
            "patient_id": pid,
            "seed": args.seed * 100 + pid,
            "tumor_antigen_mean": round(rng.uniform(0.25, 0.75), 3),
            "tumor_antigen_b_mean": round(rng.uniform(0.55, 0.90), 3),
            "tumor_pd_l1_mean": round(rng.uniform(0.15, 0.90), 3),
            "antigen_mutation_probability": round(rng.uniform(0.10, 0.30), 3),
        })

    arm_defs = [
        ("Mono BCMA | CAR-T", {
            "dual_target_enabled": False,
            "checkpoint_enabled": True,
            "anti_pd1_global_concentration": 0.0,
            "car_t_aicd_rate": 0.002,
            "car_t_reinfusion_time_min": -1.0,
            "car_t_reinfusion_count": 0,
        }),
        ("BCMA + | anti-PD-1 (PK)", {
            "dual_target_enabled": False,
            "checkpoint_enabled": True,
            "anti_pd1_global_concentration": 2.0,
            "anti_pd1_half_life_min": 360.0,
            "anti_pd1_dose_interval_min": 360.0,
            "car_t_aicd_rate": 0.002,
            "car_t_reinfusion_time_min": -1.0,
            "car_t_reinfusion_count": 0,
        }),
        ("Sequential | BCMA -> GPRC5D", {
            "dual_target_enabled": False,
            "checkpoint_enabled": True,
            "anti_pd1_global_concentration": 0.0,
            "car_t_aicd_rate": 0.002,
            "car_t_reinfusion_time_min": 360.0,
            "car_t_reinfusion_count": 40,
            "car_t_reinfusion_effector_name": "gprc5d_car_t",
        }),
        ("Tandem OR + | anti-PD-1 (PK)", {
            "dual_target_enabled": True,
            "dual_target_logic": "or_max",
            "checkpoint_enabled": True,
            "anti_pd1_global_concentration": 2.0,
            "anti_pd1_half_life_min": 360.0,
            "anti_pd1_dose_interval_min": 360.0,
            "car_t_aicd_rate": 0.002,
            "car_t_reinfusion_time_min": -1.0,
            "car_t_reinfusion_count": 0,
        }),
    ]

    jobs = []
    for p in patients:
        p_base = {
            "tumor_antigen_mean": p["tumor_antigen_mean"],
            "tumor_antigen_b_mean": p["tumor_antigen_b_mean"],
            "tumor_pd_l1_mean": p["tumor_pd_l1_mean"],
            "antigen_mutation_probability": p["antigen_mutation_probability"],
        }
        for arm_name, arm_ov in arm_defs:
            jobs.append((p["patient_id"], arm_name, str(base_xml), p["seed"], {**p_base, **arm_ov}))

    print(f"Running {len(jobs)} virtual cohort simulations ({args.n_patients} patients x {len(arm_defs)} arms) across {args.workers} workers...")
    p_map = {p["patient_id"]: p for p in patients}
    rows_by_arm = {name: [] for name, _ in arm_defs}

    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(_run_patient_arm, j) for j in jobs]
        for fut in as_completed(futs):
            pid, arm_name, init_s, final_s = fut.result()
            p = p_map[pid]
            init_t = init_s["live_tumor_count"]
            final_t = final_s["live_tumor_count"]
            pct = 100.0 * (final_t - init_t) / max(1, init_t)
            rows_by_arm[arm_name].append({
                "patient_id": pid,
                "arm": arm_name.replace(" | ", " "),
                "antigen_a_mean": p["tumor_antigen_mean"],
                "antigen_b_mean": p["tumor_antigen_b_mean"],
                "pd_l1_mean": p["tumor_pd_l1_mean"],
                "escape_prob": p["antigen_mutation_probability"],
                "init_tumor": init_t,
                "final_tumor": final_t,
                "pct_change": round(pct, 2),
                "response": classify_response(init_t, final_t),
                "final_exhaustion": round(final_s["mean_car_t_exhaustion"], 4),
            })

    print("\nVirtual Cohort Summary:")
    print(f"{'Arm':<28} {'CR':>6} {'PR':>6} {'ORR':>7} {'SD/PD':>7} {'Med Final Tumor':>16}")
    print("-" * 74)
    for arm_name, _ in arm_defs:
        rows = rows_by_arm[arm_name]
        n = len(rows)
        n_cr = sum(1 for r in rows if r["response"] == "CR")
        n_pr = sum(1 for r in rows if r["response"] == "PR")
        n_pd = n - n_cr - n_pr
        med_t = statistics.median([r["final_tumor"] for r in rows])
        label = arm_name.replace(" | ", " ")
        print(
            f"{label:<28} {100*n_cr/n:5.1f}% {100*n_pr/n:5.1f}% "
            f"{100*(n_cr+n_pr)/n:6.1f}% {100*n_pd/n:6.1f}% {med_t:16.1f}"
        )

    if args.out_csv:
        csv_path = Path(args.out_csv)
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        all_rows = [r for arm_name, _ in arm_defs for r in sorted(rows_by_arm[arm_name], key=lambda x: x["patient_id"])]
        with open(csv_path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
            writer.writeheader()
            writer.writerows(all_rows)
        print(f"Saved cohort CSV: {csv_path}")

    render_cohort_svg([name for name, _ in arm_defs], rows_by_arm, args.n_patients, Path(args.out_png))


if __name__ == "__main__":
    main()
