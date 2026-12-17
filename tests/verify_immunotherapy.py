#!/usr/bin/env python3
"""Automated verification suite for physicell-modern-immunotherapy (v0.1).

Uses only Python standard library (no numpy/scipy required) to run deterministic
PhysiCell simulations, parse MultiCellDS v2 XML + MATLAB v4 cell outputs, and
assert three emergent behaviors:
  1. Antigen escape: mean antigen_level of surviving tumor cells drops over time.
  2. CAR-T exhaustion: mean exhaustion rises with kills and effective attack rate drops.
  3. Antigen-negative control: tumor cells with antigen_level = 0.0 are not cleared.
"""

import glob
import os
import statistics
import struct
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path


def read_matlab_v4_matrix(mat_path: Path):
    """Read a 2D real float64 MATLAB v4 matrix as a list of columns (each column = 1 cell)."""
    data = mat_path.read_bytes()
    if len(data) < 20:
        raise ValueError(f"File too small to be MATLAB v4: {mat_path}")
    mat_type, mrows, ncols, imagf, namlen = struct.unpack_from("<5I", data, 0)
    if imagf != 0:
        raise ValueError(f"Unexpected complex matrix in {mat_path}")
    data_format = (mat_type % 100) // 10
    if data_format != 0:
        raise ValueError(f"Expected float64 MATLAB v4 (format 0), got {data_format}")

    offset = 20 + namlen
    expected_bytes = offset + mrows * ncols * 8
    if len(data) < expected_bytes:
        raise ValueError(f"Truncated matrix in {mat_path}: {len(data)} < {expected_bytes}")

    # MATLAB v4 stores matrices in column-major order: ncols cells, each with mrows attributes
    cells = []
    stride = mrows * 8
    fmt = f"<{mrows}d"
    for c in range(ncols):
        row_vec = struct.unpack_from(fmt, data, offset + c * stride)
        cells.append(row_vec)
    return cells


def parse_multicellds_snapshot(xml_path: Path):
    """Parse a MultiCellDS v2 XML + companion *_cells.mat file."""
    tree = ET.parse(xml_path)
    root = tree.getroot()

    time_node = root.find(".//metadata/current_time")
    sim_time = float(time_node.text.strip()) if time_node is not None else 0.0

    simp = root.find(".//cellular_information//simplified_data")
    if simp is None:
        raise ValueError(f"No simplified_data node in {xml_path}")

    cell_types = {}
    for tnode in simp.findall("./cell_types/type"):
        cell_types[tnode.text.strip()] = int(tnode.attrib["type"])

    labels = {}
    for lnode in simp.findall("./labels/label"):
        labels[lnode.text.strip()] = int(lnode.attrib["index"])

    mat_filename = simp.find("./filename").text.strip()
    mat_path = xml_path.parent / mat_filename
    cells = read_matlab_v4_matrix(mat_path)

    return {
        "time": sim_time,
        "cell_types": cell_types,
        "labels": labels,
        "cells": cells,
    }


def summarize_snapshot(snap):
    """Compute tumor and CAR-T summary statistics from a parsed snapshot."""
    labels = snap["labels"]
    types = snap["cell_types"]
    tumor_id = types["tumor_cell"]
    car_t_id = types["car_t_cell"]

    idx_type = labels["cell_type"]
    idx_dead = labels["dead"]
    idx_antigen = labels["antigen_level"]
    idx_exhaustion = labels["exhaustion"]
    idx_kills = labels["kill_count"]
    idx_eff_attack = labels["effective_attack_rate"]

    live_tumor_antigens = []
    dead_tumor_count = 0
    car_t_exhaustions = []
    car_t_kills = []
    car_t_eff_attacks = []

    for cell in snap["cells"]:
        ctype = int(round(cell[idx_type]))
        is_dead = cell[idx_dead] > 0.5
        if ctype == tumor_id:
            if is_dead:
                dead_tumor_count += 1
            else:
                live_tumor_antigens.append(cell[idx_antigen])
        elif ctype == car_t_id and not is_dead:
            car_t_exhaustions.append(cell[idx_exhaustion])
            car_t_kills.append(cell[idx_kills])
            car_t_eff_attacks.append(cell[idx_eff_attack])

    return {
        "time": snap["time"],
        "live_tumor_count": len(live_tumor_antigens),
        "dead_tumor_count": dead_tumor_count,
        "mean_tumor_antigen": statistics.mean(live_tumor_antigens) if live_tumor_antigens else float("nan"),
        "live_car_t_count": len(car_t_exhaustions),
        "mean_car_t_exhaustion": statistics.mean(car_t_exhaustions) if car_t_exhaustions else float("nan"),
        "total_car_t_kills": sum(car_t_kills),
        "mean_car_t_effective_attack_rate": statistics.mean(car_t_eff_attacks) if car_t_eff_attacks else float("nan"),
    }


def run_simulation(physicell_root: Path, base_xml: Path, overrides: dict, work_dir: Path):
    """Write a modified XML config into work_dir, run ./project, and return snapshot summaries."""
    out_dir = work_dir / "output"
    out_dir.mkdir(parents=True, exist_ok=True)

    tree = ET.parse(base_xml)
    root = tree.getroot()

    # Point save folder to isolated temp output directory
    folder_node = root.find("./save/folder")
    folder_node.text = str(out_dir)

    # Ensure deterministic single-threaded execution
    omp_node = root.find("./parallel/omp_num_threads")
    if omp_node is not None:
        omp_node.text = "1"

    # Apply <user_parameters> overrides
    user_params = root.find("./user_parameters")
    for key, val in overrides.items():
        node = user_params.find(key)
        if node is None:
            raise KeyError(f"User parameter '{key}' not found in {base_xml}")
        node.text = str(val)

    cfg_path = work_dir / "PhysiCell_settings.xml"
    tree.write(cfg_path, encoding="utf-8")

    exe = physicell_root / "project"
    if not exe.exists():
        raise FileNotFoundError(
            f"Compiled executable not found at {exe}. Run 'make load PROJ=physicell-modern-immunotherapy && make' first."
        )

    proc = subprocess.run(
        [str(exe), str(cfg_path)],
        cwd=str(physicell_root),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Simulation failed (exit {proc.returncode}):\nSTDOUT:\n{proc.stdout[-2000:]}\nSTDERR:\n{proc.stderr[-2000:]}"
        )

    initial_summary = summarize_snapshot(parse_multicellds_snapshot(out_dir / "initial.xml"))
    final_summary = summarize_snapshot(parse_multicellds_snapshot(out_dir / "final.xml"))

    series = []
    for xml_file in sorted(glob.glob(str(out_dir / "output*.xml"))):
        series.append(summarize_snapshot(parse_multicellds_snapshot(Path(xml_file))))

    return initial_summary, series, final_summary


def main():
    script_path = Path(__file__).resolve()
    project_dir = script_path.parents[1]
    physicell_root = script_path.parents[3]
    base_xml = project_dir / "config" / "PhysiCell_settings.xml"

    all_passed = True

    with tempfile.TemporaryDirectory(prefix="pc_modern_immuno_") as tmp:
        tmp_path = Path(tmp)

        print("Running Scenario A (baseline heterogeneous antigen + CAR-T)...")
        base_init, base_series, base_final = run_simulation(
            physicell_root, base_xml, overrides={}, work_dir=tmp_path / "baseline"
        )

        print("Running Scenario B (antigen-negative control, antigen_level = 0.0)...")
        ctrl_init, _ctrl_series, ctrl_final = run_simulation(
            physicell_root,
            base_xml,
            overrides={
                "tumor_antigen_mean": 0.0,
                "tumor_antigen_std": 0.0,
                "tumor_antigen_min": 0.0,
                "tumor_antigen_max": 0.0,
            },
            work_dir=tmp_path / "control_antigen_zero",
        )

    # --- Test 1: Antigen escape ---
    antigen_drop = base_init["mean_tumor_antigen"] - base_final["mean_tumor_antigen"]
    t1_pass = (
        base_final["live_tumor_count"] > 0
        and antigen_drop > 0.05
    )
    all_passed = all_passed and t1_pass
    print(
        f"\n[{'PASS' if t1_pass else 'FAIL'}] Test 1 (Antigen escape):\n"
        f"  Live tumor cells: {base_init['live_tumor_count']} -> {base_final['live_tumor_count']}\n"
        f"  Mean tumor antigen_level: {base_init['mean_tumor_antigen']:.4f} -> {base_final['mean_tumor_antigen']:.4f} "
        f"(delta = -{antigen_drop:.4f})"
    )

    # --- Test 2: CAR-T exhaustion ---
    exh_init = base_init["mean_car_t_exhaustion"]
    exh_final = base_final["mean_car_t_exhaustion"]
    eff_init = base_init["mean_car_t_effective_attack_rate"]
    eff_final = base_final["mean_car_t_effective_attack_rate"]
    kills_final = base_final["total_car_t_kills"]
    mid_exh = base_series[len(base_series) // 2]["mean_car_t_exhaustion"] if base_series else exh_final

    t2_pass = (
        kills_final > 0
        and exh_init == 0.0
        and exh_final > 0.10
        and eff_final < eff_init * 0.90
    )
    all_passed = all_passed and t2_pass
    print(
        f"\n[{'PASS' if t2_pass else 'FAIL'}] Test 2 (CAR-T exhaustion):\n"
        f"  Cumulative CAR-T kills: {int(round(kills_final))}\n"
        f"  Mean CAR-T exhaustion: {exh_init:.4f} (t=0) -> {mid_exh:.4f} (mid) -> {exh_final:.4f} (t={base_final['time']:.0f} min)\n"
        f"  Mean effective_attack_rate: {eff_init:.4f} -> {eff_final:.4f} 1/min "
        f"({100.0 * (1.0 - eff_final / eff_init):.1f}% drop)"
    )

    # --- Test 3: Control sanity check (antigen_level = 0.0) ---
    t3_pass = (
        ctrl_init["mean_tumor_antigen"] == 0.0
        and ctrl_final["mean_tumor_antigen"] == 0.0
        and ctrl_final["total_car_t_kills"] == 0.0
        and ctrl_final["mean_car_t_exhaustion"] == 0.0
        and ctrl_final["live_tumor_count"] >= ctrl_init["live_tumor_count"]
    )
    all_passed = all_passed and t3_pass
    print(
        f"\n[{'PASS' if t3_pass else 'FAIL'}] Test 3 (Antigen-negative control):\n"
        f"  Mean tumor antigen_level: {ctrl_init['mean_tumor_antigen']:.4f} -> {ctrl_final['mean_tumor_antigen']:.4f}\n"
        f"  Live tumor cells: {ctrl_init['live_tumor_count']} -> {ctrl_final['live_tumor_count']}\n"
        f"  Cumulative CAR-T kills: {int(round(ctrl_final['total_car_t_kills']))}, "
        f"Mean CAR-T exhaustion: {ctrl_final['mean_car_t_exhaustion']:.4f}"
    )

    print(f"\nOverall: {'ALL 3 TESTS PASSED' if all_passed else 'ONE OR MORE TESTS FAILED'}")
    sys.exit(0 if all_passed else 1)


if __name__ == "__main__":
    main()
