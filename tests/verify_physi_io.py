#!/usr/bin/env python3
"""Automated verification suite for PhysiIO (v0.2).

Stdlib-only (no numpy/scipy required). Runs deterministic and multi-threaded
PhysiCell simulations, parses MultiCellDS v2 XML + MATLAB v4 cell outputs, and
asserts six emergent and integrity checks:
  1. Antigen escape: mean antigen_level of surviving tumor cells drops over time.
  2. CAR-T exhaustion & clonal expansion wave: kills drive exhaustion + potency
     drop while antigen engagement drives clear CAR-T expansion vs control.
  3. Antigen-negative control: tumor cells with antigen_level = 0.0 are not cleared.
  4. OpenMP multi-threaded smoke test (omp_num_threads = 4): no crashes, NaNs,
     out-of-range states, or corrupted kill counts.
  5. Dual-target escape resistance: tandem OR-gate CAR-T clears an Antigen-A-low /
     Antigen-B-high tumor that escapes single-antigen CAR-T.
  6. Checkpoint blockade rescue: anti-PD-1 against PD-L1-high tumors reduces
     CAR-T exhaustion and improves tumor clearance vs untreated PD-L1-high control.
  7. Cytokine feedback loop (IFN-gamma + IL-2): active CAR-T engagement upregulates
     tumor pd_l1_level via local IFN-gamma and boosts CAR-T expansion via local IL-2.
  8. AND-gate safety (bystander sparing): single-positive (A-high, B=0) cells are
     spared under and_min logic while double-positive (A-high, B-high) cells are cleared.
  9. BiTE drug-gated bridging: zero kills when BiTE = 0, tumor clearance when BiTE > 0.
 10. 3D tumor-spheroid infiltration smoke test: 3D CAR-T shell migrates inward,
     kills tumor cells, and produces zero NaNs/out-of-range states.
"""

import glob
import math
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
    """Compute tumor and CAR-T summary statistics and integrity flags from a parsed snapshot."""
    labels = snap["labels"]
    types = snap["cell_types"]
    tumor_id = types["tumor_cell"]
    car_t_id = types["car_t_cell"]
    bystander_id = types.get("healthy_bystander", None)
    switch_car_t_id = types.get("gprc5d_car_t", None)

    idx_pos = labels["position"]
    idx_type = labels["cell_type"]
    idx_dead = labels["dead"]
    idx_antigen = labels["antigen_level"]
    idx_antigen_b = labels.get("antigen_b_level", None)
    idx_pdl1 = labels.get("pd_l1_level", None)
    idx_exhaustion = labels["exhaustion"]
    idx_kills = labels["kill_count"]
    idx_eff_attack = labels["effective_attack_rate"]
    idx_activation = labels.get("activation", None)

    live_tumor_antigens = []
    live_tumor_antigens_b = []
    live_tumor_pdl1 = []
    live_bystander_count = 0
    live_switch_car_t_count = 0
    switch_car_t_kills = []
    dead_tumor_count = 0
    car_t_exhaustions = []
    car_t_kills = []
    car_t_eff_attacks = []
    car_t_activations = []
    car_t_radii = []
    max_abs_z = 0.0
    has_invalid_values = False

    def check_unit(v):
        return (not math.isfinite(v)) or v < -1e-9 or v > 1.0 + 1e-9

    for cell in snap["cells"]:
        px, py, pz = cell[idx_pos], cell[idx_pos + 1], cell[idx_pos + 2]
        if not (math.isfinite(px) and math.isfinite(py) and math.isfinite(pz)):
            has_invalid_values = True
        max_abs_z = max(max_abs_z, abs(pz))
        ctype = int(round(cell[idx_type]))
        is_dead = cell[idx_dead] > 0.5
        if ctype == tumor_id:
            if is_dead:
                dead_tumor_count += 1
            else:
                va = cell[idx_antigen]
                if check_unit(va):
                    has_invalid_values = True
                live_tumor_antigens.append(va)
                if idx_antigen_b is not None:
                    vb = cell[idx_antigen_b]
                    if check_unit(vb):
                        has_invalid_values = True
                    live_tumor_antigens_b.append(vb)
                if idx_pdl1 is not None:
                    vp = cell[idx_pdl1]
                    if check_unit(vp):
                        has_invalid_values = True
                    live_tumor_pdl1.append(vp)
        elif bystander_id is not None and ctype == bystander_id and not is_dead:
            live_bystander_count += 1
        elif switch_car_t_id is not None and ctype == switch_car_t_id and not is_dead:
            live_switch_car_t_count += 1
            kills = cell[idx_kills]
            if not math.isfinite(kills) or kills < -1e-9:
                has_invalid_values = True
            switch_car_t_kills.append(kills)
        elif ctype == car_t_id and not is_dead:
            exh = cell[idx_exhaustion]
            kills = cell[idx_kills]
            eff = cell[idx_eff_attack]
            if (
                check_unit(exh)
                or not math.isfinite(kills)
                or kills < -1e-9
                or abs(kills - round(kills)) > 1e-6
                or not math.isfinite(eff)
                or eff < -1e-9
            ):
                has_invalid_values = True
            car_t_exhaustions.append(exh)
            car_t_kills.append(kills)
            car_t_eff_attacks.append(eff)
            car_t_radii.append(math.sqrt(px * px + py * py + pz * pz))
            if idx_activation is not None:
                act = cell[idx_activation]
                if check_unit(act):
                    has_invalid_values = True
                car_t_activations.append(act)

    return {
        "time": snap["time"],
        "live_tumor_count": len(live_tumor_antigens),
        "live_bystander_count": live_bystander_count,
        "dead_tumor_count": dead_tumor_count,
        "mean_tumor_antigen": statistics.mean(live_tumor_antigens) if live_tumor_antigens else float("nan"),
        "mean_tumor_antigen_b": statistics.mean(live_tumor_antigens_b) if live_tumor_antigens_b else float("nan"),
        "mean_tumor_pd_l1": statistics.mean(live_tumor_pdl1) if live_tumor_pdl1 else float("nan"),
        "live_car_t_count": len(car_t_exhaustions),
        "live_switch_car_t_count": live_switch_car_t_count,
        "switch_car_t_kills": sum(switch_car_t_kills),
        "mean_car_t_exhaustion": statistics.mean(car_t_exhaustions) if car_t_exhaustions else float("nan"),
        "total_car_t_kills": sum(car_t_kills),
        "mean_car_t_effective_attack_rate": statistics.mean(car_t_eff_attacks) if car_t_eff_attacks else float("nan"),
        "mean_car_t_activation": statistics.mean(car_t_activations) if car_t_activations else 0.0,
        "mean_car_t_radius": statistics.mean(car_t_radii) if car_t_radii else float("nan"),
        "max_abs_z": max_abs_z,
        "has_invalid_values": has_invalid_values,
    }


def validate_studio_xml_presets(config_dir: Path):
    """Validate all XML presets for PhysiCell Studio compatibility and MultiCellDS custom_data alignment."""
    xml_files = sorted(config_dir.glob("PhysiCell_settings*.xml"))
    if not xml_files:
        return False, ["No PhysiCell_settings*.xml files found"]

    errors = []
    for xml_path in xml_files:
        try:
            root = ET.parse(xml_path).getroot()
        except ET.ParseError as exc:
            errors.append(f"{xml_path.name}: XML parse error: {exc}")
            continue

        # 1. Check <user_parameters> attributes
        up = root.find("./user_parameters")
        if up is None:
            errors.append(f"{xml_path.name}: missing <user_parameters>")
        else:
            for child in up:
                if child.attrib.get("type") not in ("double", "int", "bool", "string"):
                    errors.append(f"{xml_path.name}: invalid type on <{child.tag}>")
                if "units" not in child.attrib or "description" not in child.attrib:
                    errors.append(f"{xml_path.name}: missing units/description on <{child.tag}>")

        # 2. Check <Dirichlet_options> on every microenvironment variable
        for var in root.findall("./microenvironment_setup/variable"):
            if var.find("./Dirichlet_options") is None:
                errors.append(f"{xml_path.name}: variable '{var.attrib.get('name')}' missing <Dirichlet_options>")

        # 3. Check <advanced_chemotaxis> and consistent <custom_data> order across all cell definitions
        expected_custom_order = None
        for cd in root.findall("./cell_definitions/cell_definition"):
            cname = cd.attrib.get("name", "?")
            if cd.find("./phenotype/motility/options/advanced_chemotaxis") is None:
                errors.append(f"{xml_path.name}: cell_definition '{cname}' missing <advanced_chemotaxis>")
            cdata = cd.find("./custom_data")
            order = [c.tag for c in cdata] if cdata is not None else []
            if expected_custom_order is None:
                expected_custom_order = order
            elif order != expected_custom_order:
                errors.append(f"{xml_path.name}: cell_definition '{cname}' custom_data order mismatch: {order} != {expected_custom_order}")

    return (len(errors) == 0), errors


def run_simulation(physicell_root: Path, base_xml: Path, overrides: dict, work_dir: Path, omp_threads: int = 1, substrate_ic_overrides: dict = None):
    """Write a modified XML config into work_dir, run ./project, and return snapshot summaries."""
    out_dir = work_dir / "output"
    out_dir.mkdir(parents=True, exist_ok=True)

    tree = ET.parse(base_xml)
    root = tree.getroot()

    folder_node = root.find("./save/folder")
    folder_node.text = str(out_dir)

    interval_node = root.find("./save/full_data/interval")
    if interval_node is not None:
        interval_node.text = "60"

    omp_node = root.find("./parallel/omp_num_threads")
    if omp_node is not None:
        omp_node.text = str(omp_threads)

    user_params = root.find("./user_parameters")
    for key, val in overrides.items():
        node = user_params.find(key)
        if node is None:
            raise KeyError(f"User parameter '{key}' not found in {base_xml}")
        if isinstance(val, bool):
            node.text = "true" if val else "false"
        else:
            node.text = str(val)

    if substrate_ic_overrides:
        for sub_name, ic_val in substrate_ic_overrides.items():
            var = root.find(f"./microenvironment_setup/variable[@name='{sub_name}']")
            if var is None:
                raise KeyError(f"Substrate '{sub_name}' not found in {base_xml}")
            var.find("./initial_condition").text = str(ic_val)
            var.find("./physical_parameter_set/decay_rate").text = "0.0"

    cfg_path = work_dir / "PhysiCell_settings.xml"
    tree.write(cfg_path, encoding="utf-8")

    exe = physicell_root / "project"
    if not exe.exists():
        raise FileNotFoundError(
            f"Compiled executable not found at {exe}. Run 'make load PROJ=PhysiIO && make' first."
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

    with tempfile.TemporaryDirectory(prefix="pc_physi_io_") as tmp:
        tmp_path = Path(tmp)

        print("Running Scenario A (baseline heterogeneous antigen + CAR-T, 1 thread)...")
        base_init, base_series, base_final = run_simulation(
            physicell_root, base_xml, overrides={}, work_dir=tmp_path / "baseline", omp_threads=1
        )

        print("Running Scenario B (antigen-negative control, antigen_level = 0.0, 1 thread)...")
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
            omp_threads=1,
        )

        print("Running Scenario C (OpenMP multi-threaded smoke test, omp_num_threads = 4)...")
        omp4_init, omp4_series, omp4_final = run_simulation(
            physicell_root, base_xml, overrides={}, work_dir=tmp_path / "omp4", omp_threads=4
        )

        print("Running Scenario D (Dual-Target OR-gate vs Single-Target on Antigen-A-low / Antigen-B-high tumor)...")
        dt_common = {
            "tumor_antigen_mean": 0.05,
            "tumor_antigen_std": 0.05,
            "tumor_antigen_b_mean": 0.80,
            "tumor_antigen_b_std": 0.10,
            "antigen_b_mutation_probability": 0.05,
        }
        _, _, single_esc_final = run_simulation(
            physicell_root,
            base_xml,
            overrides={**dt_common, "dual_target_enabled": False},
            work_dir=tmp_path / "single_escape",
            omp_threads=1,
        )
        _, _, tandem_final = run_simulation(
            physicell_root,
            base_xml,
            overrides={**dt_common, "dual_target_enabled": True, "dual_target_logic": "or_max"},
            work_dir=tmp_path / "tandem_or",
            omp_threads=1,
        )

        print("Running Scenario E (Checkpoint blockade: PD-L1-high untreated vs anti-PD-1 rescue)...")
        cp_common = {
            "checkpoint_enabled": True,
            "cytokine_feedback_enabled": True,
            "tumor_antigen_mean": 0.75,
            "tumor_antigen_std": 0.10,
            "antigen_mutation_probability": 0.05,
            "tumor_pd_l1_mean": 0.85,
            "tumor_pd_l1_std": 0.05,
        }
        _, _, pdl1_untreated = run_simulation(
            physicell_root,
            base_xml,
            overrides={**cp_common, "anti_pd1_global_concentration": 0.0},
            work_dir=tmp_path / "pdl1_untreated",
            omp_threads=1,
        )
        _, _, pdl1_anti_pd1 = run_simulation(
            physicell_root,
            base_xml,
            overrides={**cp_common, "anti_pd1_global_concentration": 3.0},
            work_dir=tmp_path / "pdl1_anti_pd1",
            omp_threads=1,
        )

        print("Running Scenario F (Cytokine feedback loop: IFN-gamma PD-L1 induction + IL-2 CAR-T boost)...")
        cyto_common = {
            "checkpoint_enabled": True,
            "anti_pd1_global_concentration": 5.0,
            "tumor_pd_l1_mean": 0.15,
            "tumor_pd_l1_std": 0.0,
            "car_t_activation_proliferation_boost": 0.0005,
            "car_t_il2_secretion_rate": 10.0,
            "ifn_gamma_pd_l1_upregulation_rate": 0.008,
            "il2_proliferation_boost": 0.008,
            "il2_half_max": 0.05,
        }
        _, cyto_off_series, cyto_off_final = run_simulation(
            physicell_root,
            base_xml,
            overrides={**cyto_common, "cytokine_feedback_enabled": False},
            work_dir=tmp_path / "cyto_off",
            omp_threads=1,
        )
        _, cyto_on_series, cyto_on_final = run_simulation(
            physicell_root,
            base_xml,
            overrides={**cyto_common, "cytokine_feedback_enabled": True},
            work_dir=tmp_path / "cyto_on",
            omp_threads=1,
        )

        print("Running Scenario G (AND-gate safety: single-positive bystander sparing vs double-positive killing)...")
        and_common = {
            "dual_target_enabled": True,
            "dual_target_logic": "and_min",
            "tumor_antigen_mean": 0.90,
            "tumor_antigen_std": 0.0,
            "antigen_mutation_probability": 0.0,
            "antigen_b_mutation_probability": 0.0,
        }
        _, _, and_bystander = run_simulation(
            physicell_root,
            base_xml,
            overrides={**and_common, "tumor_antigen_b_mean": 0.0, "tumor_antigen_b_std": 0.0},
            work_dir=tmp_path / "and_bystander",
            omp_threads=1,
        )
        _, _, and_double_pos = run_simulation(
            physicell_root,
            base_xml,
            overrides={**and_common, "tumor_antigen_b_mean": 0.90, "tumor_antigen_b_std": 0.0},
            work_dir=tmp_path / "and_double_pos",
            omp_threads=1,
        )

        print("Running Scenario H (BiTE drug-gated bridging: BiTE=0 vs BiTE=2.0)...")
        bite_common = {
            "bite_enabled": True,
            "tumor_antigen_mean": 0.85,
            "tumor_antigen_std": 0.05,
            "antigen_mutation_probability": 0.0,
        }
        _, _, bite_off = run_simulation(
            physicell_root,
            base_xml,
            overrides={**bite_common, "bite_global_concentration": 0.0},
            work_dir=tmp_path / "bite_off",
            omp_threads=1,
        )
        _, _, bite_on = run_simulation(
            physicell_root,
            base_xml,
            overrides={**bite_common, "bite_global_concentration": 2.0},
            work_dir=tmp_path / "bite_on",
            omp_threads=1,
        )

        print("Running Scenario I (3D tumor-spheroid infiltration smoke test, 4 threads)...")
        spheroid_xml = project_dir / "config" / "PhysiCell_settings_3D_spheroid.xml"
        s3d_init, s3d_series, s3d_final = run_simulation(
            physicell_root,
            spheroid_xml,
            overrides={},
            work_dir=tmp_path / "spheroid_3d",
            omp_threads=4,
        )

        print("Running Scenario J (Multi-pair 3-cell-type bystander sparing: single-target vs AND-gate)...")
        bystander_xml = project_dir / "config" / "PhysiCell_settings_bystander.xml"
        bys_init, _, bys_single_final = run_simulation(
            physicell_root,
            bystander_xml,
            overrides={"dual_target_enabled": False},
            work_dir=tmp_path / "bystander_single",
            omp_threads=1,
        )
        _, _, bys_and_final = run_simulation(
            physicell_root,
            bystander_xml,
            overrides={"dual_target_enabled": True, "dual_target_logic": "and_min"},
            work_dir=tmp_path / "bystander_and",
            omp_threads=1,
        )

        print("Running Scenario K (CAR-T AICD attrition + delayed BiTE dosing window)...")
        aicd_common = {
            "checkpoint_enabled": True,
            "tumor_pd_l1_mean": 0.90,
            "tumor_pd_l1_std": 0.0,
            "tumor_antigen_mean": 0.75,
            "tumor_antigen_std": 0.10,
        }
        _, _, aicd_off = run_simulation(
            physicell_root,
            base_xml,
            overrides={**aicd_common, "car_t_aicd_rate": 0.0},
            work_dir=tmp_path / "aicd_off",
            omp_threads=1,
        )
        _, _, aicd_on = run_simulation(
            physicell_root,
            base_xml,
            overrides={**aicd_common, "car_t_aicd_rate": 0.004},
            work_dir=tmp_path / "aicd_on",
            omp_threads=1,
        )
        _, timed_bite_series, timed_bite_final = run_simulation(
            physicell_root,
            base_xml,
            overrides={
                "bite_enabled": True,
                "bite_global_concentration": 2.0,
                "bite_dose_start_min": 360.0,
                "tumor_antigen_mean": 0.85,
                "tumor_antigen_std": 0.05,
                "antigen_mutation_probability": 0.0,
            },
            work_dir=tmp_path / "timed_bite",
            omp_threads=1,
        )

        print("Running Scenario L (BioFVM diffusing anti_pd1 substrate rescue, global_concentration=0)...")
        _, _, biofvm_anti_pd1 = run_simulation(
            physicell_root,
            base_xml,
            overrides={**cp_common, "anti_pd1_global_concentration": 0.0},
            work_dir=tmp_path / "biofvm_anti_pd1",
            omp_threads=1,
            substrate_ic_overrides={"anti_pd1": 3.0},
        )

        print("Running Scenario M (3D TGF-beta TME immune exclusion vs anti-TGF-beta rescue)...")
        tme_common = {
            "tme_suppression_enabled": True,
            "tumor_tgf_beta_secretion_rate": 10.0,
            "tgf_beta_half_max": 0.10,
            "tgf_beta_motility_suppression": 0.85,
            "tgf_beta_potency_suppression": 0.75,
        }
        _, tme_excl_series, tme_excluded = run_simulation(
            physicell_root,
            spheroid_xml,
            overrides={**tme_common, "anti_tgf_beta_global_concentration": 0.0},
            work_dir=tmp_path / "tme_excluded",
            omp_threads=4,
        )
        _, tme_resc_series, tme_rescued = run_simulation(
            physicell_root,
            spheroid_xml,
            overrides={**tme_common, "anti_tgf_beta_global_concentration": 3.0},
            work_dir=tmp_path / "tme_rescued",
            omp_threads=4,
        )

        print("Running Scenario N (Fractionated CAR-T re-infusion relapse rescue)...")
        reinf_common = {
            "checkpoint_enabled": True,
            "tumor_pd_l1_mean": 0.90,
            "tumor_pd_l1_std": 0.0,
            "tumor_antigen_mean": 0.75,
            "tumor_antigen_std": 0.10,
            "antigen_mutation_probability": 0.05,
            "car_t_aicd_rate": 0.004,
        }
        _, _, reinf_single = run_simulation(
            physicell_root,
            base_xml,
            overrides={**reinf_common, "car_t_reinfusion_time_min": -1.0, "car_t_reinfusion_count": 0},
            work_dir=tmp_path / "reinf_single",
            omp_threads=1,
        )
        _, _, reinf_repeat = run_simulation(
            physicell_root,
            base_xml,
            overrides={
                **reinf_common,
                "car_t_reinfusion_time_min": 360.0,
                "car_t_reinfusion_count": 40,
                "car_t_reinfusion_inner_radius": 0.0,
                "car_t_reinfusion_outer_radius": 110.0,
            },
            work_dir=tmp_path / "reinf_repeat",
            omp_threads=1,
        )

        # Scenario O: Sequential antigen-switch therapy (BCMA CAR-T -> GPRC5D CAR-T)
        switch_xml = project_dir / "config" / "PhysiCell_settings_sequential_switch.xml"
        _, _, switch_same = run_simulation(
            physicell_root,
            switch_xml,
            overrides={"car_t_reinfusion_effector_name": "car_t_cell"},
            work_dir=tmp_path / "switch_same",
            omp_threads=1,
        )
        _, _, switch_alt = run_simulation(
            physicell_root,
            switch_xml,
            overrides={"car_t_reinfusion_effector_name": "gprc5d_car_t"},
            work_dir=tmp_path / "switch_alt",
            omp_threads=1,
        )

        # Scenario P: Bolus + exponential clearance PK dosing (single short-half-life BiTE bolus vs repeat dosing)
        print("Running Scenario P (PK bolus exponential clearance vs repeat BiTE dosing)...")
        pk_common = {
            "bite_enabled": True,
            "bite_global_concentration": 1.5,
            "bite_half_life_min": 30.0,
            "tumor_antigen_mean": 0.85,
            "tumor_antigen_std": 0.0,
            "antigen_mutation_probability": 0.0,
        }
        _, _, pk_single = run_simulation(
            physicell_root,
            base_xml,
            overrides={**pk_common, "bite_dose_interval_min": -1.0},
            work_dir=tmp_path / "pk_single",
            omp_threads=1,
        )
        _, _, pk_repeat = run_simulation(
            physicell_root,
            base_xml,
            overrides={**pk_common, "bite_dose_interval_min": 60.0},
            work_dir=tmp_path / "pk_repeat",
            omp_threads=1,
        )

    # --- Test 1: Antigen escape ---
    antigen_drop = base_init["mean_tumor_antigen"] - base_final["mean_tumor_antigen"]
    t1_pass = (
        base_final["live_tumor_count"] > 0
        and antigen_drop > 0.05
        and not base_final["has_invalid_values"]
    )
    all_passed = all_passed and t1_pass
    print(
        f"\n[{'PASS' if t1_pass else 'FAIL'}] Test 1 (Antigen escape):\n"
        f"  Live tumor cells: {base_init['live_tumor_count']} -> {base_final['live_tumor_count']}\n"
        f"  Mean tumor antigen_level: {base_init['mean_tumor_antigen']:.4f} -> {base_final['mean_tumor_antigen']:.4f} "
        f"(delta = -{antigen_drop:.4f})"
    )

    # --- Test 2: CAR-T exhaustion & clonal expansion wave ---
    exh_init = base_init["mean_car_t_exhaustion"]
    exh_final = base_final["mean_car_t_exhaustion"]
    eff_init = base_init["mean_car_t_effective_attack_rate"]
    eff_final = base_final["mean_car_t_effective_attack_rate"]
    kills_final = base_final["total_car_t_kills"]
    mid_exh = base_series[len(base_series) // 2]["mean_car_t_exhaustion"] if base_series else exh_final
    expansion_ratio = base_final["live_car_t_count"] / max(1, base_init["live_car_t_count"])

    t2_pass = (
        kills_final > 0
        and exh_init == 0.0
        and exh_final > 0.10
        and eff_final < eff_init * 0.90
        and base_final["live_car_t_count"] >= int(base_init["live_car_t_count"] * 1.25)
        and base_final["live_car_t_count"] > ctrl_final["live_car_t_count"]
    )
    all_passed = all_passed and t2_pass
    print(
        f"\n[{'PASS' if t2_pass else 'FAIL'}] Test 2 (CAR-T exhaustion & clonal expansion wave):\n"
        f"  Cumulative CAR-T kills: {int(round(kills_final))}\n"
        f"  Live CAR-T cells: {base_init['live_car_t_count']} -> {base_final['live_car_t_count']} "
        f"({expansion_ratio:.2f}x expansion vs control {ctrl_final['live_car_t_count']})\n"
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

    # --- Test 4: OpenMP 4-thread smoke & integrity check ---
    omp4_any_invalid = omp4_init["has_invalid_values"] or omp4_final["has_invalid_values"] or any(
        s["has_invalid_values"] for s in omp4_series
    )
    omp4_antigen_drop = omp4_init["mean_tumor_antigen"] - omp4_final["mean_tumor_antigen"]
    t4_pass = (
        not omp4_any_invalid
        and omp4_final["total_car_t_kills"] > 0
        and omp4_final["mean_car_t_exhaustion"] > 0.10
        and omp4_antigen_drop > 0.05
    )
    all_passed = all_passed and t4_pass
    print(
        f"\n[{'PASS' if t4_pass else 'FAIL'}] Test 4 (OpenMP multi-threaded smoke test, 4 threads):\n"
        f"  Invalid/NaN/out-of-range values: {'YES' if omp4_any_invalid else 'none'}\n"
        f"  Live tumor cells: {omp4_init['live_tumor_count']} -> {omp4_final['live_tumor_count']}, "
        f"antigen_level: {omp4_init['mean_tumor_antigen']:.4f} -> {omp4_final['mean_tumor_antigen']:.4f}\n"
        f"  Cumulative CAR-T kills: {int(round(omp4_final['total_car_t_kills']))}, "
        f"Mean exhaustion: {omp4_final['mean_car_t_exhaustion']:.4f}"
    )

    # --- Test 5: Dual-target OR-gate escape resistance ---
    t5_pass = (
        tandem_final["live_tumor_count"] < single_esc_final["live_tumor_count"] * 0.5
        and tandem_final["total_car_t_kills"] > single_esc_final["total_car_t_kills"] * 2.0
    )
    all_passed = all_passed and t5_pass
    print(
        f"\n[{'PASS' if t5_pass else 'FAIL'}] Test 5 (Dual-target OR-gate escape resistance):\n"
        f"  Single-target CAR-T (Antigen-A-low tumor): live tumor = {single_esc_final['live_tumor_count']}, "
        f"kills = {int(round(single_esc_final['total_car_t_kills']))}\n"
        f"  Tandem OR-gate CAR-T (Antigen A OR B):     live tumor = {tandem_final['live_tumor_count']}, "
        f"kills = {int(round(tandem_final['total_car_t_kills']))}"
    )

    # --- Test 6: Checkpoint blockade (anti-PD-1) rescue ---
    t6_pass = (
        pdl1_anti_pd1["mean_car_t_exhaustion"] < pdl1_untreated["mean_car_t_exhaustion"] - 0.10
        and pdl1_anti_pd1["live_tumor_count"] < pdl1_untreated["live_tumor_count"]
    )
    all_passed = all_passed and t6_pass
    print(
        f"\n[{'PASS' if t6_pass else 'FAIL'}] Test 6 (Checkpoint blockade anti-PD-1 rescue):\n"
        f"  Untreated PD-L1-high:  live tumor = {pdl1_untreated['live_tumor_count']}, "
        f"mean exhaustion = {pdl1_untreated['mean_car_t_exhaustion']:.4f}, "
        f"kills = {int(round(pdl1_untreated['total_car_t_kills']))}\n"
        f"  + anti-PD-1 blockade:  live tumor = {pdl1_anti_pd1['live_tumor_count']}, "
        f"mean exhaustion = {pdl1_anti_pd1['mean_car_t_exhaustion']:.4f}, "
        f"kills = {int(round(pdl1_anti_pd1['total_car_t_kills']))}"
    )

    # --- Test 7: Cytokine feedback loop (IFN-gamma + IL-2) ---
    cyto_off_pdl1_peak = max(s["mean_tumor_pd_l1"] for s in cyto_off_series if not math.isnan(s["mean_tumor_pd_l1"]))
    cyto_on_pdl1_peak = max(s["mean_tumor_pd_l1"] for s in cyto_on_series if not math.isnan(s["mean_tumor_pd_l1"]))
    t7_pass = (
        cyto_on_pdl1_peak > cyto_off_pdl1_peak + 0.05
        and cyto_on_final["mean_tumor_pd_l1"] > cyto_off_final["mean_tumor_pd_l1"] + 0.05
        and cyto_on_final["live_car_t_count"] > cyto_off_final["live_car_t_count"]
    )
    all_passed = all_passed and t7_pass
    print(
        f"\n[{'PASS' if t7_pass else 'FAIL'}] Test 7 (Cytokine feedback loop — IFN-gamma + IL-2):\n"
        f"  Cytokine feedback OFF: mean tumor pd_l1 = {cyto_off_final['mean_tumor_pd_l1']:.4f} (peak {cyto_off_pdl1_peak:.4f}), "
        f"live CAR-T = {cyto_off_final['live_car_t_count']}\n"
        f"  Cytokine feedback ON:  mean tumor pd_l1 = {cyto_on_final['mean_tumor_pd_l1']:.4f} (peak {cyto_on_pdl1_peak:.4f}), "
        f"live CAR-T = {cyto_on_final['live_car_t_count']}"
    )

    # --- Test 8: AND-gate safety (bystander sparing) ---
    t8_pass = (
        and_bystander["total_car_t_kills"] == 0.0
        and and_bystander["live_tumor_count"] >= 120
        and and_double_pos["total_car_t_kills"] > 50
        and and_double_pos["live_tumor_count"] < 20
    )
    all_passed = all_passed and t8_pass
    print(
        f"\n[{'PASS' if t8_pass else 'FAIL'}] Test 8 (AND-gate bystander sparing):\n"
        f"  Single-positive bystander (A=0.9, B=0.0): live tumor = {and_bystander['live_tumor_count']}, "
        f"kills = {int(round(and_bystander['total_car_t_kills']))}\n"
        f"  Double-positive target    (A=0.9, B=0.9): live tumor = {and_double_pos['live_tumor_count']}, "
        f"kills = {int(round(and_double_pos['total_car_t_kills']))}"
    )

    # --- Test 9: BiTE drug-gated bridging ---
    t9_pass = (
        bite_off["total_car_t_kills"] == 0.0
        and bite_off["live_tumor_count"] >= 120
        and bite_on["total_car_t_kills"] > 50
        and bite_on["live_tumor_count"] < 20
    )
    all_passed = all_passed and t9_pass
    print(
        f"\n[{'PASS' if t9_pass else 'FAIL'}] Test 9 (BiTE drug-gated bridging):\n"
        f"  BiTE = 0.0: live tumor = {bite_off['live_tumor_count']}, kills = {int(round(bite_off['total_car_t_kills']))}\n"
        f"  BiTE = 2.0: live tumor = {bite_on['live_tumor_count']}, kills = {int(round(bite_on['total_car_t_kills']))}"
    )

    # --- Test 10: 3D tumor-spheroid infiltration ---
    s3d_invalid = s3d_init["has_invalid_values"] or s3d_final["has_invalid_values"] or any(
        s["has_invalid_values"] for s in s3d_series
    )
    t10_pass = (
        not s3d_invalid
        and s3d_init["max_abs_z"] > 20.0
        and s3d_final["mean_car_t_radius"] < s3d_init["mean_car_t_radius"] - 10.0
        and s3d_final["total_car_t_kills"] > 0
    )
    all_passed = all_passed and t10_pass
    print(
        f"\n[{'PASS' if t10_pass else 'FAIL'}] Test 10 (3D tumor-spheroid infiltration, 4 threads):\n"
        f"  Invalid/NaN states: {'YES' if s3d_invalid else 'none'}, initial max |z| = {s3d_init['max_abs_z']:.1f} micron\n"
        f"  Mean CAR-T radius: {s3d_init['mean_car_t_radius']:.1f} -> {s3d_final['mean_car_t_radius']:.1f} micron (inward infiltration)\n"
        f"  Live tumor: {s3d_init['live_tumor_count']} -> {s3d_final['live_tumor_count']}, "
        f"kills = {int(round(s3d_final['total_car_t_kills']))}"
    )

    # --- Test 11: Multi-pair 3-cell-type bystander sparing ---
    t11_pass = (
        bys_single_final["live_bystander_count"] < bys_init["live_bystander_count"] * 0.6
        and bys_and_final["live_bystander_count"] >= bys_init["live_bystander_count"]
        and bys_and_final["live_tumor_count"] < 15
    )
    all_passed = all_passed and t11_pass
    print(
        f"\n[{'PASS' if t11_pass else 'FAIL'}] Test 11 (Multi-pair 3-cell-type bystander sparing):\n"
        f"  Single-target (off-tumor toxicity): tumor = {bys_single_final['live_tumor_count']}, "
        f"healthy bystander = {bys_init['live_bystander_count']} -> {bys_single_final['live_bystander_count']}\n"
        f"  AND-gate (selective killing):       tumor = {bys_and_final['live_tumor_count']}, "
        f"healthy bystander = {bys_init['live_bystander_count']} -> {bys_and_final['live_bystander_count']}"
    )

    # --- Test 12: CAR-T AICD attrition & delayed BiTE dosing window ---
    mid_bite = [s for s in timed_bite_series if abs(s["time"] - 360.0) < 1e-3]
    kills_at_360 = mid_bite[0]["total_car_t_kills"] if mid_bite else float("nan")
    t12_pass = (
        aicd_on["live_car_t_count"] < aicd_off["live_car_t_count"]
        and kills_at_360 == 0.0
        and timed_bite_final["total_car_t_kills"] > 30
    )
    all_passed = all_passed and t12_pass
    print(
        f"\n[{'PASS' if t12_pass else 'FAIL'}] Test 12 (CAR-T AICD attrition & timed BiTE dosing):\n"
        f"  AICD contraction (PD-L1-high): live CAR-T = {aicd_off['live_car_t_count']} (AICD=0) -> "
        f"{aicd_on['live_car_t_count']} (AICD=0.004)\n"
        f"  Delayed BiTE (start=360 min):  kills at t=360 = {int(round(kills_at_360))}, "
        f"kills at t=720 = {int(round(timed_bite_final['total_car_t_kills']))}"
    )

    # --- Test 13: BioFVM diffusing anti_pd1 substrate sampling ---
    t13_pass = (
        biofvm_anti_pd1["mean_car_t_exhaustion"] < pdl1_untreated["mean_car_t_exhaustion"] - 0.10
        and biofvm_anti_pd1["live_tumor_count"] < pdl1_untreated["live_tumor_count"]
    )
    all_passed = all_passed and t13_pass
    print(
        f"\n[{'PASS' if t13_pass else 'FAIL'}] Test 13 (BioFVM diffusing anti_pd1 substrate sampling):\n"
        f"  Untreated PD-L1-high:     live tumor = {pdl1_untreated['live_tumor_count']}, "
        f"mean exhaustion = {pdl1_untreated['mean_car_t_exhaustion']:.4f}\n"
        f"  BioFVM anti_pd1 (IC=3.0): live tumor = {biofvm_anti_pd1['live_tumor_count']}, "
        f"mean exhaustion = {biofvm_anti_pd1['mean_car_t_exhaustion']:.4f}"
    )

    # --- Test 14: XML & PhysiCell Studio schema validation ---
    t14_pass, xml_errors = validate_studio_xml_presets(project_dir / "config")
    all_passed = all_passed and t14_pass
    print(
        f"\n[{'PASS' if t14_pass else 'FAIL'}] Test 14 (XML & PhysiCell Studio schema check across all presets):\n"
        + ("  All XML presets valid (user_parameters, Dirichlet_options, advanced_chemotaxis, custom_data alignment)" if t14_pass else "  Errors: " + "; ".join(xml_errors))
    )

    # --- Test 15: 3D TGF-beta TME immune exclusion & anti-TGF-beta rescue ---
    early_excl_r = tme_excl_series[1]["mean_car_t_radius"] if len(tme_excl_series) > 1 else tme_excluded["mean_car_t_radius"]
    early_resc_r = tme_resc_series[1]["mean_car_t_radius"] if len(tme_resc_series) > 1 else tme_rescued["mean_car_t_radius"]
    t15_pass = (
        early_resc_r < early_excl_r - 10.0
        and tme_rescued["live_tumor_count"] < tme_excluded["live_tumor_count"]
    )
    all_passed = all_passed and t15_pass
    print(
        f"\n[{'PASS' if t15_pass else 'FAIL'}] Test 15 (3D TGF-beta TME exclusion & anti-TGF-beta rescue):\n"
        f"  TGF-beta TME (untreated): early CAR-T radius (t=60m) = {early_excl_r:.1f} um, "
        f"final tumor = {tme_excluded['live_tumor_count']}, kills = {int(round(tme_excluded['total_car_t_kills']))}\n"
        f"  + anti-TGF-beta blockade: early CAR-T radius (t=60m) = {early_resc_r:.1f} um, "
        f"final tumor = {tme_rescued['live_tumor_count']}, kills = {int(round(tme_rescued['total_car_t_kills']))}"
    )

    # --- Test 16: Fractionated CAR-T re-infusion relapse rescue ---
    t16_pass = (
        reinf_repeat["live_car_t_count"] > reinf_single["live_car_t_count"]
        and reinf_repeat["live_tumor_count"] < reinf_single["live_tumor_count"]
    )
    all_passed = all_passed and t16_pass
    print(
        f"\n[{'PASS' if t16_pass else 'FAIL'}] Test 16 (Fractionated CAR-T re-infusion relapse rescue):\n"
        f"  Single dose (AICD attrition): live tumor = {reinf_single['live_tumor_count']}, "
        f"live CAR-T = {reinf_single['live_car_t_count']}\n"
        f"  + Wave 2 at t=360m (+40):     live tumor = {reinf_repeat['live_tumor_count']}, "
        f"live CAR-T = {reinf_repeat['live_car_t_count']}"
    )

    # --- Test 17: Sequential antigen-switch therapy (BCMA -> GPRC5D) ---
    t17_pass = (
        switch_alt["live_switch_car_t_count"] > 0
        and switch_alt["switch_car_t_kills"] > 0
        and switch_alt["live_tumor_count"] < switch_same["live_tumor_count"] * 0.5
        and not switch_alt["has_invalid_values"]
    )
    all_passed = all_passed and t17_pass
    print(
        f"\n[{'PASS' if t17_pass else 'FAIL'}] Test 17 (Sequential antigen-switch therapy: BCMA -> GPRC5D):\n"
        f"  Same-antigen Wave 2 (BCMA -> BCMA):     live tumor = {switch_same['live_tumor_count']}, "
        f"mean antigen A = {switch_same['mean_tumor_antigen']:.4f}\n"
        f"  Antigen-switch Wave 2 (BCMA -> GPRC5D): live tumor = {switch_alt['live_tumor_count']}, "
        f"live GPRC5D CAR-T = {switch_alt['live_switch_car_t_count']}, "
        f"GPRC5D kills = {int(round(switch_alt['switch_car_t_kills']))}"
    )

    # --- Test 18: Bolus + exponential clearance PK dosing ---
    t18_pass = (
        pk_repeat["live_tumor_count"] < pk_single["live_tumor_count"] * 0.5
        and pk_repeat["total_car_t_kills"] > pk_single["total_car_t_kills"]
    )
    all_passed = all_passed and t18_pass
    print(
        f"\n[{'PASS' if t18_pass else 'FAIL'}] Test 18 (PK bolus exponential clearance vs repeat BiTE dosing):\n"
        f"  Single bolus (t1/2 = 30m):         live tumor = {pk_single['live_tumor_count']}, "
        f"kills = {int(round(pk_single['total_car_t_kills']))}\n"
        f"  Repeat bolus (q60m, t1/2 = 30m):   live tumor = {pk_repeat['live_tumor_count']}, "
        f"kills = {int(round(pk_repeat['total_car_t_kills']))}"
    )

    print(f"\nOverall: {'ALL TESTS PASSED' if all_passed else 'ONE OR MORE TESTS FAILED'}")
    sys.exit(0 if all_passed else 1)


if __name__ == "__main__":
    main()
