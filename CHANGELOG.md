# Changelog

All notable changes to `PhysiIO` are documented in this file.

## v1.0
- Feature-complete API freeze for the reusable `PhysiIO` user project and template (`namespace PhysiIO`).
- Added `CITATION.cff` (CFF 1.2.0 academic citation metadata) and `CONTRIBUTING.md` (C++11, OpenMP, Studio XML, and testing guidelines).
- Expanded `docs/PARAMETERS.md` with clinical PK half-life references (BiTE vs. IgG mAb) and sequential antigen-switch calibration notes.
- Audited all documentation links, presets, and CI workflows for consistency.

## v0.9
- Added **bolus + exponential clearance PK dosing** (`compute_pk_concentration`) across `anti_pd1`, `bite`, and `anti_tgf_beta` (`*_half_life_min`, `*_dose_interval_min`, `*_dose_start_min`, `*_dose_end_min`), using exact O(1) closed-form repeat-bolus superposition while preserving full backwards compatibility (`half_life_min <= 0` = square-wave window).
- Added **parallel *in silico* virtual patient cohort runner** (`scripts/virtual_cohort.py`, stdlib-only `ProcessPoolExecutor`) sampling inter-patient heterogeneity in BCMA/GPRC5D expression, PD-L1 level, and escape propensity across 4 paired regimens, reporting CR / PR / ORR / SD-PD, exporting optional `.csv`, and rendering `docs/assets/virtual_cohort.png`.
- Added PK unit tests and end-to-end single-bolus vs. repeat-bolus BiTE verification.

## v0.8
- Added **sequential antigen-switch therapy (`BCMA CAR-T -> GPRC5D CAR-T`)**:
  - Added `PairConfig::target_antigen_channel` (`"antigen_a"` or `"antigen_b"`) so single-target effectors can recognize Antigen B independently of Antigen A.
  - Added `car_t_reinfusion_effector_name` so `step_scheduled_reinfusions` can infuse a distinct registered effector cell type in Wave 2.
  - Added Studio-compatible `config/PhysiCell_settings_sequential_switch.xml` preset and automatic `gprc5d_car_t` binding in `custom.cpp`.
  - Added unit tests and end-to-end verification showing Wave 2 `gprc5d_car_t` eradicating BCMA-negative escape clones (`38 -> 0` tumor cells) that survive same-antigen re-infusion.

## v0.7
- Added **parallel 2D parameter sweep & therapeutic phase-diagram CLI** (`scripts/sweep_phase_diagram.py`, stdlib-only `ProcessPoolExecutor`) supporting arbitrary `<user_parameters>` sweep axes, optional `.csv` export, and dual-heatmap rendering (`docs/assets/phase_diagram.png`).

## v0.6
- Added **fractionated / repeat CAR-T re-infusion** (`car_t_reinfusion_time_min`, `car_t_reinfusion_count`, `infuse_effector_wave`, `step_scheduled_reinfusions`) supporting both 2D annulus and 3D spherical-shell second waves with automatic deduplication across multi-pair bindings.
- Added unit tests and end-to-end relapse-rescue verification showing a second CAR-T wave eradicating tumors that relapse under PD-L1 + AICD attrition.
- Added **parameter provenance & calibration guide** (`docs/PARAMETERS.md`) separating literature-grounded parameters from phenomenological calibration targets, and corrected `PhysiCell_settings_physiological.xml` cytokine/mAb diffusion coefficients (`1500 - 5000 um^2/min`) to match interstitial protein diffusion.

## v0.5
- Added **solid-tumor TGF-beta TME immune exclusion & blockade** (`tme_suppression_enabled`): tumor-secreted `tgf_beta` suppresses CAR-T migration speed (down to `car_t_tme_speed_floor`), cytotoxic potency, and proliferation via a Hill suppression curve, with optional `anti_tgf_beta` rescue.
- Added diffusing `tgf_beta` substrate and TME parameters across all PhysiCell Studio-compatible XML presets.
- Added unit tests and 3D spheroid TGF-beta exclusion / anti-TGF-beta rescue verification.

## v0.4
- Added **3-cell-type multi-pair bystander sparing preset** (`config/PhysiCell_settings_bystander.xml`) demonstrating on-target/off-tumor toxicity vs. selective `AND`-gate killing (`tumor_cell` [A+, B+] + `healthy_bystander` [A+, B-] + `car_t_cell`).
- Added **exhaustion-induced CAR-T attrition (AICD)** (`car_t_aicd_rate`, `car_t_aicd_half_max`) for realistic multi-day effector contraction.
- Added **timed drug dosing windows** (`anti_pd1_dose_start_min`/`end_min`, `bite_dose_start_min`/`end_min`).
- Added BioFVM diffusing `anti_pd1` substrate sampling verification and automated PhysiCell Studio XML schema validation across all presets.
- Refreshed `docs/assets/summary.png` (4-panel) and `docs/assets/physiological.png` (5-day run with AICD).

## v0.3
- Added **`AND`-gate recognition logic** (`and_min`, `and_prod`) for single-positive bystander sparing.
- Added **BiTE drug-gated bridging** (`bite_enabled`, Hill dose-response gating on local/global `bite`).
- Added **3D tumor-spheroid infiltration preset** (`config/PhysiCell_settings_3D_spheroid.xml`) and 3D spherical tissue placement in `custom.cpp`.
- Added standalone C++11 unit tests (`tests/test_physi_io_unit.cpp`) and GitHub Actions CI (`.github/workflows/ci.yml`).

## v0.2 / v0.2.1
- Renamed project to **`PhysiIO`** (`custom_modules/physi_io.{h,cpp}`, `namespace PhysiIO`) and refactored to a **per-pair `(target, effector)` binding registry**.
- Added **dual-target (`OR`-gate) tandem CAR-T**, **PD-1/PD-L1 checkpoint blockade + anti-PD-1**, and **`IFN-gamma` / `IL-2` cytokine feedback**.
- Added 5-day physiological myeloma/CAR-T preset (`config/PhysiCell_settings_physiological.xml`), PhysiCell Studio XML compatibility blocks, 2D spatial demo GIF, and BSD 3-Clause license.
- Increased default save resolution to `10 min` (12 h) and `60 min` (5 d) based on community feedback.

## v0.1 / v0.1.1
- Initial library-first prototype of CAR-T functional exhaustion, antigen-driven clonal expansion, Hill-function antigen recognition, and heritable tumor antigen escape.
- Resolved `antigen_level` double-scaling (enforcing single-scaled recognition at attack initiation) and OpenMP kill-crediting race condition (`#pragma omp critical(physi_io_kill)`).
