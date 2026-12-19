# PhysiIO Architecture & Integration Guide (`v0.9`)

This document describes how `PhysiIO` integrates with PhysiCell's update loop as a reusable user project and template, how per-pair `(target, effector)` binding works, and how OpenMP thread safety and MultiCellDS alignment are enforced.

---

## 1. Per-Pair `(target, effector)` Registry

`PhysiIO` stores interaction configurations in an internal registry of `PairBinding` entries keyed by `(target_type_id, effector_type_id)`. Each binding holds its own `PairConfig` plus pre-resolved BioFVM substrate indices (`ifn_gamma`, `il2`, `anti_pd1`, `bite`).

- Registering multiple pairs in one simulation (e.g., `bcma_car_t` + `gprc5d_car_t` targeting `myeloma_plasma_cell`, or `car_t_cell` targeting both `tumor_cell` and `healthy_bystander`) works out of the box:
  - `initialize_target_cell` resolves Antigen A, Antigen B, and PD-L1 distributions across all bindings targeting that cell type and syncs `immunogenicities[effector_def_index]` for every bound effector.
  - `target_phenotype_function` iterates over all bindings matching `pCell->type`, updates each effector's `immunogenicities` independently, runs adaptive `ifn_gamma` PD-L1 upregulation if any bound pair enables cytokine feedback, and checks fallback lethal damage against the minimum `tumor_damage_kill_threshold`.
  - `effector_custom_rule` resolves the exact `(pTarget->type, pCell->type)` binding during an active attack and updates every bound target's `attack_rates[target_def_index]`.
- Because `g_bindings` is populated once during `create_cell_types()` and read-only during simulation, concurrent lookups inside OpenMP parallel loops are lock-free and race-free.

---

## 2. Execution Order & Single-Scaled Recognition

1. **Diffusion (`dt_diffusion = 0.01 min`):** BioFVM updates `chemokine`, `ifn_gamma`, `il2`, `anti_pd1`, `tgf_beta` (and optional `bite` / `anti_tgf_beta`).
2. **Phenotype (`dt_phenotype = 6.0 min`):**
   - `target_phenotype_function`: computes `compute_target_recognition(cfg, A, B)` (linear or Hill; single-target, `or_max`, `or_prob`, `and_min`, or `and_prod`), multiplies by `compute_bite_bridging` if `bite_enabled`, writes `immunogenicities`, applies optional `ifn_gamma`-driven PD-L1 adaptive upregulation, and runs a fallback lethal-damage check.
   - `effector_phenotype_function`: computes `(base + activation_boost * activation + il2_boost * hill(il2)) * (1 - exhaustion)` for `cycle.data.transition_rate(0, 0)`, and adds exhaustion-driven AICD apoptosis `compute_aicd_rate(cfg, exhaustion)` when `car_t_aicd_rate > 0`.
   - Serial cell division: `target_division_function` applies independent heritable downregulation to Antigen A and Antigen B; `effector_division_function` resets daughter `kill_count = 0` while preserving `exhaustion` and `activation`.
3. **Mechanics (`dt_mechanics = 0.1 min`):**
   - `effector_custom_rule` runs before `standard_cell_cell_interactions`:
     - Computes effective PD-L1 (`pd_l1 / (1 + (anti_pd1 / IC50)^n)`), combining local BioFVM `anti_pd1` with `compute_pk_concentration(...)` (supporting both square-wave windows and closed-form bolus + exponential clearance repeat-dosing PK across `anti_pd1`, `bite`, and `anti_tgf_beta`).
     - Samples local `tgf_beta` (and optional `anti_tgf_beta`) via `compute_tme_suppression`, scaling `phenotype.motility.migration_speed` down toward `car_t_tme_speed_floor` and suppressing cytotoxic potency/proliferation.
     - Scales `attack_damage_rate` by effector potency, PD-L1 suppression, and TME suppression (no second antigen multiplication), updates sustained-attack exhaustion/activation, toggles `ifn_gamma` / `il2` secretion, and credits lethal kills atomically inside `#pragma omp critical(physi_io_kill)`.
   - `standard_cell_cell_interactions` runs next, evaluating attack initiation (`attack_rate * immunogenicity * dt`), delivering damage via `Cell::attack_cell`, and calling `end_attack` when a target dies.
4. **Scheduled Re-Infusions & Antigen Switching (main thread, after `update_all_cells`):**
   - `main.cpp` calls `PhysiIO::step_scheduled_reinfusions(PhysiCell_globals.current_time)` serially so `infuse_effector_wave(...)` spawns fresh effector cells safely with zero OpenMP contention and deduplicates across multi-pair bindings sharing the same effector type.
   - When `car_t_reinfusion_effector_name` is set (e.g., `"gprc5d_car_t"`), Wave 2 spawns that registered effector type (which can target `"antigen_b"` via `PairConfig::target_antigen_channel`) to model sequential antigen-switch therapy.

---

## 3. 2D & 3D Scene Support

`custom_modules/custom.cpp` checks `default_microenvironment_options.simulate_2D`:
- When `true`, tumor and CAR-T cells are placed uniformly in a 2D disk / annulus.
- When `false`, cells are placed uniformly in a 3D sphere / spherical shell (used by `config/PhysiCell_settings_3D_spheroid.xml`).
- If `healthy_bystander` is declared in XML (e.g., `config/PhysiCell_settings_bystander.xml`), `custom.cpp` automatically binds it as a second `PhysiIO` pair and spawns `number_of_bystander_cells`.
- If `gprc5d_car_t` is declared in XML (e.g., `config/PhysiCell_settings_sequential_switch.xml`), `custom.cpp` automatically registers it against `tumor_cell` with `target_antigen_channel = "antigen_b"` so Wave 2 can target Antigen B independently of Wave 1.

---

## 4. OpenMP Thread Safety & MultiCellDS Alignment

- `cell_integrity.damage` is read-only during the `custom_cell_rule` parallel loop (`Cell::attack_cell` mutates `damage` in the subsequent `standard_cell_cell_interactions` parallel loop).
- Both `pTarget->phenotype.death.dead == false` and `pTarget->start_death(apoptosis_idx)` execute inside `#pragma omp critical(physi_io_kill)`, preventing unsynchronized reads/writes on `dead` and guaranteeing that concurrent attackers never double-count a kill.
- `register_pair(...)` ensures all seven custom variables (`antigen_level`, `antigen_b_level`, `pd_l1_level`, `exhaustion`, `kill_count`, `effective_attack_rate`, `activation`) exist in identical order on `cell_defaults` and every cell definition so `save_PhysiCell_to_MultiCellDS_v2` exports every variable cleanly for all cells.
