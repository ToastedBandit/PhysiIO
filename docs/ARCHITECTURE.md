# PhysiIO Architecture & Integration Guide (`v0.2`)

This document describes how `PhysiIO` integrates with PhysiCell's update loop, how per-pair `(target, effector)` binding works, how OpenMP thread safety is enforced, and how to promote `PhysiIO` into `PhysiCell/addons/PhysiIO/`.

---

## 1. Per-Pair `(target, effector)` Registry

`PhysiIO` stores interaction configurations in an internal registry of `PairBinding` entries keyed by `(target_type_id, effector_type_id)`. Each binding holds its own `PairConfig` plus pre-resolved BioFVM substrate indices (`ifn_gamma`, `il2`, `anti_pd1`).

- Registering multiple pairs in one simulation (e.g., `bcma_car_t` and `gprc5d_car_t` both targeting `myeloma_plasma_cell`) works out of the box:
  - `target_phenotype_function` iterates over all bindings matching `pCell->type` and writes each effector's `immunogenicities[effector_def_index]` independently.
  - `effector_custom_rule` resolves the exact `(pTarget->type, pCell->type)` binding during an active attack and updates every bound target's `attack_rates[target_def_index]`.
- Because `g_bindings` is populated once during `create_cell_types()` and read-only during simulation, concurrent lookups inside OpenMP parallel loops are lock-free and race-free.

---

## 2. Execution Order & Single-Scaled Recognition

1. **Diffusion (`dt_diffusion = 0.01 min`):** BioFVM updates `chemokine`, `ifn_gamma`, `il2`, and `anti_pd1`.
2. **Phenotype (`dt_phenotype = 6.0 min`):**
   - `target_phenotype_function`: updates `immunogenicities` via `compute_target_recognition(cfg, A, B)` (linear or Hill, single-target or `OR`-gate), applies optional `ifn_gamma`-driven PD-L1 adaptive upregulation, and runs a fallback lethal-damage check.
   - `effector_phenotype_function`: computes `(base + activation_boost * activation + il2_boost * hill(il2)) * (1 - exhaustion)` and writes `cycle.data.transition_rate(0, 0)`.
   - Serial cell division: `target_division_function` applies independent heritable downregulation to Antigen A and Antigen B; `effector_division_function` resets daughter `kill_count = 0` while preserving `exhaustion` and `activation`.
3. **Mechanics (`dt_mechanics = 0.1 min`):**
   - `effector_custom_rule` runs before `standard_cell_cell_interactions`:
     - Computes effective PD-L1 (`pd_l1 / (1 + (anti_pd1 / IC50)^n)`), scales `attack_damage_rate` by potency and PD-L1 suppression (no second antigen multiplication), updates sustained-attack exhaustion/activation, toggles `ifn_gamma` / `il2` secretion, and credits lethal kills atomically inside `#pragma omp critical(physi_io_kill)`.
   - `standard_cell_cell_interactions` runs next, evaluating attack initiation (`attack_rate * immunogenicity * dt`), delivering damage via `Cell::attack_cell`, and calling `end_attack` when a target dies.

---

## 3. OpenMP Thread Safety

- `cell_integrity.damage` is read-only during the `custom_cell_rule` parallel loop (`Cell::attack_cell` mutates `damage` in the subsequent `standard_cell_cell_interactions` parallel loop).
- Both `pTarget->phenotype.death.dead == false` and `pTarget->start_death(apoptosis_idx)` execute inside `#pragma omp critical(physi_io_kill)`, preventing unsynchronized reads/writes on `dead` and guaranteeing that concurrent attackers never double-count a kill.
- Verified with `omp_num_threads = 4` in `tests/verify_physi_io.py` (Test 4).

---

## 4. MultiCellDS v2 `custom_data` Alignment

`register_pair(...)` ensures all seven custom variables (`antigen_level`, `antigen_b_level`, `pd_l1_level`, `exhaustion`, `kill_count`, `effective_attack_rate`, `activation`) exist in identical order on `cell_defaults` and every cell definition so `save_PhysiCell_to_MultiCellDS_v2` exports every variable cleanly for all cells.
