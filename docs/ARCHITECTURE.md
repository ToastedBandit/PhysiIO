# Architecture & Integration Guide

This document explains how `ModernImmunotherapy` integrates with PhysiCell's internal update loop, why specific design decisions were made, and how to reuse the library in other projects or promote it into `PhysiCell/addons/`.

---

## 1. Execution Order in PhysiCell's Update Loop

In `core/PhysiCell_cell_container.cpp`, each simulation step executes in this order:

1. **Diffusion (`dt_diffusion = 0.01 min`):** BioFVM updates `chemokine` secretion/diffusion/decay.
2. **Phenotype (`dt_phenotype = 6.0 min`):**
   - `tumor_phenotype_function`: clamps `antigen_level`, syncs `phenotype.cell_interactions.immunogenicities[car_t_index]`, and runs a fallback lethal-damage check.
   - `car_t_phenotype_function`: scales CAR-T `cycle.data.transition_rate(0, 0)` by `max(0.0, 1.0 - exhaustion)`.
   - Serial cell division: invokes `tumor_division_function(pParent, pDaughter)` or `car_t_division_function(pParent, pDaughter)`.
3. **Mechanics (`dt_mechanics = 0.1 min`):**
   - `car_t_custom_rule` runs **before** `standard_cell_cell_interactions`:
     - If `pAttackTarget != NULL`: updates `attack_damage_rate = base_damage_rate * target_antigen * potency`, adds sustained-attack exhaustion, and checks whether `pTarget->phenotype.cell_integrity.damage >= tumor_damage_kill_threshold`. If so, triggers apoptosis under `#pragma omp critical`, increments `kill_count`, and adds `car_t_exhaustion_per_kill`.
     - If `pAttackTarget == NULL`: applies gradual `car_t_exhaustion_decay_rate * dt`.
     - Updates `attack_rates[tumor_index]` and `effective_attack_rate`.
   - `standard_cell_cell_interactions` runs next:
     - Evaluates new attack initiation with `probability = attack_rates[tumor] * pTarget->immunogenicities[car_t] * dt`.
     - Calls `attack_cell(pAttackTarget, dt)` to deliver `attack_damage_rate * dt`.
     - Automatically calls `end_attack(pCell, pAttackTarget)` when `pAttackTarget->phenotype.death.dead == true` or attack duration expires.

### Why kill-crediting runs in `custom_cell_rule` (not `update_phenotype`)
`standard_cell_cell_interactions` runs every `dt_mechanics` (`0.1 min`) and clears `pAttackTarget = NULL` as soon as a target dies. Monitoring `pAttackTarget` inside `car_t_custom_rule` at `dt_mechanics` guarantees that every lethal damage crossing is attributed to the exact attacking CAR-T cell before `end_attack` clears the link.

---

## 2. MultiCellDS v2 `custom_data` Alignment

In PhysiCell's `modules/PhysiCell_MultiCellDS.cpp`, `save_PhysiCell_to_MultiCellDS_v2` writes cell matrix rows by iterating over `cell_defaults.custom_data.variables` (index `0..N-1`) and reading `pCell->custom_data.variables[j].value` for every cell.

To ensure all four immunotherapy variables (`antigen_level`, `exhaustion`, `kill_count`, `effective_attack_rate`) are exported reliably for both `tumor_cell` and `car_t_cell`:
- `PhysiCell_settings.xml` declares all four variables in identical order on both cell definitions.
- `ModernImmunotherapy::register_cell_definitions()` additionally enforces their presence on `cell_defaults` and every entry in `cell_definitions_by_index`.

---

## 3. Reusing `ModernImmunotherapy` in Another Project

Any PhysiCell project with a tumor cell definition and a CAR-T cell definition can adopt the module in four lines:

```cpp
#include "./modern_immunotherapy.h"

// Inside create_cell_types(), after build_cell_definitions_maps():
ModernImmunotherapy::Config cfg = ModernImmunotherapy::load_config_from_parameters();
ModernImmunotherapy::configure( cfg );
ModernImmunotherapy::register_cell_definitions();

// Inside setup_tissue(), when spawning cells:
ModernImmunotherapy::initialize_tumor_cell( pTumorCell );
ModernImmunotherapy::initialize_car_t_cell( pCarTCell );
```

Custom cell definition names can be overridden via `cfg.tumor_cell_name` / `cfg.car_t_cell_name` (or `<user_parameters>` string parameters of the same names).

---

## 4. Promoting to `PhysiCell/addons/`

When ready to upstream into `MathCancer/PhysiCell`:
1. Move `modern_immunotherapy.h` and `modern_immunotherapy.cpp` into `addons/modern_immunotherapy/src/`.
2. Update the two `#include "../core/..."` paths to `#include "../../../core/..."` (matching existing addons like `addons/PhysiBoSS/` or `addons/dFBA/`).
3. Keep `config/`, `custom_modules/custom.{h,cpp}`, and `tests/` as a sample project under `sample_projects/modern_immunotherapy/`.
