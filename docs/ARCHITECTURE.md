# Architecture & Integration Guide

This document explains how `ModernImmunotherapy` (`v0.1.1`) integrates with PhysiCell's internal update loop, how OpenMP thread safety and single-scaled antigen recognition are enforced, and how to reuse the library in other projects or promote it into `PhysiCell/addons/`.

---

## 1. Execution Order in PhysiCell's Update Loop

In `core/PhysiCell_cell_container.cpp`, each simulation step executes in this order:

1. **Diffusion (`dt_diffusion = 0.01 min`):** BioFVM updates `chemokine` secretion/diffusion/decay.
2. **Phenotype (`dt_phenotype = 6.0 min`):**
   - `tumor_phenotype_function`: clamps `antigen_level`, syncs `phenotype.cell_interactions.immunogenicities[car_t_index] = compute_antigen_recognition(antigen)`, and runs a fallback lethal-damage check.
   - `car_t_phenotype_function`: computes `(base_proliferation_rate + activation_boost * activation) * max(0.0, 1.0 - exhaustion)` and writes `cycle.data.transition_rate(0, 0)`.
   - Serial cell division: invokes `tumor_division_function(pParent, pDaughter)` or `car_t_division_function(pParent, pDaughter)`.
3. **Mechanics (`dt_mechanics = 0.1 min`):**
   - `car_t_custom_rule` runs **before** `standard_cell_cell_interactions`:
     - If `pAttackTarget != NULL`: sets `attack_damage_rate = base_damage_rate * potency` (no second antigen multiplication; gated to `0.0` only if `compute_antigen_recognition(target_antigen) <= 0.0`), accumulates sustained-attack exhaustion and activation, and checks whether `pTarget->phenotype.cell_integrity.damage >= tumor_damage_kill_threshold`. If so, enters `#pragma omp critical(modern_immunotherapy_kill)` to check `dead == false`, call `pTarget->start_death(apoptosis_idx)`, increment `kill_count`, and add per-kill exhaustion and activation.
     - If `pAttackTarget == NULL`: applies gradual `car_t_exhaustion_decay_rate * dt` and `car_t_activation_decay_rate * dt`.
     - Updates `attack_rates[tumor_index]` and `effective_attack_rate`.
   - `standard_cell_cell_interactions` runs next:
     - Evaluates new attack initiation with `probability = attack_rates[tumor] * pTarget->immunogenicities[car_t] * dt`.
     - Calls `attack_cell(pAttackTarget, dt)` to deliver `attack_damage_rate * dt`.
     - Automatically calls `end_attack(pCell, pAttackTarget)` when `pAttackTarget->phenotype.death.dead == true` or attack duration expires.

### Single-Scaled Antigen Recognition (No $A^2$ Double-Scaling)
Antigen recognition $f(A)$ (linear or Hill $\frac{A^n}{K^n + A^n}$) is applied **strictly once**, at the synapse/attack-initiation gate via PhysiCell's native `immunogenicities`. Once an immunological synapse forms, cytotoxic damage delivery scales with effector potency (`max(kill_rate_floor, 1 - exhaustion)`) alone.

### OpenMP Thread Safety
- During `custom_cell_rule`, `pTarget->phenotype.cell_integrity.damage` is read-only (mutations via `Cell::attack_cell` happen in the subsequent `standard_cell_cell_interactions` parallel-for).
- Both the `pTarget->phenotype.death.dead == false` test and `pTarget->start_death(apoptosis_idx)` execute inside `#pragma omp critical(modern_immunotherapy_kill)` — eliminating unsynchronized reads of `dead` and guaranteeing that when multiple CAR-T cells attack the same tumor cell on different threads, **exactly one** CAR-T cell receives kill credit.

---

## 2. MultiCellDS v2 `custom_data` Alignment

In PhysiCell's `modules/PhysiCell_MultiCellDS.cpp`, `save_PhysiCell_to_MultiCellDS_v2` writes cell matrix rows by iterating over `cell_defaults.custom_data.variables` (index `0..N-1`) and reading `pCell->custom_data.variables[j].value` for every cell.

To ensure all five immunotherapy variables (`antigen_level`, `exhaustion`, `kill_count`, `effective_attack_rate`, `activation`) are exported reliably for every cell type:
- `PhysiCell_settings.xml` declares all five variables in identical order on both cell definitions.
- `ModernImmunotherapy::register_cell_definitions(...)` additionally enforces their presence on `cell_defaults` and every entry in `cell_definitions_by_index`.

---

## 3. Decoupled Cell-Type Registration

`ModernImmunotherapy` never hardcodes `"tumor_cell"` or `"car_t_cell"` internally. Bind it to any pair of XML cell definitions by name or index:

```cpp
// By XML name:
ModernImmunotherapy::register_cell_definitions( "myeloma_plasma_cell", "bcma_car_t" );

// Or by cell_definitions_by_index index:
ModernImmunotherapy::register_cell_definitions( tumor_idx, car_t_idx );
```

Coloring and interaction lookups use the bound numeric type IDs and definition indices stored during registration.

---

## 4. Promoting to `PhysiCell/addons/`

When ready to upstream into `MathCancer/PhysiCell`:
1. Move `modern_immunotherapy.h` and `modern_immunotherapy.cpp` into `addons/modern_immunotherapy/src/`.
2. Update the two `#include "../core/..."` paths to `#include "../../../core/..."` (matching existing addons like `addons/PhysiBoSS/` or `addons/dFBA/`).
3. Keep `config/`, `custom_modules/custom.{h,cpp}`, `scripts/`, and `tests/` as a sample project under `sample_projects/modern_immunotherapy/`.
