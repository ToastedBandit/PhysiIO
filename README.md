# PhysiCell Modern Immunotherapy (`v0.1`)

A reusable, library-first **modern immunotherapy module** for [PhysiCell](https://github.com/MathCancer/PhysiCell), prototyping **CAR-T functional exhaustion** and **tumor antigen escape** in a standalone PhysiCell user project.

Built with **zero core-engine edits** (`core/`, `BioFVM/`, and the root `Makefile` remain untouched) and cleanly separated under `namespace ModernImmunotherapy` so it can be promoted into a formal PhysiCell `addons/` module without rewriting the mechanics.

---

## Biological Scope (v0.1)

The module models two interacting cell populations in 2D (or 3D):

### 1. `tumor_cell` (Antigen Heterogeneity & Escape)
- **Custom variable:** `antigen_level` $\in [0.0, 1.0]$, initialized from a configurable clamped normal distribution across the tumor population.
- **Native immunogenicity coupling:** Each tumor cell's `antigen_level` directly sets its PhysiCell `immunogenicities[car_t_cell]`, so antigen-negative (`antigen_level = 0.0`) cells are invisible to CAR-T attack initiation.
- **Heritable antigen escape on division:** Via PhysiCell's `cell_division_function`, daughter cells inherit the parent's `antigen_level` with a configurable probability (`antigen_mutation_probability`) of downregulating antigen by `antigen_downregulation_step` (clamped to `[0.0, 1.0]`).
- **Chemokine secretion:** Tumor cells secrete `chemokine` to recruit motile CAR-T cells into the tumor mass, ensuring even antigen-negative control tumors are physically contacted by CAR-T cells.

### 2. `car_t_cell` (Effector Killing & Exhaustion)
- **Custom variables:**
  - `exhaustion` $\in [0.0, 1.0]$ (starts at `0.0`)
  - `kill_count` (cumulative tumor kills by this CAR-T cell; starts at `0`)
  - `effective_attack_rate` (current exhaustion-scaled attack initiation rate in `1/min`)
- **Dual-gated killing potency:**
  - Effector potency (bounded below by `car_t_kill_rate_floor`) is defined as:

    $$
    \text{potency} = \max\big(\text{kill rate floor}, 1.0 - \text{exhaustion}\big)
    $$

  - **Attack initiation rate** scales with both effector potency (`car_t_base_attack_rate`) and target `antigen_level`:

    $$
    P(\text{start attack}) = (\text{base attack rate} \cdot \text{potency}) \cdot \text{antigen level} \cdot \Delta t
    $$

  - **Damage delivery rate** (`car_t_base_damage_rate`) during an active attack also scales with both target `antigen_level` and effector potency:

    $$
    \text{attack damage rate} = \text{base damage rate} \cdot \text{antigen level} \cdot \text{potency}
    $$
  - When a target tumor cell's cumulative `cell_integrity.damage` reaches `tumor_damage_kill_threshold`, apoptosis is triggered, `kill_count` increments by `1`, and `exhaustion` increases by `car_t_exhaustion_per_kill`.
- **Sustained-attack exhaustion & recovery:**
  - Active engagement accumulates `car_t_exhaustion_per_attack_min * dt`.
  - When resting (no active attack target), exhaustion gradually decays at `car_t_exhaustion_decay_rate * dt`.
- **Proliferation suppression:** CAR-T division rate scales linearly with `(1.0 - exhaustion)`. Daughter cells inherit epigenetic `exhaustion` while starting their own `kill_count` at `0`.

---

## Repository Layout

```text
physicell-modern-immunotherapy/
├── README.md                              # Project overview, parameters, and quickstart
├── docs/
│   └── ARCHITECTURE.md                    # Lifecycle hooks, MultiCellDS alignment, and addon promotion guide
├── config/
│   └── PhysiCell_settings.xml             # Cell definitions, microenvironment, and <user_parameters>
├── custom_modules/
│   ├── modern_immunotherapy.h             # Public C++11 library API (namespace ModernImmunotherapy)
│   ├── modern_immunotherapy.cpp           # Immunotherapy mechanics implementation
│   ├── custom.h                           # Thin PhysiCell project header
│   └── custom.cpp                         # Thin scene-initialization wrapper delegating to library
├── tests/
│   └── verify_immunotherapy.py            # Stdlib-only automated verification suite (3 emergent tests)
├── main.cpp                               # Standard PhysiCell entrypoint (make load compatible)
└── Makefile                               # Builds custom.o + modern_immunotherapy.o
```

---

## Quickstart

### Prerequisites
- A local clone of [PhysiCell](https://github.com/MathCancer/PhysiCell) (`development` branch or v1.13+)
- A C++11 compiler with OpenMP (`g++` or `clang++`)
- Python 3 (standard library only — **no** `numpy`/`scipy` required for verification)

### 1. Place inside `PhysiCell/user_projects/`
```bash
git clone <your-repo-url> /path/to/PhysiCell/user_projects/physicell-modern-immunotherapy
```

### 2. Load, Compile, and Run
From the root `PhysiCell/` directory:
```bash
make load PROJ=physicell-modern-immunotherapy
make -j4
./project
```

### 3. Run Automated Verification Tests
From the root `PhysiCell/` directory (after compiling `./project`):
```bash
python3 user_projects/physicell-modern-immunotherapy/tests/verify_immunotherapy.py
```

### 4. Clean Up Parent PhysiCell Repo (Optional)
```bash
make reset && make data-cleanup
```

---

## Configuration Parameters (`config/PhysiCell_settings.xml`)

All biological parameters live under `<user_parameters>` (no hardcoded magic numbers):

| Parameter | Default | Units | Description |
| --- | --- | --- | --- |
| `number_of_tumor_cells` | `120` | none | Initial tumor cell count |
| `number_of_car_t_cells` | `40` | none | Initial CAR-T cell count |
| `tumor_radius` | `100.0` | micron | Radius of initial 2D tumor disk |
| `car_t_ring_inner_radius` | `0.0` | micron | Inner radius for CAR-T placement |
| `car_t_ring_outer_radius` | `130.0` | micron | Outer radius for CAR-T placement |
| `tumor_antigen_mean` | `0.55` | dimensionless | Mean initial tumor `antigen_level` |
| `tumor_antigen_std` | `0.30` | dimensionless | Std dev of initial tumor `antigen_level` |
| `tumor_antigen_min` | `0.0` | dimensionless | Lower clamp on initial `antigen_level` |
| `tumor_antigen_max` | `1.0` | dimensionless | Upper clamp on initial `antigen_level` |
| `antigen_mutation_probability` | `0.20` | dimensionless | Probability of antigen downregulation on tumor division |
| `antigen_downregulation_step` | `0.25` | dimensionless | Magnitude of `antigen_level` drop on downregulation |
| `car_t_base_attack_rate` | `0.25` | 1/min | Baseline attack initiation rate against `antigen_level = 1.0` |
| `car_t_base_damage_rate` | `1.0` | 1/min | Baseline damage delivery rate against `antigen_level = 1.0` |
| `tumor_damage_kill_threshold` | `5.0` | dimensionless | Cumulative damage required to trigger tumor apoptosis |
| `car_t_kill_rate_floor` | `0.10` | dimensionless | Minimum potency multiplier at `exhaustion = 1.0` |
| `car_t_exhaustion_per_kill` | `0.25` | dimensionless | Exhaustion added per completed tumor kill |
| `car_t_exhaustion_per_attack_min` | `0.002` | 1/min | Exhaustion accumulated per minute of active attack |
| `car_t_exhaustion_decay_rate` | `0.0002` | 1/min | Exhaustion recovery rate per minute while resting |
| `car_t_base_proliferation_rate` | `0.0006` | 1/min | Baseline CAR-T proliferation rate at `exhaustion = 0.0` |

Determinism is controlled in `<options><random_seed>42</random_seed></options>` and `<parallel><omp_num_threads>1</omp_num_threads></parallel>`.

---

## Automated Verification Suite

`tests/verify_immunotherapy.py` runs `./project` in two isolated temporary directories, parses the MultiCellDS v2 XML and MATLAB v4 `*_cells.mat` outputs directly, and asserts three emergent behaviors:

1. **Test 1 — Antigen Escape:** Mean `antigen_level` of surviving live tumor cells at `t = 720 min` is measurably lower than at `t = 0` (baseline: `0.5020 -> 0.0273`, live tumor `120 -> 26`).
2. **Test 2 — CAR-T Exhaustion:** Cumulative kills rise (`114`), mean `exhaustion` increases over time (`0.0000 -> 0.6498 (mid) -> 0.6297 (final)`), and mean `effective_attack_rate` drops accordingly (`0.2500 -> 0.0939 1/min`, `-62.4%`).
3. **Test 3 — Antigen-Negative Control:** With `antigen_level = 0.0` for all tumor cells, CAR-T cells record `0` kills and `0.0000` exhaustion, and the tumor expands unimpeded (`120 -> 287` live tumor cells).

---

## Roadmap (Future Versions)

- **v0.2:** Checkpoint blockade (PD-1/PD-L1 axis and anti-PD-1 therapy modulating exhaustion rate/floor), cytokine release (`IFN-gamma` / `IL-2` feedback), and dual-target / tandem CAR-T (antigen A + antigen B).
- **v0.3:** Promotion to a formal PhysiCell `addons/modern_immunotherapy/` module with CMake/Makefile integration and unit tests.
