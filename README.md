# PhysiCell Modern Immunotherapy (`v0.1.1`)

A reusable, library-first **modern immunotherapy module** for [PhysiCell](https://github.com/MathCancer/PhysiCell), modeling **CAR-T functional exhaustion**, **antigen-driven CAR-T expansion**, and **tumor antigen escape** in a standalone PhysiCell user project.

Built with **zero core-engine edits** (`core/`, `BioFVM/`, and the root `Makefile` remain untouched) and cleanly decoupled under `namespace ModernImmunotherapy` so it can be bound to any custom cell types or promoted into a formal PhysiCell `addons/` module without rewriting the mechanics.

![Tumor clearance, antigen escape, and CAR-T exhaustion summary](docs/assets/v0.1_summary.png)

---

## Plug Into Your Own Model (10-Line Integration)

`ModernImmunotherapy` does not hardcode `"tumor_cell"` or `"car_t_cell"` internally. Drop `modern_immunotherapy.{h,cpp}` into your `custom_modules/` and bind it to your own XML cell definitions (e.g., `"myeloma_plasma_cell"` and `"bcma_car_t"`):

```cpp
#include "./modern_immunotherapy.h"

// Inside create_cell_types(), after build_cell_definitions_maps():
auto cfg = ModernImmunotherapy::load_config_from_parameters();
ModernImmunotherapy::configure( cfg );
ModernImmunotherapy::register_cell_definitions( "myeloma_plasma_cell", "bcma_car_t" );

// Inside setup_tissue(), when spawning cells:
ModernImmunotherapy::initialize_tumor_cell( pMyelomaCell );
ModernImmunotherapy::initialize_car_t_cell( pCarTCell );
```

---

## Biological Scope (`v0.1.1`)

### 1. Tumor Population (Antigen Heterogeneity, Threshold Recognition & Escape)
- **Custom variable:** `antigen_level` $\in [0.0, 1.0]$, initialized from a configurable clamped normal distribution across the tumor population.
- **Single-scaled Hill-function recognition:** Each tumor cell's `antigen_level` ($A$) maps to its native PhysiCell `immunogenicities[effector]` **once** at the attack-initiation gate (avoiding unintended $A^2$ double-scaling):

$$
f(A) = \frac{A^n}{K^n + A^n} \quad (\text{with } f(0) = 0)
$$

where $K$ (`antigen_hill_half_max`) sets the antigen-density recognition threshold and $n$ (`antigen_hill_coefficient`) sets the Hill steepness. Set `use_hill_antigen_recognition = false` to fall back to linear $f(A) = A$.

- **Heritable antigen escape on division:** Via PhysiCell's `cell_division_function`, daughter cells inherit the parent's `antigen_level` with probability `antigen_mutation_probability` of downregulating antigen by `antigen_downregulation_step` (clamped to `[0.0, 1.0]`).
- **Chemokine secretion:** Tumor cells secrete `chemokine` to recruit motile CAR-T cells into the tumor mass, ensuring even antigen-negative control tumors are physically contacted by CAR-T cells.

### 2. CAR-T Population (Effector Killing, Exhaustion & Antigen-Driven Expansion)
- **Custom variables:**
  - `exhaustion` $\in [0.0, 1.0]$ (starts at `0.0`)
  - `activation` $\in [0.0, 1.0]$ (antigen-engagement state driving proliferation boost; starts at `0.0`)
  - `kill_count` (cumulative tumor kills by this CAR-T cell; starts at `0`)
  - `effective_attack_rate` (current exhaustion-scaled attack initiation rate in `1/min`)
- **Sustained-attack exhaustion & recovery:**
  - Active engagement accumulates `car_t_exhaustion_per_attack_min * dt` and `car_t_activation_per_attack_min * dt`.
  - When resting (no active attack target), exhaustion decays at `car_t_exhaustion_decay_rate * dt` and activation decays at `car_t_activation_decay_rate * dt`.
- **Antigen-driven expansion with exhaustion suppression:** When `car_t_antigen_expansion_enabled = true`, CAR-T proliferation is boosted by target engagement (`activation`) and suppressed as `exhaustion` approaches `1.0`. Daughter cells inherit `exhaustion` and `activation`, while starting their own `kill_count` at `0`.

#### Killing & Expansion Kinetics

Effector potency (bounded below by `car_t_kill_rate_floor`):

$$
\text{potency} = \max\big(\text{kill rate floor}, 1.0 - \text{exhaustion}\big)
$$

Attack initiation probability per step (antigen recognition $f(A)$ applied once via PhysiCell `immunogenicities`):

$$
P(\text{start attack}) = (\text{base attack rate} \cdot \text{potency}) \cdot f(A) \cdot \Delta t
$$

Damage delivery rate once engaged in an immunological synapse (scales with effector potency only):

$$
\text{attack damage rate} = \text{base damage rate} \cdot \text{potency}
$$

Antigen-driven CAR-T proliferation rate:

$$
r_{\text{prolif}} = \big(\text{base proliferation} + \text{activation boost} \cdot \text{activation}\big) \cdot (1.0 - \text{exhaustion})
$$

When a target tumor cell's cumulative `cell_integrity.damage` reaches `tumor_damage_kill_threshold`, apoptosis is triggered atomically inside a named OpenMP critical section (`modern_immunotherapy_kill`) so concurrent attackers never race or double-count kills; the crediting CAR-T cell increments `kill_count`, adds `car_t_exhaustion_per_kill`, and adds `car_t_activation_per_kill`.

---

## Repository Layout

```text
physicell-modern-immunotherapy/
├── README.md                              # Project overview, equations, parameters, and quickstart
├── docs/
│   ├── ARCHITECTURE.md                    # Lifecycle hooks, OpenMP safety, MultiCellDS alignment, addon guide
│   └── assets/
│       └── v0.1_summary.png               # 2-panel summary plot (treatment vs control)
├── config/
│   └── PhysiCell_settings.xml             # Cell definitions, microenvironment, and <user_parameters>
├── custom_modules/
│   ├── modern_immunotherapy.h             # Public C++11 library API (namespace ModernImmunotherapy)
│   ├── modern_immunotherapy.cpp           # Immunotherapy mechanics implementation
│   ├── custom.h                           # Thin PhysiCell project header
│   └── custom.cpp                         # Thin scene-initialization wrapper delegating to library
├── scripts/
│   └── plot_results.py                    # Reproduces docs/assets/v0.1_summary.png
├── tests/
│   └── verify_immunotherapy.py            # Stdlib-only verification suite (4 tests incl. 4-thread OpenMP)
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
git clone https://github.com/ToastedBandit/physicell-modern-immunotherapy.git /path/to/PhysiCell/user_projects/physicell-modern-immunotherapy
```

### 2. Load, Compile, and Run
From the root `PhysiCell/` directory:
```bash
make load PROJ=physicell-modern-immunotherapy
make -j4
./project
```

### 3. Run Automated Verification Tests & Regenerate Plot
From the root `PhysiCell/` directory (after compiling `./project`):
```bash
python3 user_projects/physicell-modern-immunotherapy/tests/verify_immunotherapy.py
python3 user_projects/physicell-modern-immunotherapy/scripts/plot_results.py
```

### 4. Clean Up Parent PhysiCell Repo (Optional)
```bash
make reset && make data-cleanup
```

---

## Configuration Parameters (`config/PhysiCell_settings.xml`)

> [!NOTE]
> **Accelerated Verification Regime:** The default XML parameters below (12-hour horizon, rapid tumor division rate `0.0012 1/min`, and `antigen_mutation_probability = 0.20`) are tuned for fast, deterministic automated verification (~1.5 s per run) and represent rapid transcriptional antigen downregulation or trogocytosis rather than physiological multiple-myeloma or solid-tumor doubling times. For physiological multi-day simulations, scale `max_time`, cycle rates, and `antigen_mutation_probability` accordingly.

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
| `use_hill_antigen_recognition` | `true` | none | Toggle Hill threshold $A^n/(K^n+A^n)$ vs linear $A$ |
| `antigen_hill_half_max` | `0.35` | dimensionless | Half-maximal antigen density $K$ |
| `antigen_hill_coefficient` | `3.0` | dimensionless | Hill steepness coefficient $n$ |
| `car_t_base_attack_rate` | `0.25` | 1/min | Baseline attack initiation rate at saturating antigen |
| `car_t_base_damage_rate` | `1.0` | 1/min | Baseline damage delivery rate once engaged |
| `tumor_damage_kill_threshold` | `5.0` | dimensionless | Cumulative damage required to trigger tumor apoptosis |
| `car_t_kill_rate_floor` | `0.10` | dimensionless | Minimum potency multiplier at `exhaustion = 1.0` |
| `car_t_exhaustion_per_kill` | `0.25` | dimensionless | Exhaustion added per completed tumor kill |
| `car_t_exhaustion_per_attack_min` | `0.002` | 1/min | Exhaustion accumulated per minute of active attack |
| `car_t_exhaustion_decay_rate` | `0.0002` | 1/min | Exhaustion recovery rate per minute while resting |
| `car_t_base_proliferation_rate` | `0.0001` | 1/min | Baseline CAR-T proliferation rate at zero activation/exhaustion |
| `car_t_antigen_expansion_enabled` | `true` | none | Enable antigen-engagement-driven CAR-T expansion |
| `car_t_activation_proliferation_boost` | `0.0015` | 1/min | Additional CAR-T proliferation rate at full activation |
| `car_t_activation_per_kill` | `0.45` | dimensionless | Activation increment per completed tumor kill |
| `car_t_activation_per_attack_min` | `0.02` | 1/min | Activation accumulation rate per minute of active attack |
| `car_t_activation_decay_rate` | `0.002` | 1/min | Activation decay rate per minute while resting |

Determinism is controlled via `<options><random_seed>42</random_seed></options>` and `<parallel><omp_num_threads>1</omp_num_threads></parallel>`.

---

## Automated Verification Suite

`tests/verify_immunotherapy.py` runs `./project` in isolated temporary directories, parses MultiCellDS v2 XML and MATLAB v4 `*_cells.mat` outputs directly, and asserts four checks:

1. **Test 1 — Antigen Escape (`1 thread`):** Mean `antigen_level` of surviving live tumor cells drops from `0.5020` to `0.0199` (`delta = -0.4820`; live tumor `120 -> 29`).
2. **Test 2 — CAR-T Exhaustion & Expansion (`1 thread`):** Cumulative kills reach `111`, CAR-T count expands (`40 -> 46` vs `43` in control), mean `exhaustion` rises (`0.0000 -> 0.6179 (mid) -> 0.5731 (final)`), and mean `effective_attack_rate` drops `57.1%` (`0.2500 -> 0.1074 1/min`).
3. **Test 3 — Antigen-Negative Control (`1 thread`):** With `antigen_level = 0.0`, CAR-T cells record `0` kills and `0.0000` exhaustion while the tumor grows unimpeded (`120 -> 268`).
4. **Test 4 — OpenMP Multi-Threaded Smoke Test (`omp_num_threads = 4`):** Confirms zero crashes, zero NaN/Inf/out-of-range states, integer kill counts (`113`), and consistent emergent antigen escape (`0.5020 -> 0.0234`) and exhaustion (`0.5652`).

---

## Roadmap (Future Versions)

- **v0.2:** Checkpoint blockade (PD-1/PD-L1 axis and anti-PD-1 therapy modulating exhaustion rate/floor), cytokine release (`IFN-gamma` / `IL-2` feedback), and dual-target / tandem CAR-T (antigen A + antigen B).
- **v0.3:** Promotion to a formal PhysiCell `addons/modern_immunotherapy/` module with CMake/Makefile integration and unit tests.
