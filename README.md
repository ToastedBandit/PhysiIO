# PhysiIO (`v1.0`)

[![PhysiIO CI](https://github.com/ToastedBandit/PhysiIO/actions/workflows/ci.yml/badge.svg)](https://github.com/ToastedBandit/PhysiIO/actions/workflows/ci.yml)

A reusable, library-first **immuno-oncology user project and template** for [PhysiCell](https://github.com/MathCancer/PhysiCell), implementing **CAR-T functional exhaustion & AICD attrition**, **fractionated CAR-T re-infusion & sequential antigen-switch therapy (`BCMA -> GPRC5D`)**, **bolus + exponential clearance PK dosing**, **antigen-driven clonal expansion**, **tumor antigen escape**, **dual-target (`OR` / `AND`-gate) bystander sparing**, **BiTE & anti-PD-1 checkpoint blockade**, **`IFN-gamma` / `IL-2` cytokine feedback**, **3D solid-tumor TGF-beta TME immune exclusion & blockade**, and **parallel *in silico* virtual patient cohort trials**.

Built with **zero core-engine edits** (`core/`, `BioFVM/`, and the root `Makefile` remain untouched), `PhysiIO` drops cleanly into `user_projects/` via `make load PROJ=PhysiIO` and is architected around **per-pair `(target, effector)` binding** under `namespace PhysiIO` so a single simulation can register multiple distinct effector/target pairs.

![PhysiIO summary: antigen escape, CAR-T clonal expansion, dual-target OR-gate, anti-PD-1 rescue, AND-gate bystander sparing, and delayed BiTE dosing](docs/assets/summary.png)
*A: CAR-T clears high-antigen tumor cells while antigen-low escape clones survive (blue vs. gray control; red = mean antigen). B: Antigen engagement drives a 2.3x CAR-T clonal expansion wave (purple vs. flat gray control) alongside progressive exhaustion (orange). C: Tandem OR-gate CAR-T clears Antigen-A-low escape tumors (translucent teal vs. dashed slate), and anti-PD-1 rescues exhaustion and tumor clearance against PD-L1-high tumors (dashed green with open diamonds vs. dashed magenta). D: AND-gate CAR-T spares single-positive healthy bystanders (solid blue vs. dashed red off-tumor toxicity), and delayed BiTE dosing activates tumor clearance when turned on at 6 h (amber).*

<p align="center">
  <img src="docs/assets/physi_io_demo.gif" alt="2D spatial simulation of CAR-T killing, exhaustion, and tumor antigen escape" width="460"/>
</p>
<p align="center"><em>2D spatial demo (12 h): high-antigen tumor cells (bright red) are rapidly cleared by infiltrating CAR-T cells (cyan -> orange as exhaustion rises), leaving pale-gray antigen-negative escape clones behind.</em></p>

---

## Plug Into Your Own Model (10-Line Integration)

`PhysiIO` binds configurations **per `(target_cell_type, effector_cell_type)` pair** - nothing hardcodes `"tumor_cell"` or `"car_t_cell"`. Drop `physi_io.{h,cpp}` into your `custom_modules/` and register one or more pairs:

```cpp
#include "./physi_io.h"

// Inside create_cell_types(), after build_cell_definitions_maps():
PhysiIO::clear_pairs();
auto bcma_cfg = PhysiIO::load_config_from_parameters();
PhysiIO::register_pair( "myeloma_plasma_cell", "bcma_car_t", bcma_cfg );

// Optional: register a second effector pair (e.g., GPRC5D CAR-T) against the same tumor
auto gprc5d_cfg = bcma_cfg;
gprc5d_cfg.dual_target_enabled = true;
PhysiIO::register_pair( "myeloma_plasma_cell", "gprc5d_car_t", gprc5d_cfg );

// Inside setup_tissue(), when spawning cells:
PhysiIO::initialize_target_cell( pMyelomaCell );
PhysiIO::initialize_effector_cell( pCarTCell );
```

---

## Biological Scope (`v1.0`)

All optional immuno-oncology modules are controlled by clean boolean toggles in `<user_parameters>`, so single-antigen behavior works out of the box.

### 1. Tumor Population (Antigen Heterogeneity, Threshold Recognition & Escape)
- **Custom variables:** `antigen_level` (Antigen A), `antigen_b_level` (Antigen B), and `pd_l1_level` $\in [0.0, 1.0]$.
- **Single-scaled Hill-function recognition:** Applied **once** at the attack-initiation gate via PhysiCell's native `immunogenicities[effector]` (preventing unintended $A^2$ double-scaling):

$$
f(A) = \frac{A^n}{K^n + A^n} \quad (\text{with } f(0) = 0)
$$

- **Dual-Target Logic (`dual_target_enabled`):** Supports both **`OR` gates** (`or_max`, `or_prob`) for tandem CAR-T escape resistance and **`AND` gates** (`and_min`, `and_prod`) to spare single-positive healthy bystander cells:

$$
f_{\text{OR}}(A, B) = \max\big(f(A), f(B)\big), \qquad f_{\text{AND}}(A, B) = \min\big(f(A), f(B)\big)
$$

- **BiTE Drug-Gated Bridging (`bite_enabled`):** Optional diffusing `bite` substrate (or `bite_global_concentration`) gates target recognition by a Hill dose-response curve $g([\text{BiTE}]) = \frac{[\text{BiTE}]^n}{K^n + [\text{BiTE}]^n}$ (with $g(0) = 0$), allowing modeling of bispecific T-cell engagers.

- **Heritable antigen escape:** Via `cell_division_function`, daughter cells inherit both `antigen_level` and `antigen_b_level` with independent per-division downregulation probabilities and steps.

### 2. CAR-T Population (Killing, Exhaustion, Clonal Expansion, Checkpoints & Cytokines)
- **Custom variables:** `exhaustion`, `activation`, `kill_count`, and `effective_attack_rate`.
- **Effector potency** (bounded below by `car_t_kill_rate_floor`):

$$
\text{potency} = \max\big(\text{kill rate floor}, 1.0 - \text{exhaustion}\big)
$$

- **Checkpoint blockade (`checkpoint_enabled`):** Target `pd_l1_level` accelerates CAR-T exhaustion and suppresses engagement potency, blocked by local/global `anti_pd1` via a Hill inhibition term:

$$
\text{effective PD-L1} = \text{PD-L1} \cdot \frac{1}{1 + \big([\text{anti-PD-1}] / K_{\text{IC50}}\big)^n}
$$

- **Cytokine feedback (`cytokine_feedback_enabled`):** Actively attacking CAR-T cells secrete `ifn_gamma` and `il2` into the BioFVM microenvironment. Local `ifn_gamma` induces tumor `pd_l1_level` upregulation (adaptive immune resistance), while local `il2` boosts CAR-T proliferation/persistence.
- **Antigen-driven clonal expansion & IL-2 boost:**

$$
r_{\text{prolif}} = \big(\text{base rate} + \text{activation boost} \cdot \text{activation} + \text{IL-2 boost} \cdot h(\text{IL-2})\big) \cdot (1.0 - \text{exhaustion})
$$

- **Exhaustion-induced CAR-T attrition (`car_t_aicd_rate`):** Heavily exhausted CAR-T cells undergo activation-induced cell death (AICD) via a Hill apoptosis term $r_{\text{AICD}} = r_{\text{max}} \cdot \frac{E^2}{K_{\text{AICD}}^2 + E^2}$, producing realistic multi-day effector contraction.
- **Bolus + exponential clearance PK dosing:** Systemic `anti_pd1`, `bite`, and `anti_tgf_beta` support both square-wave windows (`half_life_min <= 0`) and exact closed-form bolus + exponential half-life clearance with repeat dosing superposition (`*_half_life_min`, `*_dose_interval_min`, `*_dose_start_min`, `*_dose_end_min`), enabling realistic short half-life BiTE regimens vs. long half-life mAb regimens.
- **Solid-tumor TGF-beta TME immune exclusion (`tme_suppression_enabled`):** Tumor cells secrete diffusing `tgf_beta` into BioFVM, suppressing CAR-T migration speed (`tgf_beta_motility_suppression` down to `car_t_tme_speed_floor`), cytotoxic potency, and proliferation via a Hill suppression term (blocked by optional `anti_tgf_beta` therapy).
- **Fractionated CAR-T re-infusion & sequential antigen-switch therapy (`car_t_reinfusion_time_min`, `car_t_reinfusion_count`, `car_t_reinfusion_effector_name`):** Schedules a second wave of fresh effector cells (2D annulus or 3D spherical shell) mid-simulation via `PhysiIO::step_scheduled_reinfusions(current_time)` to rescue AICD-driven relapse or switch to a second antigen target (e.g., `BCMA -> GPRC5D` via `target_antigen_channel = "antigen_b"`) to eradicate antigen-negative escape clones.
- **OpenMP safety:** Lethal damage attribution (`pTarget->phenotype.death.dead == false` check + `pTarget->start_death(...)`) executes atomically inside `#pragma omp critical(physi_io_kill)` so concurrent attackers on different threads never race or double-count kills.

---

## Repository Layout

```text
PhysiIO/
├── README.md                                       # Overview, equations, parameters, and quickstart
├── docs/
│   ├── ARCHITECTURE.md                             # Per-pair registry, OpenMP safety, MultiCellDS alignment
│   ├── PARAMETERS.md                               # Literature provenance & assay calibration guide
│   └── assets/
│       ├── summary.png                             # 4-panel summary figure
│       ├── physiological.png                       # 5-day physiological debulking, AICD & relapse figure
│       ├── phase_diagram.png                       # 2D therapeutic phase diagram (CAR-T dose x anti-PD-1)
│       └── physi_io_demo.gif                       # 2D spatial demo animation (< 1 MB)
├── config/
│   ├── PhysiCell_settings.xml                      # Fast 12-hour Accelerated Verification Regime (10 min saves)
│   ├── PhysiCell_settings_physiological.xml        # 5-day physiological myeloma / CAR-T preset (60 min saves)
│   ├── PhysiCell_settings_3D_spheroid.xml          # 3D tumor-spheroid rim-to-core infiltration preset
│   ├── PhysiCell_settings_bystander.xml            # 3-cell-type multi-pair bystander sparing preset (A+B+ vs A+B-)
│   └── PhysiCell_settings_sequential_switch.xml    # Sequential antigen-switch therapy preset (BCMA -> GPRC5D)
├── custom_modules/
│   ├── physi_io.h                                  # Public C++11 library API (namespace PhysiIO)
│   ├── physi_io.cpp                                # Per-pair immunotherapy mechanics implementation
│   ├── custom.h                                    # Thin PhysiCell project header
│   └── custom.cpp                                  # Thin 2D/3D scene wrapper delegating to PhysiIO
├── scripts/
│   ├── plot_results.py                             # Reproduces docs/assets/summary.png
│   ├── plot_physiological.py                       # Reproduces docs/assets/physiological.png
│   ├── sweep_phase_diagram.py                      # Parallel 2D parameter sweep & phase-diagram heatmap CLI
│   ├── virtual_cohort.py                           # Parallel in silico virtual patient cohort & response-rate CLI
│   └── make_demo_gif.py                            # Reproduces docs/assets/physi_io_demo.gif
├── tests/
│   ├── test_physi_io_unit.cpp                      # Standalone C++11 unit tests for kinetic functions
│   └── verify_physi_io.py                          # Stdlib-only end-to-end verification suite (incl. 4-thread & 3D)
├── .github/workflows/ci.yml                        # GitHub Actions CI (compile, unit tests, verification suite)
├── CITATION.cff                                    # Academic citation metadata (GitHub Cite widget)
├── CONTRIBUTING.md                                 # Contributor & verification guidelines
├── LICENSE                                         # BSD 3-Clause License
├── CHANGELOG.md                                    # Version history (v0.1 -> v1.0)
├── main.cpp                                        # Standard PhysiCell entrypoint (make load compatible)
└── Makefile                                        # Builds custom.o + physi_io.o
```

---

## Quickstart

### 1. Place inside `PhysiCell/user_projects/`
```bash
git clone https://github.com/ToastedBandit/PhysiIO.git /path/to/PhysiCell/user_projects/PhysiIO
```

### 2. Load, Compile, and Run
From the root `PhysiCell/` directory:
```bash
make load PROJ=PhysiIO
make -j4

# Fast 12-hour verification regime (~2 s, 10 min saves):
./project

# Multi-day physiological myeloma / CAR-T preset (5 days, 4 OpenMP threads):
./project ./config/PhysiCell_settings_physiological.xml

# 3D tumor-spheroid rim-to-core infiltration benchmark (4 OpenMP threads):
./project ./config/PhysiCell_settings_3D_spheroid.xml

# 3-cell-type multi-pair bystander sparing showcase (tumor + healthy bystander + CAR-T):
./project ./config/PhysiCell_settings_bystander.xml

# Sequential antigen-switch therapy showcase (Wave 1 BCMA CAR-T -> Wave 2 GPRC5D CAR-T):
./project ./config/PhysiCell_settings_sequential_switch.xml
```

### 3. Run Unit Tests & Verification Suite
```bash
# C++11 unit tests
g++ -std=c++11 -O2 -fopenmp -I. user_projects/PhysiIO/tests/test_physi_io_unit.cpp \
  physi_io.o BioFVM_*.o PhysiCell_*.o pugixml.o -o test_physi_io_unit && ./test_physi_io_unit

# End-to-end simulation verification suite
python3 user_projects/PhysiIO/tests/verify_physi_io.py
```

### 4. Run a Parallel 2D Parameter Sweep & Phase Diagram
Sweep any pair of `<user_parameters>` across parallel CPU workers to map clearance-vs-relapse phase boundaries and optionally export a tidy `.csv`:
```bash
python3 user_projects/PhysiIO/scripts/sweep_phase_diagram.py \
  --x-param anti_pd1_global_concentration --x-values 0.0,0.25,0.5,1.0,2.0,4.0 \
  --y-param number_of_car_t_cells --y-values 10,20,30,45,60 \
  --out-csv phase_sweep.csv
```

![PhysiIO therapeutic phase diagram: final tumor count and CAR-T exhaustion across CAR-T dose and anti-PD-1 concentration](docs/assets/phase_diagram.png)
*2D therapeutic phase diagram (30 runs in ~13 s across 6 workers) against PD-L1-high tumors with AICD enabled: anti-PD-1 shifts intermediate CAR-T doses (20 - 30 cells) across the clearance boundary while preserving effector fitness.*

### 5. Run a Parallel Virtual Patient Cohort Trial (*In Silico* Clinical Trial)
Sample $N$ virtual patients with inter-patient heterogeneity in BCMA, GPRC5D, PD-L1, and antigen escape propensity across 4 paired immunotherapy regimens, reporting Complete Response (CR), Partial Response (PR), Objective Response Rate (ORR), and per-patient tumor burden change:
```bash
python3 user_projects/PhysiIO/scripts/virtual_cohort.py --n-patients 16 --out-csv cohort.csv
```

![PhysiIO virtual patient cohort: objective response rates and per-patient tumor burden change across 4 paired immunotherapy regimens](docs/assets/virtual_cohort.png)
*Paired virtual cohort (N = 16 patients x 4 regimens = 64 runs in ~22 s across 6 workers): PK anti-PD-1 lifts ORR from 56% to 94% by rescuing exhaustion, while sequential BCMA -> GPRC5D switching (94% CR) and Tandem OR-Gate + anti-PD-1 (100% CR) overcome BCMA-negative escape.*

### 6. Clean Up Parent PhysiCell Repo (Optional)
```bash
make reset && make data-cleanup
```

---

## Configuration Presets & Parameters

> [!NOTE]
> **Built-in Presets (all PhysiCell Studio compatible):**
> - [PhysiCell_settings.xml](config/PhysiCell_settings.xml) - **Accelerated 12-Hour Verification Regime** (rapid division rate `0.0012 1/min`, `antigen_mutation_probability = 0.20`, `10 min` saves) tuned for fast testing (~2 s/run).
> - [PhysiCell_settings_physiological.xml](config/PhysiCell_settings_physiological.xml) - **5-Day In Vitro / Aggressive Myeloma Cell-Line Regime** (~41 h *in vitro* myeloma line doubling time, `antigen_mutation_probability = 0.02`, 40-minute cytotoxic synapse, realistic protein/mAb tissue diffusion `1500 - 5000 um^2/min`, `checkpoint_enabled = true`, `cytokine_feedback_enabled = true`, `car_t_aicd_rate = 0.0004`, `60 min` saves).
> - [PhysiCell_settings_3D_spheroid.xml](config/PhysiCell_settings_3D_spheroid.xml) - **3D Tumor-Spheroid Infiltration Benchmark** (outer CAR-T shell infiltrating a 3D tumor sphere).
> - [PhysiCell_settings_bystander.xml](config/PhysiCell_settings_bystander.xml) - **3-Cell-Type Multi-Pair Bystander Sparing Showcase** (`tumor_cell` [A+, B+] + `healthy_bystander` [A+, B-] + `car_t_cell`).
> - [PhysiCell_settings_sequential_switch.xml](config/PhysiCell_settings_sequential_switch.xml) - **Sequential Antigen-Switch Therapy Showcase** (`car_t_cell` targeting Antigen A / BCMA in Wave 1 -> `gprc5d_car_t` targeting Antigen B / GPRC5D in Wave 2 at 6 h).
>
> See [docs/PARAMETERS.md](docs/PARAMETERS.md) for literature citations, biophysical ranges, and which dimensionless parameters are phenomenological calibration targets.

| Parameter | Verification Default | Physiological Preset | Description |
| --- | --- | --- | --- |
| `tumor_antigen_mean` / `std` | `0.55` / `0.30` | `0.65` / `0.25` | Initial Antigen A (e.g., BCMA) distribution |
| `antigen_mutation_probability` | `0.20` | `0.02` | Per-division Antigen A downregulation probability |
| `use_hill_antigen_recognition` | `true` | `true` | Toggle Hill threshold $A^n/(K^n+A^n)$ vs linear $A$ |
| `antigen_hill_half_max` / `coeff` | `0.35` / `3.0` | `0.35` / `3.0` | Hill recognition threshold $K$ and steepness $n$ |
| `dual_target_enabled` | `false` | `false` | Enable dual-target recognition (`OR` or `AND` gate on Antigen A & B) |
| `dual_target_logic` | `or_max` | `or_max` | Logic gate: `or_max`, `or_prob`, `and_min`, or `and_prod` |
| `bite_enabled` | `false` | `false` | Require BiTE drug concentration to bridge effector to target |
| `bite_half_max` / `coeff` | `0.5` / `2.0` | `0.5` / `2.0` | BiTE Hill bridging IC50 and steepness |
| `bite_global_concentration` | `0.0` | `0.0` | Global BiTE floor (combined with local `bite` substrate) |
| `anti_pd1_dose_start_min` / `end_min` | `0.0` / `-1.0` | `0.0` / `-1.0` | Timed anti-PD-1 dosing window (`end < 0` = continuous) |
| `anti_pd1_half_life_min` / `interval_min` | `-1.0` / `-1.0` | `-1.0` / `-1.0` | Anti-PD-1 PK clearance half-life & repeat bolus interval (`<= 0` = square wave / single bolus) |
| `bite_dose_start_min` / `end_min` | `0.0` / `-1.0` | `0.0` / `-1.0` | Timed BiTE dosing window (`end < 0` = continuous) |
| `bite_half_life_min` / `interval_min` | `-1.0` / `-1.0` | `-1.0` / `-1.0` | BiTE PK clearance half-life & repeat bolus interval (`<= 0` = square wave / single bolus) |
| `car_t_aicd_rate` / `half_max` | `0.0` / `0.60` | `0.0004` / `0.60` | Exhaustion-induced CAR-T apoptosis (AICD) rate & half-max |
| `tme_suppression_enabled` | `false` | `false` | Enable tumor TGF-beta motility & potency exclusion |
| `tgf_beta_motility_suppression` / `potency` | `0.85` / `0.70` | `0.85` / `0.70` | Max fractional CAR-T speed and potency suppression |
| `anti_tgf_beta_global_concentration` | `0.0` | `0.0` | Global anti-TGF-beta blockade floor (combined with local substrate) |
| `car_t_reinfusion_time_min` / `count` | `-1.0` / `0` | `-1.0` / `0` | Scheduled second CAR-T wave time (`< 0` = disabled) & cell count |
| `car_t_reinfusion_effector_name` | `""` | `""` | Wave 2 effector type (empty = same effector; e.g., `gprc5d_car_t` for antigen switch) |
| `tumor_antigen_b_mean` / `std` | `0.55` / `0.30` | `0.65` / `0.25` | Initial Antigen B (e.g., GPRC5D) distribution |
| `checkpoint_enabled` | `false` | `true` | Enable tumor PD-L1 penalty & anti-PD-1 blockade |
| `tumor_pd_l1_mean` | `0.20` | `0.25` | Baseline tumor `pd_l1_level` |
| `pd_l1_exhaustion_multiplier` | `3.0` | `2.5` | Extra exhaustion acceleration at PD-L1 = 1 |
| `pd_l1_potency_suppression` | `0.60` | `0.50` | Fractional potency suppression at PD-L1 = 1 |
| `anti_pd1_global_concentration` | `0.0` | `0.0` | Global anti-PD-1 floor (combined with diffusing `anti_pd1`) |
| `cytokine_feedback_enabled` | `false` | `true` | Enable CAR-T `ifn_gamma` / `il2` secretion & feedback |
| `ifn_gamma_pd_l1_upregulation_rate` | `0.004` | `0.001` | Adaptive PD-L1 induction rate by local `ifn_gamma` |
| `il2_proliferation_boost` | `0.002` | `0.0005` | Additional CAR-T proliferation rate at saturating `il2` |
| `car_t_base_attack_rate` | `0.25` | `0.08` | Baseline attack initiation rate (`1/min`) |
| `car_t_base_damage_rate` | `1.0` | `0.25` | Baseline damage rate once engaged (`1/min`) |
| `tumor_damage_kill_threshold` | `5.0` | `10.0` | Cumulative damage required to trigger tumor apoptosis |
| `car_t_kill_rate_floor` | `0.10` | `0.10` | Minimum potency multiplier at `exhaustion = 1.0` |
| `car_t_exhaustion_per_kill` | `0.14` | `0.12` | Exhaustion increment per completed tumor kill |
| `car_t_antigen_expansion_enabled` | `true` | `true` | Enable antigen-triggered CAR-T clonal expansion |
| `car_t_activation_proliferation_boost` | `0.0045` | `0.0009` | Peak activated CAR-T proliferation boost (`1/min`) |

---

## Automated Verification Suite (`tests/verify_physi_io.py` & `tests/test_physi_io_unit.cpp`)

The C++11 unit tests and end-to-end simulation verification suite run automatically in GitHub Actions CI (`seed = 42`, zero third-party Python dependencies):

| Test | Status | v1.0 Metrics |
| --- | --- | --- |
| **1. Antigen escape (1 thread)** | **PASS** | Live tumor: `120 -> 15`; mean `antigen_level`: `0.5218 -> 0.0000` (`delta = -0.5218`) |
| **2. CAR-T exhaustion & clonal expansion** | **PASS** | Kills: `112`; CAR-T count: `40 -> 92` (`2.30x` vs control `42`); exhaustion: `0.0000 -> 0.3136 (mid) -> 0.2511`; `effective_attack_rate`: `-25.1%` |
| **3. Antigen-negative control** | **PASS** | `antigen_level = 0.0000`; live tumor: `120 -> 266`; kills: `0`; exhaustion: `0.0000` |
| **4. OpenMP smoke test (`4 threads`)** | **PASS** | Zero crashes/NaNs/out-of-range states; tumor `120 -> 17`; kills `116`; exhaustion `0.2741` |
| **5. Dual-target OR-gate escape resistance** | **PASS** | Single-target (AgA-low): `203` tumor (`44` kills) vs Tandem OR-gate: `0` tumor (`121` kills) |
| **6. Checkpoint blockade (anti-PD-1) rescue** | **PASS** | Untreated PD-L1-high: `15` tumor, exhaustion `0.9775` vs `+ anti-PD-1`: `0` tumor, exhaustion `0.3176` |
| **7. Cytokine feedback (`IFN-gamma` + `IL-2`)** | **PASS** | Feedback OFF: `pd_l1 = 0.1500`, CAR-T `50` vs Feedback ON: `pd_l1 = 0.3000` (peak `0.3331`), CAR-T `64` |
| **8. AND-gate bystander sparing** | **PASS** | Single-positive (`A=0.9, B=0.0`): `268` tumor (`0` kills) vs Double-positive (`A=0.9, B=0.9`): `0` tumor (`115` kills) |
| **9. BiTE drug-gated bridging** | **PASS** | `BiTE = 0.0`: `293` tumor (`0` kills) vs `BiTE = 2.0`: `0` tumor (`121` kills) |
| **10. 3D tumor-spheroid infiltration (`4 threads`)** | **PASS** | Zero NaNs; `max |z| = 103.8 um`; mean CAR-T radius `98.8 -> 38.4 um`; tumor `100 -> 27` (`95` kills) |
| **11. Multi-pair 3-cell-type bystander sparing** | **PASS** | Single-target: bystander `60 -> 3` (off-tumor toxicity) vs AND-gate: tumor `0`, bystander `60 -> 65` |
| **12. CAR-T AICD attrition & timed BiTE dosing** | **PASS** | AICD contraction: CAR-T `45 -> 4`; delayed BiTE (`start=360`): `0` kills at `t=360`, `207` kills at `t=720` |
| **13. BioFVM diffusing `anti_pd1` substrate** | **PASS** | Spatial `anti_pd1` (`global=0.0`, BioFVM `IC=3.0`) rescues exhaustion & clears PD-L1-high tumor |
| **14. XML & PhysiCell Studio schema check** | **PASS** | All XML presets pass `<user_parameters>`, `<Dirichlet_options>`, `<advanced_chemotaxis>`, and `<custom_data>` alignment checks |
| **15. 3D TGF-beta TME exclusion & rescue** | **PASS** | Untreated: early CAR-T radius `78.3 um`, tumor `70` vs `+ anti-TGF-beta`: radius `34.0 um`, tumor `13` |
| **16. Fractionated CAR-T re-infusion rescue** | **PASS** | Single dose (AICD): tumor `62`, CAR-T `9` vs `+ Wave 2 (+40 at 6 h)`: tumor `0`, CAR-T `28` |
| **17. Sequential antigen-switch (`BCMA -> GPRC5D`)** | **PASS** | Same-antigen Wave 2: `38` escape tumor (`AgA = 0.0097`) vs GPRC5D switch Wave 2: `0` tumor (`32` GPRC5D kills) |
| **18. PK bolus clearance vs repeat BiTE dosing** | **PASS** | Single bolus (`t1/2 = 30m`): `6` tumor (`116` kills) vs repeat bolus (`q60m`): `0` tumor (`120` kills) |

---

## Contributing & Citation
- **Contributing:** See [CONTRIBUTING.md](CONTRIBUTING.md) for code style, OpenMP safety, Studio XML schema requirements, and test commands.
- **Citing PhysiIO:** Use GitHub's **Cite this repository** button or [CITATION.cff](CITATION.cff) to cite `PhysiIO` alongside PhysiCell (Ghaffarizadeh et al., *PLOS Computational Biology*, 2018).

## Development Note
Built with AI coding assistance and verified end-to-end with the included testing suite.

## License
`PhysiIO` is released under the [BSD 3-Clause License](LICENSE), matching PhysiCell's own license.
