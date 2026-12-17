# PhysiIO (`v0.2.1`)

A reusable, library-first **immuno-oncology module** for [PhysiCell](https://github.com/MathCancer/PhysiCell) - modeled after the `PhysiBoSS` / `PhysiMeSS` / `PhysiPKPD` addon convention - implementing **CAR-T functional exhaustion**, **antigen-driven clonal expansion**, **tumor antigen escape**, **dual-target (`OR`-gate) tandem CAR-T**, **PD-1/PD-L1 checkpoint blockade**, and **`IFN-gamma` / `IL-2` cytokine feedback**.

Built with **zero core-engine edits** (`core/`, `BioFVM/`, and the root `Makefile` remain untouched) and architected around **per-pair `(target, effector)` binding** under `namespace PhysiIO` so a single simulation can register multiple distinct effector/target pairs or promote cleanly into `PhysiCell/addons/PhysiIO/`.

![PhysiIO v0.2 summary: antigen escape, CAR-T clonal expansion, dual-target escape resistance, and anti-PD-1 checkpoint rescue](docs/assets/v0.2_summary.png)
*Left: CAR-T clears high-antigen tumor cells while antigen-low escape clones survive (blue vs. gray control; red = mean antigen). Center: Antigen engagement drives a 2.3x CAR-T clonal expansion wave (purple vs. flat gray control) alongside progressive exhaustion (orange). Right: v0.2 tandem OR-gate CAR-T clears Antigen-A-low escape tumors (translucent teal vs. dashed slate), and anti-PD-1 rescues exhaustion and tumor clearance against PD-L1-high tumors (dashed green with open diamonds vs. dashed magenta).*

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

## Biological Scope (`v0.2`)

All v0.2 modules are controlled by clean boolean toggles in `<user_parameters>`, so single-antigen behavior works out of the box.

### 1. Tumor Population (Antigen Heterogeneity, Threshold Recognition & Escape)
- **Custom variables:** `antigen_level` (Antigen A), `antigen_b_level` (Antigen B), and `pd_l1_level` $\in [0.0, 1.0]$.
- **Single-scaled Hill-function recognition:** Applied **once** at the attack-initiation gate via PhysiCell's native `immunogenicities[effector]` (preventing unintended $A^2$ double-scaling):

$$
f(A) = \frac{A^n}{K^n + A^n} \quad (\text{with } f(0) = 0)
$$

- **Dual-Target / Tandem CAR-T (`dual_target_enabled`):** Combines Antigen A and Antigen B via an `OR` gate (`or_max` or `or_prob`), so tumor cells must downregulate *both* antigens independently on division to escape:

$$
f_{\text{OR}}(A, B) = \max\big(f(A), f(B)\big) \quad \text{or} \quad 1 - \big(1 - f(A)\big)\big(1 - f(B)\big)
$$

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

- **OpenMP safety:** Lethal damage attribution (`pTarget->phenotype.death.dead == false` check + `pTarget->start_death(...)`) executes atomically inside `#pragma omp critical(physi_io_kill)` so concurrent attackers on different threads never race or double-count kills.

---

## Repository Layout

```text
PhysiIO/
├── README.md                                       # Overview, equations, parameters, and quickstart
├── docs/
│   ├── ARCHITECTURE.md                             # Per-pair registry, OpenMP safety, MultiCellDS alignment
│   └── assets/
│       ├── v0.2_summary.png                        # 3-panel v0.2 summary figure
│       └── physi_io_demo.gif                       # 2D spatial demo animation (< 500 KB)
├── config/
│   ├── PhysiCell_settings.xml                      # Fast 12-hour Accelerated Verification Regime (CI/tests)
│   └── PhysiCell_settings_physiological.xml        # 5-day physiological myeloma / CAR-T preset
├── custom_modules/
│   ├── physi_io.h                                  # Public C++11 library API (namespace PhysiIO)
│   ├── physi_io.cpp                                # Per-pair immunotherapy mechanics implementation
│   ├── custom.h                                    # Thin PhysiCell project header
│   └── custom.cpp                                  # Thin scene wrapper delegating to PhysiIO
├── scripts/
│   ├── plot_results.py                             # Reproduces docs/assets/v0.2_summary.png
│   └── make_demo_gif.py                            # Reproduces docs/assets/physi_io_demo.gif
├── tests/
│   └── verify_physi_io.py                          # Stdlib-only 7-test verification suite (incl. 4-thread OpenMP)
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

# Fast 12-hour verification regime (~1.5 s):
./project

# Multi-day physiological myeloma / CAR-T preset (5 days, 4 OpenMP threads):
./project ./config/PhysiCell_settings_physiological.xml
```

### 3. Run the 7-Test Verification Suite & Regenerate Visuals
```bash
python3 user_projects/PhysiIO/tests/verify_physi_io.py
python3 user_projects/PhysiIO/scripts/plot_results.py
python3 user_projects/PhysiIO/scripts/make_demo_gif.py
```

### 4. Clean Up Parent PhysiCell Repo (Optional)
```bash
make reset && make data-cleanup
```

---

## Configuration Presets & Parameters

> [!NOTE]
> **Two Built-in Regimes:**
> - [PhysiCell_settings.xml](config/PhysiCell_settings.xml) is an **Accelerated 12-Hour Verification Regime** (rapid division rate `0.0012 1/min`, `antigen_mutation_probability = 0.20`, representing rapid transcriptional downregulation / trogocytosis) tuned for fast CI verification (~1.5 s/run).
> - [PhysiCell_settings_physiological.xml](config/PhysiCell_settings_physiological.xml) provides a **5-Day Physiological Myeloma / CAR-T Regime** (~41 h tumor doubling time, `antigen_mutation_probability = 0.02`, 40-minute cytotoxic synapse, `checkpoint_enabled = true`, `cytokine_feedback_enabled = true`).

| Parameter | Verification Default | Physiological Preset | Description |
| --- | --- | --- | --- |
| `tumor_antigen_mean` / `std` | `0.55` / `0.30` | `0.65` / `0.25` | Initial Antigen A (e.g., BCMA) distribution |
| `antigen_mutation_probability` | `0.20` | `0.02` | Per-division Antigen A downregulation probability |
| `use_hill_antigen_recognition` | `true` | `true` | Toggle Hill threshold $A^n/(K^n+A^n)$ vs linear $A$ |
| `antigen_hill_half_max` / `coeff` | `0.35` / `3.0` | `0.35` / `3.0` | Hill recognition threshold $K$ and steepness $n$ |
| `dual_target_enabled` | `false` | `false` | Enable tandem CAR-T (`OR` gate on Antigen A & B) |
| `dual_target_logic` | `or_max` | `or_max` | Tandem gate: `or_max` or `or_prob` |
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

## Automated Verification Suite (`tests/verify_physi_io.py`)

All 7 tests run deterministically (`seed = 42`) with zero third-party Python dependencies:

| Test | Status | v0.2.1 Metrics |
| --- | --- | --- |
| **1. Antigen escape (1 thread)** | **PASS** | Live tumor: `120 -> 15`; mean `antigen_level`: `0.5218 -> 0.0000` (`delta = -0.5218`) |
| **2. CAR-T exhaustion & clonal expansion** | **PASS** | Kills: `112`; CAR-T count: `40 -> 92` (`2.30x` vs control `42`); exhaustion: `0.0000 -> 0.3136 (mid) -> 0.2511`; `effective_attack_rate`: `-25.1%` |
| **3. Antigen-negative control** | **PASS** | `antigen_level = 0.0000`; live tumor: `120 -> 266`; kills: `0`; exhaustion: `0.0000` |
| **4. OpenMP smoke test (`4 threads`)** | **PASS** | Zero crashes/NaNs/out-of-range states; tumor `120 -> 20`; kills `111`; exhaustion `0.2547` |
| **5. Dual-target OR-gate escape resistance** | **PASS** | Single-target (AgA-low): `203` tumor (`44` kills) vs Tandem OR-gate: `0` tumor (`121` kills) |
| **6. Checkpoint blockade (anti-PD-1) rescue** | **PASS** | Untreated PD-L1-high: `15` tumor, exhaustion `0.9775` vs `+ anti-PD-1`: `0` tumor, exhaustion `0.3176` |
| **7. Cytokine feedback (`IFN-gamma` + `IL-2`)** | **PASS** | Feedback OFF: `pd_l1 = 0.1500`, CAR-T `50` vs Feedback ON: `pd_l1 = 0.3000` (peak `0.3331`), CAR-T `64` |

---

## Roadmap
- **v0.3:** 3D tumor-spheroid infiltration benchmarks, C++ unit tests, and API refinements from community feedback.
- **v1.0:** Stable public API and formal promotion into `PhysiCell/addons/PhysiIO/` with CMake/Makefile integration.

## Development Note
Built with AI coding assistance and verified end-to-end with the included 7-test simulation suite.

## License
`PhysiIO` is released under the [BSD 3-Clause License](LICENSE), matching PhysiCell's own license.
