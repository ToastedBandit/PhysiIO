# Parameter Provenance & Calibration Guide (`PhysiIO`)

This document explicitly separates `PhysiIO`'s default parameters into three provenance tiers:
1. **Literature-grounded biophysical parameters** (order-of-magnitude match to experimental data)
2. **Preset-specific timescale choices** (12-hour verification vs. 5-day *in vitro* cell-line regime)
3. **Phenomenological / normalized parameters** (dimensionless `[0, 1]` scales that should be calibrated to a specific experimental assay before making quantitative predictions)

---

## 1. Literature-Grounded Biophysical Parameters (`PhysiCell_settings_physiological.xml`)

| Parameter | Physiological Default | Literature Range | Source / Rationale |
| --- | --- | --- | --- |
| `car_t_cell` migration speed | `1.5 micron/min` | `2 - 12 micron/min` (lower in dense 3D stroma/marrow) | Intravital T-cell microscopy; PhysiCell `cancer-immune-3D` (Ghaffarizadeh et al., *PLoS Comput. Biol.* 2018) |
| Cytotoxic synapse / kill time (`threshold / damage_rate`) | `~40 min` (`10.0 / 0.25`) | `10 min - 2 h` per target | Live-cell CAR-T serial killing microscopy (Davenport et al., *Cancer Immunol. Res.* 2015) and TIMING nanowell assays |
| Serial kills before exhaustion (`1 / car_t_exhaustion_per_kill`) | `~8 kills` (`0.12 / kill`) | `2 - 6+` sequential kills *in vitro* | Single-cell CAR-T serial killing assays |
| Activated CAR-T doubling time (`car_t_activation_proliferation_boost`) | `~12.8 h` (`0.0009 1/min`) | `6 - 16 h` at peak clonal expansion | Effector T-cell proliferation kinetics |
| Tumor & CAR-T cell volumes | `2494 um^3` / `1200 um^3` | Cancer `15 - 18 um` dia; T cell `12 - 14 um` dia | Standard PhysiCell mammalian cell biophysics |
| Hill antigen recognition threshold (`n`, `K`) | `n = 3.0`, `K = 0.35` (normalized) | Switch-like threshold (`~10^3 - 10^4` molecules/cell) | Majzner et al., *Cancer Discovery* 2020 (CAR-T antigen-density threshold tuning) |
| `il2` diffusion coefficient | `5000 um^2/min` (`~83 um^2/s`) | `3000 - 6000 um^2/min` | ~15 kDa cytokine diffusion in interstitial tissue |
| `ifn_gamma` diffusion coefficient | `4500 um^2/min` (`~75 um^2/s`) | `2000 - 5000 um^2/min` | ~17 - 34 kDa homodimer cytokine diffusion in tissue |
| `tgf_beta` diffusion coefficient | `3500 um^2/min` (`~58 um^2/s`) | `2000 - 4500 um^2/min` | ~25 kDa dimer diffusion in extracellular matrix |
| `anti_pd1` diffusion coefficient | `1500 um^2/min` (`~25 um^2/s`) | `600 - 2000 um^2/min` | ~150 kDa IgG monoclonal antibody diffusion in solid tumor tissue |
| BiTE systemic PK half-life (`bite_half_life_min`) | `-1` (disabled by default) | `~120 min` (`~2 h`, canonical BiTE e.g. blinatumomab) | Short serum half-life of non-Fc bispecific T-cell engagers (continuous infusion or frequent dosing) |
| Anti-PD-1 / Anti-TGF-beta mAb PK half-life (`*_half_life_min`) | `-1` (disabled by default) | `~20,000 - 38,000 min` (`~14 - 27 days`) | Clinical IgG4/IgG1 mAb terminal clearance (e.g., pembrolizumab, nivolumab, fresolimumab) |

---

## 2. Preset Timescale Distinctions

- **`config/PhysiCell_settings.xml` (12-Hour Accelerated Verification Regime):**
  - Intentionally accelerated (`tumor` doubling time ~9.6 h at `0.0012 1/min`, `antigen_mutation_probability = 0.20` representing rapid transcriptional downregulation / trogocytosis, high cytokine diffusivity) so automated testing completes rapidly (~2 s/run) while exercising every code path.
  - **Do not** interpret 12-hour verification outputs as clinical timescales.
- **`config/PhysiCell_settings_physiological.xml` (5-Day *In Vitro* / Aggressive Myeloma Cell-Line Regime):**
  - Uses a ~41 h tumor doubling time (`0.00028 1/min`), matching fast *in vitro* myeloma cell lines (e.g., RPMI-8226, MM.1S: ~24 - 48 h) rather than indolent *in vivo* patient myeloma (which often doubles over weeks to months).
  - Uses realistic protein/antibody tissue diffusion coefficients (`1500 - 5000 um^2/min`), 40-minute cytotoxic synapses, `checkpoint_enabled = true`, `cytokine_feedback_enabled = true`, and `car_t_aicd_rate = 0.0004 1/min`.

---

## 3. Phenomenological / Normalized Parameters (Assay Calibration Targets)

The following parameters operate on normalized `[0, 1]` internal states or relative drug units (analogous to predator-prey CAR-T ODE models such as CARRGO, Sahoo et al., *J. R. Soc. Interface* 2020). They capture qualitative dose-response shapes but should be fit to experimental data for quantitative predictions:

| Parameter Group | Parameters | Suggested Calibration Assay |
| --- | --- | --- |
| **Surface antigen density** | `tumor_antigen_mean/std`, `antigen_hill_half_max`, `antigen_hill_coefficient` | Flow cytometry MFI + CAR-T cytotoxicity titration across antigen-density clones |
| **Antigen downregulation** | `antigen_mutation_probability`, `antigen_downregulation_step` | Longitudinal flow cytometry / scRNA-seq of relapsed tumor cells |
| **PD-1/PD-L1 & anti-PD-1** | `pd_l1_exhaustion_multiplier`, `pd_l1_potency_suppression`, `anti_pd1_half_max` | Co-culture killing assays +/- anti-PD-1 dose titration |
| **BiTE bridging** | `bite_half_max`, `bite_hill_coefficient` | Bispecific antibody EC50 lysis curves |
| **TGF-beta TME exclusion** | `tgf_beta_half_max`, `tgf_beta_motility_suppression`, `tgf_beta_potency_suppression` | 3D spheroid infiltration microscopy +/- exogenous TGF-beta / galunisertib |
| **CAR-T AICD attrition** | `car_t_aicd_rate`, `car_t_aicd_half_max` | Repeat-challenge CAR-T persistence & viability curves |
| **Sequential switch / re-infusion** | `car_t_reinfusion_time_min`, `car_t_reinfusion_count`, `car_t_reinfusion_effector_name` | Clinical relapse kinetics and multi-antigen salvage trials (e.g., BCMA -> GPRC5D in multiple myeloma) |
