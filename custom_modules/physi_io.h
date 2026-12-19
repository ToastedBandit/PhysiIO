#ifndef PHYSICELL_PHYSI_IO_H
#define PHYSICELL_PHYSI_IO_H

#include "../core/PhysiCell.h"
#include "../modules/PhysiCell_standard_modules.h"

#include <string>
#include <vector>

namespace PhysiIO
{

struct PairConfig
{
	// Cell definition names for this (target, effector) interaction pair
	std::string target_cell_name;
	std::string effector_cell_name;

	// Primary antigen (Antigen A) heterogeneity, escape, and recognition
	std::string target_antigen_channel; // "antigen_a" (default) or "antigen_b" when dual_target_enabled == false
	double tumor_antigen_mean;
	double tumor_antigen_std;
	double tumor_antigen_min;
	double tumor_antigen_max;
	double antigen_mutation_probability;
	double antigen_downregulation_step;
	bool use_hill_antigen_recognition;
	double antigen_hill_half_max;
	double antigen_hill_coefficient;

	// v0.2/v0.3: Dual-target / tandem CAR-T (Antigen B + OR/AND-gate logic)
	bool dual_target_enabled;
	std::string dual_target_logic; // "or_max", "or_prob", "and_min", "and_prod"
	double tumor_antigen_b_mean;
	double tumor_antigen_b_std;
	double tumor_antigen_b_min;
	double tumor_antigen_b_max;
	double antigen_b_mutation_probability;
	double antigen_b_downregulation_step;
	double antigen_b_hill_half_max;
	double antigen_b_hill_coefficient;

	// v0.2: Checkpoint blockade (PD-1 / PD-L1 axis + anti-PD-1)
	bool checkpoint_enabled;
	double tumor_pd_l1_mean;
	double tumor_pd_l1_std;
	double tumor_pd_l1_min;
	double tumor_pd_l1_max;
	double pd_l1_exhaustion_multiplier;
	double pd_l1_potency_suppression;
	std::string anti_pd1_substrate_name;
	double anti_pd1_half_max;
	double anti_pd1_hill_coefficient;
	double anti_pd1_global_concentration;
	double anti_pd1_dose_start_min;
	double anti_pd1_dose_end_min; // < 0 means continuous
	double anti_pd1_half_life_min; // <= 0 means constant square-wave window
	double anti_pd1_dose_interval_min; // <= 0 means single bolus when half_life > 0

	// v0.2: Cytokine feedback (IFN-gamma adaptive PD-L1 + IL-2 proliferation boost)
	bool cytokine_feedback_enabled;
	std::string ifn_gamma_substrate_name;
	std::string il2_substrate_name;
	double car_t_ifn_gamma_secretion_rate;
	double car_t_il2_secretion_rate;
	double ifn_gamma_pd_l1_upregulation_rate;
	double ifn_gamma_half_max;
	double pd_l1_decay_rate;
	double il2_proliferation_boost;
	double il2_half_max;

	// v0.3: Bispecific T-cell Engager (BiTE) drug-gated bridging
	bool bite_enabled;
	std::string bite_substrate_name;
	double bite_half_max;
	double bite_hill_coefficient;
	double bite_global_concentration;
	double bite_dose_start_min;
	double bite_dose_end_min; // < 0 means continuous
	double bite_half_life_min; // <= 0 means constant square-wave window
	double bite_dose_interval_min; // <= 0 means single bolus when half_life > 0

	// v0.4: Exhaustion-induced CAR-T attrition (AICD)
	double car_t_aicd_rate;
	double car_t_aicd_half_max;

	// v0.5: Solid-tumor TME suppression (TGF-beta immune exclusion + anti-TGF-beta blockade)
	bool tme_suppression_enabled;
	std::string tgf_beta_substrate_name;
	std::string anti_tgf_beta_substrate_name;
	double tumor_tgf_beta_secretion_rate;
	double tgf_beta_half_max;
	double tgf_beta_hill_coefficient;
	double tgf_beta_motility_suppression;
	double tgf_beta_potency_suppression;
	double car_t_tme_speed_floor;
	double anti_tgf_beta_half_max;
	double anti_tgf_beta_hill_coefficient;
	double anti_tgf_beta_global_concentration;
	double anti_tgf_beta_dose_start_min;
	double anti_tgf_beta_dose_end_min; // < 0 means continuous
	double anti_tgf_beta_half_life_min; // <= 0 means constant square-wave window
	double anti_tgf_beta_dose_interval_min; // <= 0 means single bolus when half_life > 0

	// v0.6/v0.8: Fractionated / sequential antigen-switch CAR-T re-infusion wave
	double car_t_reinfusion_time_min; // < 0 means disabled
	int car_t_reinfusion_count;
	double car_t_reinfusion_inner_radius;
	double car_t_reinfusion_outer_radius;
	std::string car_t_reinfusion_effector_name; // empty -> same effector; or another registered effector (e.g. "gprc5d_car_t")

	// CAR-T attack and exhaustion kinetics
	double car_t_base_attack_rate;
	double car_t_base_damage_rate;
	double tumor_damage_kill_threshold;
	double car_t_kill_rate_floor;
	double car_t_exhaustion_per_kill;
	double car_t_exhaustion_per_attack_min;
	double car_t_exhaustion_decay_rate;

	// CAR-T proliferation and antigen-driven clonal expansion
	double car_t_base_proliferation_rate;
	bool car_t_antigen_expansion_enabled;
	double car_t_activation_proliferation_boost;
	double car_t_activation_per_kill;
	double car_t_activation_per_attack_min;
	double car_t_activation_decay_rate;

	PairConfig();
};

// Backwards-compatible alias
typedef PairConfig Config;

// Load a PairConfig from PhysiCell's XML <user_parameters>, falling back to defaults.
PairConfig load_config_from_parameters( void );

// Per-pair registration API (supports multiple distinct target/effector pairs in one simulation).
// Call after initialize_cell_definitions_from_pugixml() and build_cell_definitions_maps().
void clear_pairs( void );
bool register_pair( const PairConfig& cfg );
bool register_pair( const std::string& target_name, const std::string& effector_name, const PairConfig& cfg );
bool register_pair( int target_def_index, int effector_def_index, const PairConfig& cfg );
const PairConfig* find_pair_config( int target_type_id, int effector_type_id );
size_t pair_count( void );

// Convenience single-pair wrappers (configure + register_cell_definitions)
void configure( const PairConfig& cfg );
const PairConfig& get_config( void );
void register_cell_definitions( void );
void register_cell_definitions( const std::string& target_name, const std::string& effector_name );
void register_cell_definitions( int target_def_index, int effector_def_index );

// Per-cell initialization (automatically resolves the bound PairConfig from pCell->type)
void initialize_target_cell( PhysiCell::Cell* pCell );
void initialize_effector_cell( PhysiCell::Cell* pCell );

// Backwards-compatible aliases
void initialize_tumor_cell( PhysiCell::Cell* pCell );
void initialize_car_t_cell( PhysiCell::Cell* pCell );

// v0.6: Fractionated / repeat effector wave infusion (2D annulus or 3D spherical shell)
int infuse_effector_wave( const std::string& effector_name, int count, double inner_radius, double outer_radius );
int step_scheduled_reinfusions( double current_time );

// Pure kinetic helpers
double compute_hill_recognition( double antigen_level, double half_max, double hill_n, bool use_hill );
double compute_target_recognition( const PairConfig& cfg, double antigen_a, double antigen_b );
double compute_bite_bridging( const PairConfig& cfg, double bite_conc );
double compute_effector_potency( const PairConfig& cfg, double exhaustion );
double compute_effective_pd_l1( const PairConfig& cfg, double pd_l1_level, double anti_pd1_conc );
double compute_aicd_rate( const PairConfig& cfg, double exhaustion );
bool is_in_dose_window( double current_time, double start_min, double end_min );
double compute_pk_concentration( double current_time, double dose_conc, double start_min, double end_min,
	double half_life_min, double interval_min );
double compute_tme_suppression( const PairConfig& cfg, double tgf_beta_conc, double anti_tgf_beta_conc );

// PhysiCell cell hooks
void target_phenotype_function( PhysiCell::Cell* pCell, PhysiCell::Phenotype& phenotype, double dt );
void target_division_function( PhysiCell::Cell* pParent, PhysiCell::Cell* pDaughter );

void effector_phenotype_function( PhysiCell::Cell* pCell, PhysiCell::Phenotype& phenotype, double dt );
void effector_custom_rule( PhysiCell::Cell* pCell, PhysiCell::Phenotype& phenotype, double dt );
void effector_division_function( PhysiCell::Cell* pParent, PhysiCell::Cell* pDaughter );

// Diagnostic coloring: targets colored by antigen_level, effectors by exhaustion.
std::vector<std::string> coloring_function( PhysiCell::Cell* pCell );

} // namespace PhysiIO

#endif // PHYSICELL_PHYSI_IO_H
