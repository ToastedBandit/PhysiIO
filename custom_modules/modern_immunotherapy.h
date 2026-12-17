#ifndef PHYSICELL_MODERN_IMMUNOTHERAPY_H
#define PHYSICELL_MODERN_IMMUNOTHERAPY_H

#include "../core/PhysiCell.h"
#include "../modules/PhysiCell_standard_modules.h"

#include <string>
#include <vector>

namespace ModernImmunotherapy
{

struct Config
{
	// Cell definition names (decoupled from any hardcoded project names)
	std::string tumor_cell_name;
	std::string car_t_cell_name;

	// Initial tumor antigen distribution (clamped normal)
	double tumor_antigen_mean;
	double tumor_antigen_std;
	double tumor_antigen_min;
	double tumor_antigen_max;

	// Antigen escape on tumor cell division
	double antigen_mutation_probability;
	double antigen_downregulation_step;

	// Antigen recognition curve (linear or Hill threshold) applied once at attack initiation
	bool use_hill_antigen_recognition;
	double antigen_hill_half_max;
	double antigen_hill_coefficient;

	// CAR-T attack and exhaustion kinetics
	double car_t_base_attack_rate;
	double car_t_base_damage_rate;
	double tumor_damage_kill_threshold;
	double car_t_kill_rate_floor;
	double car_t_exhaustion_per_kill;
	double car_t_exhaustion_per_attack_min;
	double car_t_exhaustion_decay_rate;

	// CAR-T proliferation and antigen-driven expansion
	double car_t_base_proliferation_rate;
	bool car_t_antigen_expansion_enabled;
	double car_t_activation_proliferation_boost;
	double car_t_activation_per_kill;
	double car_t_activation_per_attack_min;
	double car_t_activation_decay_rate;

	Config();
};

// Load configuration from PhysiCell's XML <user_parameters>, falling back to defaults.
Config load_config_from_parameters( void );

// Set or inspect the active module configuration.
void configure( const Config& cfg );
const Config& get_config( void );

// Register ModernImmunotherapy hooks onto the configured tumor and CAR-T cell definitions.
// Call after initialize_cell_definitions_from_pugixml() and build_cell_definitions_maps().
void register_cell_definitions( void );
void register_cell_definitions( const std::string& tumor_name, const std::string& car_t_name );
void register_cell_definitions( int tumor_def_index, int car_t_def_index );

// Initialize per-cell custom variables and synced interaction parameters.
void initialize_tumor_cell( PhysiCell::Cell* pCell );
void initialize_car_t_cell( PhysiCell::Cell* pCell );

// Pure kinetic helpers
double compute_antigen_recognition( double antigen_level );
double compute_effector_potency( double exhaustion );

// PhysiCell cell hooks
void tumor_phenotype_function( PhysiCell::Cell* pCell, PhysiCell::Phenotype& phenotype, double dt );
void tumor_division_function( PhysiCell::Cell* pParent, PhysiCell::Cell* pDaughter );

void car_t_phenotype_function( PhysiCell::Cell* pCell, PhysiCell::Phenotype& phenotype, double dt );
void car_t_custom_rule( PhysiCell::Cell* pCell, PhysiCell::Phenotype& phenotype, double dt );
void car_t_division_function( PhysiCell::Cell* pParent, PhysiCell::Cell* pDaughter );

// Diagnostic coloring: tumor cells colored by antigen_level, CAR-T cells by exhaustion.
std::vector<std::string> coloring_function( PhysiCell::Cell* pCell );

} // namespace ModernImmunotherapy

#endif // PHYSICELL_MODERN_IMMUNOTHERAPY_H
