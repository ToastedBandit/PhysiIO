#include "./modern_immunotherapy.h"

#include <algorithm>
#include <cmath>
#include <iostream>

namespace ModernImmunotherapy
{

namespace
{

Config g_config;
int g_tumor_def_index = -1;
int g_car_t_def_index = -1;

double clamp_unit( double x )
{
	if( x < 0.0 ) { return 0.0; }
	if( x > 1.0 ) { return 1.0; }
	return x;
}

double clamp_range( double x, double lo, double hi )
{
	if( x < lo ) { return lo; }
	if( x > hi ) { return hi; }
	return x;
}

double get_double_param( const std::string& name, double fallback )
{
	int idx = PhysiCell::parameters.doubles.find_index( name );
	if( idx != -1 )
	{
		return PhysiCell::parameters.doubles( idx );
	}
	return fallback;
}

std::string get_string_param( const std::string& name, const std::string& fallback )
{
	int idx = PhysiCell::parameters.strings.find_index( name );
	if( idx != -1 )
	{
		return PhysiCell::parameters.strings( idx );
	}
	return fallback;
}

void ensure_custom_variable( PhysiCell::Cell_Definition* pCD, const std::string& name, const std::string& units, double default_val )
{
	if( pCD == NULL )
	{ return; }
	if( pCD->custom_data.find_variable_index( name ) == -1 )
	{
		pCD->custom_data.add_variable( name, units, default_val );
	}
}

} // anonymous namespace

Config::Config()
	: tumor_cell_name( "tumor_cell" )
	, car_t_cell_name( "car_t_cell" )
	, tumor_antigen_mean( 0.55 )
	, tumor_antigen_std( 0.30 )
	, tumor_antigen_min( 0.0 )
	, tumor_antigen_max( 1.0 )
	, antigen_mutation_probability( 0.20 )
	, antigen_downregulation_step( 0.25 )
	, car_t_base_attack_rate( 0.25 )
	, car_t_base_damage_rate( 1.0 )
	, tumor_damage_kill_threshold( 5.0 )
	, car_t_kill_rate_floor( 0.10 )
	, car_t_exhaustion_per_kill( 0.25 )
	, car_t_exhaustion_per_attack_min( 0.002 )
	, car_t_exhaustion_decay_rate( 0.0002 )
	, car_t_base_proliferation_rate( 0.0006 )
{
}

Config load_config_from_parameters( void )
{
	Config cfg;
	cfg.tumor_cell_name = get_string_param( "tumor_cell_name", cfg.tumor_cell_name );
	cfg.car_t_cell_name = get_string_param( "car_t_cell_name", cfg.car_t_cell_name );

	cfg.tumor_antigen_mean = get_double_param( "tumor_antigen_mean", cfg.tumor_antigen_mean );
	cfg.tumor_antigen_std = get_double_param( "tumor_antigen_std", cfg.tumor_antigen_std );
	cfg.tumor_antigen_min = clamp_unit( get_double_param( "tumor_antigen_min", cfg.tumor_antigen_min ) );
	cfg.tumor_antigen_max = clamp_unit( get_double_param( "tumor_antigen_max", cfg.tumor_antigen_max ) );
	if( cfg.tumor_antigen_max < cfg.tumor_antigen_min )
	{
		cfg.tumor_antigen_max = cfg.tumor_antigen_min;
	}

	cfg.antigen_mutation_probability = clamp_unit( get_double_param( "antigen_mutation_probability", cfg.antigen_mutation_probability ) );
	cfg.antigen_downregulation_step = clamp_unit( get_double_param( "antigen_downregulation_step", cfg.antigen_downregulation_step ) );

	cfg.car_t_base_attack_rate = std::max( 0.0, get_double_param( "car_t_base_attack_rate", cfg.car_t_base_attack_rate ) );
	cfg.car_t_base_damage_rate = std::max( 0.0, get_double_param( "car_t_base_damage_rate", cfg.car_t_base_damage_rate ) );
	cfg.tumor_damage_kill_threshold = std::max( 1e-6, get_double_param( "tumor_damage_kill_threshold", cfg.tumor_damage_kill_threshold ) );
	cfg.car_t_kill_rate_floor = clamp_unit( get_double_param( "car_t_kill_rate_floor", cfg.car_t_kill_rate_floor ) );
	cfg.car_t_exhaustion_per_kill = std::max( 0.0, get_double_param( "car_t_exhaustion_per_kill", cfg.car_t_exhaustion_per_kill ) );
	cfg.car_t_exhaustion_per_attack_min = std::max( 0.0, get_double_param( "car_t_exhaustion_per_attack_min", cfg.car_t_exhaustion_per_attack_min ) );
	cfg.car_t_exhaustion_decay_rate = std::max( 0.0, get_double_param( "car_t_exhaustion_decay_rate", cfg.car_t_exhaustion_decay_rate ) );
	cfg.car_t_base_proliferation_rate = std::max( 0.0, get_double_param( "car_t_base_proliferation_rate", cfg.car_t_base_proliferation_rate ) );

	return cfg;
}

void configure( const Config& cfg )
{
	g_config = cfg;
}

const Config& get_config( void )
{
	return g_config;
}

double compute_effector_potency( double exhaustion )
{
	double clamped = clamp_unit( exhaustion );
	return std::max( g_config.car_t_kill_rate_floor, 1.0 - clamped );
}

void register_cell_definitions( void )
{
	PhysiCell::Cell_Definition* pTumor = PhysiCell::find_cell_definition( g_config.tumor_cell_name );
	PhysiCell::Cell_Definition* pCarT = PhysiCell::find_cell_definition( g_config.car_t_cell_name );

	if( pTumor == NULL || pCarT == NULL )
	{
		std::cerr << "[ModernImmunotherapy] Error: required cell definitions '"
			<< g_config.tumor_cell_name << "' and '" << g_config.car_t_cell_name
			<< "' must be declared in XML before register_cell_definitions()." << std::endl;
		return;
	}

	g_tumor_def_index = PhysiCell::find_cell_definition_index( g_config.tumor_cell_name );
	g_car_t_def_index = PhysiCell::find_cell_definition_index( g_config.car_t_cell_name );

	// Ensure required custom_data fields exist in consistent order on cell_defaults
	// and all cell definitions so MultiCellDS exports every variable for all cells.
	ensure_custom_variable( &PhysiCell::cell_defaults, "antigen_level", "dimensionless", g_config.tumor_antigen_mean );
	ensure_custom_variable( &PhysiCell::cell_defaults, "exhaustion", "dimensionless", 0.0 );
	ensure_custom_variable( &PhysiCell::cell_defaults, "kill_count", "dimensionless", 0.0 );
	ensure_custom_variable( &PhysiCell::cell_defaults, "effective_attack_rate", "1/min", g_config.car_t_base_attack_rate );

	for( size_t i = 0; i < PhysiCell::cell_definitions_by_index.size(); i++ )
	{
		PhysiCell::Cell_Definition* pCD = PhysiCell::cell_definitions_by_index[i];
		ensure_custom_variable( pCD, "antigen_level", "dimensionless", g_config.tumor_antigen_mean );
		ensure_custom_variable( pCD, "exhaustion", "dimensionless", 0.0 );
		ensure_custom_variable( pCD, "kill_count", "dimensionless", 0.0 );
		ensure_custom_variable( pCD, "effective_attack_rate", "1/min", g_config.car_t_base_attack_rate );
	}

	// Register hooks
	pTumor->functions.update_phenotype = tumor_phenotype_function;
	pTumor->functions.cell_division_function = tumor_division_function;

	pCarT->functions.update_phenotype = car_t_phenotype_function;
	pCarT->functions.custom_cell_rule = car_t_custom_rule;
	pCarT->functions.cell_division_function = car_t_division_function;

	// Sync baseline interaction rates on definitions
	if( g_tumor_def_index >= 0 && g_tumor_def_index < (int) pCarT->phenotype.cell_interactions.attack_rates.size() )
	{
		pCarT->phenotype.cell_interactions.attack_rates[g_tumor_def_index] = g_config.car_t_base_attack_rate;
	}
	pCarT->phenotype.cell_interactions.attack_damage_rate = g_config.car_t_base_damage_rate;
}

void initialize_tumor_cell( PhysiCell::Cell* pCell )
{
	if( pCell == NULL )
	{ return; }

	int idx_antigen = pCell->custom_data.find_variable_index( "antigen_level" );
	if( idx_antigen == -1 )
	{ return; }

	double drawn = g_config.tumor_antigen_mean;
	if( g_config.tumor_antigen_std > 0.0 )
	{
		drawn = PhysiCell::NormalRandom( g_config.tumor_antigen_mean, g_config.tumor_antigen_std );
	}
	double antigen = clamp_range( drawn, g_config.tumor_antigen_min, g_config.tumor_antigen_max );
	pCell->custom_data[idx_antigen] = antigen;

	if( g_car_t_def_index >= 0 && g_car_t_def_index < (int) pCell->phenotype.cell_interactions.immunogenicities.size() )
	{
		pCell->phenotype.cell_interactions.immunogenicities[g_car_t_def_index] = antigen;
	}
}

void initialize_car_t_cell( PhysiCell::Cell* pCell )
{
	if( pCell == NULL )
	{ return; }

	int idx_exh = pCell->custom_data.find_variable_index( "exhaustion" );
	int idx_kills = pCell->custom_data.find_variable_index( "kill_count" );
	int idx_eff = pCell->custom_data.find_variable_index( "effective_attack_rate" );

	if( idx_exh != -1 )
	{ pCell->custom_data[idx_exh] = 0.0; }
	if( idx_kills != -1 )
	{ pCell->custom_data[idx_kills] = 0.0; }

	double potency = compute_effector_potency( 0.0 );
	double eff_attack = g_config.car_t_base_attack_rate * potency;

	if( idx_eff != -1 )
	{ pCell->custom_data[idx_eff] = eff_attack; }

	if( g_tumor_def_index >= 0 && g_tumor_def_index < (int) pCell->phenotype.cell_interactions.attack_rates.size() )
	{
		pCell->phenotype.cell_interactions.attack_rates[g_tumor_def_index] = eff_attack;
	}
	pCell->phenotype.cell_interactions.attack_damage_rate = g_config.car_t_base_damage_rate * potency;
	pCell->phenotype.cycle.data.transition_rate( 0, 0 ) = g_config.car_t_base_proliferation_rate;
}

void tumor_phenotype_function( PhysiCell::Cell* pCell, PhysiCell::Phenotype& phenotype, double dt )
{
	(void) dt;
	if( phenotype.death.dead == true )
	{ return; }

	int idx_antigen = pCell->custom_data.find_variable_index( "antigen_level" );
	if( idx_antigen != -1 )
	{
		double antigen = clamp_unit( pCell->custom_data[idx_antigen] );
		pCell->custom_data[idx_antigen] = antigen;

		if( g_car_t_def_index >= 0 && g_car_t_def_index < (int) phenotype.cell_interactions.immunogenicities.size() )
		{
			phenotype.cell_interactions.immunogenicities[g_car_t_def_index] = antigen;
		}
	}

	// Fallback lethal-damage check in case damage crossed threshold outside an active CAR-T step
	if( phenotype.cell_integrity.damage >= g_config.tumor_damage_kill_threshold )
	{
		int apoptosis_idx = phenotype.death.find_death_model_index( PhysiCell::PhysiCell_constants::apoptosis_death_model );
		if( apoptosis_idx != -1 )
		{
			#pragma omp critical
			{
				if( phenotype.death.dead == false )
				{
					pCell->start_death( apoptosis_idx );
				}
			}
		}
	}
}

void tumor_division_function( PhysiCell::Cell* pParent, PhysiCell::Cell* pDaughter )
{
	if( pParent == NULL || pDaughter == NULL )
	{ return; }

	int idx_parent = pParent->custom_data.find_variable_index( "antigen_level" );
	int idx_daughter = pDaughter->custom_data.find_variable_index( "antigen_level" );
	if( idx_parent == -1 || idx_daughter == -1 )
	{ return; }

	double inherited = clamp_unit( pParent->custom_data[idx_parent] );

	if( PhysiCell::UniformRandom() < g_config.antigen_mutation_probability )
	{
		inherited = clamp_unit( inherited - g_config.antigen_downregulation_step );
	}

	pDaughter->custom_data[idx_daughter] = inherited;
	if( g_car_t_def_index >= 0 && g_car_t_def_index < (int) pDaughter->phenotype.cell_interactions.immunogenicities.size() )
	{
		pDaughter->phenotype.cell_interactions.immunogenicities[g_car_t_def_index] = inherited;
	}
}

void car_t_custom_rule( PhysiCell::Cell* pCell, PhysiCell::Phenotype& phenotype, double dt )
{
	if( phenotype.death.dead == true )
	{ return; }

	int idx_exh = pCell->custom_data.find_variable_index( "exhaustion" );
	int idx_kills = pCell->custom_data.find_variable_index( "kill_count" );
	int idx_eff = pCell->custom_data.find_variable_index( "effective_attack_rate" );
	if( idx_exh == -1 )
	{ return; }

	double exhaustion = clamp_unit( pCell->custom_data[idx_exh] );
	PhysiCell::Cell* pTarget = phenotype.cell_interactions.pAttackTarget;

	if( pTarget != NULL )
	{
		// Scale active damage rate by both target antigen_level and effector potency
		double target_antigen = 1.0;
		int idx_antigen = pTarget->custom_data.find_variable_index( "antigen_level" );
		if( idx_antigen != -1 )
		{
			target_antigen = clamp_unit( pTarget->custom_data[idx_antigen] );
		}

		double potency = compute_effector_potency( exhaustion );
		phenotype.cell_interactions.attack_damage_rate = g_config.car_t_base_damage_rate * target_antigen * potency;

		// Sustained-attack exhaustion
		exhaustion = clamp_unit( exhaustion + g_config.car_t_exhaustion_per_attack_min * dt );

		// Check whether target has accumulated lethal damage; credit kill to this CAR-T cell
		if( pTarget->phenotype.death.dead == false &&
		    pTarget->phenotype.cell_integrity.damage >= g_config.tumor_damage_kill_threshold )
		{
			int apoptosis_idx = pTarget->phenotype.death.find_death_model_index( PhysiCell::PhysiCell_constants::apoptosis_death_model );
			if( apoptosis_idx != -1 )
			{
				bool credited_kill = false;
				#pragma omp critical
				{
					if( pTarget->phenotype.death.dead == false )
					{
						pTarget->start_death( apoptosis_idx );
						credited_kill = true;
					}
				}
				if( credited_kill )
				{
					if( idx_kills != -1 )
					{
						pCell->custom_data[idx_kills] += 1.0;
					}
					exhaustion = clamp_unit( exhaustion + g_config.car_t_exhaustion_per_kill );
				}
			}
		}
	}
	else
	{
		// Gradual exhaustion recovery when not engaged
		exhaustion = clamp_unit( exhaustion - g_config.car_t_exhaustion_decay_rate * dt );
	}

	pCell->custom_data[idx_exh] = exhaustion;

	double potency = compute_effector_potency( exhaustion );
	double eff_attack = g_config.car_t_base_attack_rate * potency;

	if( g_tumor_def_index >= 0 && g_tumor_def_index < (int) phenotype.cell_interactions.attack_rates.size() )
	{
		phenotype.cell_interactions.attack_rates[g_tumor_def_index] = eff_attack;
	}
	if( idx_eff != -1 )
	{
		pCell->custom_data[idx_eff] = eff_attack;
	}
}

void car_t_phenotype_function( PhysiCell::Cell* pCell, PhysiCell::Phenotype& phenotype, double dt )
{
	(void) dt;
	if( phenotype.death.dead == true )
	{ return; }

	int idx_exh = pCell->custom_data.find_variable_index( "exhaustion" );
	if( idx_exh == -1 )
	{ return; }

	double exhaustion = clamp_unit( pCell->custom_data[idx_exh] );
	double prolif_scale = std::max( 0.0, 1.0 - exhaustion );
	phenotype.cycle.data.transition_rate( 0, 0 ) = g_config.car_t_base_proliferation_rate * prolif_scale;
}

void car_t_division_function( PhysiCell::Cell* pParent, PhysiCell::Cell* pDaughter )
{
	(void) pParent;
	if( pDaughter == NULL )
	{ return; }

	// Daughter inherits exhaustion state, but starts its own kill tally at 0
	int idx_kills = pDaughter->custom_data.find_variable_index( "kill_count" );
	if( idx_kills != -1 )
	{
		pDaughter->custom_data[idx_kills] = 0.0;
	}
}

std::vector<std::string> coloring_function( PhysiCell::Cell* pCell )
{
	std::vector<std::string> out = PhysiCell::paint_by_number_cell_coloring( pCell );
	if( pCell->phenotype.death.dead == true )
	{
		return out;
	}

	if( pCell->type_name == g_config.tumor_cell_name )
	{
		int idx = pCell->custom_data.find_variable_index( "antigen_level" );
		double antigen = (idx != -1) ? clamp_unit( pCell->custom_data[idx] ) : 0.5;
		int r = (int) std::round( 255.0 * (1.0 - antigen) );
		int b = (int) std::round( 255.0 * antigen );
		std::string color = "rgb(" + std::to_string( r ) + ",60," + std::to_string( b ) + ")";
		out[0] = color;
		out[2] = color;
		return out;
	}

	if( pCell->type_name == g_config.car_t_cell_name )
	{
		int idx = pCell->custom_data.find_variable_index( "exhaustion" );
		double exh = (idx != -1) ? clamp_unit( pCell->custom_data[idx] ) : 0.0;
		int g = (int) std::round( 220.0 * (1.0 - exh) );
		int r = (int) std::round( 180.0 * exh + 40.0 );
		std::string color = "rgb(" + std::to_string( r ) + "," + std::to_string( g ) + ",40)";
		out[0] = color;
		out[2] = color;
		return out;
	}

	return out;
}

} // namespace ModernImmunotherapy
