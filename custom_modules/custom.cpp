#include "./custom.h"

#include <cmath>

void create_cell_types( void )
{
	if( parameters.ints.find_index( "random_seed" ) != -1 )
	{
		SeedRandom( parameters.ints( "random_seed" ) );
	}

	initialize_default_cell_definition();
	cell_defaults.phenotype.secretion.sync_to_microenvironment( &microenvironment );

	cell_defaults.functions.volume_update_function = standard_volume_update_function;
	cell_defaults.functions.update_velocity = standard_update_cell_velocity;
	cell_defaults.functions.update_migration_bias = NULL;
	cell_defaults.functions.update_phenotype = NULL;
	cell_defaults.functions.custom_cell_rule = NULL;
	cell_defaults.functions.contact_function = NULL;
	cell_defaults.functions.cell_division_function = NULL;
	cell_defaults.functions.add_cell_basement_membrane_interactions = NULL;
	cell_defaults.functions.calculate_distance_to_membrane = NULL;

	initialize_cell_definitions_from_pugixml();
	build_cell_definitions_maps();
	setup_signal_behavior_dictionaries();
	setup_cell_rules();

	// Configure and register the reusable ModernImmunotherapy library
	ModernImmunotherapy::Config cfg = ModernImmunotherapy::load_config_from_parameters();
	ModernImmunotherapy::configure( cfg );
	ModernImmunotherapy::register_cell_definitions();

	display_cell_definitions( std::cout );
}

void setup_microenvironment( void )
{
	initialize_microenvironment();
}

void setup_tissue( void )
{
	const ModernImmunotherapy::Config& cfg = ModernImmunotherapy::get_config();
	Cell_Definition* pTumorDef = find_cell_definition( cfg.tumor_cell_name );
	Cell_Definition* pCarTDef = find_cell_definition( cfg.car_t_cell_name );

	const double two_pi = 6.28318530717958647692;
	int n_tumor = parameters.ints( "number_of_tumor_cells" );
	int n_car_t = parameters.ints( "number_of_car_t_cells" );
	double tumor_radius = parameters.doubles( "tumor_radius" );
	double car_t_inner = parameters.doubles( "car_t_ring_inner_radius" );
	double car_t_outer = parameters.doubles( "car_t_ring_outer_radius" );

	if( pTumorDef != NULL )
	{
		std::cout << "Placing " << n_tumor << " " << pTumorDef->name << " cells..." << std::endl;
		for( int n = 0; n < n_tumor; n++ )
		{
			double r = tumor_radius * std::sqrt( UniformRandom() );
			double theta = two_pi * UniformRandom();
			std::vector<double> pos = { r * std::cos( theta ), r * std::sin( theta ), 0.0 };

			Cell* pC = create_cell( *pTumorDef );
			pC->assign_position( pos );
			ModernImmunotherapy::initialize_tumor_cell( pC );
		}
	}

	if( pCarTDef != NULL )
	{
		std::cout << "Placing " << n_car_t << " " << pCarTDef->name << " cells..." << std::endl;
		double r_in_sq = car_t_inner * car_t_inner;
		double r_out_sq = car_t_outer * car_t_outer;
		for( int n = 0; n < n_car_t; n++ )
		{
			double r = std::sqrt( r_in_sq + UniformRandom() * (r_out_sq - r_in_sq) );
			double theta = two_pi * UniformRandom();
			std::vector<double> pos = { r * std::cos( theta ), r * std::sin( theta ), 0.0 };

			Cell* pC = create_cell( *pCarTDef );
			pC->assign_position( pos );
			ModernImmunotherapy::initialize_car_t_cell( pC );
		}
	}

	load_cells_from_pugixml();
	set_parameters_from_distributions();
}

std::vector<std::string> my_coloring_function( Cell* pCell )
{
	return ModernImmunotherapy::coloring_function( pCell );
}
