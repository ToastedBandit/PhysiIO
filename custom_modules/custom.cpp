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

	// Configure and register the per-pair PhysiIO library
	PhysiIO::clear_pairs();
	PhysiIO::PairConfig cfg = PhysiIO::load_config_from_parameters();
	PhysiIO::register_pair( cfg );

	display_cell_definitions( std::cout );
}

void setup_microenvironment( void )
{
	initialize_microenvironment();
}

void setup_tissue( void )
{
	const PhysiIO::PairConfig& cfg = PhysiIO::get_config();
	Cell_Definition* pTargetDef = find_cell_definition( cfg.target_cell_name );
	Cell_Definition* pEffectorDef = find_cell_definition( cfg.effector_cell_name );

	const double two_pi = 6.28318530717958647692;
	int n_tumor = parameters.ints( "number_of_tumor_cells" );
	int n_car_t = parameters.ints( "number_of_car_t_cells" );
	double tumor_radius = parameters.doubles( "tumor_radius" );
	double car_t_inner = parameters.doubles( "car_t_ring_inner_radius" );
	double car_t_outer = parameters.doubles( "car_t_ring_outer_radius" );

	const bool is_2d = default_microenvironment_options.simulate_2D;

	if( pTargetDef != NULL )
	{
		std::cout << "Placing " << n_tumor << " " << pTargetDef->name << " cells..." << std::endl;
		for( int n = 0; n < n_tumor; n++ )
		{
			std::vector<double> pos = { 0.0, 0.0, 0.0 };
			if( is_2d )
			{
				double r = tumor_radius * std::sqrt( UniformRandom() );
				double theta = two_pi * UniformRandom();
				pos[0] = r * std::cos( theta );
				pos[1] = r * std::sin( theta );
			}
			else
			{
				double r = tumor_radius * std::cbrt( UniformRandom() );
				double theta = two_pi * UniformRandom();
				double cos_phi = 2.0 * UniformRandom() - 1.0;
				double sin_phi = std::sqrt( std::max( 0.0, 1.0 - cos_phi * cos_phi ) );
				pos[0] = r * sin_phi * std::cos( theta );
				pos[1] = r * sin_phi * std::sin( theta );
				pos[2] = r * cos_phi;
			}

			Cell* pC = create_cell( *pTargetDef );
			pC->assign_position( pos );
			PhysiIO::initialize_target_cell( pC );
		}
	}

	if( pEffectorDef != NULL )
	{
		std::cout << "Placing " << n_car_t << " " << pEffectorDef->name << " cells..." << std::endl;
		double r_in_sq = car_t_inner * car_t_inner;
		double r_out_sq = car_t_outer * car_t_outer;
		double r_in_cb = r_in_sq * car_t_inner;
		double r_out_cb = r_out_sq * car_t_outer;
		for( int n = 0; n < n_car_t; n++ )
		{
			std::vector<double> pos = { 0.0, 0.0, 0.0 };
			if( is_2d )
			{
				double r = std::sqrt( r_in_sq + UniformRandom() * ( r_out_sq - r_in_sq ) );
				double theta = two_pi * UniformRandom();
				pos[0] = r * std::cos( theta );
				pos[1] = r * std::sin( theta );
			}
			else
			{
				double r = std::cbrt( r_in_cb + UniformRandom() * ( r_out_cb - r_in_cb ) );
				double theta = two_pi * UniformRandom();
				double cos_phi = 2.0 * UniformRandom() - 1.0;
				double sin_phi = std::sqrt( std::max( 0.0, 1.0 - cos_phi * cos_phi ) );
				pos[0] = r * sin_phi * std::cos( theta );
				pos[1] = r * sin_phi * std::sin( theta );
				pos[2] = r * cos_phi;
			}

			Cell* pC = create_cell( *pEffectorDef );
			pC->assign_position( pos );
			PhysiIO::initialize_effector_cell( pC );
		}
	}

	load_cells_from_pugixml();
	set_parameters_from_distributions();
}

std::vector<std::string> my_coloring_function( Cell* pCell )
{
	return PhysiIO::coloring_function( pCell );
}
