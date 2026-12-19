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

	// Configure and register the primary (target, effector) pair
	PhysiIO::clear_pairs();
	PhysiIO::PairConfig cfg = PhysiIO::load_config_from_parameters();
	PhysiIO::register_pair( cfg );

	// Optional v0.4 multi-pair showcase: bind healthy_bystander if defined in XML
	if( find_cell_definition( "healthy_bystander" ) != NULL )
	{
		PhysiIO::PairConfig bystander_cfg = cfg;
		bystander_cfg.target_cell_name = "healthy_bystander";
		if( parameters.doubles.find_index( "bystander_antigen_mean" ) != -1 )
		{ bystander_cfg.tumor_antigen_mean = parameters.doubles( "bystander_antigen_mean" ); }
		if( parameters.doubles.find_index( "bystander_antigen_std" ) != -1 )
		{ bystander_cfg.tumor_antigen_std = parameters.doubles( "bystander_antigen_std" ); }
		if( parameters.doubles.find_index( "bystander_antigen_b_mean" ) != -1 )
		{ bystander_cfg.tumor_antigen_b_mean = parameters.doubles( "bystander_antigen_b_mean" ); }
		if( parameters.doubles.find_index( "bystander_antigen_b_std" ) != -1 )
		{ bystander_cfg.tumor_antigen_b_std = parameters.doubles( "bystander_antigen_b_std" ); }
		bystander_cfg.antigen_mutation_probability = 0.0;
		bystander_cfg.antigen_b_mutation_probability = 0.0;
		PhysiIO::register_pair( "healthy_bystander", cfg.effector_cell_name, bystander_cfg );
	}

	// Optional v0.8 sequential antigen-switch showcase: bind gprc5d_car_t (targets Antigen B) if defined in XML
	if( find_cell_definition( "gprc5d_car_t" ) != NULL )
	{
		PhysiIO::PairConfig switch_cfg = cfg;
		switch_cfg.effector_cell_name = "gprc5d_car_t";
		switch_cfg.target_antigen_channel = "antigen_b";
		switch_cfg.dual_target_enabled = false;
		switch_cfg.car_t_reinfusion_time_min = -1.0;
		switch_cfg.car_t_reinfusion_count = 0;
		PhysiIO::register_pair( cfg.target_cell_name, "gprc5d_car_t", switch_cfg );
	}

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
	Cell_Definition* pBystanderDef = find_cell_definition( "healthy_bystander" );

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

	if( pBystanderDef != NULL && parameters.ints.find_index( "number_of_bystander_cells" ) != -1 )
	{
		int n_bystander = parameters.ints( "number_of_bystander_cells" );
		std::cout << "Placing " << n_bystander << " " << pBystanderDef->name << " cells..." << std::endl;
		for( int n = 0; n < n_bystander; n++ )
		{
			std::vector<double> pos = { 0.0, 0.0, 0.0 };
			if( is_2d )
			{
				double r = car_t_outer * std::sqrt( UniformRandom() );
				double theta = two_pi * UniformRandom();
				pos[0] = r * std::cos( theta );
				pos[1] = r * std::sin( theta );
			}
			else
			{
				double r = car_t_outer * std::cbrt( UniformRandom() );
				double theta = two_pi * UniformRandom();
				double cos_phi = 2.0 * UniformRandom() - 1.0;
				double sin_phi = std::sqrt( std::max( 0.0, 1.0 - cos_phi * cos_phi ) );
				pos[0] = r * sin_phi * std::cos( theta );
				pos[1] = r * sin_phi * std::sin( theta );
				pos[2] = r * cos_phi;
			}

			Cell* pC = create_cell( *pBystanderDef );
			pC->assign_position( pos );
			PhysiIO::initialize_target_cell( pC );
		}
	}

	load_cells_from_pugixml();
	set_parameters_from_distributions();
}

std::vector<std::string> my_coloring_function( Cell* pCell )
{
	return PhysiIO::coloring_function( pCell );
}
