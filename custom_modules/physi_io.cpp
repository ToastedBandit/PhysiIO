#include "./physi_io.h"

#include <algorithm>
#include <cmath>
#include <iostream>

namespace PhysiIO
{

namespace
{

struct PairBinding
{
	PairConfig cfg;
	int target_def_index;
	int effector_def_index;
	int target_type_id;
	int effector_type_id;
	int idx_ifn_gamma;
	int idx_il2;
	int idx_anti_pd1;
	int idx_bite;
	int idx_tgf_beta;
	int idx_anti_tgf_beta;
	bool reinfusion_done;

	PairBinding()
		: target_def_index( -1 )
		, effector_def_index( -1 )
		, target_type_id( -1 )
		, effector_type_id( -1 )
		, idx_ifn_gamma( -1 )
		, idx_il2( -1 )
		, idx_anti_pd1( -1 )
		, idx_bite( -1 )
		, idx_tgf_beta( -1 )
		, idx_anti_tgf_beta( -1 )
		, reinfusion_done( false )
	{
	}
};

std::vector<PairBinding> g_bindings;
PairConfig g_default_config;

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

bool get_bool_param( const std::string& name, bool fallback )
{
	int idx = PhysiCell::parameters.bools.find_index( name );
	if( idx != -1 )
	{
		return PhysiCell::parameters.bools( idx );
	}
	return fallback;
}

int get_int_param( const std::string& name, int fallback )
{
	int idx = PhysiCell::parameters.ints.find_index( name );
	if( idx != -1 )
	{
		return PhysiCell::parameters.ints( idx );
	}
	return fallback;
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

void ensure_all_custom_variables( const PairConfig& cfg )
{
	ensure_custom_variable( &PhysiCell::cell_defaults, "antigen_level", "dimensionless", cfg.tumor_antigen_mean );
	ensure_custom_variable( &PhysiCell::cell_defaults, "antigen_b_level", "dimensionless", cfg.tumor_antigen_b_mean );
	ensure_custom_variable( &PhysiCell::cell_defaults, "pd_l1_level", "dimensionless", cfg.tumor_pd_l1_mean );
	ensure_custom_variable( &PhysiCell::cell_defaults, "exhaustion", "dimensionless", 0.0 );
	ensure_custom_variable( &PhysiCell::cell_defaults, "kill_count", "dimensionless", 0.0 );
	ensure_custom_variable( &PhysiCell::cell_defaults, "effective_attack_rate", "1/min", cfg.car_t_base_attack_rate );
	ensure_custom_variable( &PhysiCell::cell_defaults, "activation", "dimensionless", 0.0 );

	for( size_t i = 0; i < PhysiCell::cell_definitions_by_index.size(); i++ )
	{
		PhysiCell::Cell_Definition* pCD = PhysiCell::cell_definitions_by_index[i];
		ensure_custom_variable( pCD, "antigen_level", "dimensionless", cfg.tumor_antigen_mean );
		ensure_custom_variable( pCD, "antigen_b_level", "dimensionless", cfg.tumor_antigen_b_mean );
		ensure_custom_variable( pCD, "pd_l1_level", "dimensionless", cfg.tumor_pd_l1_mean );
		ensure_custom_variable( pCD, "exhaustion", "dimensionless", 0.0 );
		ensure_custom_variable( pCD, "kill_count", "dimensionless", 0.0 );
		ensure_custom_variable( pCD, "effective_attack_rate", "1/min", cfg.car_t_base_attack_rate );
		ensure_custom_variable( pCD, "activation", "dimensionless", 0.0 );
	}
}

const PairBinding* find_binding( int target_type_id, int effector_type_id )
{
	for( size_t i = 0; i < g_bindings.size(); i++ )
	{
		if( g_bindings[i].target_type_id == target_type_id &&
		    g_bindings[i].effector_type_id == effector_type_id )
		{
			return &g_bindings[i];
		}
	}
	return NULL;
}

const PairBinding* find_first_binding_for_target( int target_type_id )
{
	for( size_t i = 0; i < g_bindings.size(); i++ )
	{
		if( g_bindings[i].target_type_id == target_type_id )
		{
			return &g_bindings[i];
		}
	}
	return NULL;
}

const PairBinding* find_first_binding_for_effector( int effector_type_id )
{
	for( size_t i = 0; i < g_bindings.size(); i++ )
	{
		if( g_bindings[i].effector_type_id == effector_type_id )
		{
			return &g_bindings[i];
		}
	}
	return NULL;
}

const PairBinding* find_dual_target_binding_for_target( int target_type_id )
{
	for( size_t i = 0; i < g_bindings.size(); i++ )
	{
		if( g_bindings[i].target_type_id == target_type_id && g_bindings[i].cfg.dual_target_enabled )
		{
			return &g_bindings[i];
		}
	}
	return find_first_binding_for_target( target_type_id );
}

const PairBinding* find_checkpoint_binding_for_target( int target_type_id )
{
	for( size_t i = 0; i < g_bindings.size(); i++ )
	{
		if( g_bindings[i].target_type_id == target_type_id && g_bindings[i].cfg.checkpoint_enabled )
		{
			return &g_bindings[i];
		}
	}
	return find_first_binding_for_target( target_type_id );
}

const PairBinding* find_cytokine_binding_for_target( int target_type_id )
{
	for( size_t i = 0; i < g_bindings.size(); i++ )
	{
		if( g_bindings[i].target_type_id == target_type_id &&
		    g_bindings[i].cfg.cytokine_feedback_enabled &&
		    g_bindings[i].idx_ifn_gamma >= 0 )
		{
			return &g_bindings[i];
		}
	}
	return NULL;
}

const PairBinding* find_tme_binding_for_target( int target_type_id )
{
	for( size_t i = 0; i < g_bindings.size(); i++ )
	{
		if( g_bindings[i].target_type_id == target_type_id &&
		    g_bindings[i].cfg.tme_suppression_enabled &&
		    g_bindings[i].idx_tgf_beta >= 0 )
		{
			return &g_bindings[i];
		}
	}
	return NULL;
}

double min_kill_threshold_for_target( int target_type_id, double fallback )
{
	bool found = false;
	double min_thresh = fallback;
	for( size_t i = 0; i < g_bindings.size(); i++ )
	{
		if( g_bindings[i].target_type_id == target_type_id )
		{
			if( !found || g_bindings[i].cfg.tumor_damage_kill_threshold < min_thresh )
			{
				min_thresh = g_bindings[i].cfg.tumor_damage_kill_threshold;
				found = true;
			}
		}
	}
	return min_thresh;
}

double sample_local_density( PhysiCell::Cell* pCell, int substrate_idx )
{
	if( pCell == NULL || substrate_idx < 0 )
	{ return 0.0; }
	const std::vector<double>& densities = pCell->nearest_density_vector();
	if( substrate_idx >= (int) densities.size() )
	{ return 0.0; }
	return std::max( 0.0, densities[substrate_idx] );
}

void sync_target_immunogenicities( PhysiCell::Cell* pCell, double antigen_a, double antigen_b )
{
	if( pCell == NULL )
	{ return; }
	for( size_t i = 0; i < g_bindings.size(); i++ )
	{
		const PairBinding& b = g_bindings[i];
		if( b.target_type_id != pCell->type )
		{ continue; }
		if( b.effector_def_index >= 0 &&
		    b.effector_def_index < (int) pCell->phenotype.cell_interactions.immunogenicities.size() )
		{
			// Antigen recognition (and optional BiTE drug bridging) applied strictly once
			// at the synapse/attack-initiation gate.
			double recog = compute_target_recognition( b.cfg, antigen_a, antigen_b );
			if( b.cfg.bite_enabled )
			{
				double local_bite = sample_local_density( pCell, b.idx_bite );
				double global_bite = compute_pk_concentration( PhysiCell::PhysiCell_globals.current_time,
					b.cfg.bite_global_concentration, b.cfg.bite_dose_start_min, b.cfg.bite_dose_end_min,
					b.cfg.bite_half_life_min, b.cfg.bite_dose_interval_min );
				double bite_conc = std::max( local_bite, global_bite );
				recog *= compute_bite_bridging( b.cfg, bite_conc );
			}
			pCell->phenotype.cell_interactions.immunogenicities[b.effector_def_index] = recog;
		}
	}
}

} // anonymous namespace

PairConfig::PairConfig()
	: target_cell_name( "tumor_cell" )
	, effector_cell_name( "car_t_cell" )
	, target_antigen_channel( "antigen_a" )
	, tumor_antigen_mean( 0.55 )
	, tumor_antigen_std( 0.30 )
	, tumor_antigen_min( 0.0 )
	, tumor_antigen_max( 1.0 )
	, antigen_mutation_probability( 0.20 )
	, antigen_downregulation_step( 0.25 )
	, use_hill_antigen_recognition( true )
	, antigen_hill_half_max( 0.35 )
	, antigen_hill_coefficient( 3.0 )
	, dual_target_enabled( false )
	, dual_target_logic( "or_max" )
	, tumor_antigen_b_mean( 0.55 )
	, tumor_antigen_b_std( 0.30 )
	, tumor_antigen_b_min( 0.0 )
	, tumor_antigen_b_max( 1.0 )
	, antigen_b_mutation_probability( 0.20 )
	, antigen_b_downregulation_step( 0.25 )
	, antigen_b_hill_half_max( 0.35 )
	, antigen_b_hill_coefficient( 3.0 )
	, checkpoint_enabled( false )
	, tumor_pd_l1_mean( 0.20 )
	, tumor_pd_l1_std( 0.05 )
	, tumor_pd_l1_min( 0.0 )
	, tumor_pd_l1_max( 1.0 )
	, pd_l1_exhaustion_multiplier( 3.0 )
	, pd_l1_potency_suppression( 0.60 )
	, anti_pd1_substrate_name( "anti_pd1" )
	, anti_pd1_half_max( 0.5 )
	, anti_pd1_hill_coefficient( 2.0 )
	, anti_pd1_global_concentration( 0.0 )
	, anti_pd1_dose_start_min( 0.0 )
	, anti_pd1_dose_end_min( -1.0 )
	, anti_pd1_half_life_min( -1.0 )
	, anti_pd1_dose_interval_min( -1.0 )
	, cytokine_feedback_enabled( false )
	, ifn_gamma_substrate_name( "ifn_gamma" )
	, il2_substrate_name( "il2" )
	, car_t_ifn_gamma_secretion_rate( 5.0 )
	, car_t_il2_secretion_rate( 3.0 )
	, ifn_gamma_pd_l1_upregulation_rate( 0.004 )
	, ifn_gamma_half_max( 0.25 )
	, pd_l1_decay_rate( 0.0005 )
	, il2_proliferation_boost( 0.002 )
	, il2_half_max( 0.25 )
	, bite_enabled( false )
	, bite_substrate_name( "bite" )
	, bite_half_max( 0.5 )
	, bite_hill_coefficient( 2.0 )
	, bite_global_concentration( 0.0 )
	, bite_dose_start_min( 0.0 )
	, bite_dose_end_min( -1.0 )
	, bite_half_life_min( -1.0 )
	, bite_dose_interval_min( -1.0 )
	, car_t_aicd_rate( 0.0 )
	, car_t_aicd_half_max( 0.60 )
	, tme_suppression_enabled( false )
	, tgf_beta_substrate_name( "tgf_beta" )
	, anti_tgf_beta_substrate_name( "anti_tgf_beta" )
	, tumor_tgf_beta_secretion_rate( 5.0 )
	, tgf_beta_half_max( 0.20 )
	, tgf_beta_hill_coefficient( 2.0 )
	, tgf_beta_motility_suppression( 0.85 )
	, tgf_beta_potency_suppression( 0.70 )
	, car_t_tme_speed_floor( 0.15 )
	, anti_tgf_beta_half_max( 0.50 )
	, anti_tgf_beta_hill_coefficient( 2.0 )
	, anti_tgf_beta_global_concentration( 0.0 )
	, anti_tgf_beta_dose_start_min( 0.0 )
	, anti_tgf_beta_dose_end_min( -1.0 )
	, anti_tgf_beta_half_life_min( -1.0 )
	, anti_tgf_beta_dose_interval_min( -1.0 )
	, car_t_reinfusion_time_min( -1.0 )
	, car_t_reinfusion_count( 0 )
	, car_t_reinfusion_inner_radius( 80.0 )
	, car_t_reinfusion_outer_radius( 140.0 )
	, car_t_reinfusion_effector_name( "" )
	, car_t_base_attack_rate( 0.25 )
	, car_t_base_damage_rate( 1.0 )
	, tumor_damage_kill_threshold( 5.0 )
	, car_t_kill_rate_floor( 0.10 )
	, car_t_exhaustion_per_kill( 0.14 )
	, car_t_exhaustion_per_attack_min( 0.002 )
	, car_t_exhaustion_decay_rate( 0.0002 )
	, car_t_base_proliferation_rate( 0.0001 )
	, car_t_antigen_expansion_enabled( true )
	, car_t_activation_proliferation_boost( 0.0045 )
	, car_t_activation_per_kill( 0.45 )
	, car_t_activation_per_attack_min( 0.03 )
	, car_t_activation_decay_rate( 0.002 )
{
}

PairConfig load_config_from_parameters( void )
{
	PairConfig cfg;
	cfg.target_cell_name = get_string_param( "target_cell_name",
		get_string_param( "tumor_cell_name", cfg.target_cell_name ) );
	cfg.effector_cell_name = get_string_param( "effector_cell_name",
		get_string_param( "car_t_cell_name", cfg.effector_cell_name ) );

	// Primary antigen A
	cfg.target_antigen_channel = get_string_param( "target_antigen_channel", cfg.target_antigen_channel );
	cfg.tumor_antigen_mean = get_double_param( "tumor_antigen_mean", cfg.tumor_antigen_mean );
	cfg.tumor_antigen_std = get_double_param( "tumor_antigen_std", cfg.tumor_antigen_std );
	cfg.tumor_antigen_min = clamp_unit( get_double_param( "tumor_antigen_min", cfg.tumor_antigen_min ) );
	cfg.tumor_antigen_max = clamp_unit( get_double_param( "tumor_antigen_max", cfg.tumor_antigen_max ) );
	if( cfg.tumor_antigen_max < cfg.tumor_antigen_min )
	{ cfg.tumor_antigen_max = cfg.tumor_antigen_min; }

	cfg.antigen_mutation_probability = clamp_unit( get_double_param( "antigen_mutation_probability", cfg.antigen_mutation_probability ) );
	cfg.antigen_downregulation_step = clamp_unit( get_double_param( "antigen_downregulation_step", cfg.antigen_downregulation_step ) );
	cfg.use_hill_antigen_recognition = get_bool_param( "use_hill_antigen_recognition", cfg.use_hill_antigen_recognition );
	cfg.antigen_hill_half_max = std::max( 1e-6, get_double_param( "antigen_hill_half_max", cfg.antigen_hill_half_max ) );
	cfg.antigen_hill_coefficient = std::max( 1e-3, get_double_param( "antigen_hill_coefficient", cfg.antigen_hill_coefficient ) );

	// Dual-target / tandem CAR-T (Antigen B)
	cfg.dual_target_enabled = get_bool_param( "dual_target_enabled", cfg.dual_target_enabled );
	cfg.dual_target_logic = get_string_param( "dual_target_logic", cfg.dual_target_logic );
	cfg.tumor_antigen_b_mean = get_double_param( "tumor_antigen_b_mean", cfg.tumor_antigen_b_mean );
	cfg.tumor_antigen_b_std = get_double_param( "tumor_antigen_b_std", cfg.tumor_antigen_b_std );
	cfg.tumor_antigen_b_min = clamp_unit( get_double_param( "tumor_antigen_b_min", cfg.tumor_antigen_b_min ) );
	cfg.tumor_antigen_b_max = clamp_unit( get_double_param( "tumor_antigen_b_max", cfg.tumor_antigen_b_max ) );
	if( cfg.tumor_antigen_b_max < cfg.tumor_antigen_b_min )
	{ cfg.tumor_antigen_b_max = cfg.tumor_antigen_b_min; }

	cfg.antigen_b_mutation_probability = clamp_unit( get_double_param( "antigen_b_mutation_probability", cfg.antigen_b_mutation_probability ) );
	cfg.antigen_b_downregulation_step = clamp_unit( get_double_param( "antigen_b_downregulation_step", cfg.antigen_b_downregulation_step ) );
	cfg.antigen_b_hill_half_max = std::max( 1e-6, get_double_param( "antigen_b_hill_half_max", cfg.antigen_b_hill_half_max ) );
	cfg.antigen_b_hill_coefficient = std::max( 1e-3, get_double_param( "antigen_b_hill_coefficient", cfg.antigen_b_hill_coefficient ) );

	// Checkpoint blockade (PD-1 / PD-L1 + anti-PD-1)
	cfg.checkpoint_enabled = get_bool_param( "checkpoint_enabled", cfg.checkpoint_enabled );
	cfg.tumor_pd_l1_mean = get_double_param( "tumor_pd_l1_mean", cfg.tumor_pd_l1_mean );
	cfg.tumor_pd_l1_std = get_double_param( "tumor_pd_l1_std", cfg.tumor_pd_l1_std );
	cfg.tumor_pd_l1_min = clamp_unit( get_double_param( "tumor_pd_l1_min", cfg.tumor_pd_l1_min ) );
	cfg.tumor_pd_l1_max = clamp_unit( get_double_param( "tumor_pd_l1_max", cfg.tumor_pd_l1_max ) );
	if( cfg.tumor_pd_l1_max < cfg.tumor_pd_l1_min )
	{ cfg.tumor_pd_l1_max = cfg.tumor_pd_l1_min; }

	cfg.pd_l1_exhaustion_multiplier = std::max( 0.0, get_double_param( "pd_l1_exhaustion_multiplier", cfg.pd_l1_exhaustion_multiplier ) );
	cfg.pd_l1_potency_suppression = clamp_unit( get_double_param( "pd_l1_potency_suppression", cfg.pd_l1_potency_suppression ) );
	cfg.anti_pd1_substrate_name = get_string_param( "anti_pd1_substrate_name", cfg.anti_pd1_substrate_name );
	cfg.anti_pd1_half_max = std::max( 1e-6, get_double_param( "anti_pd1_half_max", cfg.anti_pd1_half_max ) );
	cfg.anti_pd1_hill_coefficient = std::max( 1e-3, get_double_param( "anti_pd1_hill_coefficient", cfg.anti_pd1_hill_coefficient ) );
	cfg.anti_pd1_global_concentration = std::max( 0.0, get_double_param( "anti_pd1_global_concentration", cfg.anti_pd1_global_concentration ) );
	cfg.anti_pd1_dose_start_min = get_double_param( "anti_pd1_dose_start_min", cfg.anti_pd1_dose_start_min );
	cfg.anti_pd1_dose_end_min = get_double_param( "anti_pd1_dose_end_min", cfg.anti_pd1_dose_end_min );
	cfg.anti_pd1_half_life_min = get_double_param( "anti_pd1_half_life_min", cfg.anti_pd1_half_life_min );
	cfg.anti_pd1_dose_interval_min = get_double_param( "anti_pd1_dose_interval_min", cfg.anti_pd1_dose_interval_min );

	// Cytokine feedback (IFN-gamma / IL-2)
	cfg.cytokine_feedback_enabled = get_bool_param( "cytokine_feedback_enabled", cfg.cytokine_feedback_enabled );
	cfg.ifn_gamma_substrate_name = get_string_param( "ifn_gamma_substrate_name", cfg.ifn_gamma_substrate_name );
	cfg.il2_substrate_name = get_string_param( "il2_substrate_name", cfg.il2_substrate_name );
	cfg.car_t_ifn_gamma_secretion_rate = std::max( 0.0, get_double_param( "car_t_ifn_gamma_secretion_rate", cfg.car_t_ifn_gamma_secretion_rate ) );
	cfg.car_t_il2_secretion_rate = std::max( 0.0, get_double_param( "car_t_il2_secretion_rate", cfg.car_t_il2_secretion_rate ) );
	cfg.ifn_gamma_pd_l1_upregulation_rate = std::max( 0.0, get_double_param( "ifn_gamma_pd_l1_upregulation_rate", cfg.ifn_gamma_pd_l1_upregulation_rate ) );
	cfg.ifn_gamma_half_max = std::max( 1e-6, get_double_param( "ifn_gamma_half_max", cfg.ifn_gamma_half_max ) );
	cfg.pd_l1_decay_rate = std::max( 0.0, get_double_param( "pd_l1_decay_rate", cfg.pd_l1_decay_rate ) );
	cfg.il2_proliferation_boost = std::max( 0.0, get_double_param( "il2_proliferation_boost", cfg.il2_proliferation_boost ) );
	cfg.il2_half_max = std::max( 1e-6, get_double_param( "il2_half_max", cfg.il2_half_max ) );

	// v0.3: Bispecific T-cell Engager (BiTE) bridging
	cfg.bite_enabled = get_bool_param( "bite_enabled", cfg.bite_enabled );
	cfg.bite_substrate_name = get_string_param( "bite_substrate_name", cfg.bite_substrate_name );
	cfg.bite_half_max = std::max( 1e-6, get_double_param( "bite_half_max", cfg.bite_half_max ) );
	cfg.bite_hill_coefficient = std::max( 1e-3, get_double_param( "bite_hill_coefficient", cfg.bite_hill_coefficient ) );
	cfg.bite_global_concentration = std::max( 0.0, get_double_param( "bite_global_concentration", cfg.bite_global_concentration ) );
	cfg.bite_dose_start_min = get_double_param( "bite_dose_start_min", cfg.bite_dose_start_min );
	cfg.bite_dose_end_min = get_double_param( "bite_dose_end_min", cfg.bite_dose_end_min );
	cfg.bite_half_life_min = get_double_param( "bite_half_life_min", cfg.bite_half_life_min );
	cfg.bite_dose_interval_min = get_double_param( "bite_dose_interval_min", cfg.bite_dose_interval_min );

	// v0.4: Exhaustion-induced CAR-T attrition (AICD)
	cfg.car_t_aicd_rate = std::max( 0.0, get_double_param( "car_t_aicd_rate", cfg.car_t_aicd_rate ) );
	cfg.car_t_aicd_half_max = std::max( 1e-6, get_double_param( "car_t_aicd_half_max", cfg.car_t_aicd_half_max ) );

	// v0.5: Solid-tumor TME suppression (TGF-beta immune exclusion + anti-TGF-beta blockade)
	cfg.tme_suppression_enabled = get_bool_param( "tme_suppression_enabled", cfg.tme_suppression_enabled );
	cfg.tgf_beta_substrate_name = get_string_param( "tgf_beta_substrate_name", cfg.tgf_beta_substrate_name );
	cfg.anti_tgf_beta_substrate_name = get_string_param( "anti_tgf_beta_substrate_name", cfg.anti_tgf_beta_substrate_name );
	cfg.tumor_tgf_beta_secretion_rate = std::max( 0.0, get_double_param( "tumor_tgf_beta_secretion_rate", cfg.tumor_tgf_beta_secretion_rate ) );
	cfg.tgf_beta_half_max = std::max( 1e-6, get_double_param( "tgf_beta_half_max", cfg.tgf_beta_half_max ) );
	cfg.tgf_beta_hill_coefficient = std::max( 1e-3, get_double_param( "tgf_beta_hill_coefficient", cfg.tgf_beta_hill_coefficient ) );
	cfg.tgf_beta_motility_suppression = clamp_unit( get_double_param( "tgf_beta_motility_suppression", cfg.tgf_beta_motility_suppression ) );
	cfg.tgf_beta_potency_suppression = clamp_unit( get_double_param( "tgf_beta_potency_suppression", cfg.tgf_beta_potency_suppression ) );
	cfg.car_t_tme_speed_floor = clamp_unit( get_double_param( "car_t_tme_speed_floor", cfg.car_t_tme_speed_floor ) );
	cfg.anti_tgf_beta_half_max = std::max( 1e-6, get_double_param( "anti_tgf_beta_half_max", cfg.anti_tgf_beta_half_max ) );
	cfg.anti_tgf_beta_hill_coefficient = std::max( 1e-3, get_double_param( "anti_tgf_beta_hill_coefficient", cfg.anti_tgf_beta_hill_coefficient ) );
	cfg.anti_tgf_beta_global_concentration = std::max( 0.0, get_double_param( "anti_tgf_beta_global_concentration", cfg.anti_tgf_beta_global_concentration ) );
	cfg.anti_tgf_beta_dose_start_min = get_double_param( "anti_tgf_beta_dose_start_min", cfg.anti_tgf_beta_dose_start_min );
	cfg.anti_tgf_beta_dose_end_min = get_double_param( "anti_tgf_beta_dose_end_min", cfg.anti_tgf_beta_dose_end_min );
	cfg.anti_tgf_beta_half_life_min = get_double_param( "anti_tgf_beta_half_life_min", cfg.anti_tgf_beta_half_life_min );
	cfg.anti_tgf_beta_dose_interval_min = get_double_param( "anti_tgf_beta_dose_interval_min", cfg.anti_tgf_beta_dose_interval_min );

	// v0.6: Fractionated / repeat CAR-T re-infusion wave
	cfg.car_t_reinfusion_time_min = get_double_param( "car_t_reinfusion_time_min", cfg.car_t_reinfusion_time_min );
	cfg.car_t_reinfusion_count = std::max( 0, get_int_param( "car_t_reinfusion_count", cfg.car_t_reinfusion_count ) );
	cfg.car_t_reinfusion_inner_radius = std::max( 0.0, get_double_param( "car_t_reinfusion_inner_radius", cfg.car_t_reinfusion_inner_radius ) );
	cfg.car_t_reinfusion_outer_radius = std::max( cfg.car_t_reinfusion_inner_radius, get_double_param( "car_t_reinfusion_outer_radius", cfg.car_t_reinfusion_outer_radius ) );
	cfg.car_t_reinfusion_effector_name = get_string_param( "car_t_reinfusion_effector_name", cfg.car_t_reinfusion_effector_name );

	// CAR-T attack, exhaustion, and clonal expansion
	cfg.car_t_base_attack_rate = std::max( 0.0, get_double_param( "car_t_base_attack_rate", cfg.car_t_base_attack_rate ) );
	cfg.car_t_base_damage_rate = std::max( 0.0, get_double_param( "car_t_base_damage_rate", cfg.car_t_base_damage_rate ) );
	cfg.tumor_damage_kill_threshold = std::max( 1e-6, get_double_param( "tumor_damage_kill_threshold", cfg.tumor_damage_kill_threshold ) );
	cfg.car_t_kill_rate_floor = clamp_unit( get_double_param( "car_t_kill_rate_floor", cfg.car_t_kill_rate_floor ) );
	cfg.car_t_exhaustion_per_kill = std::max( 0.0, get_double_param( "car_t_exhaustion_per_kill", cfg.car_t_exhaustion_per_kill ) );
	cfg.car_t_exhaustion_per_attack_min = std::max( 0.0, get_double_param( "car_t_exhaustion_per_attack_min", cfg.car_t_exhaustion_per_attack_min ) );
	cfg.car_t_exhaustion_decay_rate = std::max( 0.0, get_double_param( "car_t_exhaustion_decay_rate", cfg.car_t_exhaustion_decay_rate ) );

	cfg.car_t_base_proliferation_rate = std::max( 0.0, get_double_param( "car_t_base_proliferation_rate", cfg.car_t_base_proliferation_rate ) );
	cfg.car_t_antigen_expansion_enabled = get_bool_param( "car_t_antigen_expansion_enabled", cfg.car_t_antigen_expansion_enabled );
	cfg.car_t_activation_proliferation_boost = std::max( 0.0, get_double_param( "car_t_activation_proliferation_boost", cfg.car_t_activation_proliferation_boost ) );
	cfg.car_t_activation_per_kill = std::max( 0.0, get_double_param( "car_t_activation_per_kill", cfg.car_t_activation_per_kill ) );
	cfg.car_t_activation_per_attack_min = std::max( 0.0, get_double_param( "car_t_activation_per_attack_min", cfg.car_t_activation_per_attack_min ) );
	cfg.car_t_activation_decay_rate = std::max( 0.0, get_double_param( "car_t_activation_decay_rate", cfg.car_t_activation_decay_rate ) );

	return cfg;
}

double compute_hill_recognition( double antigen_level, double half_max, double hill_n, bool use_hill )
{
	double a = clamp_unit( antigen_level );
	if( a <= 0.0 )
	{ return 0.0; }
	if( !use_hill )
	{ return a; }
	double an = std::pow( a, hill_n );
	double kn = std::pow( std::max( 1e-6, half_max ), hill_n );
	return an / ( kn + an );
}

double compute_target_recognition( const PairConfig& cfg, double antigen_a, double antigen_b )
{
	double f_a = compute_hill_recognition( antigen_a, cfg.antigen_hill_half_max, cfg.antigen_hill_coefficient, cfg.use_hill_antigen_recognition );
	if( !cfg.dual_target_enabled )
	{
		if( cfg.target_antigen_channel == "antigen_b" )
		{
			return compute_hill_recognition( antigen_b, cfg.antigen_b_hill_half_max, cfg.antigen_b_hill_coefficient, cfg.use_hill_antigen_recognition );
		}
		return f_a;
	}
	double f_b = compute_hill_recognition( antigen_b, cfg.antigen_b_hill_half_max, cfg.antigen_b_hill_coefficient, cfg.use_hill_antigen_recognition );
	if( cfg.dual_target_logic == "or_prob" )
	{
		return clamp_unit( 1.0 - ( 1.0 - f_a ) * ( 1.0 - f_b ) );
	}
	if( cfg.dual_target_logic == "and_min" )
	{
		return std::min( f_a, f_b );
	}
	if( cfg.dual_target_logic == "and_prod" )
	{
		return clamp_unit( f_a * f_b );
	}
	// Default: "or_max"
	return std::max( f_a, f_b );
}

double compute_bite_bridging( const PairConfig& cfg, double bite_conc )
{
	if( !cfg.bite_enabled )
	{ return 1.0; }
	double c = std::max( 0.0, bite_conc );
	if( c <= 0.0 )
	{ return 0.0; }
	double cn = std::pow( c, cfg.bite_hill_coefficient );
	double kn = std::pow( std::max( 1e-6, cfg.bite_half_max ), cfg.bite_hill_coefficient );
	return cn / ( kn + cn );
}

double compute_effector_potency( const PairConfig& cfg, double exhaustion )
{
	double clamped = clamp_unit( exhaustion );
	return std::max( cfg.car_t_kill_rate_floor, 1.0 - clamped );
}

double compute_effective_pd_l1( const PairConfig& cfg, double pd_l1_level, double anti_pd1_conc )
{
	if( !cfg.checkpoint_enabled )
	{ return 0.0; }
	double pdl1 = clamp_unit( pd_l1_level );
	if( pdl1 <= 0.0 )
	{ return 0.0; }
	double conc = std::max( 0.0, anti_pd1_conc );
	if( conc <= 0.0 )
	{ return pdl1; }
	double ratio = std::pow( conc / std::max( 1e-6, cfg.anti_pd1_half_max ), cfg.anti_pd1_hill_coefficient );
	double inhibition = 1.0 / ( 1.0 + ratio );
	return pdl1 * inhibition;
}

double compute_aicd_rate( const PairConfig& cfg, double exhaustion )
{
	if( cfg.car_t_aicd_rate <= 0.0 )
	{ return 0.0; }
	double e = clamp_unit( exhaustion );
	if( e <= 0.0 )
	{ return 0.0; }
	double e2 = e * e;
	double k2 = cfg.car_t_aicd_half_max * cfg.car_t_aicd_half_max;
	return cfg.car_t_aicd_rate * ( e2 / ( k2 + e2 ) );
}

bool is_in_dose_window( double current_time, double start_min, double end_min )
{
	if( current_time < start_min )
	{ return false; }
	if( end_min >= 0.0 && current_time > end_min )
	{ return false; }
	return true;
}

double compute_pk_concentration( double current_time, double dose_conc, double start_min, double end_min,
	double half_life_min, double interval_min )
{
	if( dose_conc <= 0.0 || current_time < start_min )
	{ return 0.0; }
	if( half_life_min <= 0.0 )
	{
		return is_in_dose_window( current_time, start_min, end_min ) ? dose_conc : 0.0;
	}

	const double ke = std::log( 2.0 ) / half_life_min;
	if( interval_min <= 0.0 )
	{
		// Single bolus at start_min with exponential clearance
		return dose_conc * std::exp( -ke * ( current_time - start_min ) );
	}

	// Closed-form superposition of repeated boluses every interval_min up to min(current_time, end_min)
	double last_allowed = ( end_min >= 0.0 ) ? std::min( current_time, end_min ) : current_time;
	if( last_allowed < start_min )
	{ return 0.0; }

	double n_doses = std::floor( ( last_allowed - start_min ) / interval_min ) + 1.0;
	double t_last = start_min + ( n_doses - 1.0 ) * interval_min;
	double r = std::exp( -ke * interval_min );
	double geom = ( 1.0 - r > 1e-12 ) ? ( ( 1.0 - std::pow( r, n_doses ) ) / ( 1.0 - r ) ) : n_doses;
	return dose_conc * std::exp( -ke * ( current_time - t_last ) ) * geom;
}

double compute_tme_suppression( const PairConfig& cfg, double tgf_beta_conc, double anti_tgf_beta_conc )
{
	if( !cfg.tme_suppression_enabled )
	{ return 0.0; }
	double c = std::max( 0.0, tgf_beta_conc );
	if( c <= 0.0 )
	{ return 0.0; }
	double block = std::max( 0.0, anti_tgf_beta_conc );
	if( block > 0.0 )
	{
		double b_ratio = std::pow( block / std::max( 1e-6, cfg.anti_tgf_beta_half_max ), cfg.anti_tgf_beta_hill_coefficient );
		c *= 1.0 / ( 1.0 + b_ratio );
	}
	double cn = std::pow( c, cfg.tgf_beta_hill_coefficient );
	double kn = std::pow( std::max( 1e-6, cfg.tgf_beta_half_max ), cfg.tgf_beta_hill_coefficient );
	return clamp_unit( cn / ( kn + cn ) );
}

void clear_pairs( void )
{
	g_bindings.clear();
}

size_t pair_count( void )
{
	return g_bindings.size();
}

const PairConfig* find_pair_config( int target_type_id, int effector_type_id )
{
	const PairBinding* pB = find_binding( target_type_id, effector_type_id );
	return (pB != NULL) ? &(pB->cfg) : NULL;
}

bool register_pair( const PairConfig& cfg )
{
	return register_pair( cfg.target_cell_name, cfg.effector_cell_name, cfg );
}

bool register_pair( const std::string& target_name, const std::string& effector_name, const PairConfig& cfg )
{
	int target_idx = PhysiCell::find_cell_definition_index( target_name );
	int effector_idx = PhysiCell::find_cell_definition_index( effector_name );
	if( target_idx < 0 || effector_idx < 0 )
	{
		std::cerr << "[PhysiIO] Error: cell definitions '" << target_name
			<< "' and '" << effector_name
			<< "' must be declared in XML before register_pair()." << std::endl;
		return false;
	}
	PairConfig copy = cfg;
	copy.target_cell_name = target_name;
	copy.effector_cell_name = effector_name;
	return register_pair( target_idx, effector_idx, copy );
}

bool register_pair( int target_def_index, int effector_def_index, const PairConfig& cfg )
{
	int n_defs = (int) PhysiCell::cell_definitions_by_index.size();
	if( target_def_index < 0 || target_def_index >= n_defs ||
	    effector_def_index < 0 || effector_def_index >= n_defs )
	{
		std::cerr << "[PhysiIO] Error: invalid cell definition indices ("
			<< target_def_index << ", " << effector_def_index << ")." << std::endl;
		return false;
	}

	PhysiCell::Cell_Definition* pTarget = PhysiCell::cell_definitions_by_index[target_def_index];
	PhysiCell::Cell_Definition* pEffector = PhysiCell::cell_definitions_by_index[effector_def_index];
	if( pTarget == NULL || pEffector == NULL )
	{ return false; }

	PairBinding binding;
	binding.cfg = cfg;
	binding.cfg.target_cell_name = pTarget->name;
	binding.cfg.effector_cell_name = pEffector->name;
	binding.target_def_index = target_def_index;
	binding.effector_def_index = effector_def_index;
	binding.target_type_id = pTarget->type;
	binding.effector_type_id = pEffector->type;

	// Resolve optional microenvironment substrate indices (gracefully -1 if absent)
	binding.idx_ifn_gamma = BioFVM::microenvironment.find_density_index( binding.cfg.ifn_gamma_substrate_name );
	binding.idx_il2 = BioFVM::microenvironment.find_density_index( binding.cfg.il2_substrate_name );
	binding.idx_anti_pd1 = BioFVM::microenvironment.find_density_index( binding.cfg.anti_pd1_substrate_name );
	binding.idx_bite = BioFVM::microenvironment.find_density_index( binding.cfg.bite_substrate_name );
	binding.idx_tgf_beta = BioFVM::microenvironment.find_density_index( binding.cfg.tgf_beta_substrate_name );
	binding.idx_anti_tgf_beta = BioFVM::microenvironment.find_density_index( binding.cfg.anti_tgf_beta_substrate_name );

	// Replace existing binding for same pair if already registered
	bool replaced = false;
	for( size_t i = 0; i < g_bindings.size(); i++ )
	{
		if( g_bindings[i].target_type_id == binding.target_type_id &&
		    g_bindings[i].effector_type_id == binding.effector_type_id )
		{
			g_bindings[i] = binding;
			replaced = true;
			break;
		}
	}
	if( !replaced )
	{
		g_bindings.push_back( binding );
	}
	if( g_bindings.size() == 1 )
	{
		g_default_config = binding.cfg;
	}

	ensure_all_custom_variables( binding.cfg );

	// Register hooks on both cell definitions
	pTarget->functions.update_phenotype = target_phenotype_function;
	pTarget->functions.cell_division_function = target_division_function;

	pEffector->functions.update_phenotype = effector_phenotype_function;
	pEffector->functions.custom_cell_rule = effector_custom_rule;
	pEffector->functions.cell_division_function = effector_division_function;

	if( target_def_index < (int) pEffector->phenotype.cell_interactions.attack_rates.size() )
	{
		pEffector->phenotype.cell_interactions.attack_rates[target_def_index] = binding.cfg.car_t_base_attack_rate;
	}
	pEffector->phenotype.cell_interactions.attack_damage_rate = binding.cfg.car_t_base_damage_rate;

	return true;
}

void configure( const PairConfig& cfg )
{
	g_default_config = cfg;
}

const PairConfig& get_config( void )
{
	return g_default_config;
}

void register_cell_definitions( void )
{
	register_pair( g_default_config );
}

void register_cell_definitions( const std::string& target_name, const std::string& effector_name )
{
	register_pair( target_name, effector_name, g_default_config );
}

void register_cell_definitions( int target_def_index, int effector_def_index )
{
	register_pair( target_def_index, effector_def_index, g_default_config );
}

void initialize_target_cell( PhysiCell::Cell* pCell )
{
	if( pCell == NULL )
	{ return; }

	// When multiple effector pairs share this target cell type, resolve each
	// feature's distribution from the binding that enables it (falling back to primary).
	const PairBinding* pPrimary = find_first_binding_for_target( pCell->type );
	const PairBinding* pDual = find_dual_target_binding_for_target( pCell->type );
	const PairBinding* pCheckpoint = find_checkpoint_binding_for_target( pCell->type );

	const PairConfig& cfg_a = (pPrimary != NULL) ? pPrimary->cfg : g_default_config;
	const PairConfig& cfg_b = (pDual != NULL) ? pDual->cfg : cfg_a;
	const PairConfig& cfg_cp = (pCheckpoint != NULL) ? pCheckpoint->cfg : cfg_a;

	double antigen_a = cfg_a.tumor_antigen_mean;
	if( cfg_a.tumor_antigen_std > 0.0 )
	{
		antigen_a = PhysiCell::NormalRandom( cfg_a.tumor_antigen_mean, cfg_a.tumor_antigen_std );
	}
	antigen_a = clamp_range( antigen_a, cfg_a.tumor_antigen_min, cfg_a.tumor_antigen_max );

	double antigen_b = cfg_b.tumor_antigen_b_mean;
	if( cfg_b.tumor_antigen_b_std > 0.0 )
	{
		antigen_b = PhysiCell::NormalRandom( cfg_b.tumor_antigen_b_mean, cfg_b.tumor_antigen_b_std );
	}
	antigen_b = clamp_range( antigen_b, cfg_b.tumor_antigen_b_min, cfg_b.tumor_antigen_b_max );

	double pd_l1 = cfg_cp.tumor_pd_l1_mean;
	if( cfg_cp.tumor_pd_l1_std > 0.0 )
	{
		pd_l1 = PhysiCell::NormalRandom( cfg_cp.tumor_pd_l1_mean, cfg_cp.tumor_pd_l1_std );
	}
	pd_l1 = clamp_range( pd_l1, cfg_cp.tumor_pd_l1_min, cfg_cp.tumor_pd_l1_max );

	int idx_a = pCell->custom_data.find_variable_index( "antigen_level" );
	int idx_b = pCell->custom_data.find_variable_index( "antigen_b_level" );
	int idx_pdl1 = pCell->custom_data.find_variable_index( "pd_l1_level" );

	if( idx_a != -1 ) { pCell->custom_data[idx_a] = antigen_a; }
	if( idx_b != -1 ) { pCell->custom_data[idx_b] = antigen_b; }
	if( idx_pdl1 != -1 ) { pCell->custom_data[idx_pdl1] = pd_l1; }

	// Sync immunogenicities[effector_def_index] for EVERY registered effector pair targeting this type
	sync_target_immunogenicities( pCell, antigen_a, antigen_b );

	// v0.5: Enable tumor TGF-beta secretion if any bound pair enables TME suppression
	const PairBinding* pTme = find_tme_binding_for_target( pCell->type );
	if( pTme != NULL && pTme->idx_tgf_beta < (int) pCell->phenotype.secretion.secretion_rates.size() )
	{
		pCell->phenotype.secretion.secretion_rates[pTme->idx_tgf_beta] = pTme->cfg.tumor_tgf_beta_secretion_rate;
	}
}

void initialize_effector_cell( PhysiCell::Cell* pCell )
{
	if( pCell == NULL )
	{ return; }

	const PairBinding* pB = find_first_binding_for_effector( pCell->type );
	const PairConfig& cfg = (pB != NULL) ? pB->cfg : g_default_config;

	int idx_exh = pCell->custom_data.find_variable_index( "exhaustion" );
	int idx_kills = pCell->custom_data.find_variable_index( "kill_count" );
	int idx_eff = pCell->custom_data.find_variable_index( "effective_attack_rate" );
	int idx_act = pCell->custom_data.find_variable_index( "activation" );

	if( idx_exh != -1 ) { pCell->custom_data[idx_exh] = 0.0; }
	if( idx_kills != -1 ) { pCell->custom_data[idx_kills] = 0.0; }
	if( idx_act != -1 ) { pCell->custom_data[idx_act] = 0.0; }

	double potency = compute_effector_potency( cfg, 0.0 );
	double eff_attack = cfg.car_t_base_attack_rate * potency;
	if( idx_eff != -1 ) { pCell->custom_data[idx_eff] = eff_attack; }

	for( size_t i = 0; i < g_bindings.size(); i++ )
	{
		if( g_bindings[i].effector_type_id == pCell->type )
		{
			int tidx = g_bindings[i].target_def_index;
			if( tidx >= 0 && tidx < (int) pCell->phenotype.cell_interactions.attack_rates.size() )
			{
				pCell->phenotype.cell_interactions.attack_rates[tidx] =
					g_bindings[i].cfg.car_t_base_attack_rate * compute_effector_potency( g_bindings[i].cfg, 0.0 );
			}
		}
	}

	pCell->phenotype.cell_interactions.attack_damage_rate = cfg.car_t_base_damage_rate * potency;
	pCell->phenotype.cycle.data.transition_rate( 0, 0 ) = cfg.car_t_base_proliferation_rate;
}

void initialize_tumor_cell( PhysiCell::Cell* pCell )
{
	initialize_target_cell( pCell );
}

void initialize_car_t_cell( PhysiCell::Cell* pCell )
{
	initialize_effector_cell( pCell );
}

int infuse_effector_wave( const std::string& effector_name, int count, double inner_radius, double outer_radius )
{
	if( count <= 0 )
	{ return 0; }

	PhysiCell::Cell_Definition* pEffDef = PhysiCell::find_cell_definition( effector_name );
	if( pEffDef == NULL )
	{ return 0; }

	const double two_pi = 6.28318530717958647692;
	const bool is_2d = BioFVM::default_microenvironment_options.simulate_2D;
	double r_in = std::max( 0.0, inner_radius );
	double r_out = std::max( r_in, outer_radius );
	double r_in_sq = r_in * r_in;
	double r_out_sq = r_out * r_out;
	double r_in_cb = r_in_sq * r_in;
	double r_out_cb = r_out_sq * r_out;

	for( int n = 0; n < count; n++ )
	{
		std::vector<double> pos = { 0.0, 0.0, 0.0 };
		if( is_2d )
		{
			double r = std::sqrt( r_in_sq + PhysiCell::UniformRandom() * ( r_out_sq - r_in_sq ) );
			double theta = two_pi * PhysiCell::UniformRandom();
			pos[0] = r * std::cos( theta );
			pos[1] = r * std::sin( theta );
		}
		else
		{
			double r = std::cbrt( r_in_cb + PhysiCell::UniformRandom() * ( r_out_cb - r_in_cb ) );
			double theta = two_pi * PhysiCell::UniformRandom();
			double cos_phi = 2.0 * PhysiCell::UniformRandom() - 1.0;
			double sin_phi = std::sqrt( std::max( 0.0, 1.0 - cos_phi * cos_phi ) );
			pos[0] = r * sin_phi * std::cos( theta );
			pos[1] = r * sin_phi * std::sin( theta );
			pos[2] = r * cos_phi;
		}
		PhysiCell::Cell* pC = PhysiCell::create_cell( *pEffDef );
		pC->assign_position( pos );
		initialize_effector_cell( pC );
	}
	return count;
}

int step_scheduled_reinfusions( double current_time )
{
	int total_infused = 0;
	for( size_t i = 0; i < g_bindings.size(); i++ )
	{
		PairBinding& b = g_bindings[i];
		if( !b.reinfusion_done &&
		    b.cfg.car_t_reinfusion_time_min >= 0.0 &&
		    b.cfg.car_t_reinfusion_count > 0 &&
		    current_time >= b.cfg.car_t_reinfusion_time_min )
		{
			b.reinfusion_done = true;
			// Mark any other bindings sharing this effector type as done so we infuse once per effector type
			for( size_t j = i + 1; j < g_bindings.size(); j++ )
			{
				if( g_bindings[j].effector_type_id == b.effector_type_id )
				{ g_bindings[j].reinfusion_done = true; }
			}
			std::string wave_effector = b.cfg.car_t_reinfusion_effector_name.empty()
				? b.cfg.effector_cell_name
				: b.cfg.car_t_reinfusion_effector_name;
			int added = infuse_effector_wave(
				wave_effector,
				b.cfg.car_t_reinfusion_count,
				b.cfg.car_t_reinfusion_inner_radius,
				b.cfg.car_t_reinfusion_outer_radius );
			total_infused += added;
			std::cout << "[PhysiIO] Infused " << added << " fresh " << wave_effector
				<< " cells at t = " << current_time << " min." << std::endl;
		}
	}
	return total_infused;
}

void target_phenotype_function( PhysiCell::Cell* pCell, PhysiCell::Phenotype& phenotype, double dt )
{
	if( phenotype.death.dead == true )
	{ return; }

	int idx_a = pCell->custom_data.find_variable_index( "antigen_level" );
	int idx_b = pCell->custom_data.find_variable_index( "antigen_b_level" );
	int idx_pdl1 = pCell->custom_data.find_variable_index( "pd_l1_level" );

	double antigen_a = (idx_a != -1) ? clamp_unit( pCell->custom_data[idx_a] ) : 0.0;
	double antigen_b = (idx_b != -1) ? clamp_unit( pCell->custom_data[idx_b] ) : 0.0;
	if( idx_a != -1 ) { pCell->custom_data[idx_a] = antigen_a; }
	if( idx_b != -1 ) { pCell->custom_data[idx_b] = antigen_b; }

	sync_target_immunogenicities( pCell, antigen_a, antigen_b );

	// v0.2: Adaptive immune resistance — local IFN-gamma upregulates tumor PD-L1
	// if any registered effector pair for this target enables cytokine feedback.
	const PairBinding* pCyto = find_cytokine_binding_for_target( pCell->type );
	if( idx_pdl1 != -1 && pCyto != NULL )
	{
		const PairConfig& ccfg = pCyto->cfg;
		double pd_l1 = clamp_unit( pCell->custom_data[idx_pdl1] );
		double ifng = sample_local_density( pCell, pCyto->idx_ifn_gamma );
		double hill_ifng = ifng / ( ccfg.ifn_gamma_half_max + ifng );
		double d_pdl1 = ( ccfg.ifn_gamma_pd_l1_upregulation_rate * hill_ifng * ( 1.0 - pd_l1 )
			- ccfg.pd_l1_decay_rate * std::max( 0.0, pd_l1 - ccfg.tumor_pd_l1_mean ) ) * dt;
		pCell->custom_data[idx_pdl1] = clamp_unit( pd_l1 + d_pdl1 );
	}

	// v0.5: Keep tumor TGF-beta secretion active when TME suppression is enabled
	const PairBinding* pTme = find_tme_binding_for_target( pCell->type );
	if( pTme != NULL && pTme->idx_tgf_beta < (int) phenotype.secretion.secretion_rates.size() )
	{
		phenotype.secretion.secretion_rates[pTme->idx_tgf_beta] = pTme->cfg.tumor_tgf_beta_secretion_rate;
	}

	// Fallback lethal-damage check using the minimum threshold across all bound pairs
	double kill_threshold = min_kill_threshold_for_target( pCell->type, g_default_config.tumor_damage_kill_threshold );
	if( phenotype.cell_integrity.damage >= kill_threshold )
	{
		int apoptosis_idx = phenotype.death.find_death_model_index( PhysiCell::PhysiCell_constants::apoptosis_death_model );
		if( apoptosis_idx != -1 )
		{
			#pragma omp critical(physi_io_kill)
			{
				if( phenotype.death.dead == false )
				{
					pCell->start_death( apoptosis_idx );
				}
			}
		}
	}
}

void target_division_function( PhysiCell::Cell* pParent, PhysiCell::Cell* pDaughter )
{
	if( pParent == NULL || pDaughter == NULL )
	{ return; }

	const PairBinding* pPrimary = find_first_binding_for_target( pParent->type );
	const PairBinding* pDual = find_dual_target_binding_for_target( pParent->type );
	const PairConfig& cfg_a = (pPrimary != NULL) ? pPrimary->cfg : g_default_config;
	const PairConfig& cfg_b = (pDual != NULL) ? pDual->cfg : cfg_a;

	int idx_a_p = pParent->custom_data.find_variable_index( "antigen_level" );
	int idx_a_d = pDaughter->custom_data.find_variable_index( "antigen_level" );
	double inherited_a = 0.0;
	if( idx_a_p != -1 && idx_a_d != -1 )
	{
		inherited_a = clamp_unit( pParent->custom_data[idx_a_p] );
		if( PhysiCell::UniformRandom() < cfg_a.antigen_mutation_probability )
		{
			inherited_a = clamp_unit( inherited_a - cfg_a.antigen_downregulation_step );
		}
		pDaughter->custom_data[idx_a_d] = inherited_a;
	}

	// Independent heritable downregulation for Antigen B
	int idx_b_p = pParent->custom_data.find_variable_index( "antigen_b_level" );
	int idx_b_d = pDaughter->custom_data.find_variable_index( "antigen_b_level" );
	double inherited_b = 0.0;
	if( idx_b_p != -1 && idx_b_d != -1 )
	{
		inherited_b = clamp_unit( pParent->custom_data[idx_b_p] );
		if( PhysiCell::UniformRandom() < cfg_b.antigen_b_mutation_probability )
		{
			inherited_b = clamp_unit( inherited_b - cfg_b.antigen_b_downregulation_step );
		}
		pDaughter->custom_data[idx_b_d] = inherited_b;
	}

	sync_target_immunogenicities( pDaughter, inherited_a, inherited_b );
}

void effector_custom_rule( PhysiCell::Cell* pCell, PhysiCell::Phenotype& phenotype, double dt )
{
	if( phenotype.death.dead == true )
	{ return; }

	int idx_exh = pCell->custom_data.find_variable_index( "exhaustion" );
	int idx_kills = pCell->custom_data.find_variable_index( "kill_count" );
	int idx_eff = pCell->custom_data.find_variable_index( "effective_attack_rate" );
	int idx_act = pCell->custom_data.find_variable_index( "activation" );
	if( idx_exh == -1 )
	{ return; }

	const PairBinding* pDefaultB = find_first_binding_for_effector( pCell->type );
	if( pDefaultB == NULL )
	{ return; }

	double exhaustion = clamp_unit( pCell->custom_data[idx_exh] );
	double activation = (idx_act != -1) ? clamp_unit( pCell->custom_data[idx_act] ) : 0.0;
	PhysiCell::Cell* pTarget = phenotype.cell_interactions.pAttackTarget;

	// v0.5: Sample local TGF-beta TME suppression (shared across motility & killing)
	double tme_supp = 0.0;
	if( pDefaultB->cfg.tme_suppression_enabled && pDefaultB->idx_tgf_beta >= 0 )
	{
		double local_tgfb = sample_local_density( pCell, pDefaultB->idx_tgf_beta );
		double local_anti_tgfb = sample_local_density( pCell, pDefaultB->idx_anti_tgf_beta );
		double global_anti_tgfb = compute_pk_concentration( PhysiCell::PhysiCell_globals.current_time,
			pDefaultB->cfg.anti_tgf_beta_global_concentration, pDefaultB->cfg.anti_tgf_beta_dose_start_min,
			pDefaultB->cfg.anti_tgf_beta_dose_end_min, pDefaultB->cfg.anti_tgf_beta_half_life_min,
			pDefaultB->cfg.anti_tgf_beta_dose_interval_min );
		double anti_tgfb_conc = std::max( local_anti_tgfb, global_anti_tgfb );
		tme_supp = compute_tme_suppression( pDefaultB->cfg, local_tgfb, anti_tgfb_conc );

		PhysiCell::Cell_Definition* pEffCD = PhysiCell::cell_definitions_by_index[pDefaultB->effector_def_index];
		if( pEffCD != NULL )
		{
			double speed_scale = std::max( pDefaultB->cfg.car_t_tme_speed_floor,
				1.0 - pDefaultB->cfg.tgf_beta_motility_suppression * tme_supp );
			phenotype.motility.migration_speed = pEffCD->phenotype.motility.migration_speed * speed_scale;
		}
	}

	if( pTarget != NULL )
	{
		const PairBinding* pB = find_binding( pTarget->type, pCell->type );
		if( pB == NULL ) { pB = pDefaultB; }
		const PairConfig& cfg = pB->cfg;

		int idx_a = pTarget->custom_data.find_variable_index( "antigen_level" );
		int idx_b = pTarget->custom_data.find_variable_index( "antigen_b_level" );
		double a_val = (idx_a != -1) ? pTarget->custom_data[idx_a] : 1.0;
		double b_val = (idx_b != -1) ? pTarget->custom_data[idx_b] : 0.0;
		double target_recognition = compute_target_recognition( cfg, a_val, b_val );
		if( cfg.bite_enabled )
		{
			double local_bite = sample_local_density( pTarget, pB->idx_bite );
			double global_bite = compute_pk_concentration( PhysiCell::PhysiCell_globals.current_time,
				cfg.bite_global_concentration, cfg.bite_dose_start_min, cfg.bite_dose_end_min,
				cfg.bite_half_life_min, cfg.bite_dose_interval_min );
			double bite_conc = std::max( local_bite, global_bite );
			target_recognition *= compute_bite_bridging( cfg, bite_conc );
		}

		// v0.2/v0.4/v0.9: Checkpoint blockade (PD-1 / PD-L1 + PK anti-PD-1 Hill inhibition)
		double eff_pd_l1 = 0.0;
		if( cfg.checkpoint_enabled )
		{
			int idx_pdl1 = pTarget->custom_data.find_variable_index( "pd_l1_level" );
			double target_pdl1 = (idx_pdl1 != -1) ? clamp_unit( pTarget->custom_data[idx_pdl1] ) : 0.0;
			double local_anti_pd1 = sample_local_density( pCell, pB->idx_anti_pd1 );
			double global_anti_pd1 = compute_pk_concentration( PhysiCell::PhysiCell_globals.current_time,
				cfg.anti_pd1_global_concentration, cfg.anti_pd1_dose_start_min, cfg.anti_pd1_dose_end_min,
				cfg.anti_pd1_half_life_min, cfg.anti_pd1_dose_interval_min );
			double anti_pd1_conc = std::max( local_anti_pd1, global_anti_pd1 );
			eff_pd_l1 = compute_effective_pd_l1( cfg, target_pdl1, anti_pd1_conc );
		}

		double pd_l1_exh_factor = 1.0 + cfg.pd_l1_exhaustion_multiplier * eff_pd_l1;
		double pd_l1_potency_factor = std::max( 0.0, 1.0 - cfg.pd_l1_potency_suppression * eff_pd_l1 );
		double tme_potency_factor = std::max( 0.0, 1.0 - cfg.tgf_beta_potency_suppression * tme_supp );

		double potency = compute_effector_potency( cfg, exhaustion ) * pd_l1_potency_factor * tme_potency_factor;
		phenotype.cell_interactions.attack_damage_rate =
			( target_recognition > 0.0 ) ? ( cfg.car_t_base_damage_rate * potency ) : 0.0;

		// Sustained-attack exhaustion (accelerated by unblocked PD-L1) and activation
		exhaustion = clamp_unit( exhaustion + cfg.car_t_exhaustion_per_attack_min * pd_l1_exh_factor * dt );
		activation = clamp_unit( activation + cfg.car_t_activation_per_attack_min * dt );

		// v0.2: Cytokine secretion while actively engaged in target killing
		if( cfg.cytokine_feedback_enabled )
		{
			if( pB->idx_ifn_gamma >= 0 && pB->idx_ifn_gamma < (int) phenotype.secretion.secretion_rates.size() )
			{
				phenotype.secretion.secretion_rates[pB->idx_ifn_gamma] = cfg.car_t_ifn_gamma_secretion_rate * potency;
			}
			if( pB->idx_il2 >= 0 && pB->idx_il2 < (int) phenotype.secretion.secretion_rates.size() )
			{
				phenotype.secretion.secretion_rates[pB->idx_il2] = cfg.car_t_il2_secretion_rate * potency;
			}
		}

		// Atomic kill crediting under named OpenMP critical section
		if( pTarget->phenotype.cell_integrity.damage >= cfg.tumor_damage_kill_threshold )
		{
			int apoptosis_idx = pTarget->phenotype.death.find_death_model_index( PhysiCell::PhysiCell_constants::apoptosis_death_model );
			if( apoptosis_idx != -1 )
			{
				bool credited_kill = false;
				#pragma omp critical(physi_io_kill)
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
					exhaustion = clamp_unit( exhaustion + cfg.car_t_exhaustion_per_kill * pd_l1_exh_factor );
					activation = clamp_unit( activation + cfg.car_t_activation_per_kill );
				}
			}
		}
	}
	else
	{
		const PairConfig& cfg = pDefaultB->cfg;
		exhaustion = clamp_unit( exhaustion - cfg.car_t_exhaustion_decay_rate * dt );
		activation = clamp_unit( activation - cfg.car_t_activation_decay_rate * dt );

		if( cfg.cytokine_feedback_enabled )
		{
			if( pDefaultB->idx_ifn_gamma >= 0 && pDefaultB->idx_ifn_gamma < (int) phenotype.secretion.secretion_rates.size() )
			{
				phenotype.secretion.secretion_rates[pDefaultB->idx_ifn_gamma] = 0.0;
			}
			if( pDefaultB->idx_il2 >= 0 && pDefaultB->idx_il2 < (int) phenotype.secretion.secretion_rates.size() )
			{
				phenotype.secretion.secretion_rates[pDefaultB->idx_il2] = 0.0;
			}
		}
	}

	pCell->custom_data[idx_exh] = exhaustion;
	if( idx_act != -1 )
	{
		pCell->custom_data[idx_act] = activation;
	}

	// Update per-target attack initiation rates for all bindings owned by this effector
	for( size_t i = 0; i < g_bindings.size(); i++ )
	{
		if( g_bindings[i].effector_type_id == pCell->type )
		{
			int tidx = g_bindings[i].target_def_index;
			double tme_scale = std::max( 0.0, 1.0 - g_bindings[i].cfg.tgf_beta_potency_suppression * tme_supp );
			double eff_attack = g_bindings[i].cfg.car_t_base_attack_rate *
				compute_effector_potency( g_bindings[i].cfg, exhaustion ) * tme_scale;
			if( tidx >= 0 && tidx < (int) phenotype.cell_interactions.attack_rates.size() )
			{
				phenotype.cell_interactions.attack_rates[tidx] = eff_attack;
			}
		}
	}

	if( idx_eff != -1 )
	{
		double tme_scale = std::max( 0.0, 1.0 - pDefaultB->cfg.tgf_beta_potency_suppression * tme_supp );
		pCell->custom_data[idx_eff] = pDefaultB->cfg.car_t_base_attack_rate *
			compute_effector_potency( pDefaultB->cfg, exhaustion ) * tme_scale;
	}
}

void effector_phenotype_function( PhysiCell::Cell* pCell, PhysiCell::Phenotype& phenotype, double dt )
{
	(void) dt;
	if( phenotype.death.dead == true )
	{ return; }

	const PairBinding* pB = find_first_binding_for_effector( pCell->type );
	if( pB == NULL )
	{ return; }
	const PairConfig& cfg = pB->cfg;

	int idx_exh = pCell->custom_data.find_variable_index( "exhaustion" );
	if( idx_exh == -1 )
	{ return; }

	double exhaustion = clamp_unit( pCell->custom_data[idx_exh] );
	double prolif_scale = std::max( 0.0, 1.0 - exhaustion );
	if( cfg.tme_suppression_enabled && pB->idx_tgf_beta >= 0 )
	{
		double local_tgfb = sample_local_density( pCell, pB->idx_tgf_beta );
		double local_anti_tgfb = sample_local_density( pCell, pB->idx_anti_tgf_beta );
		double global_anti_tgfb = compute_pk_concentration( PhysiCell::PhysiCell_globals.current_time,
			cfg.anti_tgf_beta_global_concentration, cfg.anti_tgf_beta_dose_start_min,
			cfg.anti_tgf_beta_dose_end_min, cfg.anti_tgf_beta_half_life_min,
			cfg.anti_tgf_beta_dose_interval_min );
		double anti_tgfb_conc = std::max( local_anti_tgfb, global_anti_tgfb );
		double tme_supp = compute_tme_suppression( cfg, local_tgfb, anti_tgfb_conc );
		prolif_scale *= std::max( 0.0, 1.0 - cfg.tgf_beta_potency_suppression * tme_supp );
	}

	double raw_rate = cfg.car_t_base_proliferation_rate;
	if( cfg.car_t_antigen_expansion_enabled )
	{
		int idx_act = pCell->custom_data.find_variable_index( "activation" );
		double activation = (idx_act != -1) ? clamp_unit( pCell->custom_data[idx_act] ) : 0.0;
		raw_rate += cfg.car_t_activation_proliferation_boost * activation;
	}

	// v0.2: Local IL-2 feedback boosts CAR-T proliferation/persistence
	if( cfg.cytokine_feedback_enabled && pB->idx_il2 >= 0 )
	{
		double il2 = sample_local_density( pCell, pB->idx_il2 );
		double hill_il2 = il2 / ( cfg.il2_half_max + il2 );
		raw_rate += cfg.il2_proliferation_boost * hill_il2;
	}

	phenotype.cycle.data.transition_rate( 0, 0 ) = raw_rate * prolif_scale;

	// v0.4: Exhaustion-induced CAR-T attrition (AICD)
	if( cfg.car_t_aicd_rate > 0.0 )
	{
		int apoptosis_idx = phenotype.death.find_death_model_index( PhysiCell::PhysiCell_constants::apoptosis_death_model );
		if( apoptosis_idx != -1 )
		{
			PhysiCell::Cell_Definition* pCD = PhysiCell::cell_definitions_by_index[pB->effector_def_index];
			double base_death = (pCD != NULL) ? pCD->phenotype.death.rates[apoptosis_idx] : 0.0;
			phenotype.death.rates[apoptosis_idx] = base_death + compute_aicd_rate( cfg, exhaustion );
		}
	}
}

void effector_division_function( PhysiCell::Cell* pParent, PhysiCell::Cell* pDaughter )
{
	(void) pParent;
	if( pDaughter == NULL )
	{ return; }

	// Daughter inherits exhaustion and activation state, but starts its own kill tally at 0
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

	if( find_first_binding_for_target( pCell->type ) != NULL )
	{
		// Tumor cells: light gray (antigen=0 escape) -> bright crimson red (antigen=1)
		int idx = pCell->custom_data.find_variable_index( "antigen_level" );
		double a = (idx != -1) ? clamp_unit( pCell->custom_data[idx] ) : 0.5;
		int r = (int) std::round( 205.0 + 15.0 * a );
		int g = (int) std::round( 210.0 * ( 1.0 - a ) + 45.0 * a );
		int b = (int) std::round( 218.0 * ( 1.0 - a ) + 55.0 * a );
		std::string color = "rgb(" + std::to_string( r ) + "," + std::to_string( g ) + "," + std::to_string( b ) + ")";
		out[0] = color;
		out[2] = color;
		return out;
	}

	if( find_first_binding_for_effector( pCell->type ) != NULL )
	{
		// CAR-T cells: cyan (exhaustion=0) -> orange (exhaustion=1)
		int idx = pCell->custom_data.find_variable_index( "exhaustion" );
		double exh = (idx != -1) ? clamp_unit( pCell->custom_data[idx] ) : 0.0;
		int r = (int) std::round( 245.0 * exh );
		int g = (int) std::round( 195.0 * ( 1.0 - exh ) + 130.0 * exh );
		int b = (int) std::round( 225.0 * ( 1.0 - exh ) + 20.0 * exh );
		std::string color = "rgb(" + std::to_string( r ) + "," + std::to_string( g ) + "," + std::to_string( b ) + ")";
		out[0] = color;
		out[2] = color;
		return out;
	}

	return out;
}

} // namespace PhysiIO
