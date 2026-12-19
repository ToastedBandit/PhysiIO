// Standalone C++11 unit tests for PhysiIO v0.3 pure kinetic functions.
// Compile from PhysiCell root (after `make load PROJ=PhysiIO && make -j4`):
//   g++ -std=c++11 -O2 -fopenmp -I. user_projects/PhysiIO/tests/test_physi_io_unit.cpp \
//       physi_io.o BioFVM_*.o PhysiCell_*.o pugixml.o -o test_physi_io_unit && ./test_physi_io_unit

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

#include "custom_modules/physi_io.h"

namespace
{

int g_failures = 0;

void check( bool cond, const std::string& msg )
{
	if( !cond )
	{
		std::cerr << "[FAIL] " << msg << std::endl;
		g_failures++;
	}
	else
	{
		std::cout << "[PASS] " << msg << std::endl;
	}
}

bool near( double a, double b, double eps = 1e-6 )
{
	return std::fabs( a - b ) <= eps;
}

} // namespace

int main()
{
	// 1. Hill & linear antigen recognition
	check( near( PhysiIO::compute_hill_recognition( 0.0, 0.35, 3.0, true ), 0.0 ),
	       "Hill recognition is strictly 0 at antigen = 0" );
	check( near( PhysiIO::compute_hill_recognition( 0.35, 0.35, 3.0, true ), 0.5 ),
	       "Hill recognition equals 0.5 at antigen = K" );
	check( PhysiIO::compute_hill_recognition( 0.9, 0.35, 3.0, true ) > 0.9,
	       "Hill recognition saturates (> 0.9) at high antigen" );
	check( near( PhysiIO::compute_hill_recognition( 0.42, 0.35, 3.0, false ), 0.42 ),
	       "Linear mode returns antigen unchanged" );

	// 2. Dual-target logic gates: or_max, or_prob, and_min, and_prod
	PhysiIO::PairConfig cfg;
	cfg.use_hill_antigen_recognition = false; // exact arithmetic checks
	cfg.dual_target_enabled = true;

	cfg.dual_target_logic = "or_max";
	check( near( PhysiIO::compute_target_recognition( cfg, 0.0, 0.8 ), 0.8 ),
	       "OR-max recognizes single-positive (A=0, B=0.8)" );

	cfg.dual_target_logic = "or_prob";
	check( near( PhysiIO::compute_target_recognition( cfg, 0.5, 0.5 ), 0.75 ),
	       "OR-prob computes 1 - (1-0.5)(1-0.5) = 0.75" );

	cfg.dual_target_logic = "and_min";
	check( near( PhysiIO::compute_target_recognition( cfg, 0.9, 0.0 ), 0.0 ),
	       "AND-min spares single-positive bystander (A=0.9, B=0.0 -> 0.0)" );
	check( near( PhysiIO::compute_target_recognition( cfg, 0.9, 0.6 ), 0.6 ),
	       "AND-min recognizes double-positive (A=0.9, B=0.6 -> 0.6)" );

	cfg.dual_target_logic = "and_prod";
	check( near( PhysiIO::compute_target_recognition( cfg, 0.9, 0.0 ), 0.0 ),
	       "AND-prod spares single-positive bystander (A=0.9, B=0.0 -> 0.0)" );
	check( near( PhysiIO::compute_target_recognition( cfg, 0.8, 0.5 ), 0.4 ),
	       "AND-prod computes 0.8 * 0.5 = 0.4" );

	// 3. BiTE drug-gated bridging
	cfg.bite_enabled = false;
	check( near( PhysiIO::compute_bite_bridging( cfg, 0.0 ), 1.0 ),
	       "BiTE bridging returns 1.0 when disabled" );
	cfg.bite_enabled = true;
	cfg.bite_half_max = 0.5;
	cfg.bite_hill_coefficient = 2.0;
	check( near( PhysiIO::compute_bite_bridging( cfg, 0.0 ), 0.0 ),
	       "BiTE bridging is strictly 0.0 when drug concentration = 0" );
	check( near( PhysiIO::compute_bite_bridging( cfg, 0.5 ), 0.5 ),
	       "BiTE bridging equals 0.5 at concentration = K" );
	check( PhysiIO::compute_bite_bridging( cfg, 2.5 ) > 0.95,
	       "BiTE bridging saturates (> 0.95) at high concentration" );

	// 4. Effector potency floor
	cfg.car_t_kill_rate_floor = 0.15;
	check( near( PhysiIO::compute_effector_potency( cfg, 0.0 ), 1.0 ),
	       "Potency is 1.0 at exhaustion = 0" );
	check( near( PhysiIO::compute_effector_potency( cfg, 0.5 ), 0.5 ),
	       "Potency is 0.5 at exhaustion = 0.5" );
	check( near( PhysiIO::compute_effector_potency( cfg, 1.0 ), 0.15 ),
	       "Potency clamps to car_t_kill_rate_floor at exhaustion = 1.0" );

	// 5. Checkpoint PD-L1 + anti-PD-1 Hill inhibition
	cfg.checkpoint_enabled = false;
	check( near( PhysiIO::compute_effective_pd_l1( cfg, 0.9, 0.0 ), 0.0 ),
	       "Effective PD-L1 is 0.0 when checkpoint_enabled = false" );
	cfg.checkpoint_enabled = true;
	cfg.anti_pd1_half_max = 0.5;
	cfg.anti_pd1_hill_coefficient = 2.0;
	check( near( PhysiIO::compute_effective_pd_l1( cfg, 0.8, 0.0 ), 0.8 ),
	       "Effective PD-L1 equals raw pd_l1 when anti-PD-1 = 0" );
	check( near( PhysiIO::compute_effective_pd_l1( cfg, 0.8, 0.5 ), 0.4 ),
	       "Effective PD-L1 is halved at anti-PD-1 = IC50" );
	check( PhysiIO::compute_effective_pd_l1( cfg, 0.8, 3.0 ) < 0.05,
	       "Effective PD-L1 is strongly blocked (< 0.05) at high anti-PD-1" );

	// 6. Exhaustion-induced CAR-T AICD attrition
	cfg.car_t_aicd_rate = 0.0;
	check( near( PhysiIO::compute_aicd_rate( cfg, 1.0 ), 0.0 ),
	       "AICD rate is 0.0 when car_t_aicd_rate = 0" );
	cfg.car_t_aicd_rate = 0.002;
	cfg.car_t_aicd_half_max = 0.6;
	check( near( PhysiIO::compute_aicd_rate( cfg, 0.0 ), 0.0 ),
	       "AICD rate is 0.0 at exhaustion = 0" );
	check( near( PhysiIO::compute_aicd_rate( cfg, 0.6 ), 0.001 ),
	       "AICD rate is half-maximal at exhaustion = K" );
	check( PhysiIO::compute_aicd_rate( cfg, 1.0 ) > 0.0014,
	       "AICD rate approaches max (> 70%) at exhaustion = 1.0" );

	// 7. Timed drug dosing windows
	check( PhysiIO::is_in_dose_window( 500.0, 0.0, -1.0 ),
	       "Continuous window (end < 0) is active at t = 500" );
	check( !PhysiIO::is_in_dose_window( 100.0, 360.0, -1.0 ),
	       "Delayed window (start = 360) is inactive at t = 100" );
	check( PhysiIO::is_in_dose_window( 400.0, 360.0, 600.0 ),
	       "Bounded window [360, 600] is active at t = 400" );
	check( !PhysiIO::is_in_dose_window( 650.0, 360.0, 600.0 ),
	       "Bounded window [360, 600] is inactive at t = 650" );

	// 8. Single-target isolation & registry sanity
	cfg.dual_target_enabled = false;
	cfg.use_hill_antigen_recognition = false;
	check( near( PhysiIO::compute_target_recognition( cfg, 0.0, 0.9 ), 0.0 ),
	       "Single-target mode ignores Antigen B when dual_target_enabled = false" );
	PhysiIO::clear_pairs();
	check( PhysiIO::pair_count() == 0 && PhysiIO::find_pair_config( 0, 1 ) == NULL,
	       "clear_pairs() resets registry to empty" );

	// 9. Solid-tumor TGF-beta TME suppression & anti-TGF-beta blockade
	cfg.tme_suppression_enabled = false;
	check( near( PhysiIO::compute_tme_suppression( cfg, 1.0, 0.0 ), 0.0 ),
	       "TME suppression is 0.0 when disabled" );
	cfg.tme_suppression_enabled = true;
	cfg.tgf_beta_half_max = 0.2;
	cfg.tgf_beta_hill_coefficient = 2.0;
	cfg.anti_tgf_beta_half_max = 0.5;
	cfg.anti_tgf_beta_hill_coefficient = 2.0;
	check( near( PhysiIO::compute_tme_suppression( cfg, 0.0, 0.0 ), 0.0 ),
	       "TME suppression is 0.0 when TGF-beta = 0" );
	check( near( PhysiIO::compute_tme_suppression( cfg, 0.2, 0.0 ), 0.5 ),
	       "TME suppression equals 0.5 at TGF-beta = K" );
	check( PhysiIO::compute_tme_suppression( cfg, 0.8, 0.0 ) > 0.9,
	       "TME suppression saturates (> 0.9) at high TGF-beta" );
	check( PhysiIO::compute_tme_suppression( cfg, 0.8, 3.0 ) < 0.05,
	       "Anti-TGF-beta strongly blocks TME suppression (< 0.05)" );

	// 10. Scheduled re-infusion defaults
	PhysiIO::PairConfig default_cfg;
	check( default_cfg.car_t_reinfusion_time_min < 0.0 && default_cfg.car_t_reinfusion_count == 0,
	       "Re-infusion is disabled by default" );
	check( default_cfg.car_t_reinfusion_effector_name.empty(),
	       "Re-infusion effector name defaults to empty (same effector)" );
	check( PhysiIO::step_scheduled_reinfusions( 1000.0 ) == 0,
	       "step_scheduled_reinfusions returns 0 when no pairs are registered" );

	// 11. Single-target Antigen B channel (sequential antigen-switch Wave 2)
	PhysiIO::PairConfig switch_cfg;
	switch_cfg.dual_target_enabled = false;
	switch_cfg.use_hill_antigen_recognition = true;
	switch_cfg.antigen_b_hill_half_max = 0.35;
	switch_cfg.antigen_b_hill_coefficient = 3.0;
	switch_cfg.target_antigen_channel = "antigen_b";
	check( near( PhysiIO::compute_target_recognition( switch_cfg, 1.0, 0.0 ), 0.0 ),
	       "antigen_b channel returns 0.0 when Antigen A=1.0, Antigen B=0.0" );
	check( near( PhysiIO::compute_target_recognition( switch_cfg, 0.0, 0.35 ), 0.5 ),
	       "antigen_b channel returns 0.5 at Antigen B = K (even when Antigen A=0.0)" );
	check( PhysiIO::compute_target_recognition( switch_cfg, 0.0, 0.85 ) > 0.9,
	       "antigen_b channel strongly recognizes Antigen-A-negative, Antigen-B-high escape clone" );

	// 12. Bolus + exponential clearance PK dosing (single bolus, repeat superposition, washout)
	check( near( PhysiIO::compute_pk_concentration( 100.0, 2.0, 0.0, -1.0, -1.0, -1.0 ), 2.0 ),
	       "PK with half_life <= 0 preserves square-wave window" );
	check( near( PhysiIO::compute_pk_concentration( 50.0, 2.0, 100.0, -1.0, 60.0, -1.0 ), 0.0 ),
	       "PK is 0.0 before start_min" );
	check( near( PhysiIO::compute_pk_concentration( 60.0, 2.0, 0.0, -1.0, 60.0, -1.0 ), 1.0 ),
	       "Single bolus halves after exactly 1 half-life" );
	check( near( PhysiIO::compute_pk_concentration( 120.0, 2.0, 0.0, -1.0, 60.0, -1.0 ), 0.5 ),
	       "Single bolus quarters after 2 half-lives" );
	check( near( PhysiIO::compute_pk_concentration( 60.0, 2.0, 0.0, -1.0, 60.0, 60.0 ), 3.0 ),
	       "Repeat bolus at t = interval superposes residual (1.0) + fresh bolus (2.0) = 3.0" );
	check( near( PhysiIO::compute_pk_concentration( 180.0, 2.0, 0.0, 60.0, 60.0, 60.0 ), 0.75 ),
	       "Repeat bolus after end_min washes out cleanly (3.0 * 0.25 = 0.75 after 2 half-lives)" );

	if( g_failures == 0 )
	{
		std::cout << "\nALL C++ UNIT TESTS PASSED" << std::endl;
		return 0;
	}
	std::cerr << "\n" << g_failures << " C++ UNIT TEST(S) FAILED" << std::endl;
	return 1;
}
