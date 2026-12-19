#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <ctime>
#include <cmath>
#include <omp.h>
#include <fstream>

#include "./core/PhysiCell.h"
#include "./modules/PhysiCell_standard_modules.h"

#include "./custom_modules/custom.h"

using namespace BioFVM;
using namespace PhysiCell;

int main( int argc, char* argv[] )
{
	bool XML_status = false;
	char copy_command[1024];
	if( argc > 1 )
	{
		XML_status = load_PhysiCell_config_file( argv[1] );
		sprintf( copy_command, "cp %s %s", argv[1], PhysiCell_settings.folder.c_str() );
	}
	else
	{
		XML_status = load_PhysiCell_config_file( "./config/PhysiCell_settings.xml" );
		sprintf( copy_command, "cp ./config/PhysiCell_settings.xml %s", PhysiCell_settings.folder.c_str() );
	}
	if( !XML_status )
	{ exit( -1 ); }

	int sys_ret = system( copy_command );
	(void) sys_ret;

	omp_set_num_threads( PhysiCell_settings.omp_num_threads );

	setup_microenvironment();

	double mechanics_voxel_size = 30;
	Cell_Container* cell_container = create_cell_container_for_microenvironment( microenvironment, mechanics_voxel_size );
	(void) cell_container;

	create_cell_types();
	setup_tissue();

	set_save_biofvm_mesh_as_matlab( true );
	set_save_biofvm_data_as_matlab( true );
	set_save_biofvm_cell_data( true );
	set_save_biofvm_cell_data_as_custom_matlab( true );

	char filename[1024];
	sprintf( filename, "%s/initial", PhysiCell_settings.folder.c_str() );
	save_PhysiCell_to_MultiCellDS_v2( filename, microenvironment, PhysiCell_globals.current_time );

	PhysiCell_SVG_options.length_bar = 100;
	std::vector<std::string> (*cell_coloring_function)(Cell*) = my_coloring_function;
	std::string (*substrate_coloring_function)(double, double, double) = paint_by_density_percentage;

	if( PhysiCell_settings.enable_SVG_saves == true )
	{
		sprintf( filename, "%s/initial.svg", PhysiCell_settings.folder.c_str() );
		SVG_plot( filename, microenvironment, 0.0, PhysiCell_globals.current_time, cell_coloring_function, substrate_coloring_function );

		sprintf( filename, "%s/legend.svg", PhysiCell_settings.folder.c_str() );
		create_plot_legend( filename, cell_coloring_function );
	}

	BioFVM::RUNTIME_TIC();
	BioFVM::TIC();

	std::ofstream report_file;
	if( PhysiCell_settings.enable_legacy_saves == true )
	{
		sprintf( filename, "%s/simulation_report.txt", PhysiCell_settings.folder.c_str() );
		report_file.open( filename );
		report_file << "simulated time\tnum cells\tnum division\tnum death\twall time" << std::endl;
	}

	try
	{
		while( PhysiCell_globals.current_time < PhysiCell_settings.max_time + 0.1 * diffusion_dt )
		{
			if( PhysiCell_globals.current_time > PhysiCell_globals.next_full_save_time - 0.5 * diffusion_dt )
			{
				display_simulation_status( std::cout );
				if( PhysiCell_settings.enable_legacy_saves == true )
				{
					log_output( PhysiCell_globals.current_time, PhysiCell_globals.full_output_index, microenvironment, report_file );
				}

				if( PhysiCell_settings.enable_full_saves == true )
				{
					sprintf( filename, "%s/output%08u", PhysiCell_settings.folder.c_str(), PhysiCell_globals.full_output_index );
					save_PhysiCell_to_MultiCellDS_v2( filename, microenvironment, PhysiCell_globals.current_time );
				}

				PhysiCell_globals.full_output_index++;
				PhysiCell_globals.next_full_save_time += PhysiCell_settings.full_save_interval;
			}

			if( PhysiCell_globals.current_time > PhysiCell_globals.next_SVG_save_time - 0.5 * diffusion_dt )
			{
				if( PhysiCell_settings.enable_SVG_saves == true )
				{
					sprintf( filename, "%s/snapshot%08u.svg", PhysiCell_settings.folder.c_str(), PhysiCell_globals.SVG_output_index );
					SVG_plot( filename, microenvironment, 0.0, PhysiCell_globals.current_time, cell_coloring_function, substrate_coloring_function );

					PhysiCell_globals.SVG_output_index++;
					PhysiCell_globals.next_SVG_save_time += PhysiCell_settings.SVG_save_interval;
				}
			}

			microenvironment.simulate_diffusion_decay( diffusion_dt );
			((Cell_Container *)microenvironment.agent_container)->update_all_cells( PhysiCell_globals.current_time );
			PhysiIO::step_scheduled_reinfusions( PhysiCell_globals.current_time );

			PhysiCell_globals.current_time += diffusion_dt;
		}

		if( PhysiCell_settings.enable_legacy_saves == true )
		{
			log_output( PhysiCell_globals.current_time, PhysiCell_globals.full_output_index, microenvironment, report_file );
			report_file.close();
		}
	}
	catch( const std::exception& e )
	{
		std::cout << e.what();
	}

	sprintf( filename, "%s/final", PhysiCell_settings.folder.c_str() );
	save_PhysiCell_to_MultiCellDS_v2( filename, microenvironment, PhysiCell_globals.current_time );

	if( PhysiCell_settings.enable_SVG_saves == true )
	{
		sprintf( filename, "%s/final.svg", PhysiCell_settings.folder.c_str() );
		SVG_plot( filename, microenvironment, 0.0, PhysiCell_globals.current_time, cell_coloring_function, substrate_coloring_function );
	}

	std::cout << std::endl << "Total simulation runtime: " << std::endl;
	BioFVM::display_stopwatch_value( std::cout, BioFVM::runtime_stopwatch_value() );

	return 0;
}
