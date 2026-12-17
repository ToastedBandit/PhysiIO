#include "../core/PhysiCell.h"
#include "../modules/PhysiCell_standard_modules.h"
#include "./modern_immunotherapy.h"

using namespace BioFVM;
using namespace PhysiCell;

void create_cell_types( void );
void setup_tissue( void );
void setup_microenvironment( void );

std::vector<std::string> my_coloring_function( Cell* pCell );
