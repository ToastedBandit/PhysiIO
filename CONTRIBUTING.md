# Contributing to PhysiIO

Thank you for your interest in contributing to `PhysiIO`! To keep the library portable, fast, and easy for PhysiCell researchers to drop into `user_projects/`, please follow these guidelines.

## Core Design Principles

1. **Zero Core-Engine Edits:** Never modify files in PhysiCell's `core/`, `BioFVM/`, or root `Makefile`. All code must live inside `user_projects/PhysiIO/` and compile cleanly via `make load PROJ=PhysiIO && make -j4`.
2. **Cross-Platform C++11 Safety:** Compile cleanly under `-std=c++11 -Wall -Wextra -Werror -fopenmp` on Linux, macOS, and Windows (MinGW/UCRT64).
3. **OpenMP Thread Safety:** Keep `g_bindings` read-only during simulation and guard shared state transitions (such as lethal kill crediting) inside `#pragma omp critical(physi_io_kill)`.
4. **PhysiCell Studio & MultiCellDS Alignment:**
   - Every `<user_parameters>` tag must include valid `type`, `units`, and `description` attributes.
   - Every `<microenvironment_setup><variable>` must include `<Dirichlet_options>` (`xmin` through `zmax`).
   - Every `<cell_definition>` in a given XML must declare the exact same ordered `<custom_data>` variables so `save_PhysiCell_to_MultiCellDS_v2` exports cleanly.
5. **Stdlib-Only Python Tooling:** Keep `tests/` and `scripts/` free of third-party Python dependencies (`scipy`, `matplotlib`, etc.) so CI and researcher environments work out of the box.

## Running Tests Before Submitting a PR

From the root `PhysiCell/` directory:

```bash
# 1. Load and build with strict warning checks
make load PROJ=PhysiIO && make -j4
g++ -Wall -Wextra -Werror -std=c++11 -fopenmp -fsyntax-only ./custom_modules/physi_io.cpp ./custom_modules/custom.cpp

# 2. Run C++11 unit tests
g++ -std=c++11 -O2 -fopenmp -I. user_projects/PhysiIO/tests/test_physi_io_unit.cpp \
  physi_io.o BioFVM_*.o PhysiCell_*.o pugixml.o -o /tmp/test_physi_io_unit && /tmp/test_physi_io_unit

# 3. Run the end-to-end simulation & XML schema verification suite
python3 user_projects/PhysiIO/tests/verify_physi_io.py

# 4. Clean up the parent PhysiCell working tree
make reset && make data-cleanup && rm -f ./config/PhysiCell_settings_*.xml
```
