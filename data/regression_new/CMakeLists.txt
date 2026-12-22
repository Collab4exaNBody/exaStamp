# Regression tests for compute_cnp and compute_carbon_lae (compare.py checks the values)
# Layout: analysis_particle/<operator>/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/analysis_particle/cnp")
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/analysis_particle/carbon_lae")
# stats_file time series of the analysis operators (check_stats.py checks the values)
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/analysis_particle/stats_files")

# Regression tests for testing analytics library
# Layout: analytics/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/analytics")

# Regression tests for testing boundary_conditions
# Layout: boundary_conditions/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/boundary_conditions")

# Regression tests for testing local average
# Layout: compute_local_average/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/compute_local_average")

# Regression tests for testing compute local strain
# Layout: compute_local_strain/<variant>.msp
# WARNING : this depends on onika bugfix-xs_data_move branch
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/compute_local_strain")

# Regression tests for the unified compute_descriptor_<family>/write_descriptor_<family> pipeline
# (SNAP/POD/k2b/MTP per-atom + SNAP/POD/k2b global design-matrix descriptor tests)
# Layout: compute_descriptor/<testcase>/<variant>.msp
AddRegressionTestSimple("${CMAKE_CURRENT_SOURCE_DIR}/compute_descriptor")

# Regression tests for testing generic_vec3 operators
# Layout: boundary_conditions/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/constraints/generic_vec3")

# Regression tests for testing wall-related operators
# Layout: boundary_conditions/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/constraints/walls")

# Regression tests for testing deterministic noise related operators
# Layout: boundary_conditions/<variant>.msp
AddRegressionTestSimple("${CMAKE_CURRENT_SOURCE_DIR}/deterministic")

# Regression tests for testing domain-related operators
# Layout: boundary_conditions/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/domain")

# Regression tests for flexible molecules
# Layout: flexible_molecule/<testcase>/<variant>.msp
#AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/flexible_molecule/molbonds")
#AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/flexible_molecule/molperf")
#AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/flexible_molecule/molstampv4")
#AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/flexible_molecule/molxyz")
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/flexible_molecule/polybutadiene")
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/flexible_molecule/tetrahydrofurane")
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/flexible_molecule/triaminotrinitrobenzene")

# Regression tests for testing input output operators for atoms
# Layout: compute_local_strain/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/io_atoms")

# Usage examples of the aio-based atom readers (read_lammps_data, read_extxyz, read_lammps_dump, read_hdf5)
# Layout: io_aio/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/io_aio")

# Regression tests for testing input output operators for rigid molecules
# Layout: compute_local_strain/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/io_rigid_molecules")

# Regression tests for testing lattice operators
# Layout: compute_local_strain/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/lattice")

# Regression tests for MLIPs
AddRegressionTestSimple("${CMAKE_CURRENT_SOURCE_DIR}/mliaps")

# Regression tests for numerical schemes (nve, nvt, npt)
# Layout: numerical_schemes/<testcase>/<variant>.msp
AddRegressionTestSimple("${CMAKE_CURRENT_SOURCE_DIR}/numerical_schemes")

# Regression tests for testing particle regions
# Layout: compute_local_strain/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/particle_regions")

# Regression tests for pair potentials
# Layout: potentials/pair/<testcase>/<variant>.msp
AddRegressionTestSimple("${CMAKE_CURRENT_SOURCE_DIR}/potentials/pair")

# Regression tests for coulombic operators (wolf, dsf, rf, ewald), run-only on 768 atoms of UO2
# Layout: potentials/coulombic/<variant>.msp ; lammps_validation/ (accuracy vs LAMMPS, run by hand) is not registered
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/potentials/coulombic")

# OpenKIM interface: each case runs an OpenKIM model (kim.msp) and the native exaStamp potential with the same
# parameters (native.msp) against the same references. Needs EXASTAMP_KIM_BUILD and the models installed
# (kim-api-collections-management install user <model>, names in each kim.msp)
# Layout: potentials/kim/<testcase>/<variant>.msp
if(EXASTAMP_KIM_BUILD)
  AddRegressionTestSimple("${CMAKE_CURRENT_SOURCE_DIR}/potentials/kim")
endif()

# Regression tests for eam potentials
# Layout: potentials/eam/<testcase>/<variant>.msp
AddRegressionTestSimple("${CMAKE_CURRENT_SOURCE_DIR}/potentials/eam")

# Regression tests for eam potentials
# Layout: potentials/eam/<testcase>/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/random")

# Regression tests for REBO
# Layout: potentials/eam/<testcase>/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/rebo")

# Regression tests for rigid molecules
# Layout: rigid_molecule/<testcase>/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/rigid_molecule/H2O")
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/rigid_molecule/O2")

# Regression tests for TTM
# Layout: potentials/ttm/<testcase>/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/ttm")

# Regression tests for applied deformation using xform_function
# Layout: potentials/eam/<testcase>/<variant>.msp
AddRegressionTestFlat("${CMAKE_CURRENT_SOURCE_DIR}/xform_function")
# Physics regression collection: one case per interatomic potential, noisy start, 10 steps,
# compared to committed references (check_values + check_thermodynamic_state), see physics_regression/README.md
# Layout: physics_regression/<case>/run.msp
AddRegressionTestSimple("${CMAKE_CURRENT_SOURCE_DIR}/physics_regression")
