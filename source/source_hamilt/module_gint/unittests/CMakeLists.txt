if(ENABLE_MPI)
  set(mpi_main ../../../source_base/test/mpi_test_main.cpp)
endif()
addtest(
  TARGET MODULE_GINT_slab_layout
  LIBS parameter base device planewave
  SOURCES test_gint_slab_layout.cpp ../gint_slab_layout.cpp
          ../test/tmp_mocks.cpp ${mpi_main})
set_tests_properties(MODULE_GINT_slab_layout PROPERTIES ENVIRONMENT
                                                        "OMP_NUM_THREADS=1")

if(ENABLE_MPI)
  foreach(ranks IN ITEMS 3 4)
    add_test(
      NAME MODULE_GINT_slab_layout_mpi_${ranks}
      COMMAND
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks}
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:MODULE_GINT_slab_layout>
        ${MPIEXEC_POSTFLAGS})
    set_tests_properties(
      MODULE_GINT_slab_layout_mpi_${ranks}
      PROPERTIES PROCESSORS ${ranks} TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1")
  endforeach()
endif()

addtest(
  TARGET MODULE_GINT_grid_support
  SOURCES test_grid_support.cpp)
set_tests_properties(MODULE_GINT_grid_support PROPERTIES ENVIRONMENT
                                                         "OMP_NUM_THREADS=1")

set(gint_common_spinor_sources
    test_gint_common.cpp
    ../gint_common.cpp
    ../test/tmp_mocks.cpp
    ../../../source_hamilt/module_hcontainer/base_matrix.cpp
    ../../../source_hamilt/module_hcontainer/hcontainer.cpp
    ../../../source_hamilt/module_hcontainer/atom_pair.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp)
if(ENABLE_MPI)
  list(
    APPEND
    gint_common_spinor_sources
    ../../../source_hamilt/module_hcontainer/func_transfer.cpp
    ../../../source_hamilt/module_hcontainer/transfer.cpp
    ${mpi_main})
endif()

addtest(
  TARGET MODULE_GINT_common_spinor
  LIBS parameter psi base device
  SOURCES ${gint_common_spinor_sources})
set_tests_properties(MODULE_GINT_common_spinor PROPERTIES ENVIRONMENT
                                                          "OMP_NUM_THREADS=1")

if(ENABLE_MPI)
  foreach(ranks IN ITEMS 2 4)
    add_test(
      NAME MODULE_GINT_common_spinor_mpi_${ranks}
      COMMAND
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks}
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:MODULE_GINT_common_spinor>
        ${MPIEXEC_POSTFLAGS})
    set_tests_properties(
      MODULE_GINT_common_spinor_mpi_${ranks}
      PROPERTIES PROCESSORS ${ranks} TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1")
  endforeach()
endif()
