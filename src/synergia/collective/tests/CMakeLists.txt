add_executable(test_deposit test_deposit.cc ${test_main})
target_link_libraries(test_deposit PRIVATE synergia_collective ${testing_libs})
add_mpi_test(test_deposit 1)

add_executable(test_space_charge_3d_open_hockney_mpi
               test_space_charge_3d_open_hockney_mpi.cc ${test_main})
target_link_libraries(test_space_charge_3d_open_hockney_mpi
                      PRIVATE synergia_collective ${testing_libs})
add_mpi_test(test_space_charge_3d_open_hockney_mpi 1)

# The legacy rod fixtures use global particle indices and are one-rank only.
add_test(
  NAME test_space_charge_3d_open_hockney_mpi_2
  COMMAND
    ${CMAKE_COMMAND} -E env OMP_NUM_THREADS=1 OMP_PROC_BIND=spread
    OMP_PLACES=cores OMPI_MCA_rmaps_base_oversubscribe=true
    PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe
    ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
    $<TARGET_FILE:test_space_charge_3d_open_hockney_mpi> ${MPIEXEC_POSTFLAGS}
    "[rest_frame]")

add_executable(test_space_charge_3d_rectangular_mpi
               test_space_charge_3d_rectangular_mpi.cc ${test_main})
target_link_libraries(test_space_charge_3d_rectangular_mpi
                      PRIVATE synergia_collective ${testing_libs})
add_mpi_test(test_space_charge_3d_rectangular_mpi 1)

if(BUILD_PYTHON_BINDINGS)
  add_py_test(test_impedance_options.py)
  add_py_test(test_open_hockney_options.py)
  add_py_test(test_space_charge_3d_sphere.py)
endif()

if(${BUILD_FD_SPACE_CHARGE_SOLVER})
  add_executable(test_space_charge_3d_fd_mpi test_space_charge_3d_fd_mpi.cc
                                             ${test_main})
  target_link_libraries(test_space_charge_3d_fd_mpi PRIVATE synergia_collective
                                                            ${testing_libs})
  add_mpi_test(test_space_charge_3d_fd_mpi 1)

endif()
