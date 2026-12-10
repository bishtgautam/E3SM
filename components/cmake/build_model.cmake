# This function must be a macro so that it does not get its own scope.
# This way, changes to CMAKE_* vars affect the directory which is what
# we want.
macro(build_model COMP_CLASS COMP_NAME)

  # We want real variables, not macro expansions
  set(COMP_CLASS ${COMP_CLASS})
  set(COMP_NAME ${COMP_NAME})

  # We support component-specific configuration of flags, etc, so this setup
  # need to be done here.
  include(${SRCROOT}/components/cmake/common_setup.cmake)

  set(MODELCONF_DIR "${BUILDCONF}/${COMP_NAME}conf")

  # Load dependency search path.
  file(STRINGS ${MODELCONF_DIR}/Filepath FILEPATH_DIRS)
  set(CPP_DIRS ${FILEPATH_DIRS})
  list(APPEND CPP_DIRS ".")

  # Load cppdefs
  # Tries CIME_cppdefs first, and if the file does not exist then tries CCSM_cppdefs
  set(CIME_CPPDEFS_FILE "${MODELCONF_DIR}/CIME_cppdefs")
  set(CCSM_CPPDEFS_FILE "${MODELCONF_DIR}/CCSM_cppdefs")
  if (EXISTS ${CIME_CPPDEFS_FILE})
    file(READ ${CIME_CPPDEFS_FILE} CIME_CPPDEFS)
    string(STRIP "${CIME_CPPDEFS}" CIME_CPPDEFS)
    set(CPPDEFS "${CPPDEFS} ${CIME_CPPDEFS}")
  elseif (EXISTS ${CCSM_CPPDEFS_FILE})
    file(READ ${CCSM_CPPDEFS_FILE} CCSM_CPPDEFS)
    string(STRIP "${CCSM_CPPDEFS}" CCSM_CPPDEFS)
    set(CPPDEFS "${CPPDEFS} ${CCSM_CPPDEFS}")
  endif()

  if (COMP_NAME STREQUAL "cpl")
    list(APPEND INCLDIR "${EXEROOT}/cmake-bld/mpas-framework/src")
    foreach(ITEM IN LISTS COMP_CLASSES)
      list(APPEND INCLDIR "${EXEROOT}/cmake-bld/cmake/${ITEM}")
    endforeach()
  endif()

  #-------------------------------------------------------------------------------
  # Build & include dependency files
  #-------------------------------------------------------------------------------

  gather_sources("${FILEPATH_DIRS}" "${CIMEROOT}")
  set(SOURCES ${SOURCES_RESULT})
  set(GEN_F90_SOURCES ${GEN_F90_SOURCES_RESULT})

  foreach(ITEM IN LISTS CPP_DIRS)
    if (EXISTS ${ITEM})
      list(APPEND INCLDIR "${ITEM}")
    endif()
  endforeach()

  #-------------------------------------------------------------------------------
  # Cam needs some special handling for cosp and turning off opts for some files
  #-------------------------------------------------------------------------------

  if (COMP_NAME STREQUAL "eam")
    # These RRTMG files take an extraordinarily long time to compile with optimization.
    # Until mods are made to read the data from files, just remove optimization from
    # their compilation.
    set(NOOPT_FILES "eam/src/physics/rrtmg/ext/rrtmg_lw/rrtmg_lw_k_g.f90;eam/src/physics/rrtmg/ext/rrtmg_sw/rrtmg_sw_k_g.f90")

    if (USE_COSP)
      include(${PROJECT_SOURCE_DIR}/eam/src/physics/cosp2/Cosp.cmake)
    endif()

    # If YAKL is needed, then set YAKL CMake vars
    if (USE_YAKL)
      # YAKL_ARCH can be CUDA, HIP, SYCL, OPENMP45, or empty
      # USE_CUDA or USE_HIP are set through Macros.cmake
      if (USE_CUDA)
        set(YAKL_ARCH "CUDA")
        # CUDA_FLAGS is set through Macros.cmake
        # For instance: cime_config/machines/cmake_macros/gnugpu_summit.cmake
        set(YAKL_CUDA_FLAGS "${CPPDEFS} ${CUDA_FLAGS}")
      elseif (USE_HIP)
        set(YAKL_ARCH "HIP")
        # HIP_FLAGS are set through Macros.cmake
        # For instance: cime_config/machines/cmake_macros/crayclanggpu_frontier.cmake
        set(YAKL_HIP_FLAGS "${CPPDEFS} ${HIP_FLAGS}")
      elseif (USE_SYCL)
        set(YAKL_ARCH "SYCL")
        # SYCL_FLAGS is set through Macros.cmake
        # For instance: cime_config/machines/cmake_macros/oneapi-ifxgpu_sunspot.cmake
        set(YAKL_SYCL_FLAGS "${CPPDEFS} ${SYCL_FLAGS}")
      else()
        # For CPU C++ compilers duplicate flags are fine, the last ones win typically
        set(YAKL_CXX_FLAGS "${CPPDEFS} ${CMAKE_CXX_FLAGS}")
        set(YAKL_ARCH "")
      endif()
      message(STATUS "Building YAKL")
      # Build YAKL as a static library
      # YAKL_HOME is YAKL's source directlry
      set(YAKL_HOME ${CMAKE_CURRENT_SOURCE_DIR}/../../../externals/YAKL)
      # YAKL_BIN is where we're placing the YAKL library
      set(YAKL_BIN  ${CMAKE_CURRENT_BINARY_DIR}/yakl)
      # Build the YAKL static library
      add_subdirectory(${YAKL_HOME} ${YAKL_BIN})
      # Add the YAKL bin directory, mainly due to a Fortran module if it's needed
      include_directories(${YAKL_BIN})
    endif()

    # if samxx is needed, build samxx as a static library
    if (USE_SAMXX)
      message(STATUS "Building SAMXX")
      # SAMXX_HOME is where the samxx source code lives
      set(SAMXX_HOME ${CMAKE_CURRENT_SOURCE_DIR}/../../eam/src/physics/crm/samxx)
      # SAMXX_BIN is where the samxx library will live
      set(SAMXX_BIN  ${CMAKE_CURRENT_BINARY_DIR}/samxx)
      # Build the static samxx library
      add_subdirectory(${SAMXX_HOME} ${SAMXX_BIN})
      # Add samxx F90 files to the main E3SM build
      set(SOURCES ${SOURCES} cmake/atm/../../eam/src/physics/crm/samxx/cpp_interface_mod.F90
                             cmake/atm/../../eam/src/physics/crm/samxx/params.F90
                             cmake/atm/../../eam/src/physics/crm/crm_ecpp_output_module.F90 )
    endif()

    if (USE_PAM)
      message(STATUS "Building PAM")
      # PAM_HOME is where the samxx source code lives
      set(PAM_HOME ${CMAKE_CURRENT_SOURCE_DIR}/../../eam/src/physics/crm/pam)
      # PAM_BIN is where the samxx library will live
      set(PAM_BIN  ${CMAKE_CURRENT_BINARY_DIR}/pam)
      # Build the static samxx library
      add_subdirectory(${PAM_HOME} ${PAM_BIN})
      # Add samxx F90 files to the main E3SM build
      set(SOURCES ${SOURCES} cmake/atm/../../eam/src/physics/crm/pam/params.F90
                             cmake/atm/../../eam/src/physics/crm/crm_ecpp_output_module.F90
                             cmake/atm/../../eam/src/physics/crm/pam/pam_driver.F90)
      # Pam interface need to include modules from pam
      include_directories(${PAM_BIN}/external/pam_core)
    endif()

    # Add rrtmgp++ source code if asked for
    if (USE_RRTMGPXX)
      message(STATUS "Building RRTMGPXX")
      # For now, hardcode YAKL mode in rrtmgp
      set(RRTMGP_ENABLE_YAKL On)
      add_definitions("-DRRTMGP_ENABLE_YAKL")
      # Build the static rrtmgpxx library
      set(RRTMGPXX_BIN ${CMAKE_CURRENT_BINARY_DIR}/rrtmgp)
      add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../../eam/src/physics/rrtmgp/external/cpp ${RRTMGPXX_BIN})
      # Build the interface code
      set(RRTMGPXX_INTERFACE_BIN ${CMAKE_CURRENT_BINARY_DIR}/rrtmgp_interface)
      add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../../eam/src/physics/rrtmgp/cpp ${RRTMGPXX_INTERFACE_BIN})
      # Interface code needs some additional headers
      target_include_directories(rrtmgp_interface PRIVATE
          ${CMAKE_CURRENT_SOURCE_DIR}/../../eam/src/physics/rrtmgp/external/cpp/extensions/fluxes_byband
          ${CMAKE_CURRENT_SOURCE_DIR}/../../eam/src/physics/rrtmgp/external/cpp/extensions/cloud_optics
          ${CMAKE_CURRENT_SOURCE_DIR}/../../eam/src/physics/rrtmgp/cpp
      )
      # The interface code needs to know about the NETCDF includes defined
      # above. The easiest way I know of to do this is to pass all of the
      # accumulated includes to the target.
      # TODO: this can go away if the above NETCDF section is refactored to
      # use find_library instead of appending to INCLDIR.
      target_include_directories(rrtmgp_interface PRIVATE ${INCLDIR})
      # Add the source files for the interface code to the main E3SM build
      set(RRTMGPXX_F90 cmake/atm/../../eam/src/physics/rrtmgp/cpp/rrtmgp_interface.F90)
      set(SOURCES ${SOURCES} ${RRTMGPXX_F90})
    endif()
  endif()

  #-------------------------------------------------------------------------------
  # iac needs specific compile flags and libraries
  # try adding them here
  #-------------------------------------------------------------------------------

  if (COMP_NAME STREQUAL "gcam")
    set(CXXFLAGS "${CXXFLAGS} -DGCAM_PARALLEL_ENABLED=0")
  endif()
  
  #-------------------------------------------------------------------------------
  # WW3 needs some special handling of files based on the switches provided
  #-------------------------------------------------------------------------------
  if (COMP_NAME STREQUAL "ww3")
    include(${PROJECT_SOURCE_DIR}/ww3/src/ww3_utils.cmake)
    # cull the sources lists based on switches
    cull_sources_from_switches("${SOURCES}" "${GEN_F90_SOURCES}")
    # reset the local variables based on the culled lists
    set(SOURCES ${SOURCES_CULLED})

    list(LENGTH SOURCES ORIGINAL_LENGTH)
    #message(FATAL_ERROR "ORIGINAL_LENGTH=${ORIGINAL_LENGTH}")
  endif()

  #-------------------------------------------------------------------------------
  # create list of component libraries - hard-wired for current e3sm components
  #-------------------------------------------------------------------------------

  # do the necessary genf90s
  foreach (SRC_FILE IN LISTS GEN_F90_SOURCES)
    get_filename_component(BASENAME ${SRC_FILE} NAME)
    add_custom_command (
      OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/${BASENAME}
      COMMAND ${CIMEROOT}/CIME/non_py/externals/genf90/genf90.pl
      ${PROJECT_SOURCE_DIR}/${SRC_FILE}.in > ${CMAKE_CURRENT_BINARY_DIR}/${BASENAME}
      DEPENDS ${PROJECT_SOURCE_DIR}/${SRC_FILE}.in genf90)
    list(REMOVE_ITEM SOURCES ${SRC_FILE})
    list(APPEND SOURCES ${CMAKE_CURRENT_BINARY_DIR}/${BASENAME})
  endforeach ()

  # Set special fixed/free compiler flags for non-cosp fortran files. This logic
  # can maybe be replaced/reworked once we have Fortran_FORMAT property
  # working
  foreach (SOURCE_FILE IN LISTS SOURCES)
    get_filename_component(SOURCE_EXT ${SOURCE_FILE} EXT)

    # Cosp manages its own flags
    if (NOT SOURCE_FILE IN_LIST COSP_SOURCES)
      # Flags are slightly different for different fortran extensions
      if (SOURCE_EXT STREQUAL ".F" OR SOURCE_EXT STREQUAL ".f")
        e3sm_set_source_property(${SOURCE_FILE} Fortran_FORMAT FIXED FALSE)
      elseif (SOURCE_EXT STREQUAL ".f90")
        e3sm_set_source_property(${SOURCE_FILE} Fortran_FORMAT FREE FALSE)
      elseif (SOURCE_EXT STREQUAL ".F90")
        e3sm_set_source_property(${SOURCE_FILE} Fortran_FORMAT FREE FALSE)
        e3sm_add_flags(${SOURCE_FILE} "${CONTIGUOUS_FLAG}")
      endif()
    endif()
  endforeach()

  # Load machine/compiler specific settings
  if (COMP_NAME STREQUAL "csm_share")
    # csm_share uses special Depends files, not customizable per case
    set(DEPENDS_LOC "${SRCROOT}/share")
  else()
    set(DEPENDS_LOC "${CASEROOT}")
  endif()

  set(COMPILER_SPECIFIC_DEPENDS ${DEPENDS_LOC}/Depends.${COMPILER}.cmake)
  set(MACHINE_SPECIFIC_DEPENDS ${DEPENDS_LOC}/Depends.${MACH}.cmake)
  set(PLATFORM_SPECIFIC_DEPENDS ${DEPENDS_LOC}/Depends.${MACH}.${COMPILER}.cmake)
  set(TRY_TO_LOAD ${COMPILER_SPECIFIC_DEPENDS} ${MACHINE_SPECIFIC_DEPENDS} ${PLATFORM_SPECIFIC_DEPENDS})
  foreach(ITEM IN LISTS TRY_TO_LOAD)
    if (EXISTS ${ITEM})
      include(${ITEM})
    endif()
  endforeach()

  # Disable optimizations on some files that would take too long to compile, expect these to all be fortran files
  foreach (SOURCE_FILE IN LISTS NOOPT_FILES)
    e3sm_deoptimize_file("${SOURCE_FILE}")
  endforeach()

  #-------------------------------------------------------------------------------
  # build rules:
  #-------------------------------------------------------------------------------

  foreach(ITEM IN LISTS SOURCES)
    if (ITEM MATCHES "${CMAKE_BINARY_DIR}/.*") # is generated
      list(APPEND REAL_SOURCES ${ITEM})
    else()
      list(APPEND REAL_SOURCES "${PROJECT_SOURCE_DIR}/${ITEM}")
    endif()
  endforeach()

  if (COMP_NAME STREQUAL "cpl")
    set(TARGET_NAME "${CIME_MODEL}.exe")
    add_executable(${TARGET_NAME})
    target_sources(${TARGET_NAME} PRIVATE ${REAL_SOURCES})

    foreach(ITEM IN LISTS COMP_CLASSES)
      if (NOT ITEM STREQUAL "cpl")
        target_link_libraries(${TARGET_NAME} ${ITEM})
      endif()
    endforeach()

    if (TARGET hdf5 AND MPILIB STREQUAL "openmpi" AND MACH MATCHES "^(pm|muller|alvarez)-")
      target_link_libraries(${TARGET_NAME} hdf5)
    endif()

    # driver-mct/main sources (e.g. cime_comp_mod.F90) use netcdf directly, but
    # the component libraries only link netcdf PRIVATEly (via csm_share), so
    # its usage requirements (e.g. include dirs for netcdf.mod) do not
    # propagate up to this exe target. Pull in just the include dirs here.
    #
    # Deliberately NOT using target_link_libraries(${TARGET_NAME} netcdf):
    # CMake treats "netcdf" as a single graph node, so linking it directly to
    # this executable pins its (and PnetCDF's) position to wherever it's
    # first encountered, ahead of the component libraries below that also
    # transitively link it via csm_share -> spio. But piof/pioc (also pulled
    # in via csm_share -> spio) reference PnetCDF symbols, so libpnetcdf.a
    # must come after them on the link line, or the linker drops its symbols
    # before piof/pioc need them. Only requesting the include dirs avoids
    # adding that extra, mis-ordering link edge, while the link libraries
    # still reach this target correctly ordered via csm_share -> spio.
    find_package(NETCDF REQUIRED)
    get_target_property(NETCDF_INTERFACE_INCLUDE_DIRS netcdf INTERFACE_INCLUDE_DIRECTORIES)
    target_include_directories(${TARGET_NAME} PRIVATE ${NETCDF_INTERFACE_INCLUDE_DIRS})

    if (USE_MOAB)
      target_link_libraries(${TARGET_NAME} ${MOAB_LIBRARIES})
      target_include_directories(${TARGET_NAME} PRIVATE ${MOAB_INCLUDE_DIRS})
    endif()

    # Make sure we link blas/lapack
    if (NOT DEFINED ENV{SKIP_BLAS})
      target_link_libraries(${TARGET_NAME} LAPACK::LAPACK)
    endif()

    if (E3SM_LINK_WITH_FORTRAN)
      set_target_properties(${TARGET_NAME} PROPERTIES LINKER_LANGUAGE Fortran)

      # A bit hacky, some platforms need help with the fortran linker
      if (COMPILER STREQUAL "intel")
        string(APPEND CMAKE_EXE_LINKER_FLAGS " -cxxlib")
      endif()

    else()
      set_target_properties(${TARGET_NAME} PROPERTIES LINKER_LANGUAGE CXX)

      if (COMPILER STREQUAL "intelgpu")
        string(APPEND CMAKE_EXE_LINKER_FLAGS " -Wl,-\-defsym,main=MAIN_\_ -lifcore -fsycl -Xsycl-target-backend \"-device pvc\" ")
      endif()

    endif()

  else()
    set(TARGET_NAME ${COMP_CLASS})
    add_library(${TARGET_NAME})
    target_sources(${TARGET_NAME} PRIVATE ${REAL_SOURCES})
    if (COMP_NAME STREQUAL "csm_share")
      find_package(NETCDF REQUIRED)
      target_link_libraries(${TARGET_NAME} PRIVATE netcdf)
      if (USE_MOAB)
        target_link_libraries(${TARGET_NAME} PRIVATE ${MOAB_LIBRARIES})
        target_include_directories(${TARGET_NAME} PRIVATE ${MOAB_INCLUDE_DIRS})
      endif()
    else()
      target_link_libraries(${TARGET_NAME} PRIVATE csm_share)
      if (COMP_NAME STREQUAL "eam")
        if (USE_YAKL)
          target_link_libraries(${TARGET_NAME} PRIVATE yakl yakl_fortran_interface)
        endif()
        if (USE_SAMXX)
          target_link_libraries(${TARGET_NAME} PRIVATE samxx)
        endif()
        if (USE_PAM)
          target_link_libraries(${TARGET_NAME} PRIVATE pam_driver)
        endif()
        if (USE_RRTMGPXX)
          target_link_libraries(${TARGET_NAME} PRIVATE rrtmgp rrtmgp_interface)
        endif()
      endif()
      if (COMP_NAME STREQUAL "elm")
        if (USE_PETSC)
          target_link_libraries(${TARGET_NAME} PRIVATE "${PETSC_LIBRARIES}")
          target_include_directories(${TARGET_NAME} PRIVATE "${PETSC_INCLUDES}")
        endif()
        if (USE_MOAB)
          target_link_libraries(${TARGET_NAME} PRIVATE ${MOAB_LIBRARIES})
          target_include_directories(${TARGET_NAME} PRIVATE ${MOAB_INCLUDE_DIRS})
        endif()
      endif()
      if (COMP_NAME STREQUAL "rdycore")
        target_include_directories(${TARGET_NAME} PRIVATE "$ENV{PETSC_DIR}/include")
        target_include_directories(${TARGET_NAME} PRIVATE "$ENV{PETSC_DIR}/$ENV{PETSC_ARCH}/include")
        target_link_libraries(${TARGET_NAME} PRIVATE rdycore_f90)
      endif()
      if (COMP_NAME STREQUAL "kelm")
        # kELM's Kokkos/C++ library, built from its submodule as part of this
        # build. Kokkos itself comes from EKAT: uses_kokkos() in
        # cime/CIME/build.py returns true for COMP_LND=kelm, so USE_KOKKOS is
        # set, EKAT is built in the sharedlibs, and Kokkos::kokkos exists by the
        # time we get here. kELM's own CMakeLists detects that target and skips
        # its bundled copy (see the KELM_STANDALONE guard there); both are the
        # same E3SM-Project/kokkos fork at 4.5.1.
        if (NOT TARGET Kokkos::kokkos)
          message(FATAL_ERROR
            "kelm requires Kokkos, but target Kokkos::kokkos does not exist. "
            "USE_KOKKOS should have been set for this case by uses_kokkos() in "
            "cime/CIME/build.py.")
        endif()
        set(KELM_LIB_DIR "${PROJECT_SOURCE_DIR}/kelm/external_models/kelm")
        if (NOT EXISTS "${KELM_LIB_DIR}/CMakeLists.txt")
          message(FATAL_ERROR
            "kELM C++ library not found at ${KELM_LIB_DIR}. Initialize the "
            "submodule with: git submodule update --init --recursive "
            "components/kelm/external_models/kelm")
        endif()
        # kELM's C++ timers go through Pacer, on the driver's GPTL (whose
        # gptl.h is installed in the shared include directory). Pacer is
        # compiled into libkelm; a second user of share/pacer in the same
        # executable would want a shared pacer target instead.
        set(KELM_PACER_DIR "${PROJECT_SOURCE_DIR}/../share/pacer")
        set(KELM_GPTL_INCLUDE_DIRS "${INSTALL_SHAREDPATH}/include")
        # KELM_EXEC_SPACE (env_build.xml, passed by kelm's buildlib_cmake):
        # host runs kELM's kernels on the CPU while EAMxx and RDycore keep
        # the GPU, all through the one Kokkos runtime.
        if (KELM_EXEC_SPACE STREQUAL "host")
          set(KELM_USE_HOST ON)
        else()
          set(KELM_USE_HOST OFF)
        endif()
        message(STATUS "kELM: KELM_EXEC_SPACE=${KELM_EXEC_SPACE}")
        add_subdirectory(${KELM_LIB_DIR} kelm-lib)
        # kelm         -> libkelm.a         (C++ kernels + C API)
        # kelm_fortran -> libkelm_fortran.a (iso_c_binding wrappers; supplies
        #                  the kelm_mod and kelm_kokkos_interface .mod files
        #                  that components/kelm/src/main/kelmMod.F90 uses)
        target_link_libraries(${TARGET_NAME} PRIVATE kelm_fortran kelm)
        # kelmMod.F90 does `use kelm_mod` / `use kelm_kokkos_interface`, so
        # this target needs kELM's Fortran module directory on its include
        # path. Read it off the target rather than reconstructing the path, so
        # it stays correct if kELM changes where it writes .mod files.
        get_target_property(KELM_MOD_DIR kelm_fortran Fortran_MODULE_DIRECTORY)
        if (NOT KELM_MOD_DIR)
          message(FATAL_ERROR
            "kelm_fortran has no Fortran_MODULE_DIRECTORY property; cannot "
            "locate kELM .mod files.")
        endif()
        target_include_directories(${TARGET_NAME} PRIVATE "${KELM_MOD_DIR}")
        add_dependencies(${TARGET_NAME} kelm_fortran)

        # Standalone perf driver (plan Stage 6.8): the coupled path without
        # the coupler, linked against this very lnd library so its compilers,
        # flags and libraries are the case's. Not part of case.build; build it
        # after one with `make kelm_perf` in ${EXEROOT}/cmake-bld, which
        # writes ${EXEROOT}/kelm_perf.
        set(KELM_PERF_DIR "${PROJECT_SOURCE_DIR}/kelm/src/perf")
        add_executable(kelm_perf EXCLUDE_FROM_ALL
          "${KELM_PERF_DIR}/kelmPerfForcingMod.F90"
          "${KELM_PERF_DIR}/kelmPerfCheckMod.F90"
          "${KELM_PERF_DIR}/kelm_perf.F90")
        set_target_properties(kelm_perf PROPERTIES
          Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/kelm_perf_mod")
        target_include_directories(kelm_perf PRIVATE
          "${CMAKE_CURRENT_BINARY_DIR}" "${KELM_MOD_DIR}" ${INCLDIR})
        separate_arguments(KELM_PERF_CPPDEFS UNIX_COMMAND "${CPPDEFS}")
        target_compile_definitions(kelm_perf PRIVATE ${KELM_PERF_CPPDEFS})
        find_package(NETCDF REQUIRED)
        target_link_libraries(kelm_perf ${TARGET_NAME} kelm_fortran kelm csm_share netcdf)
        if (USE_KOKKOS)
          target_link_libraries(kelm_perf Kokkos::kokkos)
        endif()
        if (NOT DEFINED ENV{SKIP_BLAS})
          target_link_libraries(kelm_perf LAPACK::LAPACK)
        endif()
        if (E3SM_LINK_WITH_FORTRAN)
          set_target_properties(kelm_perf PROPERTIES LINKER_LANGUAGE Fortran)
        else()
          set_target_properties(kelm_perf PROPERTIES LINKER_LANGUAGE CXX)
        endif()
      endif()
      if (COMP_NAME STREQUAL "ww3")

        set(WW3_SRC_DIR "${PROJECT_SOURCE_DIR}/ww3/src/WW3/model/src")

        #-------------------------
        # Determine compile definitions for wav
        #-------------------------
        foreach(switch ${switches})
          target_compile_definitions("${TARGET_NAME}" PUBLIC W3_${switch})
        endforeach()

        set_property(SOURCE "${WW3_SRC_DIR}/w3initmd.F90" APPEND PROPERTY COMPILE_DEFINITIONS "__WW3_SWITCHES__=\'\'")

        #add_executable(ww3_ounf "${WW3_SRC_DIR}/ww3_ounf.F90")
        #target_link_libraries(ww3_ounf "${TARGET_NAME}")
      endif()
      if (USE_KOKKOS)
        target_link_libraries (${TARGET_NAME} PRIVATE Kokkos::kokkos)
      endif ()
    endif()
  endif()

  # Subtle: In order for fortran dependency scanning to work, our CPPFPP/DEFS must be registered
  # as COMPILE_DEFINITIONS, not simple added via CMAKE_Fortran_Flags. Also, CPPDEFS *must*
  # be provided as a list, not a whitespace-separated string; otherwise, things get wonky.
  separate_arguments(CPPDEFS_LIST UNIX_COMMAND "${CPPDEFS}")
  target_compile_definitions(${TARGET_NAME} PRIVATE ${CPPDEFS_LIST})
  add_dependencies(${TARGET_NAME} genf90)

  # Set flags for target
  target_include_directories(${TARGET_NAME} PRIVATE ${INCLDIR})

endmacro(build_model)
