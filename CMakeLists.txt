cmake_minimum_required(VERSION 3.20)

project(recom LANGUAGES Fortran)
find_package(MPI REQUIRED)

# Get the list of Fortran sources in the folder
file(GLOB_RECURSE SOURCES "*.?90")

# __recom is required because recom_sinking relies on this definition.
# __usetp must match the definition fesom's own src/CMakeLists.txt adds to the
# fesom target whenever RECOM_COUPLED is on (this subdirectory is only ever
# added under that same condition, see src/CMakeLists.txt). Without it, the
# __usetp-guarded Benthos_tr buffering in recom_sinking.F90 compiles out here
# even though oce_ale_tracer.F90 (built into the fesom target) still expects
# it: the sinking code silently falls back to writing straight into Benthos
# instead, which is only actually correct when num_fesom_groups==1 (with more
# than one group, each group's tr_num range only covers a subset of the
# sinking tracers, and the Benthos_tr cross-group merge that was supposed to
# fill in the rest never receives anything to merge).
add_compile_definitions(__recom __usetp)
# the coupling macros of FESOM (target_compile_definitions PRIVATE) do not reach
# this library, so they are repeated here
if(FESOM_COUPLED)
    add_compile_definitions(__oasis)
endif()
if(OIFS_COUPLED)
    add_compile_definitions(__oifs)
endif()
if(SEAICE_TRACERS)
    add_compile_definitions(__seaice_tracers)
endif()
if(USE_YAC)
    # update_atm_forcing_yac fills neither press_air nor u_wind, v_wind, and no atmospheric
    # CO2 is received: REcoM would run with zero sea-level pressure and wind
    message(FATAL_ERROR "REcoM coupled via YAC (USE_YAC) is not supported: sea-level pressure, "
                        "10 m wind and atmospheric CO2 are not passed from the YAC coupling")
endif()

# Create the target library for REcoM and add its dependencies
add_library(recom STATIC ${SOURCES})

# CMAKE_Fortran_COMPILER_ID will also work if a wrapper is being used (e.g. mpif90 wraps ifort -> compiler id is Intel)
if(${CMAKE_Fortran_COMPILER_ID} STREQUAL  Intel OR ${CMAKE_Fortran_COMPILER_ID} STREQUAL  IntelLLVM )

    # Base compiler flags
    target_compile_options(${PROJECT_NAME} PRIVATE -O3 -r8 -i4 -fp-model precise -no-prec-div -fimf-use-svml -init=zero -no-wrap-margin -fpe0 -fpp)
    target_compile_options(${PROJECT_NAME} PRIVATE -march=core-avx2 -fPIC -qopt-malloc-options=2 -qopt-prefetch=5 -unroll-aggressive)

    # compiler flags not supported by IntelLLVM
    if(${CMAKE_Fortran_COMPILER_ID} STREQUAL  Intel )
        target_compile_options(${PROJECT_NAME} PRIVATE -no-prec-sqrt -ip )
    endif()

elseif(${CMAKE_Fortran_COMPILER_ID} STREQUAL  GNU )

    # Sets the fortran flag to allow files with no line length limit
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -ffree-line-length-none")
    # REcoM is real64 throughout and relies on zero-initialised locals, as with
    # -r8 -init=zero for Intel: promote the default real kind (unsuffixed
    # literals such as 1.0/3.0) and zero locals in every GNU build, not only in CI
    # and independent of FESOM's USE_SINGLE_PRECISION
    target_compile_options(recom PRIVATE -ffree-line-length-none -fdefault-real-8 -fdefault-double-8
        -finit-local-zero -cpp)

endif()

if(DEFINED ENV{GITHUB_ACTIONS})

    if(${CMAKE_Fortran_COMPILER_ID} STREQUAL  GNU )
        target_compile_options(recom PRIVATE -O2 -g -fbacktrace -ffloat-store -finline-functions -fimplicit-none)
    endif()

endif()

target_link_libraries(recom PUBLIC MPI::MPI_Fortran)
