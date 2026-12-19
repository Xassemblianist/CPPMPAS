# SPDX-License-Identifier: GPL-3.0-or-later
cmake_minimum_required(VERSION 3.24)

# Flags that change floating-point results, refused wherever they appear. Each is matched as a whole flag: the
# character before it and the one after it must separate flags (blank, tab, ',', ';', a generator expression's ':' or
# '>', a quote; '=' before it for -Xcompiler=...), so -fno-fast-math, -fsigned-zeros, -mno-fma or --fmad=false never
# match. The host compiler's (also when nvcc passes them on through -Xcompiler / --compiler-options, '=' or a blank,
# comma lists): -Ofast, fast-math and the flags it implies that change results, -fno-signed-zeros, complex arithmetic
# without the range checks, FMA contraction (any -ffp-contract but off), FMA instructions (-mfma, any -march), x87
# arithmetic (-mfpmath with 387, -m32, -mx32, -mno-sse, -mno-sse2, -fexcess-precision=fast). nvcc's (and ptxas's
# through -Xptxas): --use_fast_math, --fmad=true, --ftz=true, --prec-div=false, --prec-sqrt=false, with '=' or a
# blank, one dash or two.
set(_cppmpas_sep "[ \t,;:=>\"']")
set(_cppmpas_end "[ \t,;>\"']")
set(_cppmpas_val "[^ \t,;>\"']")
set(_cppmpas_fp_bad "${_cppmpas_sep}(-Ofast|-ffast-math|-funsafe-math-optimizations|-fassociative-math|-freciprocal-math|-ffinite-math-only|-fno-signed-zeros|-fcx-limited-range|-ffp-contract=(fast|on)${_cppmpas_val}*|-mfma4?|-march=${_cppmpas_val}+|-mfpmath=${_cppmpas_val}*387${_cppmpas_val}*|-m32|-mx32|-mno-sse2?|-fexcess-precision=fast|-?-use_fast_math|-?-fmad[= ]+(true|1)|-?-ftz[= ]+(true|1)|-?-prec-div[= ]+(false|0)|-?-prec-sqrt[= ]+(false|0))${_cppmpas_end}")
# cppmpas_check_fp_flags(<where> <flags>): FATAL_ERROR when <flags> (a command-line string or a CMake list, generator
# expressions included) hold a refused flag
function(cppmpas_check_fp_flags where flags)
  if(" ${flags} " MATCHES "${_cppmpas_fp_bad}")
    message(FATAL_ERROR "${where}: '${CMAKE_MATCH_1}' changes the floating-point results (CPPMPAS needs strict IEEE)")
  endif()
endfunction()
# every CMAKE_<LANG>_FLAGS, CMAKE_<LANG>_FLAGS_<CONFIG> (any configuration, also one not in
# CMAKE_CONFIGURATION_TYPES) and CMAKE_<KIND>_LINKER_FLAGS[_<CONFIG>] (-ffast-math at the link adds crtfastmath.o,
# which sets flush-to-zero), whether CUDA is enabled or not, the environment flags CMake starts them from (CXXFLAGS,
# CFLAGS, CUDAFLAGS, FFLAGS, LDFLAGS) and nvcc's own (NVCC_PREPEND_FLAGS, NVCC_APPEND_FLAGS)
function(cppmpas_check_fp_variables)
  get_cmake_property(_vars VARIABLES)
  foreach(_v IN LISTS _vars)
    if(_v MATCHES "^CMAKE_[A-Za-z]+_FLAGS(_[A-Za-z0-9_]+)?$" OR _v MATCHES "^CMAKE_[A-Z]+_LINKER_FLAGS(_[A-Za-z0-9_]+)?$")
      cppmpas_check_fp_flags("${_v}" "${${_v}}")
      # the flag variables are the user's and CMake's (cache entries): a value in this scope that differs from the
      # cache entry was set by a CMake file of the project (in any spelling: a quoted or computed name, a wrapper),
      # which would replace them (CMake's -DNDEBUG of Release, the user's flags) without a refused flag to see
      if(DEFINED CACHE{${_v}} AND NOT "${${_v}}" STREQUAL "$CACHE{${_v}}")
        message(FATAL_ERROR "CPPMPAS: ${_v} is '${${_v}}' here but '$CACHE{${_v}}' in the cache: a CMake file of the "
          "project set it; the project's flags are compile options (add_compile_options, target_compile_options)")
      endif()
      # a CACHE ... FORCE write updates $CACHE{...} itself: snapshot each cache entry on first sight (before
      # project(): the user's -D or an existing cache, kept as they are; first seen after project() or
      # enable_language(): CMake created it in this run, from its *_INIT). PROJECT_NAME, not CMAKE_PROJECT_NAME:
      # the latter is a cache entry, defined before project() on every re-configure
      if(DEFINED CACHE{${_v}})
        get_property(_cppmpas_seen GLOBAL PROPERTY "_cppmpas_cache_seen_${_v}")
        if(_cppmpas_seen)
          get_property(_cppmpas_orig GLOBAL PROPERTY "_cppmpas_cache_${_v}")
          if(NOT "$CACHE{${_v}}" STREQUAL "${_cppmpas_orig}")
            message(FATAL_ERROR "CPPMPAS: ${_v} in the cache changed from '${_cppmpas_orig}' to '$CACHE{${_v}}': a "
              "CMake file of the project forced it; the project's flags are compile options (add_compile_options, target_compile_options)")
          endif()
        else()
          if(DEFINED PROJECT_NAME)
            string(STRIP "${${_v}_INIT}" _cppmpas_init)
            if(NOT "$CACHE{${_v}}" STREQUAL "${_cppmpas_init}")
              message(FATAL_ERROR "CPPMPAS: ${_v} in the cache is '$CACHE{${_v}}' but CMake initialised it to '${_cppmpas_init}': "
                "a CMake file forced it; the project's flags are compile options (add_compile_options, target_compile_options)")
            endif()
          endif()
          set_property(GLOBAL PROPERTY "_cppmpas_cache_${_v}" "$CACHE{${_v}}")
          set_property(GLOBAL PROPERTY "_cppmpas_cache_seen_${_v}" 1)
        endif()
      endif()
    endif()
  endforeach()
  foreach(_e IN ITEMS CXXFLAGS CFLAGS CUDAFLAGS FFLAGS LDFLAGS NVCC_PREPEND_FLAGS NVCC_APPEND_FLAGS)
    cppmpas_check_fp_flags("environment ${_e}" "$ENV{${_e}}")
  endforeach()
endfunction()
# the compile and link options of every directory, every target (and the imported ones the top-level directory sees)
# and every source file of a target, from the top-level directory down
function(cppmpas_check_fp_directory dir)
  foreach(_p IN ITEMS COMPILE_OPTIONS LINK_OPTIONS)
    get_property(_x DIRECTORY "${dir}" PROPERTY ${_p})
    cppmpas_check_fp_flags("directory ${dir} ${_p}" "${_x}")
  endforeach()
  get_property(_targets DIRECTORY "${dir}" PROPERTY BUILDSYSTEM_TARGETS)
  get_property(_imported DIRECTORY "${dir}" PROPERTY IMPORTED_TARGETS)
  foreach(_t IN LISTS _targets _imported)
    if(NOT TARGET ${_t})  # an imported target that is not global is seen only in and below its own directory
      continue()
    endif()
    foreach(_p IN ITEMS COMPILE_OPTIONS INTERFACE_COMPILE_OPTIONS COMPILE_FLAGS LINK_OPTIONS INTERFACE_LINK_OPTIONS
                        LINK_FLAGS STATIC_LIBRARY_OPTIONS)
      get_property(_x TARGET ${_t} PROPERTY ${_p})
      cppmpas_check_fp_flags("target ${_t} ${_p}" "${_x}")
    endforeach()
    get_property(_is_imported TARGET ${_t} PROPERTY IMPORTED)
    if(_is_imported)
      continue()
    endif()
    get_property(_srcs TARGET ${_t} PROPERTY SOURCES)
    foreach(_s IN LISTS _srcs)
      foreach(_p IN ITEMS COMPILE_OPTIONS COMPILE_FLAGS)
        get_property(_x SOURCE "${_s}" TARGET_DIRECTORY ${_t} PROPERTY ${_p})
        cppmpas_check_fp_flags("source ${_s} of target ${_t} ${_p}" "${_x}")
      endforeach()
    endforeach()
  endforeach()
  get_property(_subdirs DIRECTORY "${dir}" PROPERTY SUBDIRECTORIES)
  foreach(_d IN LISTS _subdirs)
    cppmpas_check_fp_directory("${_d}")
  endforeach()
endfunction()
# before project(): a refused flag fails here, not in the compiler checks project() runs with it (-m32 without a
# 32-bit library); again after the languages are enabled and at the end of this file with every target
cppmpas_check_fp_variables()
project(CPPMPAS VERSION 1.2.0 LANGUAGES CXX)
cppmpas_check_fp_variables()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

# Working precision. The reference is MPAS-Atmosphere built with PRECISION=double (CONSTITUTION.md rule 1), so FP64 is
# the default.
# The FP32 build (MPAS PRECISION=single, RKIND = selected_real_kind(6), docs/FP32_PLAN.md): real = float
# (src/core/precision.hpp, the compile definition CPPMPAS_SINGLE_PRECISION). CPPMPAS_FP32 (default ON) builds it as
# the extra library cppmpas_fp32 and executable cppmpas_fp32 beside the FP64 ones, which stay unchanged; the suite
# compares it with the single-precision references (tests/fp32.cmake). CPPMPAS_SINGLE_PRECISION builds the main
# targets in FP32 instead (no tests: the suite's references are FP64). Only the configurations docs/FP32_PLAN.md
# lists as verified run in FP32; every other one is refused (src/physics/mpas_atmphys_control.cpp). With the CUDA
# backend, CPPMPAS_FP32_GPU (default ON) also builds the FP32 CUDA library cppmpas_fp32_cuda and executable
# cppmpas_fp32_gpu: the same kernels in float with the CUDA build's flags (no FMA contraction, IEEE division and
# square root, no flush to zero) and glibc 2.41's float functions and libmvec's 4-lane float lanes on the device
# (core/glibc_mathf.hpp, core/libmvec_f4.hpp through core/libm.hpp, the CPU FP32 build's lane rule), so that the
# GPU computes the CPU FP32 build's bits (tests/fp32.cmake, gpu_*_fp32).
option(CPPMPAS_SINGLE_PRECISION "Build the main targets with real = float (MPAS PRECISION=single)" OFF)
option(CPPMPAS_FP32 "Also build cppmpas_fp32 (real = float, MPAS PRECISION=single) beside the FP64 executables" ON)
option(CPPMPAS_FP32_GPU "With CPPMPAS_FP32 and the CUDA backend: also build cppmpas_fp32_gpu (FP32 on CUDA)" ON)
if(CPPMPAS_SINGLE_PRECISION)
  add_compile_definitions(CPPMPAS_SINGLE_PRECISION)
  set(CPPMPAS_FP32 OFF)
endif()
# GPU backend (src/core/backend.hpp): the same sources built a second time with nvcc as the CUDA library
# cppmpas_cuda and the executable cppmpas_gpu, next to the CPU library cppmpas and executable cppmpas (unchanged).
# CPPMPAS_CUDA is a synonym of CPPMPAS_ENABLE_CUDA.
option(CPPMPAS_ENABLE_CUDA "Also build the CUDA backend (cppmpas_gpu)" OFF)
if(CPPMPAS_CUDA)
  set(CPPMPAS_ENABLE_CUDA ON)
endif()
option(CPPMPAS_OPENMP "CPU kernels run with OpenMP (src/core/backend.hpp parallel_for)" OFF)
# cppmpas_mpi: the CPU executable on MPI_COMM_WORLD (tools/par_mpi.cpp, core/par.hpp), for runs on several ranks
# (mpiexec -n N cppmpas_mpi run ... --partition FILE). The library and the other executables hold no MPI and are
# unchanged. With CPPMPAS_ENABLE_CUDA too: cppmpas_mpi_gpu, the same on the CUDA backend (each rank's kernels on a
# device of its node; ranks may share one).
option(CPPMPAS_MPI "Also build cppmpas_mpi (MPI, CPU backend; cppmpas_mpi_gpu with the CUDA backend; with CPPMPAS_FP32 also cppmpas_fp32_mpi and cppmpas_fp32_mpi_gpu)" OFF)

# Strict IEEE, as CPPWRF (CMakeLists.txt of CPPWRF 7fac5bf): no FMA contraction (the gfortran reference on x86-64
# without -march emits none), no fast-math. Release keeps CMake's -O3 -DNDEBUG, without -march: the reference is
# built without -march. Flags the user gives are kept, and checked (cppmpas_check_fp_flags above).
add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off>)

if(CPPMPAS_ENABLE_CUDA)
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES native)  # the GPU of the build machine; pass e.g. 120 for an RTX 50xx
  endif()
  enable_language(CUDA)
  set(CMAKE_CUDA_STANDARD 20)
  set(CMAKE_CUDA_STANDARD_REQUIRED ON)
  find_package(CUDAToolkit REQUIRED)
  # kernels capture views of the whole mesh / state / dycore fields (core/views.hpp): kernel parameters above 4 KB
  # need CUDA 12.1
  if(CMAKE_CUDA_COMPILER_VERSION VERSION_LESS 12.1)
    message(FATAL_ERROR "the CUDA build needs CUDA 12.1 or later (kernel parameters above 4 KB); found ${CMAKE_CUDA_COMPILER_VERSION}")
  endif()
  # CUDA FP64 as the reference's arithmetic, bit for bit (CPPWRF 7fac5bf CMakeLists.txt:53-122): no fused
  # multiply-add contraction (--fmad=false; gfortran without -march emits none), IEEE division and square root,
  # no flush to zero, the host code of nvcc's sources without contraction either; glibc's libm / libmvec on the
  # device (src/core/glibc_math.hpp through src/core/libm.hpp), never CUDA's math library or intrinsics. These are
  # compile options of every CUDA source: they follow CMAKE_CUDA_FLAGS and CMAKE_CUDA_FLAGS_<CONFIG> on nvcc's
  # command line, so a flag the user gives cannot override them. Release keeps CMake's -O3 -DNDEBUG and the user's
  # CMAKE_CUDA_FLAGS_<CONFIG>, which are checked below.
  add_compile_options("$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false;--ftz=false;--prec-div=true;--prec-sqrt=true;-Xcompiler=-ffp-contract=off>")
  add_compile_options("$<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda;--expt-relaxed-constexpr>")
  # the user's CMAKE_CUDA_FLAGS[_<CONFIG>] and nvcc's defaults are checked with every other flag
  # (cppmpas_check_fp_variables above and at the end of this file)
  cppmpas_check_fp_variables()
endif()

# NetCDF-C from the system (nc-config / pkg-config); no MPI.
find_package(PkgConfig QUIET)
if(PKG_CONFIG_FOUND)
  pkg_check_modules(NETCDF QUIET netcdf)
endif()
find_path(NETCDF_INCDIR netcdf.h HINTS ${NETCDF_INCLUDE_DIRS} /usr/include /usr/local/include)
find_library(NETCDF_LIB NAMES netcdf HINTS ${NETCDF_LIBRARY_DIRS} /usr/lib /usr/lib/x86_64-linux-gnu /usr/local/lib)
if(NOT NETCDF_INCDIR OR NOT NETCDF_LIB)
  message(FATAL_ERROR "NetCDF-C not found (netcdf.h / libnetcdf)")
endif()

set(CPPMPAS_SOURCES
  src/core/backend.cpp
  src/core/decomp.cpp
  src/core/halo.cpp
  src/core/mesh.cpp
  src/core/par.cpp
  src/core/mpas_timekeeping.cpp
  src/core/namelist.cpp
  src/core_atmosphere/atm_advance_scalars.cpp
  src/core_atmosphere/atm_boundaries.cpp
  src/core_atmosphere/atm_dissipation.cpp
  src/core_atmosphere/atm_dissipation_models.cpp
  src/core_atmosphere/atm_dissipation_perturbation.cpp
  src/core_atmosphere/atm_dycore.cpp
  src/core_atmosphere/atm_iau.cpp
  src/core_atmosphere/atm_microphysics.cpp
  src/core_atmosphere/atm_init.cpp
  src/core_atmosphere/atm_solve_diagnostics.cpp
  src/operators/geometry_utils.cpp
  src/physics/module_cu_ntiedtke.cpp
  src/physics/module_cu_gf.cpp
  src/physics/module_cu_kfeta.cpp
  src/physics/module_cu_tiedtke.cpp
  src/physics/cu_kf_tables.cpp
  src/physics/module_mp_wsm6.cpp
  src/physics/mpas_atmphys_microphysics.cpp
  src/physics/mpas_atmphys_microphysics_thompson.cpp
  src/physics/mp_thompson_init.cpp
  src/physics/mpas_atmphys_convection.cpp
  src/physics/mpas_atmphys_gwdo.cpp
  src/physics/mpas_atmphys_driver_ugwp.cpp
  src/physics/ugwp_ngw.cpp
  src/physics/mpas_atmphys_interface.cpp
  src/physics/mpas_atmphys_pbl.cpp
  src/physics/mpas_atmphys_driver_oml.cpp
  src/physics/mpas_atmphys_sfclayer.cpp
  src/physics/mpas_atmphys_todynamics.cpp
  src/physics/module_ra_rrtmg.cpp
  src/physics/mpas_atmphys_radiation.cpp
  src/physics/rrtmg/rrtmg_lw_tables.cpp
  src/physics/rrtmg/rrtmg_sw_tables.cpp
  src/physics/module_sf_noahdrv.cpp
  src/physics/mpas_atmphys_driver_lsm.cpp
  src/physics/mpas_atmphys_driver_lsm_noahmp.cpp
  src/physics/noahmp/noahmp_tables.cpp
  src/physics/mpas_atmphys_lsm_noahinit.cpp
  src/physics/mpas_atmphys_control.cpp
  src/physics/mpas_atmphys_levels.cpp
  src/physics/mpas_atmphys_landuse.cpp
  src/physics/mpas_atmphys_update_surface.cpp
  src/core_atmosphere/diagnostics/mpas_atm_diagnostics_manager.cpp
  src/core_atmosphere/diagnostics/mpas_isobaric_diagnostics.cpp
  src/core_atmosphere/diagnostics/mpas_convective_diagnostics.cpp
  src/core_atmosphere/diagnostics/mpas_soundings.cpp
  src/physics/mpas_atmphys_driver.cpp
  src/operators/vector_operations.cpp
  src/operators/vector_reconstruct.cpp
  src/io/netcdf_file.cpp
  src/io/registry.cpp
  src/io/registry_pools.cpp
  src/io/mpas_reader.cpp
  src/io/mpas_restart.cpp
  src/io/mpas_writer.cpp
  src/io/mpas_streams.cpp
  src/core/timers.cpp
  src/physics/cam/cam_tables.cpp
  src/physics/cam/cam_rad.cpp
  src/physics/cam/cam_lw.cpp
  src/physics/cam/cam_sw.cpp
  src/physics/mpas_atmphys_radiation_cam.cpp
)
add_library(cppmpas STATIC ${CPPMPAS_SOURCES})
target_include_directories(cppmpas PUBLIC ${CMAKE_SOURCE_DIR}/src ${NETCDF_INCDIR})
target_link_libraries(cppmpas PUBLIC ${NETCDF_LIB})
target_compile_options(cppmpas PRIVATE -Wall -Wextra)
if(CPPMPAS_OPENMP)
  find_package(OpenMP REQUIRED COMPONENTS CXX)
  target_link_libraries(cppmpas PUBLIC OpenMP::OpenMP_CXX)
endif()

add_executable(cppmpas_cli tools/cppmpas.cpp)
set_target_properties(cppmpas_cli PROPERTIES OUTPUT_NAME cppmpas)
target_link_libraries(cppmpas_cli PRIVATE cppmpas)
target_compile_options(cppmpas_cli PRIVATE -Wall -Wextra)
if(CPPMPAS_SINGLE_PRECISION)
  # glibc 2.41's float functions defined in the executable (CPPWRF core/glibc_mathf_host.cpp): the float libm calls
  # of the program (the masked lanes of core/libmvec_f4.hpp among them) do not depend on the host's libm
  target_sources(cppmpas_cli PRIVATE src/core/glibc_mathf_host.cpp)
endif()

if(CPPMPAS_FP32)
  add_library(cppmpas_fp32 STATIC ${CPPMPAS_SOURCES})
  target_include_directories(cppmpas_fp32 PUBLIC ${CMAKE_SOURCE_DIR}/src ${NETCDF_INCDIR})
  target_compile_definitions(cppmpas_fp32 PUBLIC CPPMPAS_SINGLE_PRECISION)
  target_link_libraries(cppmpas_fp32 PUBLIC ${NETCDF_LIB})
  target_compile_options(cppmpas_fp32 PRIVATE -Wall -Wextra)
  add_executable(cppmpas_fp32_cli tools/cppmpas.cpp src/core/glibc_mathf_host.cpp)
  set_target_properties(cppmpas_fp32_cli PROPERTIES OUTPUT_NAME cppmpas_fp32)
  target_link_libraries(cppmpas_fp32_cli PRIVATE cppmpas_fp32)
  target_compile_options(cppmpas_fp32_cli PRIVATE -Wall -Wextra)
endif()

if(CPPMPAS_MPI)
  find_package(MPI REQUIRED COMPONENTS CXX)
  add_executable(cppmpas_mpi tools/cppmpas.cpp tools/par_mpi.cpp)
  target_compile_definitions(cppmpas_mpi PRIVATE CPPMPAS_WITH_MPI)
  target_link_libraries(cppmpas_mpi PRIVATE cppmpas MPI::MPI_CXX)
  target_compile_options(cppmpas_mpi PRIVATE -Wall -Wextra)
  if(CPPMPAS_SINGLE_PRECISION)
    target_sources(cppmpas_mpi PRIVATE src/core/glibc_mathf_host.cpp)  # as cppmpas_cli's
  endif()
  if(CPPMPAS_FP32)
    # FP32 on several ranks (MPAS PRECISION=single run by mpiexec): cppmpas_fp32's library with MPI_COMM_WORLD, the
    # C library's float functions glibc 2.41's ports as in cppmpas_fp32. tools/par_mpi.cpp has no real: the halo
    # messages carry each float widened to double (exact), the reductions are minima and maxima (exact in double)
    add_executable(cppmpas_fp32_mpi tools/cppmpas.cpp tools/par_mpi.cpp src/core/glibc_mathf_host.cpp)
    target_compile_definitions(cppmpas_fp32_mpi PRIVATE CPPMPAS_WITH_MPI)
    target_link_libraries(cppmpas_fp32_mpi PRIVATE cppmpas_fp32 MPI::MPI_CXX)
    target_compile_options(cppmpas_fp32_mpi PRIVATE -Wall -Wextra)
  endif()
endif()

# The CUDA build of the same sources: each source is compiled by nvcc through a one-line .cu that includes it
# (a source file has one language per directory in CMake, and the CPU library keeps g++). Separable compilation:
# kernels call the HD functions of other sources (geometry, libm wrappers) as in the CPU build.
if(CPPMPAS_ENABLE_CUDA)
  set(_cuda_srcs src/core/backend_cuda.cu)
  foreach(_s IN LISTS CPPMPAS_SOURCES ITEMS tools/cppmpas.cpp)
    set(_w ${CMAKE_BINARY_DIR}/cuda_src/${_s}.cu)
    file(CONFIGURE OUTPUT ${_w} CONTENT "// generated: the CUDA build of ${_s}\n#include \"${CMAKE_SOURCE_DIR}/${_s}\"\n")
    if(_s STREQUAL "tools/cppmpas.cpp")
      set(_cli_cu ${_w})
    else()
      list(APPEND _cuda_srcs ${_w})
    endif()
  endforeach()
  add_library(cppmpas_cuda STATIC ${_cuda_srcs})
  target_include_directories(cppmpas_cuda PUBLIC ${CMAKE_SOURCE_DIR}/src ${NETCDF_INCDIR})
  target_compile_definitions(cppmpas_cuda PUBLIC CPPMPAS_USE_CUDA)
  target_link_libraries(cppmpas_cuda PUBLIC ${NETCDF_LIB} CUDA::cudart)
  set_target_properties(cppmpas_cuda PROPERTIES CUDA_SEPARABLE_COMPILATION ON POSITION_INDEPENDENT_CODE ON)
  add_executable(cppmpas_gpu ${_cli_cu})
  target_link_libraries(cppmpas_gpu PRIVATE cppmpas_cuda)
  set_target_properties(cppmpas_gpu PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  if(CPPMPAS_SINGLE_PRECISION)
    # the host code's float libm calls: glibc 2.41's ports, as cppmpas_cli's (the device calls them through libm.hpp)
    target_sources(cppmpas_gpu PRIVATE src/core/glibc_mathf_host.cpp)
  endif()
  if(CPPMPAS_FP32 AND CPPMPAS_FP32_GPU)
    # FP32 on CUDA (MPAS PRECISION=single): the same generated sources compiled again with real = float. The
    # executable defines the C library's float functions with glibc 2.41's ports for its host code (as cppmpas_fp32);
    # the device code calls the same ports through core/libm.hpp.
    add_library(cppmpas_fp32_cuda STATIC ${_cuda_srcs})
    target_include_directories(cppmpas_fp32_cuda PUBLIC ${CMAKE_SOURCE_DIR}/src ${NETCDF_INCDIR})
    target_compile_definitions(cppmpas_fp32_cuda PUBLIC CPPMPAS_USE_CUDA CPPMPAS_SINGLE_PRECISION)
    target_link_libraries(cppmpas_fp32_cuda PUBLIC ${NETCDF_LIB} CUDA::cudart)
    set_target_properties(cppmpas_fp32_cuda PROPERTIES CUDA_SEPARABLE_COMPILATION ON POSITION_INDEPENDENT_CODE ON)
    add_executable(cppmpas_fp32_gpu ${_cli_cu} src/core/glibc_mathf_host.cpp)
    target_link_libraries(cppmpas_fp32_gpu PRIVATE cppmpas_fp32_cuda)
    set_target_properties(cppmpas_fp32_gpu PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  endif()
  if(CPPMPAS_MPI)
    # MPI on the CUDA backend: the CLI compiled by nvcc as cppmpas_gpu's, tools/par_mpi.cpp by the C++ compiler (only
    # it includes mpi.h; it calls no CUDA). The halo buffers MPI sends are host memory (no CUDA-aware MPI needed).
    # MPI's compile options stay on par_mpi.cpp (nvcc would not take all of them); its libraries are linked
    add_library(cppmpas_par_mpi OBJECT tools/par_mpi.cpp)
    target_include_directories(cppmpas_par_mpi PRIVATE ${CMAKE_SOURCE_DIR}/src)
    target_link_libraries(cppmpas_par_mpi PRIVATE MPI::MPI_CXX)
    target_compile_options(cppmpas_par_mpi PRIVATE -Wall -Wextra)
    add_executable(cppmpas_mpi_gpu ${_cli_cu} $<TARGET_OBJECTS:cppmpas_par_mpi>)
    target_compile_definitions(cppmpas_mpi_gpu PRIVATE CPPMPAS_WITH_MPI)
    target_link_libraries(cppmpas_mpi_gpu PRIVATE cppmpas_cuda $<LINK_ONLY:MPI::MPI_CXX>)
    set_target_properties(cppmpas_mpi_gpu PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON)
    if(CPPMPAS_SINGLE_PRECISION)
      target_sources(cppmpas_mpi_gpu PRIVATE src/core/glibc_mathf_host.cpp)  # as cppmpas_gpu's
    endif()
    if(CPPMPAS_FP32 AND CPPMPAS_FP32_GPU)
      # FP32 on CUDA on several ranks: cppmpas_fp32_gpu's sources with par_mpi.cpp (no real in it, as above)
      add_executable(cppmpas_fp32_mpi_gpu ${_cli_cu} $<TARGET_OBJECTS:cppmpas_par_mpi> src/core/glibc_mathf_host.cpp)
      target_compile_definitions(cppmpas_fp32_mpi_gpu PRIVATE CPPMPAS_WITH_MPI)
      target_link_libraries(cppmpas_fp32_mpi_gpu PRIVATE cppmpas_fp32_cuda $<LINK_ONLY:MPI::MPI_CXX>)
      set_target_properties(cppmpas_fp32_mpi_gpu PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON)
    endif()
  endif()
endif()

enable_testing()
if(CPPMPAS_SINGLE_PRECISION)
  message(STATUS "CPPMPAS_SINGLE_PRECISION: no tests (the suite runs the FP32 executable of an FP64 build, CPPMPAS_FP32)")
else()
  add_subdirectory(tests)
endif()

# every flag of the finished configuration: the variables (also those enable_language set) and every directory,
# target and source file
cppmpas_check_fp_variables()
cppmpas_check_fp_directory("${CMAKE_SOURCE_DIR}")
