cmake_minimum_required(VERSION 3.0.0)
set(CMAKE_CXX_STANDARD 11)
project(hERGPSO VERSION 0.1.0)

# A bare `cmake .` leaves CMAKE_BUILD_TYPE empty, which yields NO optimization
# flags at all. The objective library shipped at -O0 for a long time because of
# this. Default to Release so that cannot recur.
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

# x86-64-v3 (AVX2 + FMA), NOT native: cluster nodes span Zen 3, Zen 4,
# Cascadelake and Haswell. Haswell is the floor and supports v3; a
# native build on Zen 4 would SIGILL there.
#
# CACHE ... FORCE, not a plain set(): a plain set() creates a normal
# variable that shadows the cache entry project() already initialised, so
# the build would be correct while CMakeCache.txt still read `-O3 -DNDEBUG`
# with no -march. That is the same class of trap as the missing build type
# above -- the next person to grep the cache to check what shipped must see
# the truth.
#
# The cost of FORCE: the optimization level can no longer be changed from the
# cmake command line.  -DCMAKE_CXX_FLAGS_RELEASE=... is overwritten by this
# line, and -DCMAKE_CXX_FLAGS="-O2" loses because CMAKE_CXX_FLAGS is placed
# before the per-config flags, so the -O3 here wins.  To try other flags, edit
# this line -- a -D on the command line will not win.
#
# APPLE drops the -march: arm64 clang rejects x86-64-v3 outright. That build
# exists to catch a stale local library and is a smoke test, not validation --
# it differs from the cluster in architecture, BLAS and vectorization.
if(APPLE)
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG"
      CACHE STRING "Flags used by the CXX compiler during RELEASE builds."
      FORCE)
else()
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -march=x86-64-v3 -DNDEBUG"
      CACHE STRING "Flags used by the CXX compiler during RELEASE builds."
      FORCE)
endif()

#set(Eigen3_DIR /home/research/meschoening/eigeninstall/)

if(APPLE)
  # Homebrew OpenBLAS supplies cblas.h, lapack.h AND lapacke.h, so one library
  # covers BLAS, LAPACK and LAPACKE. find_package(BLAS) is skipped because on
  # macOS it picks Accelerate, which has no lapacke.h. Both kegs are keg-only,
  # so they are named explicitly.
  set(OPENBLAS_PREFIX /opt/homebrew/opt/openblas CACHE PATH "Homebrew openblas prefix")
  set(LIBOMP_PREFIX /opt/homebrew/opt/libomp CACHE PATH "Homebrew libomp prefix")
  find_library(OPENBLAS_LIBRARY openblas PATHS ${OPENBLAS_PREFIX}/lib NO_DEFAULT_PATH)
  if(NOT OPENBLAS_LIBRARY)
    message(FATAL_ERROR "libopenblas not found under ${OPENBLAS_PREFIX}/lib -- "
                        "brew install openblas, or pass -DOPENBLAS_PREFIX=...")
  endif()
  # CMAKE_PREFIX_PATH, not OpenMP_ROOT: the 3.0 minimum above leaves CMP0074
  # OLD, so <Package>_ROOT is ignored.
  list(APPEND CMAKE_PREFIX_PATH ${LIBOMP_PREFIX})
else()
  find_package(BLAS REQUIRED)
  find_package(LAPACK REQUIRED)
endif()
find_package(OpenMP REQUIRED)
find_package(Eigen3 REQUIRED NO_MODULE PATHS /eigen_install)

#add_definitions(-DEIGEN_USE_LAPACKE_STRICT)

include(CTest)
enable_testing()

set(HEADERS MarkovChannel.hpp cost.hpp model.hpp expm.hpp math.hpp modified_sobol.hpp graph.hpp matrix.hpp)

set(SOURCES main.cc MarkovChannel.cc cost.cc model.cc expm.cc math.cc modified_sobol.cc graph.cc matrix.cc)

#add_executable(hERGPSO main.cc ${HEADERS} ${SOURCES})

add_library(hERGPSO SHARED main.hpp ${HEADERS} ${SOURCES})

if(APPLE)
  # Every script loads libhERGPSO.so; CMake would otherwise emit .dylib.
  set_target_properties(hERGPSO PROPERTIES SUFFIX ".so")
  target_include_directories(hERGPSO PRIVATE ${OPENBLAS_PREFIX}/include)
  # Homebrew's lapack.h declares dlange_/dgecon_ with hidden Fortran
  # string-length args the cluster's header lacks; see the shim.
  target_compile_options(hERGPSO PRIVATE
      -include ${CMAKE_CURRENT_SOURCE_DIR}/../tools/macbuild/mac_lapack_shim.h)
  target_link_libraries(hERGPSO ${OPENBLAS_LIBRARY} OpenMP::OpenMP_CXX Eigen3::Eigen)
else()
  target_link_libraries(hERGPSO ${BLAS_LIBRARIES} /usr/lib/x86_64-linux-gnu/liblapacke.so OpenMP::OpenMP_CXX Eigen3::Eigen)
endif()

include_directories(/usr/include)

set(CPACK_PROJECT_NAME ${PROJECT_NAME})
set(CPACK_PROJECT_VERSION ${PROJECT_VERSION})
include(CPack)
