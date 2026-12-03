cmake_minimum_required(VERSION 3.5)
set(CMAKE_CXX_STANDARD 11)
project(hERGPSO VERSION 0.1.0)

# A bare `cmake .` leaves CMAKE_BUILD_TYPE empty, which yields NO optimization
# flags at all. The objective library shipped at -O0 for a long time because of
# this. Default to Release so that cannot recur.
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

# x86-64-v3 (AVX2 + FMA, Haswell or newer), NOT native: a library built with
# -march=native on a newer CPU can die with SIGILL on an older node of the same
# cluster. Edit this line if you need to run on pre-Haswell hardware.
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
# APPLE drops the -march: arm64 clang rejects x86-64-v3 outright. A Mac build
# differs from the Linux one in architecture, BLAS and vectorization, so treat
# it as a smoke test rather than a numerical reference.
if(APPLE)
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG"
      CACHE STRING "Flags used by the CXX compiler during RELEASE builds."
      FORCE)
else()
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -march=x86-64-v3 -DNDEBUG"
      CACHE STRING "Flags used by the CXX compiler during RELEASE builds."
      FORCE)
endif()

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
  # CMAKE_PREFIX_PATH, not OpenMP_ROOT: the 3.5 minimum above leaves CMP0074
  # OLD, so <Package>_ROOT is ignored.
  list(APPEND CMAKE_PREFIX_PATH ${LIBOMP_PREFIX})
else()
  find_package(BLAS REQUIRED)
  find_package(LAPACK REQUIRED)
  # LAPACKE is not covered by FindLAPACK. Debian/Ubuntu: liblapacke-dev.
  find_library(LAPACKE_LIBRARY lapacke HINTS /usr/lib/x86_64-linux-gnu)
  if(NOT LAPACKE_LIBRARY)
    message(FATAL_ERROR "liblapacke not found -- install liblapacke-dev, or "
                        "pass -DLAPACKE_LIBRARY=/path/to/liblapacke.so")
  endif()
endif()
find_package(OpenMP REQUIRED)
find_package(Eigen3 REQUIRED NO_MODULE PATHS /eigen_install)

#add_definitions(-DEIGEN_USE_LAPACKE_STRICT)

set(HEADERS lapack_compat.h MarkovChannel.hpp cost.hpp model.hpp expm.hpp math.hpp modified_sobol.hpp graph.hpp matrix.hpp)

set(SOURCES main.cc MarkovChannel.cc cost.cc model.cc expm.cc math.cc modified_sobol.cc graph.cc matrix.cc)

#add_executable(hERGPSO main.cc ${HEADERS} ${SOURCES})

add_library(hERGPSO SHARED main.hpp ${HEADERS} ${SOURCES})

if(APPLE)
  # Every script loads libhERGPSO.so; CMake would otherwise emit .dylib.
  set_target_properties(hERGPSO PROPERTIES SUFFIX ".so")
  target_include_directories(hERGPSO PRIVATE ${OPENBLAS_PREFIX}/include)
  target_link_libraries(hERGPSO ${OPENBLAS_LIBRARY} OpenMP::OpenMP_CXX Eigen3::Eigen)
else()
  target_link_libraries(hERGPSO ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES} ${LAPACKE_LIBRARY} OpenMP::OpenMP_CXX Eigen3::Eigen)
endif()

# Install to cpp/bin/libhERGPSO.so, the path every Python script loads, on
# every build -- including an out-of-source one.
add_custom_command(TARGET hERGPSO POST_BUILD
  COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_CURRENT_SOURCE_DIR}/bin
  COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_FILE:hERGPSO> ${CMAKE_CURRENT_SOURCE_DIR}/bin/libhERGPSO.so
  COMMENT "Installing libhERGPSO.so to cpp/bin/")

include_directories(/usr/include)

set(CPACK_PROJECT_NAME ${PROJECT_NAME})
set(CPACK_PROJECT_VERSION ${PROJECT_VERSION})
include(CPack)
