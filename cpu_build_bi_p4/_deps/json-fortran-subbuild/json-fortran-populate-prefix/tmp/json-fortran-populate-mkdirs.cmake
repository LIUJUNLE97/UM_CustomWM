# Distributed under the OSI-approved BSD 3-Clause License.  See accompanying
# file Copyright.txt or https://cmake.org/licensing for details.

cmake_minimum_required(VERSION 3.5)

file(MAKE_DIRECTORY
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-src"
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-build"
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-subbuild/json-fortran-populate-prefix"
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-subbuild/json-fortran-populate-prefix/tmp"
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-subbuild/json-fortran-populate-prefix/src/json-fortran-populate-stamp"
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-subbuild/json-fortran-populate-prefix/src"
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-subbuild/json-fortran-populate-prefix/src/json-fortran-populate-stamp"
)

set(configSubDirs )
foreach(subDir IN LISTS configSubDirs)
    file(MAKE_DIRECTORY "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-subbuild/json-fortran-populate-prefix/src/json-fortran-populate-stamp/${subDir}")
endforeach()
if(cfgdir)
  file(MAKE_DIRECTORY "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-subbuild/json-fortran-populate-prefix/src/json-fortran-populate-stamp${cfgdir}") # cfgdir has leading slash
endif()
