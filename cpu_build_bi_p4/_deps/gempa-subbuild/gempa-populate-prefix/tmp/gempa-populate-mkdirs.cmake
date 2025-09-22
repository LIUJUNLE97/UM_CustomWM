# Distributed under the OSI-approved BSD 3-Clause License.  See accompanying
# file Copyright.txt or https://cmake.org/licensing for details.

cmake_minimum_required(VERSION 3.5)

file(MAKE_DIRECTORY
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/gempa-src"
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/gempa-build"
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/gempa-subbuild/gempa-populate-prefix"
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/gempa-subbuild/gempa-populate-prefix/tmp"
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/gempa-subbuild/gempa-populate-prefix/src/gempa-populate-stamp"
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/gempa-subbuild/gempa-populate-prefix/src"
  "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/gempa-subbuild/gempa-populate-prefix/src/gempa-populate-stamp"
)

set(configSubDirs )
foreach(subDir IN LISTS configSubDirs)
    file(MAKE_DIRECTORY "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/gempa-subbuild/gempa-populate-prefix/src/gempa-populate-stamp/${subDir}")
endforeach()
if(cfgdir)
  file(MAKE_DIRECTORY "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/gempa-subbuild/gempa-populate-prefix/src/gempa-populate-stamp${cfgdir}") # cfgdir has leading slash
endif()
