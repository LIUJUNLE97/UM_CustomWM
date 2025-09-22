# Install script for directory: /scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-src

# Set the install prefix
if(NOT DEFINED CMAKE_INSTALL_PREFIX)
  set(CMAKE_INSTALL_PREFIX "/usr/local")
endif()
string(REGEX REPLACE "/$" "" CMAKE_INSTALL_PREFIX "${CMAKE_INSTALL_PREFIX}")

# Set the install configuration name.
if(NOT DEFINED CMAKE_INSTALL_CONFIG_NAME)
  if(BUILD_TYPE)
    string(REGEX REPLACE "^[^A-Za-z0-9_]+" ""
           CMAKE_INSTALL_CONFIG_NAME "${BUILD_TYPE}")
  else()
    set(CMAKE_INSTALL_CONFIG_NAME "Release")
  endif()
  message(STATUS "Install configuration: \"${CMAKE_INSTALL_CONFIG_NAME}\"")
endif()

# Set the component getting installed.
if(NOT CMAKE_INSTALL_COMPONENT)
  if(COMPONENT)
    message(STATUS "Install component: \"${COMPONENT}\"")
    set(CMAKE_INSTALL_COMPONENT "${COMPONENT}")
  else()
    set(CMAKE_INSTALL_COMPONENT)
  endif()
endif()

# Install shared libraries without execute permission?
if(NOT DEFINED CMAKE_INSTALL_SO_NO_EXE)
  set(CMAKE_INSTALL_SO_NO_EXE "1")
endif()

# Is this installation the result of a crosscompile?
if(NOT DEFINED CMAKE_CROSSCOMPILING)
  set(CMAKE_CROSSCOMPILING "FALSE")
endif()

# Set default install directory permissions.
if(NOT DEFINED CMAKE_OBJDUMP)
  set(CMAKE_OBJDUMP "/usr/bin/objdump")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  foreach(file
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib/libjsonfortran.so.9.0.5"
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib/libjsonfortran.so.9.0"
      )
    if(EXISTS "${file}" AND
       NOT IS_SYMLINK "${file}")
      file(RPATH_CHECK
           FILE "${file}"
           RPATH "")
    endif()
  endforeach()
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib" TYPE SHARED_LIBRARY FILES
    "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-build/lib/libjsonfortran.so.9.0.5"
    "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-build/lib/libjsonfortran.so.9.0"
    )
  foreach(file
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib/libjsonfortran.so.9.0.5"
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib/libjsonfortran.so.9.0"
      )
    if(EXISTS "${file}" AND
       NOT IS_SYMLINK "${file}")
      if(CMAKE_INSTALL_DO_STRIP)
        execute_process(COMMAND "/usr/bin/strip" "${file}")
      endif()
    endif()
  endforeach()
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  if(EXISTS "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib/libjsonfortran.so" AND
     NOT IS_SYMLINK "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib/libjsonfortran.so")
    file(RPATH_CHECK
         FILE "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib/libjsonfortran.so"
         RPATH "")
  endif()
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib" TYPE SHARED_LIBRARY FILES "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-build/lib/libjsonfortran.so")
  if(EXISTS "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib/libjsonfortran.so" AND
     NOT IS_SYMLINK "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib/libjsonfortran.so")
    if(CMAKE_INSTALL_DO_STRIP)
      execute_process(COMMAND "/usr/bin/strip" "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib/libjsonfortran.so")
    endif()
  endif()
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib" TYPE STATIC_LIBRARY FILES "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-build/lib/libjsonfortran.a")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(GLOB_RECURSE MODULE_FILES "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-build/include/*.mod")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(GLOB_RECURSE SUBMOD_FILES "/scratch/junle/UM_Sod2d/sod2d_gitlab/cpu_build_bi_p4/_deps/json-fortran-build/include/*.smod")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL ${MODULE_FILES} DESTINATION "${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL ${SUBMOD_FILES} DESTINATION "${CMAKE_INSTALL_PREFIX}/jsonfortran-nvhpc-9.0.5/lib")
endif()

