cmake_minimum_required(VERSION 3.9)

project(FalaiseModules)

find_package(Falaise REQUIRED)

add_compile_options(-W -Wall -Werror -O2)
include_directories(${CMAKE_CURRENT_SOURCE_DIR})

# automated ROOT dictionnaries generation
file(GLOB root_linkdef_files dict/*-linkdef.hh)
foreach(root_linkdef_file ${root_linkdef_files})
  cmake_path(GET root_linkdef_file STEM root_linkdef_stem)
  string(REPLACE "-linkdef" "" root_dictionnary ${root_linkdef_stem})
  message(STATUS "Adding ROOT dictionnary \"${root_dictionnary}\"")
  root_generate_dictionary(${root_dictionnary} LINKDEF ${root_linkdef_file})
  list(APPEND root_dictionnaries ${root_dictionnary})
endforeach(root_linkdef_file ${root_linkdef_files})

add_library(FalaiseModules SHARED
  ${root_dictionnaries}
  blank-module.cc
  bank-removal-module.cc
  betabeta-selection-module.cc
  geo_test.cc
  cd-killer-module.cc
  ttd-residual-module.cc
)

target_link_libraries(FalaiseModules Falaise::FalaiseModule)

# automated CONF file generation
file(GLOB configuration_files conf/*.conf.in)
foreach(configuration_file ${configuration_files})
  cmake_path(GET configuration_file FILENAME configuration_stem)
  string(REPLACE ".in" "" configuration_stem ${configuration_stem})
  message(STATUS "Configuring ${configuration_stem}")
  configure_file(${configuration_file} ${configuration_stem})
endforeach(configuration_file ${configuration_files})
