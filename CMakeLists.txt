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

# automated addition of modules
file(GLOB module_files modules/*.cc)
foreach(module_file ${module_files})
  cmake_path(GET module_file STEM module_name)
  message(STATUS "Adding module \"${module_name}\"")
  list(APPEND module_list ${module_file})
endforeach(module_file ${module_files})

add_library(FalaiseModulesDictionnary SHARED ${root_dictionnaries})
target_link_libraries(FalaiseModulesDictionnary ROOT::RIO)

add_library(FalaiseModules SHARED ${root_dictionnaries} ${module_list})
target_link_libraries(FalaiseModules Falaise::FalaiseModule)

# automated addition of programs
file(GLOB program_files programs/*.cc)
foreach(program_file ${program_files})
  cmake_path(GET program_file STEM program_name)
  message(STATUS "Adding program \"${program_name}\"")
  add_executable(${program_name} ${program_file})
  target_link_libraries(${program_name} Falaise::Falaise)
endforeach(program_file ${program_files})

# automated CONF file generation
file(GLOB configuration_files conf/*.conf.in)
foreach(configuration_file ${configuration_files})
  cmake_path(GET configuration_file FILENAME configuration_stem)
  string(REPLACE ".in" "" configuration_stem ${configuration_stem})
  message(STATUS "Configuring ${configuration_stem}")
  configure_file(${configuration_file} ${configuration_stem})
endforeach(configuration_file ${configuration_files})

# .rootlogon.C generation
configure_file("./.rootlogon.C.in" ".rootlogon.C")

