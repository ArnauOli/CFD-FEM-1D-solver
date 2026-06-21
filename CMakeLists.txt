# Arxiu CMAKE, per no compilar per terminal cada cop. 

# Versió, llenguatge i nom projecte: 
cmake_minimum_required(VERSION 3.10)
project(shock_tube_solver Fortran)

# Compilar json-fortran com a subprojecte
add_subdirectory(json-fortran)
find_package(LAPACK REQUIRED)

# Fitxers a compilar: 
add_executable(solver
    src/utils.f90
    src/solver_functions.f90
    src/solver_1D.f90
    src/config.f90
    src/elastic_solver.f90
)

# Linkejar json-fortran
target_link_libraries(solver jsonfortran-static ${LAPACK_LIBRARIES})


target_include_directories(solver PRIVATE 
    ${CMAKE_BINARY_DIR}/json-fortran
)

# Li passem on trobar el json: 
add_compile_definitions(CONFIG_PATH="${CMAKE_SOURCE_DIR}/config.json")

# Aixo per errors: 
set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fcheck=all -g")