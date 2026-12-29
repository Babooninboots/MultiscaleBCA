cmake_minimum_required(VERSION 3.15)
project(BCASimulator LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
add_compile_definitions(_USE_MATH_DEFINES)

find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
endif()

if(MSVC)
    add_compile_options($<$<CONFIG:Release>:/arch:AVX2>)
endif()

file(GLOB_RECURSE SOURCES "src/*.cpp")

add_executable(bca_simulator ${SOURCES})
target_include_directories(bca_simulator PRIVATE src)

# Standalone Milestone 1 verification test
file(GLOB_RECURSE LIB_SOURCES "src/*.cpp")
list(FILTER LIB_SOURCES EXCLUDE REGEX "src/main\\.cpp$")

add_executable(test_milestone1 tests/test_milestone1.cpp ${LIB_SOURCES})
target_include_directories(test_milestone1 PRIVATE src)

# Standalone Milestone 2 verification test
add_executable(test_milestone2 tests/test_milestone2.cpp ${LIB_SOURCES})
target_include_directories(test_milestone2 PRIVATE src)

# Standalone Milestone 3 verification test
add_executable(test_milestone3 tests/test_milestone3.cpp ${LIB_SOURCES})
target_include_directories(test_milestone3 PRIVATE src)

# Standalone High-Temperature, Polycrystal & HCP verification test
add_executable(test_high_temp_enhancements tests/test_high_temp_enhancements.cpp ${LIB_SOURCES})
target_include_directories(test_high_temp_enhancements PRIVATE src)

# Standalone 2D Dynamic Surface Height Field verification test
add_executable(test_surface_heightfield tests/test_surface_heightfield.cpp ${LIB_SOURCES})
target_include_directories(test_surface_heightfield PRIVATE src)

# Standalone Viscoelastic Surface Rheology & Temporal Envelope verification test (Open Transport Letter)
add_executable(test_surface_viscoelastic tests/test_surface_viscoelastic.cpp ${LIB_SOURCES})
target_include_directories(test_surface_viscoelastic PRIVATE src)

# Standalone Silicon (Diamond Cubic) Phase 1+2 verification test
add_executable(test_silicon_diamond tests/test_silicon_diamond.cpp ${LIB_SOURCES})
target_include_directories(test_silicon_diamond PRIVATE src)

# Standalone He -> Si Coupled Defect-Bubble Evolution verification test (Phases H1-H4)
add_executable(test_he_silicon_bubbles tests/test_he_silicon_bubbles.cpp ${LIB_SOURCES})
target_include_directories(test_he_silicon_bubbles PRIVATE src)

# Standalone He -> Metals (Fe/W/Cu/Ti/Ni) Coupled Self-Trapping, GB & Anisotropic LP test (Phases M1-M4)
add_executable(test_he_metals_bubbles tests/test_he_metals_bubbles.cpp ${LIB_SOURCES})
target_include_directories(test_he_metals_bubbles PRIVATE src)
