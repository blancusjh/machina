cmake_minimum_required(VERSION 3.24)
project(ClassicalMechanics VERSION 0.1.0 LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
option(MECHANICS_BUILD_ANTIKYTHERA "Build the Antikythera example" ON)
option(MECHANICS_BUILD_VIEWER "Build native Filament viewer" OFF)
option(MECHANICS_BUILD_PYTHON "Build Python bindings" OFF)
option(MECHANICS_EIGEN_ORACLE "Check hand-written algebra against Eigen" ON)
option(MECHANICS_SANITIZERS "Enable address and undefined-behavior sanitizers" OFF)

add_library(mechanics_math
    src/math/algebra/matrix.cpp
    src/math/algebra/quaternion.cpp
    src/math/algebra/tensor.cpp
    src/math/geometry/region.cpp
    src/math/geometry/line.cpp
    src/math/geometry/polygon.cpp
    src/math/geometry/prism_union.cpp
    src/math/geometry/moments.cpp
    src/math/geometry/separation.cpp
    src/math/geometry/perforated_plate.cpp)
target_include_directories(mechanics_math PUBLIC include)
add_library(mechanics_core
    src/physics/evolution/partial_flows.cpp
    src/physics/laws/motion.cpp
    src/physics/laws/collision.cpp
    src/physics/definitions/matter.cpp
    src/physics/definitions/particle.cpp
    src/physics/definitions/motion.cpp
    src/physics/definitions/force.cpp
    src/physics/definitions/solid.cpp
    src/physics/interactions/interaction_forces.cpp
    src/physics/interactions/torsional_spring.cpp
    src/physics/interactions/uniform_gravity.cpp
    src/physics/interactions/viscous_bearing.cpp
    src/physics/constraints/angular_stop.cpp
    src/physics/definitions/rigid_body.cpp
    src/physics/constraints/rigidity.cpp
    src/physics/constraints/hinge.cpp
    src/physics/constraints/gear_mesh.cpp
    src/physics/constraints/nonpenetration.cpp
    src/physics/constraints/system.cpp
    src/physics/constraints/pin_and_slot.cpp
    src/physics/observables/energy.cpp
    src/physics/observables/support_reactions.cpp
    src/physics/observables/momentum.cpp
    src/physics/kinematics/rigid_motion.cpp
    src/physics/kinematics/hinged_motion.cpp)
target_include_directories(mechanics_core PUBLIC include)
target_link_libraries(mechanics_core PUBLIC mechanics_math)
add_library(mechanics_numerics
    src/numerics/linear_systems/gaussian_elimination.cpp
    src/numerics/integration/force_flows.cpp
    src/numerics/integration/constraint_projection.cpp
    src/numerics/integration/principal_axis_splitting.cpp
    src/numerics/integration/configuration.cpp
    src/numerics/integration/symplectic_euler.cpp
    src/numerics/integration/velocity_verlet.cpp
    src/numerics/integration/step_control.cpp
    src/numerics/contact/active_set.cpp
    src/numerics/certification/solid_sweep.cpp
)
target_link_libraries(mechanics_numerics PUBLIC mechanics_core)
add_library(mechanics_evolution src/physics/evolution/flow.cpp)
target_link_libraries(mechanics_evolution PUBLIC mechanics_numerics)

add_library(mechanics_gears src/gears/gears.cpp src/gears/assembly.cpp)
target_link_libraries(mechanics_gears PUBLIC mechanics_core)
foreach(target mechanics_math mechanics_core mechanics_numerics mechanics_evolution mechanics_gears)
    set_target_properties(${target} PROPERTIES POSITION_INDEPENDENT_CODE ON)
    target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
endforeach()
if(MECHANICS_SANITIZERS)
    add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address,undefined)
    foreach(target mechanics_math mechanics_core mechanics_numerics mechanics_evolution mechanics_gears)
        target_compile_options(${target} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
    endforeach()
endif()

add_library(mechanics_presentation src/presentation/mesh.cpp)
target_link_libraries(mechanics_presentation PUBLIC mechanics_gears)
set_target_properties(mechanics_presentation PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_compile_options(mechanics_presentation PRIVATE -Wall -Wextra -Wpedantic)
if(MECHANICS_SANITIZERS)
    target_compile_options(mechanics_presentation PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
endif()

include(CTest)
if(BUILD_TESTING)
    add_executable(mechanics_rigidity_tests tests/rigidity_tests.cpp)
    target_link_libraries(mechanics_rigidity_tests PRIVATE mechanics_core)
    add_test(NAME mechanics_rigidity COMMAND mechanics_rigidity_tests)
    add_executable(mechanics_definition_tests tests/definition_tests.cpp)
    target_link_libraries(mechanics_definition_tests PRIVATE mechanics_core)
    add_test(NAME mechanics_definitions COMMAND mechanics_definition_tests)
    add_executable(mechanics_region_tests tests/region_moments_tests.cpp)
    target_link_libraries(mechanics_region_tests PRIVATE mechanics_math)
    add_test(NAME mechanics_region_moments COMMAND mechanics_region_tests)
    add_executable(mechanics_tests tests/physics_tests.cpp)
    target_link_libraries(mechanics_tests PRIVATE mechanics_evolution)
    if(NOT MECHANICS_BUILD_ANTIKYTHERA)
        target_link_libraries(mechanics_tests PRIVATE mechanics_gears)
    endif()
    add_test(NAME mechanics_physics COMMAND mechanics_tests)
    add_executable(mechanics_solid_tests tests/solid_tests.cpp)
    target_link_libraries(mechanics_solid_tests PRIVATE mechanics_evolution)
    if(NOT MECHANICS_BUILD_ANTIKYTHERA)
        target_link_libraries(mechanics_solid_tests PRIVATE mechanics_gears)
    endif()
    add_test(NAME mechanics_solids COMMAND mechanics_solid_tests)
    if(MECHANICS_EIGEN_ORACLE)
        find_path(EIGEN_ORACLE_INCLUDE Eigen/Dense HINTS "${CMAKE_SOURCE_DIR}/.deps/eigen-3.4.0" /opt/homebrew/include/eigen3)
        if(NOT EIGEN_ORACLE_INCLUDE)
            message(FATAL_ERROR "Eigen oracle headers missing; run scripts/bootstrap.py --eigen, or disable MECHANICS_EIGEN_ORACLE")
        endif()
        add_executable(mechanics_algebra_oracle tests/algebra_oracle.cpp)
        target_include_directories(mechanics_algebra_oracle SYSTEM PRIVATE "${EIGEN_ORACLE_INCLUDE}")
        target_link_libraries(mechanics_algebra_oracle PRIVATE mechanics_numerics)
        add_test(NAME mechanics_eigen_oracle COMMAND mechanics_algebra_oracle)
    endif()
endif()
if(MECHANICS_BUILD_ANTIKYTHERA)
    add_subdirectory(examples/antikythera)
endif()
if(MECHANICS_BUILD_PYTHON)
    find_package(Python COMPONENTS Interpreter Development.Module REQUIRED)
    find_package(pybind11 CONFIG REQUIRED)
    pybind11_add_module(classical_mechanics python/bindings.cpp)
    target_link_libraries(classical_mechanics PRIVATE mechanics_evolution)
    if(NOT MECHANICS_BUILD_ANTIKYTHERA)
        target_link_libraries(classical_mechanics PRIVATE mechanics_gears)
    endif()
    if(MECHANICS_BUILD_ANTIKYTHERA)
        target_sources(classical_mechanics PRIVATE examples/antikythera/python/bindings.cpp)
        target_link_libraries(classical_mechanics PRIVATE mechanics_antikythera)
        target_compile_definitions(classical_mechanics PRIVATE MECHANICS_ANTIKYTHERA)
    endif()
    if(BUILD_TESTING)
        add_test(NAME mechanics_python COMMAND ${Python_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python_smoke.py)
        set_tests_properties(mechanics_python PROPERTIES ENVIRONMENT "PYTHONPATH=$<TARGET_FILE_DIR:classical_mechanics>")
    endif()
endif()
