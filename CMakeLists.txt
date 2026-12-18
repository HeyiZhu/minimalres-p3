cmake_minimum_required(VERSION 3.18)
project(MinimalResolutionPrime3 LANGUAGES CXX)
include(CTest)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
  message(FATAL_ERROR "Use a separate build directory, e.g. cmake -S . -B build-p3/baseline")
endif()
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
option(P3_OPENMP "Enable OpenMP (serial is the reproducible baseline)" OFF)
option(P3_SANITIZERS "Enable address and undefined-behavior sanitizers" OFF)

# Only the p=3 pipeline is built here. Legacy p=2/motivic tools need a
# separately audited exponent profile and must not share these data files.
add_library(p3_profile INTERFACE)
target_include_directories(p3_profile INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_options(p3_profile INTERFACE -Wall -Wno-unknown-pragmas)
if(P3_SANITIZERS)
  target_compile_options(p3_profile INTERFACE -fsanitize=address,undefined -fno-omit-frame-pointer)
  target_link_options(p3_profile INTERFACE -fsanitize=address,undefined)
endif()
if(P3_OPENMP)
  if(APPLE AND CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
    find_path(LIBOMP_INCLUDE_DIR omp.h HINTS /opt/homebrew/opt/libomp/include /usr/local/opt/libomp/include REQUIRED)
    find_library(LIBOMP_LIBRARY omp HINTS /opt/homebrew/opt/libomp/lib /usr/local/opt/libomp/lib REQUIRED)
    target_compile_options(p3_profile INTERFACE -Xpreprocessor -fopenmp)
    target_include_directories(p3_profile INTERFACE ${LIBOMP_INCLUDE_DIR})
    target_link_libraries(p3_profile INTERFACE ${LIBOMP_LIBRARY})
  else()
    find_package(OpenMP REQUIRED)
    target_link_libraries(p3_profile INTERFACE OpenMP::OpenMP_CXX)
  endif()
endif()

find_path(GMP_INCLUDE_DIR gmpxx.h HINTS /opt/homebrew/opt/gmp/include /usr/local/opt/gmp/include REQUIRED)
find_library(GMP_LIBRARY gmp HINTS /opt/homebrew/opt/gmp/lib /usr/local/opt/gmp/lib REQUIRED)
find_library(GMPXX_LIBRARY gmpxx HINTS /opt/homebrew/opt/gmp/lib /usr/local/opt/gmp/lib REQUIRED)
add_library(p3_gmp INTERFACE)
target_include_directories(p3_gmp SYSTEM INTERFACE ${GMP_INCLUDE_DIR})
target_link_libraries(p3_gmp INTERFACE ${GMPXX_LIBRARY} ${GMP_LIBRARY})

add_library(p3_arithmetic STATIC Fp.cpp Z3.cpp Qp.cpp)
target_link_libraries(p3_arithmetic PUBLIC p3_profile p3_gmp)
add_library(p3_bp STATIC exponents.cpp mon_index.cpp BP.cpp BPQ.cpp BPcomplex.cpp p3_bp_saved.cpp)
target_link_libraries(p3_bp PUBLIC p3_arithmetic)
add_executable(mr_st exponents.cpp Fp.cpp mon_index.cpp steenrod.cpp steenrod_init.cpp stmain.cpp)
target_link_libraries(mr_st PRIVATE p3_profile)
add_executable(BPtab BPtable.cpp)
target_link_libraries(BPtab PRIVATE p3_bp)
add_executable(mr_BP streams.cpp algNov.cpp Boc.cpp multiplication.cpp BP_init.cpp BPmain.cpp)
target_link_libraries(mr_BP PRIVATE p3_bp)
add_custom_target(p3_anss DEPENDS mr_st BPtab mr_BP)

# The inspector and signed lift both use the saved finite-precision complex.
# Only the inspector links the local reducer. The batch driver calls both.
add_library(p3_verification STATIC p3_verification.cpp)
target_link_libraries(p3_verification PUBLIC p3_bp)
add_library(p3_local_reducer STATIC p3_local_linear.cpp p3_local_reduce.cpp)
target_link_libraries(p3_local_reducer PUBLIC p3_verification)
add_executable(bp3_inspect bp3_inspect.cpp algNov.cpp Boc.cpp)
target_link_libraries(bp3_inspect PRIVATE p3_local_reducer)
add_library(p3_bp_lift STATIC p3_bp_cofree.cpp p3_bp_split.cpp p3_bp_lift.cpp)
target_link_libraries(p3_bp_lift PUBLIC p3_verification)
add_executable(bp3_lift bp3_lift.cpp)
target_link_libraries(bp3_lift PRIVATE p3_bp_lift)
add_custom_target(p3_bounded DEPENDS p3_anss bp3_inspect bp3_lift)

if(BUILD_TESTING)
  add_executable(z3_q3_arithmetic_test tests/z3_q3_arithmetic_test.cpp)
  target_link_libraries(z3_q3_arithmetic_test PRIVATE p3_arithmetic)
  add_test(NAME z3_q3_arithmetic COMMAND z3_q3_arithmetic_test)
  add_executable(bp_baseline_test tests/bp_baseline_test.cpp)
  target_link_libraries(bp_baseline_test PRIVATE p3_bp)
  add_executable(p3_verification_test tests/p3_verification_test.cpp)
  target_link_libraries(p3_verification_test PRIVATE p3_verification)
  add_test(NAME bp3_bounds_and_status COMMAND p3_verification_test)
  add_executable(bp3_product_helpers_test tests/p3_bp_product_test.cpp)
  target_link_libraries(bp3_product_helpers_test PRIVATE p3_bp_lift)
  find_package(Python3 3.9 COMPONENTS Interpreter REQUIRED)
  add_test(NAME bp3_fresh_sphere
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_p3_baseline.py
      --bin-dir $<TARGET_FILE_DIR:mr_BP> --output-parent ${CMAKE_CURRENT_BINARY_DIR}/Testing/p3-runs)
  add_test(NAME bp3_range_workflow
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_bp3_range.py
      --bin-dir $<TARGET_FILE_DIR:bp3_inspect> --output-parent ${CMAKE_CURRENT_BINARY_DIR}/Testing/p3-step1-runs)
  add_test(NAME bp3_local_reducer
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_bp3_local_reduce.py)
  foreach(check IN ITEMS cohomology coefficients factored_coefficients greek_names product_coordinates)
    add_test(NAME bp3_${check}
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_bp3_${check}.py)
  endforeach()
  add_test(NAME bp3_alpha1_products
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_bp3_products.py
      --bin-dir $<TARGET_FILE_DIR:bp3_lift> --output-parent ${CMAKE_CURRENT_BINARY_DIR}/Testing/p3-product-runs)
  add_test(NAME bp3_ordered_yoneda_products
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_bp3_yoneda_range.py
      --bin-dir $<TARGET_FILE_DIR:bp3_lift>)
  set_tests_properties(bp3_fresh_sphere PROPERTIES TIMEOUT 180)
  set_tests_properties(bp3_range_workflow PROPERTIES TIMEOUT 240)
  set_tests_properties(bp3_alpha1_products PROPERTIES TIMEOUT 240)
  set_tests_properties(bp3_ordered_yoneda_products PROPERTIES TIMEOUT 240)
  set_tests_properties(z3_q3_arithmetic bp3_fresh_sphere bp3_bounds_and_status bp3_range_workflow bp3_alpha1_products PROPERTIES
    ENVIRONMENT "UBSAN_OPTIONS=halt_on_error=1")
endif()
