cmake_minimum_required(VERSION 3.20)
project(eustass VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

include(FetchContent)
include(GNUInstallDirs)

# ---------- Eigen (linear algebra): use an installed copy, or download it ----------
find_package(Eigen3 3.4 QUIET NO_MODULE)
if(NOT Eigen3_FOUND)
  set(EIGEN_BUILD_DOC OFF CACHE BOOL "" FORCE)
  set(EIGEN_BUILD_PKGCONFIG OFF CACHE BOOL "" FORCE)
  set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
  FetchContent_Declare(eigen
    GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
    GIT_TAG 3.4.0
    GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(eigen)
endif()

# ---------- LIBRARY: every .cpp in src/ ----------
file(GLOB EUSTASS_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp)
add_library(eustass ${EUSTASS_SOURCES})
add_library(eustass::eustass ALIAS eustass)
target_include_directories(eustass PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_link_libraries(eustass PUBLIC Eigen3::Eigen)
target_compile_options(eustass PRIVATE $<IF:$<CXX_COMPILER_ID:MSVC>,/W4,-Wall -Wextra -Wpedantic>)

# ---------- INSTALL (only with an installed Eigen; a downloaded one can't be exported) ----------
if(Eigen3_FOUND)
  include(CMakePackageConfigHelpers)
  install(TARGETS eustass EXPORT eustassTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(EXPORT eustassTargets NAMESPACE eustass::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/eustass)
  configure_package_config_file(cmake/eustassConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/eustassConfig.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/eustass)
  write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/eustassConfigVersion.cmake
    VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/eustassConfig.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/eustassConfigVersion.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/eustass)
endif()

# ---------- PYTHON: "import eustass" ----------
option(EUSTASS_PYTHON "Build the Python module" OFF)
if(EUSTASS_PYTHON)
  set(PYBIND11_FINDPYTHON ON)
  set(Python_FIND_VIRTUALENV FIRST)                 # use the active .venv's Python
  FetchContent_Declare(pybind11
    GIT_REPOSITORY https://github.com/pybind/pybind11.git
    GIT_TAG v2.13.6
    GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(pybind11)

  set_target_properties(eustass PROPERTIES POSITION_INDEPENDENT_CODE ON)
  file(GLOB EUSTASS_PY_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/python/*.cpp)  # eustass_py.cpp + one py_ file per header
  pybind11_add_module(eustass_python ${EUSTASS_PY_SOURCES})
  target_link_libraries(eustass_python PRIVATE eustass)
  set_target_properties(eustass_python PROPERTIES
    OUTPUT_NAME eustass                                       # so Python sees "import eustass"
    LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/python)      # lands in build/python/
  if(MSVC)
    target_compile_options(eustass_python PRIVATE /utf-8)      # the hover notes use symbols like λ and ∫
  endif()
  if(MINGW)
    target_compile_definitions(eustass_python PRIVATE MS_WIN64)  # python.org headers expect this on 64-bit
    target_link_options(eustass_python PRIVATE -static)          # bundle the C++ runtime into the module
  endif()
endif()

# ---------- TESTS: every .cpp in tests/ goes into one test program (off unless asked for) ----------
option(EUSTASS_TESTS "Build the tests (build/eustass_tests)" OFF)
if(EUSTASS_TESTS)
  set(CMAKE_POLICY_VERSION_MINIMUM 3.5)             # lets doctest 2.4.11 (asks for CMake 3.0) build with CMake 4
  FetchContent_Declare(doctest
    GIT_REPOSITORY https://github.com/doctest/doctest.git
    GIT_TAG v2.4.11
    GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(doctest)

  file(GLOB EUSTASS_TEST_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/tests/*.cpp)
  add_executable(eustass_tests ${EUSTASS_TEST_SOURCES})
  target_link_libraries(eustass_tests PRIVATE eustass doctest::doctest)
  target_compile_definitions(eustass_tests PRIVATE EUSTASS_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data")  # finds data/ from anywhere
  set_target_properties(eustass_tests PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})          # lands in build/
  enable_testing()
  add_test(NAME eustass_tests COMMAND eustass_tests)
endif()
