cmake_minimum_required(VERSION 3.20)
project(chain LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(CHAIN_BUILD_VIEWER "Build the SDL3 viewer (downloads SDL3)" ON)

include(FetchContent)
set(EIGEN_BUILD_DOC OFF CACHE BOOL "" FORCE)
set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
FetchContent_Declare(
    Eigen3
    URL https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)
FetchContent_MakeAvailable(Eigen3)

add_library(chain_core STATIC
    src/chain/chain.cpp
    src/chain/chainFD.cpp
    src/chain/chainFEM.cpp
    src/solvers/Tridiagonals.cpp
    src/FEM/chainElement.cpp
    src/FEM/chainSolver.cpp
    src/solvers/DE2solver.cpp
    src/chain/gridFunction.cpp
)
target_include_directories(chain_core PUBLIC src)
target_link_libraries(chain_core PUBLIC Eigen3::Eigen)

if (MSVC)
    target_compile_options(chain_core PUBLIC /utf-8)
endif()

add_executable(chain_bench bench/chain_bench.cpp)
target_link_libraries(chain_bench PRIVATE chain_core)

if (CHAIN_BUILD_VIEWER)
    # ---- SDL3: скачивается и собирается вместе с проектом (статически, без DLL) ----
    include(FetchContent)
    set(SDL_SHARED OFF CACHE BOOL "" FORCE)
    set(SDL_STATIC ON  CACHE BOOL "" FORCE)
    set(SDL_TEST_LIBRARY OFF CACHE BOOL "" FORCE)
    FetchContent_Declare(
        SDL3
        URL https://github.com/libsdl-org/SDL/archive/refs/tags/release-3.4.20.tar.gz
        DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    )
    FetchContent_MakeAvailable(SDL3)

    add_executable(chain
        src/main.cpp
        src/viewer/plot.cpp
        src/viewer/plotwindow.cpp
    )
    target_link_libraries(chain PRIVATE chain_core SDL3::SDL3-static)
endif()
