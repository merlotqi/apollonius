cmake_minimum_required(VERSION 3.10)
project(apollonius LANGUAGES C)

set(CMAKE_C_STANDARD 90)

option(BUILD_TESTING "build apollonius solution tests" OFF)

add_library(apollonius STATIC
    apollonius_types.c
    apollonius_geometry.c
    apollonius_solver.c
)

target_include_directories(apollonius PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

if(BUILD_TESTING)
    add_executable(apollonius_test apollonius_test.c)
    target_link_libraries(apollonius_test apollonius m)
endif()
