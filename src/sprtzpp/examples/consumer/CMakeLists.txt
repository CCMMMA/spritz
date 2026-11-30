# Minimal downstream project using an installed sprtzpp:
#   cmake -S src/sprtzpp/examples/consumer -B build/consumer -DCMAKE_PREFIX_PATH=<sprtzpp prefix>
#   cmake --build build/consumer && build/consumer/sprtzpp_consumer
cmake_minimum_required(VERSION 3.18)
project(sprtzpp_consumer LANGUAGES CXX)

find_package(sprtzpp REQUIRED)

add_executable(sprtzpp_consumer main.cpp)
target_link_libraries(sprtzpp_consumer PRIVATE sprtzpp::core)
