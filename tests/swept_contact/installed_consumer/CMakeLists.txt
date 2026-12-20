cmake_minimum_required(VERSION 3.19)
project(JSBSimInstalledConsumer LANGUAGES CXX)

find_package(JSBSim CONFIG REQUIRED)
add_executable(installed_consumer check.cpp)
target_link_libraries(installed_consumer PRIVATE JSBSim::JSBSim)
target_compile_features(installed_consumer PRIVATE cxx_std_17)
enable_testing()
add_test(NAME installed_consumer COMMAND installed_consumer)
