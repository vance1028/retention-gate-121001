cmake_minimum_required(VERSION 3.16)
project(Fixture008 LANGUAGES CXX)

option(REHEARSE_SANITIZE "启用 AddressSanitizer/UBSan（需要正常的 sanitizer 运行环境）" OFF)

# 离线调蓄水槽预演工具
add_executable(rehearse src/main.cpp)
target_include_directories(rehearse PRIVATE src)
target_compile_features(rehearse PRIVATE cxx_std_17)
target_compile_options(rehearse PRIVATE -Wall -Wextra)
if(REHEARSE_SANITIZE)
    target_compile_options(rehearse PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(rehearse PRIVATE -fsanitize=address,undefined)
endif()

# 兼容原资料核查工具
add_executable(fixture_probe fixture_probe.cpp)
target_compile_features(fixture_probe PRIVATE cxx_std_17)

# 侧湾耦合核验与三分辨率收敛阶自检
add_executable(coupling_check src/coupling_check.cpp)
target_include_directories(coupling_check PRIVATE src)
target_compile_features(coupling_check PRIVATE cxx_std_17)
target_compile_options(coupling_check PRIVATE -Wall -Wextra)

add_executable(order_check src/order_check.cpp)
target_include_directories(order_check PRIVATE src)
target_compile_features(order_check PRIVATE cxx_std_17)
target_compile_options(order_check PRIVATE -Wall -Wextra)

enable_testing()
add_test(NAME first_sample COMMAND fixture_probe
         "${CMAKE_CURRENT_SOURCE_DIR}/cases/first/snapshot.csv")
add_test(NAME second_sample COMMAND fixture_probe
         "${CMAKE_CURRENT_SOURCE_DIR}/cases/second/snapshot.csv")
add_test(NAME verify_analytic COMMAND rehearse verify)
add_test(NAME replay_first COMMAND rehearse replay1d
         "${CMAKE_CURRENT_SOURCE_DIR}/cases/first")
add_test(NAME replay_second COMMAND rehearse replay1d
         "${CMAKE_CURRENT_SOURCE_DIR}/cases/second")
add_test(NAME replay_two_gate COMMAND rehearse replay0d
         "${CMAKE_CURRENT_SOURCE_DIR}/two_gate")
add_test(NAME front_east COMMAND rehearse front2d
         "${CMAKE_CURRENT_SOURCE_DIR}/side_bay" east_first)
add_test(NAME front_north COMMAND rehearse front2d
         "${CMAKE_CURRENT_SOURCE_DIR}/side_bay" north_first)
add_test(NAME coupling COMMAND coupling_check
         "${CMAKE_CURRENT_SOURCE_DIR}/side_bay")
add_test(NAME convergence_order COMMAND order_check)
