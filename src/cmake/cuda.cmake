# CUDA

IF(ENABLE_CUDA)

    if(NOT DEFINED CMAKE_CUDA_STANDARD)
        set(CMAKE_CUDA_STANDARD 17)
        set(CMAKE_CUDA_STANDARD_REQUIRED ON)
    endif()

    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)

    set(CUDA_INCLUDE_DIR ${CUDAToolkit_INCLUDE_DIRS} CACHE INTERNAL "")

    message(STATUS "Enabled CUDA support")

ENDIF(ENABLE_CUDA)
