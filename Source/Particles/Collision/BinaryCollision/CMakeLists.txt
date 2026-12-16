find_path(WarpX_RANDOM123_INCLUDE_DIR NAMES Random123/philox.h
    HINTS "${WarpX_SOURCE_DIR}/../random123/include"
    DOC "Directory containing the optional Random123 headers")

foreach(D IN LISTS WarpX_DIMS)
    warpx_set_suffix_dims(SD ${D})
    if(EXISTS "${WarpX_RANDOM123_INCLUDE_DIR}/Random123/philox.h")
        target_include_directories(lib_${SD} SYSTEM PUBLIC "$<BUILD_INTERFACE:${WarpX_RANDOM123_INCLUDE_DIR}>")
        target_compile_definitions(lib_${SD} PUBLIC $<BUILD_INTERFACE:WARPX_USE_RANDOM123>)
    endif()
    target_sources(lib_${SD}
      PRIVATE
        BinaryCollisionUtils.cpp
        ParticleCreationFunc.cpp
        VirtualPhotonCreation.cpp
    )
endforeach()

add_subdirectory(DSMC)
add_subdirectory(Bremsstrahlung)
