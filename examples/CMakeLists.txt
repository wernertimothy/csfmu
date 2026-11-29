#==============================================================================
# Examples
# Every example lives in examples/<model>/. C programs among them are built
# together with their model only: examples/<model>/CMakeLists.txt, if any.
#==============================================================================

if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${MODEL}/CMakeLists.txt")
    add_subdirectory(${MODEL})
endif()
