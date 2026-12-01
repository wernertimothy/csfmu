#==============================================================================
# C examples of the first_order model (built only with -DMODEL=first_order)
#==============================================================================

# The model without FMI: simulateTo() advances it as fmi2DoStep does
add_executable(example_model example_model.c)
target_link_libraries(example_model PRIVATE ${LIB_NAME}_static)
csfmu_enable_warnings(example_model)

# The FMU through the FMI 2.0 C API
add_executable(example_fmu example_fmu.c)
target_link_libraries(example_fmu PRIVATE ${LIB_NAME}_static)
csfmu_enable_warnings(example_fmu)
