#==============================================================================
# C tests of the tire model (built only with -DMODEL=tire)
#==============================================================================

# What the FMU cannot show: the model's Jacobian against finite differences,
# the cost of a step, and the stiffness of short relaxation lengths, on
# copies of the definition with another integrator or state equation
add_executable(test_tire_integration test_tire_integration.c)
target_link_libraries(test_tire_integration PRIVATE ${LIB_NAME}_static unity)
csfmu_enable_warnings(test_tire_integration)

add_test(NAME test_tire_integration COMMAND test_tire_integration)
