#==============================================================================
# 1. Unity static lib
#==============================================================================

add_library(unity STATIC ${CMAKE_SOURCE_DIR}/external/unity/src/unity.c)
target_compile_definitions(unity PUBLIC UNITY_INCLUDE_DOUBLE)
target_include_directories(unity PUBLIC ${CMAKE_SOURCE_DIR}/external/unity/src)

#==============================================================================
# 2. Test executables
#==============================================================================

# Builds <name>.c (plus further sources given after the name) against
# model_core and Unity, with the project's warnings, and registers it with CTest
function(csfmu_unit_test name)
    add_executable(${name} ${name}.c ${ARGN})
    target_link_libraries(${name} PRIVATE model_core unity)
    csfmu_enable_warnings(${name})
    add_test(NAME ${name} COMMAND ${name})
endfunction()

csfmu_unit_test(test_newModel)
csfmu_unit_test(test_freeModel)
csfmu_unit_test(test_modelData)  # saveModelData / restoreModelData
csfmu_unit_test(test_initialize)  # initializeModel / computeCalculatedParameters / modelError
csfmu_unit_test(test_enumeration)  # modelEnumerationHasValue / enumeration variables
csfmu_unit_test(test_string)  # string parameters / modelSetString
csfmu_unit_test(test_resources)  # modelSetResourcePath / modelOpenFile
csfmu_unit_test(test_forwardEuler)
csfmu_unit_test(test_rungeKutta4)
csfmu_unit_test(test_rungeKutta)  # explicitRungeKuttaStep / Butcher tableaus / order conditions
csfmu_unit_test(test_embeddedRungeKutta)  # embeddedRungeKuttaStep / step-size control / DORMAND_PRINCE_5
csfmu_unit_test(test_implicitRungeKutta)  # diagonallyImplicitRungeKuttaStep / Newton / BACKWARD_EULER
csfmu_unit_test(test_rosenbrock)  # rosenbrockStep / ROS34PW2 / df/dt
csfmu_unit_test(test_simulation)  # simulateTo / modelDiscard / model-layer result checks
csfmu_unit_test(test_simulation_stiff)  # simulateTo on a stiff model: RUNGE_KUTTA_4 vs. ROS34PW2
csfmu_unit_test(test_simulation_adaptive)  # simulateTo with communication steps of maxStepSize: one step per call
csfmu_unit_test(test_sampledData)  # simulateTo with sample hits: discrete update, cuts, rollback
csfmu_unit_test(test_timeEvents)  # simulateTo with time events: event update, cuts, catch-up, with sample hits
csfmu_unit_test(test_stateEvents)  # simulateTo with state events: location, reference between calls, Zeno guard
csfmu_unit_test(test_eventLocation)  # simulateTo with state events: trials of the location per event
csfmu_unit_test(test_statistics)  # the counts of the work: the cost of a step per method, the three sets
csfmu_unit_test(test_linalg)  # luDecompose / luSolve / the increments of finite differences
csfmu_unit_test(test_jacobian)  # evaluateJacobian: the model's Jacobian and finite differences
csfmu_unit_test(test_algebraics)  # evaluateAlgebraics: Newton's method, the entry points that solve first, initialization
csfmu_unit_test(test_massMatrix)  # evaluateDerivatives with a mass matrix: the solve, FD Jacobian through it, failures
csfmu_unit_test(test_directionalDerivative)  # evaluateDirectionalDerivative: columns, exact zeros, initialization, refusals
csfmu_unit_test(test_outputDerivatives)  # evaluateOutputDerivatives: the differences in time and along f, refusals
csfmu_unit_test(test_inputProvider)  # model->inputProvider: every read of the inputs, df/dt of the moving inputs

# Integrator time contract, checked by fmi2DoStep. The FMI wrapper is linked
# against a model definition of the test itself (instead of the selected
# model), so the test is built for every model
csfmu_unit_test(test_fmi2_integratorContract ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_integratorContract PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# Internals block in the FMU state, the serialized FMU state, fmi2Reset and
# the rollback of a discarded step, with a model definition of the test itself
csfmu_unit_test(test_fmi2_internals ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_internals PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# Local variables: read with every getter, never set, follow a set without a
# step, and a non-finite Real local discards the step
csfmu_unit_test(test_fmi2_locals ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_locals PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# Algebraic variables: a guess settable only before the initialization, solved
# when read in Initialization Mode, a failed solution in a getter, the
# initialization and a step
csfmu_unit_test(test_fmi2_algebraics ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_algebraics PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# Initialization: calculated parameters in every state, the model's
# initialize function and its errors, states with initial="approx"
csfmu_unit_test(test_fmi2_initialize ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_initialize PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# Enumeration variables: Integer access, only item values can be set
csfmu_unit_test(test_fmi2_enumeration ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_enumeration PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# String parameters: get, set (copied in, refused if too long or NULL), fixed
# and tunable, part of the FMU state and of fmi2Reset
csfmu_unit_test(test_fmi2_string ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_string PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# A failed fmi2SetXXX of each type: the outputs read in the error state follow
# the values set before the failure
csfmu_unit_test(test_fmi2_failedSet ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_failedSet PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# Discrete states: read with every getter, set only before the simulation
# (initial="approx" only before the initialization), the sample hits of
# fmi2DoStep, part of the FMU state and of fmi2Reset
csfmu_unit_test(test_fmi2_discreteStates ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_discreteStates PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# Directional derivatives: the FMU states they are answered in, the unknowns
# and knowns of Initialization Mode and after it, the exact zeros of the
# published dependencies, errors, and the FMU state that a call leaves unchanged
csfmu_unit_test(test_fmi2_directionalDerivative ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_directionalDerivative PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# The model's own directional derivative of the outputs: used after the
# initialization, in every state from stepComplete on; Initialization Mode
# keeps the finite differences
csfmu_unit_test(test_fmi2_ownDirectionalDerivative ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_ownDirectionalDerivative PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# Output derivatives: the FMU states they are answered in, order 1 only, the
# Real outputs only, errors, and the FMU state and the simulation that a call
# leaves unchanged
csfmu_unit_test(test_fmi2_outputDerivatives ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_outputDerivatives PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# Input derivatives: the FMU states and orders they are accepted in, the Real
# inputs only, the step that interpolates the inputs, one step only, the
# inputs and outputs after it, the FMU state that keeps them, and the
# derivatives of the outputs that see them
csfmu_unit_test(test_fmi2_inputDerivatives ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_inputDerivatives PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# Resource folder: fmuResourceLocation (file URI) becomes model->resourcePath,
# other locations leave the model without one, never failing the instantiation
csfmu_unit_test(test_fmi2_resources ${CMAKE_SOURCE_DIR}/src/fmi2Functions.c)
target_include_directories(test_fmi2_resources PRIVATE ${CMAKE_SOURCE_DIR}/external/fmi2/src)

# Checks of the model definition in the modelDescription.xml generator. The
# test includes src/fmi2ModelDescription.c to reach its static functions
csfmu_unit_test(test_validateDefinition)

# The DefaultExperiment element of the generator for experiments that suggest
# only some settings, or none (the golden test below covers all four)
csfmu_unit_test(test_defaultExperiment)

#==============================================================================
# 3. modelDescription.xml generator
#==============================================================================

# The generator, linked against a model definition that uses every feature of
# the generator (instead of a real model)
add_executable(generate_fixture_description
    ${CMAKE_SOURCE_DIR}/src/fmi2ModelDescription.c
    fixtures/generator_model.c
)
# model_core provides the model-layer helpers the generator uses (e.g. modelEnumerationHasValue)
target_link_libraries(generate_fixture_description PRIVATE model_core)
csfmu_enable_warnings(generate_fixture_description)

# The generated modelDescription.xml must be equal to the handwritten one
add_test(NAME test_modelDescription_golden
    COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:generate_fixture_description>
        -DIDENTIFIER=generator_model
        -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/generator_model.xml
        -DEXPECTED=${CMAKE_CURRENT_SOURCE_DIR}/fixtures/generator_model.expected.xml
        -P ${CMAKE_CURRENT_SOURCE_DIR}/compare_generated.cmake
)

# A problem in the model definition makes the generator fail, which stops the
# build. The individual checks are tested by test_validateDefinition
add_test(NAME test_modelDescription_rejectsWrongIdentifier
    COMMAND generate_fixture_description ${CMAKE_CURRENT_BINARY_DIR}/rejected.xml another_name
)
set_tests_properties(test_modelDescription_rejectsWrongIdentifier PROPERTIES WILL_FAIL TRUE)
