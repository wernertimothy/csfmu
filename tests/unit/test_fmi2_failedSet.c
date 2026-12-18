/**
 * Test of a failed fmi2SetXXX through the FMI wrapper: the values before the
 * failure in the array are set, and the outputs read in the error state
 * follow them. Every setter marks the outputs stale before it sets a value,
 * as fmi2DoStep does on its error path.
 *
 * The FMI wrapper (src/fmi2Functions.c) is linked against the model
 * definition below instead of a real model, as in
 * test_fmi2_integratorContract.c, so the test is built for every model and
 * runs in the sanitizer job.
 */

#include <stdarg.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "fmi2Functions.h"
#include "model.h"
#include "integrator.h"

#define STEP_SIZE 0.1

/***************************************************
 * Test model: every output echoes an input of one type, or the length of
 * the text parameter; dx/dt = -x
 ***************************************************/

typedef struct { char label[MODEL_STRING_SIZE]; } Params;
typedef struct { double u; int n; bool on; } Inputs;
typedef struct { double u_echo; int n_echo; bool on_echo; int label_length; } Outputs;
typedef struct { double x; } States;

static void stateEquation(modelInstance* m)
{
    m->stateDerivatives[0] = -m->states[0];
}

static void outputEquation(modelInstance* m)
{
    const Params* p = m->params;
    const Inputs* in = m->inputs;
    Outputs* out = m->outputs;
    out->u_echo = in->u;
    out->n_echo = in->n;
    out->on_echo = in->on;
    out->label_length = (int)strlen(p->label);
}

static const modelVariable VARIABLES[] = {
    { PARAM(label),         .startString = "abc", .description = "A tunable text" },
    { INPUT(u),             .start = 0.0, .description = "A Real input" },
    { INPUT(n),             .start = 0, .description = "An Integer input" },
    { INPUT(on),            .start = 0, .description = "A Boolean input" },
    { OUTPUT(u_echo),       .dependsOn = "u", .description = "The Real input" },
    { OUTPUT(n_echo),       .dependsOn = "n", .description = "The Integer input" },
    { OUTPUT(on_echo),      .dependsOn = "on", .description = "The Boolean input" },
    { OUTPUT(label_length), .dependsOn = "", .description = "Number of bytes of label" },
    { STATE(x),             .start = 1.0, .description = "Decaying state" },
};

const modelDefinition MODEL_DEFINITION = {
    .name        = "failed_set",
    .guid        = "{00000000-0000-0000-0000-000000000046}",
    .description = "Fixture for the test of a failed fmi2SetXXX",

    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),

    .sizeOfParams   = sizeof(Params),
    .sizeOfInputs   = sizeof(Inputs),
    .sizeOfOutputs  = sizeof(Outputs),
    .numberOfStates = NUMBER_OF_DOUBLES(States),

    .getStateDerivatives = stateEquation,
    .getOutputs          = outputEquation,
    .integrator          = &FORWARD_EULER,
    .maxStepSize         = STEP_SIZE,
};

/* The first value reference that does not exist: a set fails there */
#define MISSING ((fmi2ValueReference)ARRAY_LEN(VARIABLES))

/***************************************************
 * FMU helpers
 ***************************************************/

static void logger(fmi2ComponentEnvironment environment, fmi2String instanceName, fmi2Status status,
                   fmi2String category, fmi2String message, ...)
{
    (void)environment;
    (void)instanceName;
    (void)status;
    (void)category;
    (void)message;
}

/* The memory callbacks: calloc and free behind functions of this program.
   On Windows the C library is a DLL, and MSVC does not take the address of
   one of its functions as a constant in an initializer (C4232) */
static void* allocateMemory(size_t numberOfObjects, size_t size)
{
    return calloc(numberOfObjects, size);
}

static void freeMemory(void* object)
{
    free(object);
}

static const fmi2CallbackFunctions CALLBACKS = {
    .logger               = logger,
    .allocateMemory       = allocateMemory,
    .freeMemory           = freeMemory,
    .stepFinished         = NULL,
    .componentEnvironment = NULL,
};

static fmi2Component fmu;

/* Value reference of a variable, looked up by name (never hardcoded) */
static fmi2ValueReference vr(const char* name)
{
    /* No code after the failure: Unity's fail does not return, so MSVC would
       report a return behind it as unreachable (C4702) */
    size_t k = 0;
    while (k < MODEL_DEFINITION.numberOfVariables && strcmp(MODEL_DEFINITION.variables[k].name, name) != 0) {
        k++;
    }
    if (k == MODEL_DEFINITION.numberOfVariables) {
        TEST_FAIL_MESSAGE("unknown variable");
    }
    return (fmi2ValueReference)k;
}

/* An FMU after one step: Step Complete, with outputs that are up to date */
static void stepOnce(void)
{
    fmu = fmi2Instantiate("failed_set", fmi2CoSimulation, MODEL_DEFINITION.guid, "", &CALLBACKS, fmi2False,
                          fmi2False);
    TEST_ASSERT_NOT_NULL(fmu);
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetupExperiment(fmu, fmi2False, 0.0, 0.0, fmi2False, 0.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2EnterInitializationMode(fmu));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2ExitInitializationMode(fmu));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2DoStep(fmu, 0.0, STEP_SIZE, fmi2False));
}

void setUp(void)
{
    fmu = NULL;
}

void tearDown(void)
{
    fmi2FreeInstance(fmu);
    fmu = NULL;
}

/***************************************************
 * Tests: a set of [a variable with a new value, a value reference that does
 * not exist] fails; in the error state the output reads the new value
 ***************************************************/

void test_failedSetReal_leavesOutputsThatFollowTheValuesSet(void)
{
    stepOnce();
    const fmi2ValueReference refs[] = { vr("u"), MISSING };
    const fmi2Real values[] = { 2.5, 0.0 };
    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2SetReal(fmu, refs, 2, values));

    const fmi2ValueReference echo = vr("u_echo");
    fmi2Real value = 0.0;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetReal(fmu, &echo, 1, &value));
    TEST_ASSERT_EQUAL_DOUBLE(2.5, value);
}

void test_failedSetInteger_leavesOutputsThatFollowTheValuesSet(void)
{
    stepOnce();
    const fmi2ValueReference refs[] = { vr("n"), MISSING };
    const fmi2Integer values[] = { 7, 0 };
    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2SetInteger(fmu, refs, 2, values));

    const fmi2ValueReference echo = vr("n_echo");
    fmi2Integer value = 0;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetInteger(fmu, &echo, 1, &value));
    TEST_ASSERT_EQUAL_INT(7, value);
}

void test_failedSetBoolean_leavesOutputsThatFollowTheValuesSet(void)
{
    stepOnce();
    const fmi2ValueReference refs[] = { vr("on"), MISSING };
    const fmi2Boolean values[] = { fmi2True, fmi2False };
    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2SetBoolean(fmu, refs, 2, values));

    const fmi2ValueReference echo = vr("on_echo");
    fmi2Boolean value = fmi2False;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetBoolean(fmu, &echo, 1, &value));
    TEST_ASSERT_EQUAL_INT(fmi2True, value);
}

void test_failedSetString_leavesOutputsThatFollowTheValuesSet(void)
{
    stepOnce();
    const fmi2ValueReference refs[] = { vr("label"), MISSING };
    const fmi2String values[] = { "hello", "" };
    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2SetString(fmu, refs, 2, values));

    const fmi2ValueReference length = vr("label_length");
    fmi2Integer value = 0;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetInteger(fmu, &length, 1, &value));
    TEST_ASSERT_EQUAL_INT(5, value);
}

int main(void)
{
    UNITY_BEGIN();
    RUN_TEST(test_failedSetReal_leavesOutputsThatFollowTheValuesSet);
    RUN_TEST(test_failedSetInteger_leavesOutputsThatFollowTheValuesSet);
    RUN_TEST(test_failedSetBoolean_leavesOutputsThatFollowTheValuesSet);
    RUN_TEST(test_failedSetString_leavesOutputsThatFollowTheValuesSet);
    return UNITY_END();
}
