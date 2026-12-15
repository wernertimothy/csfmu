/**
 * Test of fmi2GetDirectionalDerivative through the FMI wrapper for a model
 * that computes the derivative of its outputs itself (see
 * outputDirectionalDerivativeFn in model.h): it answers after the
 * initialization, in every state from stepComplete on, and the
 * initialization keeps the finite differences, which follow the model's
 * initialize function.
 *
 * The FMI wrapper (src/fmi2Functions.c) is linked against the model
 * definition below instead of a real model, as in
 * test_fmi2_directionalDerivative.c, which tests the same function for a
 * model without one. The model's own derivative is tested in
 * test_directionalDerivative.c and, with algebraic variables, in
 * test_algebraics.c.
 */

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "fmi2Functions.h"
#include "model.h"
#include "integrator.h"

#define STEP_SIZE 0.1

/* Agreement of a finite difference of a linear function with its slope */
#define SLOPE_TOLERANCE 1e-7

/***************************************************
 * Test model:
 *
 *     dx/dt = -x                       (NaN from the time failTime on)
 *     y     = gain*u + v               (all inputs)
 *     start = a                        (dependsOn ""), a = 3*u by initialize
 *
 * and its own derivative dy = gain*du + dv, dstart = 0, which counts its calls
 ***************************************************/

typedef struct { double gain; } Params;
typedef struct { double u; double v; } Inputs;
typedef struct { double y; double start; } Outputs;
typedef struct { double x; double a; } States;

static double failTime;  /* the state equation is NaN from this time on */
static int ownCalls;     /* calls of the model's own derivative since setUp() */

static simStatus initialize(modelInstance* m)
{
    ((States*)m->states)->a = 3.0 * ((const Inputs*)m->inputs)->u;
    return SIM_OK;
}

static void stateEquation(modelInstance* m)
{
    const States* x  = (const States*)m->states;
    States*       dx = (States*)m->stateDerivatives;

    dx->x = (m->time >= failTime) ? NAN : -x->x;
    dx->a = 0.0;
}

static void outputEquation(modelInstance* m)
{
    const Params* p  = m->params;
    const Inputs* in = m->inputs;
    Outputs*      y  = m->outputs;

    y->y     = p->gain * in->u + in->v;
    y->start = ((const States*)m->states)->a;
}

static void ownDerivative(modelInstance* m)
{
    const Params* p  = m->params;
    const Inputs* du = m->inputDirection;
    Outputs*      dy = m->outputDirectionalDerivative;

    ownCalls++;
    dy->y     = p->gain * du->u + du->v;
    dy->start = 0.0;
}

static const modelVariable VARIABLES[] = {
    { PARAM(gain),   .start = 2.0, .description = "Gain (tunable)" },
    { INPUT(u),      .start = 0.5, .description = "First input" },
    { INPUT(v),      .start = 0.25, .description = "Second input" },
    { OUTPUT(y),     .description = "gain*u + v" },
    { OUTPUT(start), .dependsOn = "", .description = "The state a" },
    { STATE(x),      .start = 1.0, .description = "Decaying state" },
    { STATE(a),      .initial = VAR_APPROX, .description = "3*u, by initialize" },
};

const modelDefinition MODEL_DEFINITION = {
    .name        = "own_directional",
    .guid        = "{00000000-0000-0000-0000-00000000000e}",
    .description = "Fixture for the test of the model's own directional derivative",

    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),

    .sizeOfParams   = sizeof(Params),
    .sizeOfInputs   = sizeof(Inputs),
    .sizeOfOutputs  = sizeof(Outputs),
    .numberOfStates = NUMBER_OF_DOUBLES(States),

    .getStateDerivatives = stateEquation,
    .getOutputs          = outputEquation,
    .integrator          = &FORWARD_EULER,
    .maxStepSize         = STEP_SIZE,  /* every step is a single sub-step */

    .initialize = initialize,

    .getOutputDirectionalDerivative = ownDerivative,
};

/***************************************************
 * FMU helpers
 ***************************************************/

static char lastMessage[512];

static void logger(fmi2ComponentEnvironment environment, fmi2String instanceName, fmi2Status status,
                   fmi2String category, fmi2String message, ...)
{
    (void)environment;
    (void)instanceName;
    (void)status;
    (void)category;

    va_list args;
    va_start(args, message);
    vsnprintf(lastMessage, sizeof(lastMessage), message, args);
    va_end(args);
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

/* The derivative of one unknown with respect to one known, seed 1, for a
   call that must succeed */
static double derivative(const char* unknown, const char* known)
{
    fmi2ValueReference unknownReference = vr(unknown);
    fmi2ValueReference knownReference = vr(known);
    fmi2Real seed = 1.0;
    fmi2Real result = NAN;

    TEST_ASSERT_EQUAL_INT_MESSAGE(fmi2OK, fmi2GetDirectionalDerivative(fmu, &unknownReference, 1, &knownReference,
                                                                       1, &seed, &result), lastMessage);
    return result;
}

/* Set up an instantiated FMU and enter Initialization Mode */
static void enterInitialization(void)
{
    fmu = fmi2Instantiate("own_directional", fmi2CoSimulation, MODEL_DEFINITION.guid, "", &CALLBACKS, fmi2False,
                          fmi2True);
    TEST_ASSERT_NOT_NULL(fmu);
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetupExperiment(fmu, fmi2False, 0.0, 0.0, fmi2False, 0.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2EnterInitializationMode(fmu));
}

/* An FMU in stepComplete after its first step */
static void stepped(void)
{
    enterInitialization();
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2ExitInitializationMode(fmu));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2DoStep(fmu, 0.0, STEP_SIZE, fmi2False));
}

/* The serialized FMU state (to compare two of them); free it after use */
static fmi2Byte* serializedState(size_t* size)
{
    fmi2FMUstate state = NULL;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetFMUstate(fmu, &state));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SerializedFMUstateSize(fmu, state, size));
    fmi2Byte* bytes = malloc(*size);
    TEST_ASSERT_NOT_NULL(bytes);
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SerializeFMUstate(fmu, state, bytes, *size));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2FreeFMUstate(fmu, &state));
    return bytes;
}

void setUp(void)
{
    failTime = INFINITY;
    ownCalls = 0;
    lastMessage[0] = '\0';
    fmu = NULL;
}

void tearDown(void)
{
    fmi2FreeInstance(fmu);
    fmu = NULL;
}

/***************************************************
 * Tests
 ***************************************************/

void test_initializationMode_keepsTheFiniteDifferences(void)
{
    enterInitialization();

    /* start = a = 3*u follows the input through initialize, which the
       model's own derivative does not see */
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 3.0, derivative("start", "u"));
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 2.0, derivative("y", "u"));
    TEST_ASSERT_EQUAL_INT(0, ownCalls);
}

void test_stepComplete_answersWithTheModelsOwn(void)
{
    stepped();
    fmi2ValueReference unknowns[] = { vr("y"), vr("start") };
    fmi2ValueReference knowns[] = { vr("u"), vr("v") };
    fmi2Real seeds[] = { 1.0, 2.0 };
    fmi2Real results[2];

    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetDirectionalDerivative(fmu, unknowns, 2, knowns, 2, seeds, results));

    TEST_ASSERT_EQUAL_INT(1, ownCalls);  /* once for both knowns */
    TEST_ASSERT_TRUE(results[0] == 2.0 * 1.0 + 2.0);
    TEST_ASSERT_TRUE(results[1] == 0.0);
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "Directional derivative computed."));
}

void test_stepComplete_withoutAColumn_doesNotCallIt(void)
{
    stepped();

    TEST_ASSERT_TRUE(derivative("start", "u") == 0.0);  /* start depends on no input */
    TEST_ASSERT_EQUAL_INT(0, ownCalls);
}

void test_stepFailed_answersWithTheModelsOwn(void)
{
    stepped();
    failTime = STEP_SIZE;
    TEST_ASSERT_EQUAL_INT(fmi2Discard, fmi2DoStep(fmu, STEP_SIZE, STEP_SIZE, fmi2False));

    TEST_ASSERT_TRUE(derivative("y", "v") == 1.0);
    TEST_ASSERT_EQUAL_INT(1, ownCalls);
}

void test_terminated_answersWithTheModelsOwn(void)
{
    stepped();
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2Terminate(fmu));

    TEST_ASSERT_TRUE(derivative("y", "u") == 2.0);
    TEST_ASSERT_EQUAL_INT(1, ownCalls);
}

void test_call_leavesTheFMUstateUnchanged(void)
{
    stepped();
    size_t sizeBefore, sizeAfter;
    fmi2Byte* before = serializedState(&sizeBefore);

    derivative("y", "u");

    fmi2Byte* after = serializedState(&sizeAfter);
    TEST_ASSERT_EQUAL_INT(1, ownCalls);
    TEST_ASSERT_EQUAL_size_t(sizeBefore, sizeAfter);
    TEST_ASSERT_EQUAL_MEMORY(before, after, sizeBefore);
    free(before);
    free(after);
}

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_initializationMode_keepsTheFiniteDifferences);
    RUN_TEST(test_stepComplete_answersWithTheModelsOwn);
    RUN_TEST(test_stepComplete_withoutAColumn_doesNotCallIt);
    RUN_TEST(test_stepFailed_answersWithTheModelsOwn);
    RUN_TEST(test_terminated_answersWithTheModelsOwn);
    RUN_TEST(test_call_leavesTheFMUstateUnchanged);

    return UNITY_END();
}
