/**
 * Test of fmi2GetRealOutputDerivatives through the FMI wrapper: the FMU
 * states it answers in (FMI 2.0.5, section 4.2.4, state machine table), the
 * orders (sections 4.2.1 and 4.3.1, maxOutputDerivativeOrder="1"), the value
 * references it refuses, its errors, and the FMU state and the simulation,
 * which a call leaves unchanged.
 *
 * The FMI wrapper (src/fmi2Functions.c) is linked against the model
 * definition below instead of a real model, as in
 * test_fmi2_integratorContract.c, so the test is built for every model and
 * runs in the sanitizer job. The finite differences themselves are tested in
 * test_outputDerivatives.c.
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

/* Agreement of the derivative of an output that is a state with the state
 * derivative: forward differences reach about 1e-8 */
#define SLOPE_TOLERANCE 1e-7

/* A value the call never writes, to see that it left the values */
#define UNTOUCHED 42.0

/***************************************************
 * Test model, an oscillator with a variable of every role:
 *
 *     dx/dt = v,  dv/dt = u - k*x      (NaN from the time failTime on)
 *     position = x,  velocity = v
 *
 * DORMAND_PRINCE_5 reuses the derivatives at the end of a step for the next
 * one (first same as last) within a communication step, which takes at least
 * two of its steps of at most STEP_SIZE/2
 ***************************************************/

typedef struct { double k; } Params;
typedef struct { double u; } Inputs;
typedef struct { double position; double velocity; int sign; } Outputs;
typedef struct { double energy; } Locals;
typedef struct { double x; double v; } States;

static double failTime;  /* the state equation is NaN from this time on */

static void stateEquation(modelInstance* m)
{
    const Params* p  = m->params;
    const Inputs* in = m->inputs;
    const States* x  = (const States*)m->states;
    States*       dx = (States*)m->stateDerivatives;

    dx->x = x->v;
    dx->v = (m->time >= failTime) ? NAN : in->u - p->k * x->x;
}

static void outputEquation(modelInstance* m)
{
    const Params* p = m->params;
    const States* x = (const States*)m->states;
    Outputs*      y = m->outputs;

    y->position = x->x;
    y->velocity = x->v;
    y->sign     = (x->x >= 0.0) ? 1 : -1;
    ((Locals*)m->locals)->energy = 0.5 * p->k * x->x * x->x + 0.5 * x->v * x->v;
}

static const modelVariable VARIABLES[] = {
    { PARAM(k),          .start = 2.0, .description = "Spring constant" },
    { INPUT(u),          .start = 0.5, .description = "Force" },
    { OUTPUT(position),  .dependsOn = "", .description = "x" },
    { OUTPUT(velocity),  .dependsOn = "", .description = "v" },
    { OUTPUT(sign),      .dependsOn = "", .description = "An Integer output" },
    { LOCAL(energy),     .description = "k*x^2/2 + v^2/2" },
    { STATE(x),          .start = 1.0, .description = "Position" },
    { STATE(v),          .start = 0.0, .description = "Velocity" },
};

const modelDefinition MODEL_DEFINITION = {
    .name        = "output_derivatives",
    .guid        = "{00000000-0000-0000-0000-00000000000e}",
    .description = "Fixture for the test of the output derivatives",

    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),

    .sizeOfParams   = sizeof(Params),
    .sizeOfInputs   = sizeof(Inputs),
    .sizeOfOutputs  = sizeof(Outputs),
    .sizeOfLocals   = sizeof(Locals),
    .numberOfStates = NUMBER_OF_DOUBLES(States),

    .getStateDerivatives = stateEquation,
    .getOutputs          = outputEquation,
    .integrator          = &DORMAND_PRINCE_5,
    .maxStepSize         = STEP_SIZE / 2.0,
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

static double getReal(const char* name)
{
    fmi2ValueReference r = vr(name);
    fmi2Real value = -1.0;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetReal(fmu, &r, 1, &value));
    return value;
}

static fmi2Status setReal(const char* name, double value)
{
    fmi2ValueReference r = vr(name);
    return fmi2SetReal(fmu, &r, 1, &value);
}

/* The derivative of the given order of one output; the status goes to
   *status. UNTOUCHED if the call did not write it */
static double tryDerivative(const char* output, fmi2Integer order, fmi2Status* status)
{
    fmi2ValueReference reference = vr(output);
    fmi2Real value = UNTOUCHED;

    *status = fmi2GetRealOutputDerivatives(fmu, &reference, 1, &order, &value);
    return value;
}

/* The first derivative of one output, for a call that must succeed */
static double derivative(const char* output)
{
    fmi2Status status;
    double value = tryDerivative(output, 1, &status);
    TEST_ASSERT_EQUAL_INT_MESSAGE(fmi2OK, status, lastMessage);
    return value;
}

/* The derivatives of position and velocity against the state equation at
   the current values */
static void assertStateDerivatives(void)
{
    double x = getReal("x");
    double v = getReal("v");

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, v, derivative("position"));
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, getReal("u") - getReal("k") * x, derivative("velocity"));
}

/* Instantiated FMU with logging switched on */
static void instantiateFmu(void)
{
    fmu = fmi2Instantiate("output_derivatives", fmi2CoSimulation, MODEL_DEFINITION.guid, "", &CALLBACKS, fmi2False,
                          fmi2True);
    TEST_ASSERT_NOT_NULL(fmu);
}

/* Set up an instantiated FMU and enter Initialization Mode */
static void enterInitialization(void)
{
    instantiateFmu();
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetupExperiment(fmu, fmi2False, 0.0, 0.0, fmi2False, 0.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2EnterInitializationMode(fmu));
}

/* An FMU in stepComplete at the start time */
static void initialized(void)
{
    enterInitialization();
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2ExitInitializationMode(fmu));
}

/* Communication step number k, from k * STEP_SIZE to (k + 1) * STEP_SIZE */
static fmi2Status step(int k)
{
    return fmi2DoStep(fmu, k * STEP_SIZE, STEP_SIZE, fmi2False);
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
    lastMessage[0] = '\0';
    fmu = NULL;
}

void tearDown(void)
{
    fmi2FreeInstance(fmu);
    fmu = NULL;
}

/***************************************************
 * FMU states
 ***************************************************/

void test_instantiated_isAnIllegalCallSequence(void)
{
    instantiateFmu();
    fmi2Status status;

    double value = tryDerivative("position", 1, &status);

    TEST_ASSERT_EQUAL_INT(fmi2Error, status);
    TEST_ASSERT_EQUAL_DOUBLE(UNTOUCHED, value);
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "Illegal call sequence for fmi2GetRealOutputDerivatives"));
}

void test_initializationMode_isAnIllegalCallSequence(void)
{
    enterInitialization();
    fmi2Status status;

    double value = tryDerivative("position", 1, &status);

    TEST_ASSERT_EQUAL_INT(fmi2Error, status);
    TEST_ASSERT_EQUAL_DOUBLE(UNTOUCHED, value);
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "Illegal call sequence for fmi2GetRealOutputDerivatives"));
}

void test_afterTheInitialization_answersAtTheStartTime(void)
{
    /* x = 1, v = 0, u = 0.5, k = 2 */
    initialized();

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 0.0, derivative("position"));
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, -1.5, derivative("velocity"));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "Output derivatives computed."));
}

void test_stepComplete_answersAtTheEndOfTheStep(void)
{
    initialized();

    for (int k = 0; k < 3; k++) {
        TEST_ASSERT_EQUAL_INT(fmi2OK, step(k));
        assertStateDerivatives();
    }
}

void test_afterASetBetweenSteps_answersForTheInputThatIsSet(void)
{
    /* like a read: d(velocity)/dt = u - k*x with the new u */
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("u", 3.0));

    assertStateDerivatives();
}

void test_stepFailed_answersForDebugging(void)
{
    /* FMI 2.0.5, section 4.2.4, footnote 8: "retrieved values are useable
       for debugging only". The FMU holds the start of the failed step,
       where the state equation is still finite */
    initialized();
    failTime = 1.5 * STEP_SIZE;
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    TEST_ASSERT_EQUAL_INT(fmi2Discard, step(1));

    assertStateDerivatives();
}

void test_stepFailed_atNonFiniteDerivatives_givesNaN(void)
{
    /* the state equation is NaN from the start of the failed step on (set
       after the first step, whose last stage is at its end) */
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    failTime = STEP_SIZE;
    TEST_ASSERT_EQUAL_INT(fmi2Discard, step(1));

    TEST_ASSERT_TRUE(isnan(derivative("position")));
}

void test_terminated_answers(void)
{
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2Terminate(fmu));

    assertStateDerivatives();
}

void test_errorState_answersForDebugging(void)
{
    /* footnote 7: "retrieved values are usable for debugging only" */
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    TEST_ASSERT_EQUAL_INT(fmi2Error, setReal("position", 1.0));  /* an output */

    assertStateDerivatives();
}

/***************************************************
 * Orders
 ***************************************************/

void test_orderAboveOne_isAnError_beyondMaxOutputDerivativeOrder(void)
{
    initialized();
    fmi2Status status;

    double value = tryDerivative("position", 2, &status);

    TEST_ASSERT_EQUAL_INT(fmi2Error, status);
    TEST_ASSERT_EQUAL_DOUBLE(UNTOUCHED, value);
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "maxOutputDerivativeOrder is 1"));
}

void test_orderZeroAndNegative_areErrors(void)
{
    /* section 4.2.1: "0 is not allowed" */
    fmi2Integer orders[] = { 0, -1 };

    for (size_t k = 0; k < ARRAY_LEN(orders); k++) {
        initialized();
        fmi2Status status;

        double value = tryDerivative("position", orders[k], &status);

        TEST_ASSERT_EQUAL_INT(fmi2Error, status);
        TEST_ASSERT_EQUAL_DOUBLE(UNTOUCHED, value);
        TEST_ASSERT_NOT_NULL(strstr(lastMessage, "is not allowed"));
        fmi2FreeInstance(fmu);
        fmu = NULL;
    }
}

void test_aRefusedOrder_computesNothing_alsoForTheOutputsBeforeIt(void)
{
    initialized();
    fmi2ValueReference references[] = { vr("position"), vr("velocity") };
    fmi2Integer orders[] = { 1, 2 };
    fmi2Real values[] = { UNTOUCHED, UNTOUCHED };

    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2GetRealOutputDerivatives(fmu, references, 2, orders, values));

    TEST_ASSERT_EQUAL_DOUBLE(UNTOUCHED, values[0]);
    TEST_ASSERT_EQUAL_DOUBLE(UNTOUCHED, values[1]);
}

/***************************************************
 * Value references
 ***************************************************/

void test_whatIsNoRealOutput_isAnError(void)
{
    const char* refused[] = { "u", "k", "x", "energy", "sign" };

    for (size_t k = 0; k < ARRAY_LEN(refused); k++) {
        initialized();
        fmi2Status status;

        double value = tryDerivative(refused[k], 1, &status);

        TEST_ASSERT_EQUAL_INT(fmi2Error, status);
        TEST_ASSERT_EQUAL_DOUBLE(UNTOUCHED, value);
        TEST_ASSERT_NOT_NULL(strstr(lastMessage, refused[k]));
        TEST_ASSERT_NOT_NULL(strstr(lastMessage, "is not a Real output"));
        fmi2FreeInstance(fmu);
        fmu = NULL;
    }
}

void test_valueReferenceThatDoesNotExistIsAnError(void)
{
    initialized();
    fmi2ValueReference reference = (fmi2ValueReference)MODEL_DEFINITION.numberOfVariables;
    fmi2Integer order = 1;
    fmi2Real value = UNTOUCHED;

    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2GetRealOutputDerivatives(fmu, &reference, 1, &order, &value));

    TEST_ASSERT_EQUAL_DOUBLE(UNTOUCHED, value);
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "does not exist"));
}

void test_missingArrayIsAnError(void)
{
    fmi2ValueReference reference = vr("position");
    fmi2Integer order = 1;
    fmi2Real value = UNTOUCHED;

    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2GetRealOutputDerivatives(fmu, NULL, 1, &order, &value));
    fmi2FreeInstance(fmu);
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2GetRealOutputDerivatives(fmu, &reference, 1, NULL, &value));
    fmi2FreeInstance(fmu);
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2GetRealOutputDerivatives(fmu, &reference, 1, &order, NULL));
}

void test_noOutputs_isNoError(void)
{
    initialized();

    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetRealOutputDerivatives(fmu, NULL, 0, NULL, NULL));
}

/***************************************************
 * The FMU state
 ***************************************************/

void test_call_leavesTheFMUstateUnchanged(void)
{
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    getReal("position");  /* the outputs are up to date, as the derivative brings them */
    size_t sizeBefore, sizeAfter;
    fmi2Byte* before = serializedState(&sizeBefore);
    fmi2ValueReference references[] = { vr("position"), vr("velocity") };
    fmi2Integer orders[] = { 1, 1 };
    fmi2Real values[2];

    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetRealOutputDerivatives(fmu, references, 2, orders, values));

    fmi2Byte* after = serializedState(&sizeAfter);
    TEST_ASSERT_EQUAL_size_t(sizeBefore, sizeAfter);
    TEST_ASSERT_EQUAL_MEMORY(before, after, sizeBefore);
    free(before);
    free(after);
}

void test_simulationAfterCalls_isTheSameAsWithout(void)
{
    /* two FMUs, one asked for derivatives after every step: the state
       derivatives they evaluate do not reach the next step of
       DORMAND_PRINCE_5, so both FMU states stay equal bit for bit */
    initialized();
    fmi2Component quiet = fmu;
    initialized();
    fmi2Component asked = fmu;

    for (int k = 0; k < 5; k++) {
        fmu = asked;
        derivative("velocity");
        TEST_ASSERT_EQUAL_INT(fmi2OK, step(k));
        fmu = quiet;
        TEST_ASSERT_EQUAL_INT(fmi2OK, step(k));
    }

    size_t quietSize, askedSize;
    fmu = quiet;
    fmi2Byte* quietState = serializedState(&quietSize);
    fmu = asked;
    fmi2Byte* askedState = serializedState(&askedSize);
    TEST_ASSERT_EQUAL_size_t(quietSize, askedSize);
    TEST_ASSERT_EQUAL_MEMORY(quietState, askedState, quietSize);
    free(quietState);
    free(askedState);
    fmi2FreeInstance(quiet);
}

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_instantiated_isAnIllegalCallSequence);
    RUN_TEST(test_initializationMode_isAnIllegalCallSequence);
    RUN_TEST(test_afterTheInitialization_answersAtTheStartTime);
    RUN_TEST(test_stepComplete_answersAtTheEndOfTheStep);
    RUN_TEST(test_afterASetBetweenSteps_answersForTheInputThatIsSet);
    RUN_TEST(test_stepFailed_answersForDebugging);
    RUN_TEST(test_stepFailed_atNonFiniteDerivatives_givesNaN);
    RUN_TEST(test_terminated_answers);
    RUN_TEST(test_errorState_answersForDebugging);

    RUN_TEST(test_orderAboveOne_isAnError_beyondMaxOutputDerivativeOrder);
    RUN_TEST(test_orderZeroAndNegative_areErrors);
    RUN_TEST(test_aRefusedOrder_computesNothing_alsoForTheOutputsBeforeIt);

    RUN_TEST(test_whatIsNoRealOutput_isAnError);
    RUN_TEST(test_valueReferenceThatDoesNotExistIsAnError);
    RUN_TEST(test_missingArrayIsAnError);
    RUN_TEST(test_noOutputs_isNoError);

    RUN_TEST(test_call_leavesTheFMUstateUnchanged);
    RUN_TEST(test_simulationAfterCalls_isTheSameAsWithout);

    return UNITY_END();
}
