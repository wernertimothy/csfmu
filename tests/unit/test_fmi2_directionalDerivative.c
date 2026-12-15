/**
 * Test of fmi2GetDirectionalDerivative through the FMI wrapper: the FMU
 * states it answers in (FMI 2.0.5, section 4.2.4, state machine table), the
 * unknowns and knowns of Initialization Mode and of the states after it
 * (sections 2.1.9 and 2.2.8), the exact zeros of the published dependencies,
 * its errors, and the FMU state, which the call leaves unchanged.
 *
 * The FMI wrapper (src/fmi2Functions.c) is linked against the model
 * definition below instead of a real model, as in
 * test_fmi2_integratorContract.c, so the test is built for every model and
 * runs in the sanitizer job. The finite differences themselves are tested in
 * test_directionalDerivative.c.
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
 * Test model, with a variable of every role:
 *
 *     dx/dt = -x                       (NaN from the time failTime on)
 *     y     = gain*u + v               (dependsOn "u": reads v, but does not declare it)
 *     sum   = u + v                    (all inputs)
 *     start = a                        (dependsOn ""), a = 3*u + held by initialize
 *     twice = 2*gain                   (a calculated parameter)
 ***************************************************/

typedef struct { double gain; double twice; int mode; } Params;
typedef struct { double u; double v; bool on; } Inputs;
typedef struct { double y; double sum; double start; } Outputs;
typedef struct { double ratio; } Locals;
typedef struct { double x; double a; } States;
typedef struct { double held; } DiscreteStates;

static double failTime;         /* the state equation is NaN from this time on */
static double initializeLimit;  /* initialize refuses an input u above this */

static void calculateParameters(modelInstance* m)
{
    Params* p = m->params;
    p->twice = 2.0 * p->gain;
}

static simStatus initialize(modelInstance* m)
{
    const Inputs*         in = m->inputs;
    const DiscreteStates* d  = m->discreteStates;

    if (in->u > initializeLimit) {
        return modelError(m, "initialize refuses u = %g.", in->u);
    }
    ((States*)m->states)->a = 3.0 * in->u + d->held;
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
    y->sum   = in->u + in->v;
    y->start = ((const States*)m->states)->a;
    ((Locals*)m->locals)->ratio = in->u / p->gain;
}

static const modelVariable VARIABLES[] = {
    { PARAM(gain),             .start = 2.0, .description = "Gain (tunable)" },
    { CALCULATED_PARAM(twice), .description = "Twice the gain" },
    { PARAM(mode),             .start = 1, .description = "An Integer parameter" },
    { INPUT(u),                .start = 0.5, .description = "Input that y declares" },
    { INPUT(v),                .start = 0.25, .description = "Input that y reads, but does not declare" },
    { INPUT(on),               .start = 0, .description = "A Boolean input" },
    { OUTPUT(y),               .dependsOn = "u", .description = "gain*u + v" },
    { OUTPUT(sum),             .description = "u + v" },
    { OUTPUT(start),           .dependsOn = "", .description = "The state a" },
    { LOCAL(ratio),            .description = "u/gain" },
    { STATE(x),                .start = 1.0, .description = "Decaying state" },
    { STATE(a),                .initial = VAR_APPROX, .description = "3*u + held, by initialize" },
    { DISCRETE_STATE(held),    .start = 0.125, .description = "A discrete state" },
};

const modelDefinition MODEL_DEFINITION = {
    .name        = "directional",
    .guid        = "{00000000-0000-0000-0000-00000000000d}",
    .description = "Fixture for the test of the directional derivatives",

    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),

    .sizeOfParams         = sizeof(Params),
    .sizeOfInputs         = sizeof(Inputs),
    .sizeOfOutputs        = sizeof(Outputs),
    .sizeOfLocals         = sizeof(Locals),
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    .numberOfStates       = NUMBER_OF_DOUBLES(States),

    .getStateDerivatives = stateEquation,
    .getOutputs          = outputEquation,
    .integrator          = &FORWARD_EULER,
    .maxStepSize         = STEP_SIZE,  /* every step is a single sub-step */

    .calculateParameters = calculateParameters,
    .initialize          = initialize,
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

/* The derivative of one unknown with respect to one known, seed 1; the
   status goes to *status */
static double tryDerivative(const char* unknown, const char* known, fmi2Status* status)
{
    fmi2ValueReference unknownReference = vr(unknown);
    fmi2ValueReference knownReference = vr(known);
    fmi2Real seed = 1.0;
    fmi2Real result = NAN;

    *status = fmi2GetDirectionalDerivative(fmu, &unknownReference, 1, &knownReference, 1, &seed, &result);
    return result;
}

/* The same, for a call that must succeed */
static double derivative(const char* unknown, const char* known)
{
    fmi2Status status;
    double result = tryDerivative(unknown, known, &status);
    TEST_ASSERT_EQUAL_INT_MESSAGE(fmi2OK, status, lastMessage);
    return result;
}

/* Instantiated FMU with logging switched on */
static void instantiateFmu(void)
{
    fmu = fmi2Instantiate("directional", fmi2CoSimulation, MODEL_DEFINITION.guid, "", &CALLBACKS, fmi2False,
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
    initializeLimit = INFINITY;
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

    tryDerivative("y", "u", &status);

    TEST_ASSERT_EQUAL_INT(fmi2Error, status);
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "Illegal call sequence for fmi2GetDirectionalDerivative"));
}

void test_initializationMode_answersForTheInitialization(void)
{
    enterInitialization();

    /* start = a = 3*u + held, computed by initialize */
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 3.0, derivative("start", "u"));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "Directional derivative computed."));
}

void test_stepComplete_answersForTheOutputs(void)
{
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 2.0, derivative("y", "u"));
}

void test_stepFailed_answersForDebugging(void)
{
    /* FMI 2.0.5, section 4.2.4, footnote 8: "retrieved values are useable
       for debugging only" */
    initialized();
    failTime = STEP_SIZE;
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    TEST_ASSERT_EQUAL_INT(fmi2Discard, step(1));

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 2.0, derivative("y", "u"));
}

void test_terminated_answers(void)
{
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2Terminate(fmu));

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, derivative("sum", "v"));
}

void test_errorState_answersForDebugging(void)
{
    /* footnote 7: "retrieved values are usable for debugging only" */
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2Error, setReal("twice", 1.0));  /* a calculated parameter */

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 2.0, derivative("y", "u"));
}

void test_errorStateEnteredInInitializationMode_answersForTheOutputs(void)
{
    /* outside Initialization Mode the unknowns and knowns of the states after
       it apply: a parameter is no known there */
    enterInitialization();
    TEST_ASSERT_EQUAL_INT(fmi2Error, setReal("twice", 1.0));
    fmi2Status status;

    tryDerivative("y", "gain", &status);

    TEST_ASSERT_EQUAL_INT(fmi2Error, status);
}

/***************************************************
 * Unknowns and knowns
 ***************************************************/

void test_initializationMode_coversCalculatedParametersParametersAndExactStates(void)
{
    enterInitialization();

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 2.0, derivative("twice", "gain"));
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 0.5, derivative("y", "gain"));  /* u = 0.5 */
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, derivative("start", "held"));
    TEST_ASSERT_TRUE(derivative("y", "x") == 0.0);
}

void test_initializationMode_hasNoDeclaredZeros(void)
{
    /* <InitialUnknowns> publish no dependencies: y depends on all knowns */
    enterInitialization();

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, derivative("y", "v"));
}

void test_afterTheInitialization_undeclaredDependencyIsExactlyZero(void)
{
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));

    TEST_ASSERT_TRUE(derivative("y", "v") == 0.0);
    TEST_ASSERT_TRUE(derivative("start", "u") == 0.0);
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, derivative("sum", "v"));
}

void test_severalUnknownsAndKnowns_giveTheJacobianTimesTheSeeds(void)
{
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    fmi2ValueReference unknowns[] = { vr("y"), vr("sum") };
    fmi2ValueReference knowns[] = { vr("u"), vr("v") };
    fmi2Real seeds[] = { 2.0, -1.0 };
    fmi2Real results[2];

    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetDirectionalDerivative(fmu, unknowns, 2, knowns, 2, seeds, results));

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 2.0 * 2.0, results[0]);  /* v does not count */
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 2.0 - 1.0, results[1]);
}

/* A refused unknown or known: an error whose message names it, and the FMU
   is in the error state (fmi2DoStep is an illegal call sequence then) */
static void assertRefused(const char* unknown, const char* known, const char* expected)
{
    fmi2Status status;

    tryDerivative(unknown, known, &status);

    TEST_ASSERT_EQUAL_INT(fmi2Error, status);
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(lastMessage, "The directional derivative could not be computed"),
                                 lastMessage);
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(lastMessage, expected), lastMessage);
}

void test_afterTheInitialization_aParameterIsNoKnown(void)
{
    initialized();
    assertRefused("y", "gain", "'gain' cannot be a known");
    TEST_ASSERT_EQUAL_INT(fmi2Error, step(0));
}

void test_afterTheInitialization_aCalculatedParameterIsNoUnknown(void)
{
    initialized();
    assertRefused("twice", "u", "'twice' cannot be an unknown");
}

void test_afterTheInitialization_aStateIsNeitherKnownNorUnknown(void)
{
    initialized();
    assertRefused("x", "u", "'x' cannot be an unknown");
    fmi2FreeInstance(fmu);
    initialized();
    assertRefused("y", "x", "'x' cannot be a known");
}

void test_initializationMode_aStateWithAStartValueThatIsAGuessIsNoKnown(void)
{
    enterInitialization();
    assertRefused("y", "a", "'a' cannot be a known");
}

void test_initializationMode_aLocalIsNoUnknown(void)
{
    enterInitialization();
    assertRefused("ratio", "u", "'ratio' cannot be an unknown");
}

void test_aBooleanInputIsNoKnown(void)
{
    initialized();
    assertRefused("y", "on", "'on' cannot be a known");
}

void test_valueReferenceThatDoesNotExistIsAnError(void)
{
    initialized();
    fmi2ValueReference unknown = vr("y");
    fmi2ValueReference known = (fmi2ValueReference)MODEL_DEFINITION.numberOfVariables;
    fmi2Real seed = 1.0;
    fmi2Real result = 0.0;

    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2GetDirectionalDerivative(fmu, &unknown, 1, &known, 1, &seed, &result));
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(lastMessage, "does not exist"), lastMessage);
}

/***************************************************
 * Arguments and failures
 ***************************************************/

void test_missingArrayIsAnError(void)
{
    initialized();
    fmi2ValueReference reference = vr("u");
    fmi2Real value = 1.0;

    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2GetDirectionalDerivative(fmu, &reference, 1, &reference, 1, NULL, &value));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "invalid value reference or value"));
}

void test_noUnknownsAndNoKnowns_isNoError(void)
{
    initialized();

    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetDirectionalDerivative(fmu, NULL, 0, NULL, 0, NULL, NULL));
}

void test_failedColumn_isAnError_andLeavesTheValues(void)
{
    /* the initialization passes at u = 1, its run for u + delta fails */
    enterInitialization();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("u", 1.0));
    initializeLimit = 1.0;
    double start = getReal("start");
    fmi2Status status;

    tryDerivative("start", "u", &status);

    TEST_ASSERT_EQUAL_INT(fmi2Error, status);
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(lastMessage, "The directional derivative could not be computed: "
                                                     "initialize refuses"), lastMessage);
    TEST_ASSERT_EQUAL_DOUBLE(start, getReal("start"));
    TEST_ASSERT_EQUAL_DOUBLE(1.0, getReal("u"));
}

void test_failedInitializationOfTheUnperturbedPoint_isReportedAsByAGetter(void)
{
    enterInitialization();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("u", 2.0));
    initializeLimit = 1.0;
    fmi2Status status;

    tryDerivative("start", "u", &status);

    TEST_ASSERT_EQUAL_INT(fmi2Error, status);
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(lastMessage, "Initialization failed: initialize refuses"), lastMessage);
}

/***************************************************
 * The FMU state
 ***************************************************/

void test_call_leavesTheFMUstateUnchanged(void)
{
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    getReal("y");  /* the outputs are up to date, as the derivative brings them */
    size_t sizeBefore, sizeAfter;
    fmi2Byte* before = serializedState(&sizeBefore);
    fmi2ValueReference unknowns[] = { vr("y"), vr("sum"), vr("start") };
    fmi2ValueReference knowns[] = { vr("u"), vr("v") };
    fmi2Real seeds[] = { 1.0, 1.0 };
    fmi2Real results[3];

    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetDirectionalDerivative(fmu, unknowns, 3, knowns, 2, seeds, results));

    fmi2Byte* after = serializedState(&sizeAfter);
    TEST_ASSERT_EQUAL_size_t(sizeBefore, sizeAfter);
    TEST_ASSERT_EQUAL_MEMORY(before, after, sizeBefore);
    free(before);
    free(after);
}

void test_callInInitializationMode_leavesTheFMUstateUnchanged(void)
{
    enterInitialization();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("u", 0.75));
    getReal("start");  /* the initialization has run for the values set */
    size_t sizeBefore, sizeAfter;
    fmi2Byte* before = serializedState(&sizeBefore);
    fmi2ValueReference unknowns[] = { vr("y"), vr("start"), vr("twice") };
    fmi2ValueReference knowns[] = { vr("u"), vr("gain"), vr("x"), vr("held") };
    fmi2Real seeds[] = { 1.0, 1.0, 1.0, 1.0 };
    fmi2Real results[3];

    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetDirectionalDerivative(fmu, unknowns, 3, knowns, 4, seeds, results));

    fmi2Byte* after = serializedState(&sizeAfter);
    TEST_ASSERT_EQUAL_size_t(sizeBefore, sizeAfter);
    TEST_ASSERT_EQUAL_MEMORY(before, after, sizeBefore);
    free(before);
    free(after);
}

void test_simulationAfterACall_isTheSameAsWithout(void)
{
    /* two FMUs, one asked for derivatives between its steps */
    initialized();
    fmi2Component quiet = fmu;
    initialized();
    fmi2Component asked = fmu;

    for (int k = 0; k < 5; k++) {
        fmu = asked;
        derivative("y", "u");
        TEST_ASSERT_EQUAL_INT(fmi2OK, step(k));
        fmu = quiet;
        TEST_ASSERT_EQUAL_INT(fmi2OK, step(k));
    }

    fmu = quiet;
    double x = getReal("x");
    fmu = asked;
    TEST_ASSERT_EQUAL_DOUBLE(x, getReal("x"));
    fmi2FreeInstance(quiet);
}

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_instantiated_isAnIllegalCallSequence);
    RUN_TEST(test_initializationMode_answersForTheInitialization);
    RUN_TEST(test_stepComplete_answersForTheOutputs);
    RUN_TEST(test_stepFailed_answersForDebugging);
    RUN_TEST(test_terminated_answers);
    RUN_TEST(test_errorState_answersForDebugging);
    RUN_TEST(test_errorStateEnteredInInitializationMode_answersForTheOutputs);

    RUN_TEST(test_initializationMode_coversCalculatedParametersParametersAndExactStates);
    RUN_TEST(test_initializationMode_hasNoDeclaredZeros);
    RUN_TEST(test_afterTheInitialization_undeclaredDependencyIsExactlyZero);
    RUN_TEST(test_severalUnknownsAndKnowns_giveTheJacobianTimesTheSeeds);
    RUN_TEST(test_afterTheInitialization_aParameterIsNoKnown);
    RUN_TEST(test_afterTheInitialization_aCalculatedParameterIsNoUnknown);
    RUN_TEST(test_afterTheInitialization_aStateIsNeitherKnownNorUnknown);
    RUN_TEST(test_initializationMode_aStateWithAStartValueThatIsAGuessIsNoKnown);
    RUN_TEST(test_initializationMode_aLocalIsNoUnknown);
    RUN_TEST(test_aBooleanInputIsNoKnown);
    RUN_TEST(test_valueReferenceThatDoesNotExistIsAnError);

    RUN_TEST(test_missingArrayIsAnError);
    RUN_TEST(test_noUnknownsAndNoKnowns_isNoError);
    RUN_TEST(test_failedColumn_isAnError_andLeavesTheValues);
    RUN_TEST(test_failedInitializationOfTheUnperturbedPoint_isReportedAsByAGetter);

    RUN_TEST(test_call_leavesTheFMUstateUnchanged);
    RUN_TEST(test_callInInitializationMode_leavesTheFMUstateUnchanged);
    RUN_TEST(test_simulationAfterACall_isTheSameAsWithout);

    return UNITY_END();
}
