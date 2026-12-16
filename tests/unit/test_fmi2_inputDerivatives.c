/**
 * Test of fmi2SetRealInputDerivatives through the FMI wrapper: the FMU
 * states it is accepted in (FMI 2.0.5, section 4.2.4, state machine table:
 * those of fmi2SetReal), the orders (section 4.2.1: 0 "is not allowed",
 * higher orders are ignored with fmi2Warning), the variables it refuses,
 * the step that moves the inputs along the derivatives, how long they hold
 * (one step), what the inputs and the outputs read after it, the FMU state
 * that keeps them, and the derivatives of the outputs that see them.
 *
 * The FMI wrapper (src/fmi2Functions.c) is linked against the model
 * definition below instead of a real model, as in
 * test_fmi2_outputDerivatives.c, so the test is built for every model and
 * runs in the sanitizer job. The reads of the inputs inside a step are
 * tested in test_inputProvider.c.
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

/* Agreement of a derivative computed by forward differences: about 1e-8 */
#define SLOPE_TOLERANCE 1e-7

/***************************************************
 * Test model, a ramp integrator with a feedthrough:
 *
 *     dx/dt = u          (NaN from the time failTime on)
 *     y = x,  z = gain * u
 *
 * RUNGE_KUTTA_4 in steps of STEP_SIZE integrates an input that moves
 * linearly in time exactly: x(t_k + h) = x_k + u_k*h + du_k*h^2/2. The
 * second Real input w and the Integer input n are not used by the
 * equations.
 ***************************************************/

typedef struct { double gain; } Params;
typedef struct { double u; double w; int n; } Inputs;
typedef struct { double y; double z; } Outputs;
typedef struct { double x; } States;

static double failTime;  /* the state equation is NaN from this time on */

static void stateEquation(modelInstance* m)
{
    const Inputs* in = m->inputs;
    m->stateDerivatives[0] = (m->time >= failTime) ? NAN : in->u;
}

static void outputEquation(modelInstance* m)
{
    const Params* p   = m->params;
    const Inputs* in  = m->inputs;
    Outputs*      out = m->outputs;

    out->y = m->states[0];
    out->z = p->gain * in->u;
}

static const modelVariable VARIABLES[] = {
    { PARAM(gain), .start = 3.0, .description = "Gain of the feedthrough" },
    { INPUT(u),    .start = 1.0, .description = "Integrated input" },
    { INPUT(w),    .start = 0.0, .description = "A Real input the equations do not use" },
    { INPUT(n),    .start = 0,   .description = "An Integer input" },
    { OUTPUT(y),   .dependsOn = "", .description = "x" },
    { OUTPUT(z),   .dependsOn = "u", .description = "gain*u" },
    { STATE(x),    .start = 0.0, .description = "Integral of u" },
};

const modelDefinition MODEL_DEFINITION = {
    .name        = "input_derivatives",
    .guid        = "{00000000-0000-0000-0000-000000000045}",
    .description = "Fixture for the test of the input derivatives",

    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),

    .sizeOfParams   = sizeof(Params),
    .sizeOfInputs   = sizeof(Inputs),
    .sizeOfOutputs  = sizeof(Outputs),
    .numberOfStates = NUMBER_OF_DOUBLES(States),

    .getStateDerivatives = stateEquation,
    .getOutputs          = outputEquation,
    .integrator          = &RUNGE_KUTTA_4,
    .maxStepSize         = STEP_SIZE,
};

/***************************************************
 * FMU helpers
 ***************************************************/

static char lastMessage[512];
static char lastWarning[512];  /* the last message logged with fmi2Warning */

static void logger(fmi2ComponentEnvironment environment, fmi2String instanceName, fmi2Status status,
                   fmi2String category, fmi2String message, ...)
{
    (void)environment;
    (void)instanceName;
    (void)category;

    va_list args;
    va_start(args, message);
    vsnprintf(lastMessage, sizeof(lastMessage), message, args);
    va_end(args);
    if (status == fmi2Warning) {
        memcpy(lastWarning, lastMessage, sizeof(lastWarning));
    }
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
    TEST_ASSERT_EQUAL_INT_MESSAGE(fmi2OK, fmi2GetReal(fmu, &r, 1, &value), lastMessage);
    return value;
}

static void setReal(const char* name, double value)
{
    fmi2ValueReference r = vr(name);
    TEST_ASSERT_EQUAL_INT_MESSAGE(fmi2OK, fmi2SetReal(fmu, &r, 1, &value), lastMessage);
}

/* Sets the derivative of the given order of one variable */
static fmi2Status setDerivative(const char* name, fmi2Integer order, double value)
{
    fmi2ValueReference r = vr(name);
    return fmi2SetRealInputDerivatives(fmu, &r, 1, &order, &value);
}

/* Instantiated FMU with logging switched on */
static void instantiateFmu(void)
{
    fmu = fmi2Instantiate("input_derivatives", fmi2CoSimulation, MODEL_DEFINITION.guid, "", &CALLBACKS, fmi2False,
                          fmi2True);
    TEST_ASSERT_NOT_NULL(fmu);
}

/* Set up an instantiated FMU and enter Initialization Mode */
static void enterInitialization(void)
{
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetupExperiment(fmu, fmi2False, 0.0, 0.0, fmi2False, 0.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2EnterInitializationMode(fmu));
}

/* An FMU in stepComplete at the start time */
static void initialized(void)
{
    instantiateFmu();
    enterInitialization();
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2ExitInitializationMode(fmu));
}

/* Communication step number k, from k * STEP_SIZE to (k + 1) * STEP_SIZE */
static fmi2Status step(int k)
{
    return fmi2DoStep(fmu, k * STEP_SIZE, STEP_SIZE, fmi2False);
}

/* x after a step of STEP_SIZE from x0 with u = u0 + du*(t - t_k) */
static double rampIntegral(double x0, double u0, double du)
{
    return x0 + u0 * STEP_SIZE + du * STEP_SIZE * STEP_SIZE / 2.0;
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
    lastWarning[0] = '\0';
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

void test_setWhenInstantiated_actsInTheFirstStep(void)
{
    /* FMI 2.0.5, section 4.2.4: in instantiated "one can set input
       derivatives" */
    instantiateFmu();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, 2.0));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "Input derivatives set."));
    enterInitialization();
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2ExitInitializationMode(fmu));

    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));

    TEST_ASSERT_DOUBLE_WITHIN(1e-15, rampIntegral(0.0, 1.0, 2.0), getReal("y"));
}

void test_setInInitializationMode_actsInTheFirstStep(void)
{
    instantiateFmu();
    enterInitialization();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, 2.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2ExitInitializationMode(fmu));

    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));

    TEST_ASSERT_DOUBLE_WITHIN(1e-15, rampIntegral(0.0, 1.0, 2.0), getReal("y"));
}

void test_setBetweenSteps_actsInTheNextStep(void)
{
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    double x = getReal("y");
    setReal("u", 2.0);
    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, -4.0));

    TEST_ASSERT_EQUAL_INT(fmi2OK, step(1));

    TEST_ASSERT_DOUBLE_WITHIN(1e-15, rampIntegral(x, 2.0, -4.0), getReal("y"));
}

void test_stepFailed_terminatedAndError_areIllegalCallSequences(void)
{
    initialized();
    failTime = 0.5 * STEP_SIZE;
    TEST_ASSERT_EQUAL_INT(fmi2Discard, step(0));
    TEST_ASSERT_EQUAL_INT(fmi2Error, setDerivative("u", 1, 1.0));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "Illegal call sequence for fmi2SetRealInputDerivatives"));
    fmi2FreeInstance(fmu);

    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2Terminate(fmu));
    TEST_ASSERT_EQUAL_INT(fmi2Error, setDerivative("u", 1, 1.0));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "Illegal call sequence for fmi2SetRealInputDerivatives"));

    /* now in the error state */
    TEST_ASSERT_EQUAL_INT(fmi2Error, setDerivative("u", 1, 1.0));
}

/***************************************************
 * Orders and variables
 ***************************************************/

void test_orderZeroAndBelow_areNotAllowed(void)
{
    static const fmi2Integer ORDERS[] = { 0, -1 };
    for (size_t k = 0; k < ARRAY_LEN(ORDERS); k++) {
        initialized();
        TEST_ASSERT_EQUAL_INT(fmi2Error, setDerivative("u", ORDERS[k], 1.0));
        TEST_ASSERT_NOT_NULL(strstr(lastMessage, "is not allowed: the first derivative is order 1."));
        fmi2FreeInstance(fmu);
        fmu = NULL;
    }
}

void test_higherOrder_isIgnoredWithAWarning(void)
{
    /* the step holds u, as without the call */
    initialized();

    TEST_ASSERT_EQUAL_INT(fmi2Warning, setDerivative("u", 2, 5.0));
    TEST_ASSERT_NOT_NULL(strstr(lastWarning, "the derivative of order 2 of 'u'"));
    TEST_ASSERT_NOT_NULL(strstr(lastWarning, "is ignored"));

    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, rampIntegral(0.0, 1.0, 0.0), getReal("y"));
}

void test_firstAndHigherOrderInOneCall_setTheFirst(void)
{
    initialized();
    fmi2ValueReference references[] = { vr("u"), vr("u") };
    fmi2Integer orders[] = { 1, 2 };
    fmi2Real values[] = { 2.0, 5.0 };

    TEST_ASSERT_EQUAL_INT(fmi2Warning, fmi2SetRealInputDerivatives(fmu, references, 2, orders, values));

    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, rampIntegral(0.0, 1.0, 2.0), getReal("y"));
}

void test_variablesThatAreNoRealInputs_areRefused(void)
{
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2Error, setDerivative("y", 1, 1.0));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "variable 'y'"));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "is no input: only inputs have derivatives."));
    fmi2FreeInstance(fmu);

    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2Error, setDerivative("gain", 1, 1.0));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "variable 'gain'"));
    fmi2FreeInstance(fmu);

    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2Error, setDerivative("n", 1, 1.0));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "is of type Integer, not Real"));
    fmi2FreeInstance(fmu);

    initialized();
    fmi2ValueReference missing = (fmi2ValueReference)MODEL_DEFINITION.numberOfVariables;
    fmi2Integer order = 1;
    fmi2Real value = 1.0;
    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2SetRealInputDerivatives(fmu, &missing, 1, &order, &value));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "does not exist"));
}

void test_missingArrays_areRefused(void)
{
    initialized();
    fmi2ValueReference reference = vr("u");
    fmi2Real value = 1.0;

    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2SetRealInputDerivatives(fmu, &reference, 1, NULL, &value));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "invalid order"));
}

void test_noVariables_isAllowed(void)
{
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetRealInputDerivatives(fmu, NULL, 0, NULL, NULL));
}

/***************************************************
 * The step and what follows
 ***************************************************/

void test_derivatives_holdForOneStep(void)
{
    /* afterwards the inputs hold again, until derivatives are set again */
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, 2.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    double x = getReal("y");

    TEST_ASSERT_EQUAL_INT(fmi2OK, step(1));

    TEST_ASSERT_DOUBLE_WITHIN(1e-15, rampIntegral(x, 1.0, 0.0), getReal("y"));
}

void test_afterTheStep_theInputsReadAsSet_andTheOutputsSeeTheInterpolatedInputs(void)
{
    /* u = 1 + 2*(t - 0): z = gain*u(0.1) = 3*1.2 at the end of the step,
       while u reads 1, the value set */
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, 2.0));

    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));

    TEST_ASSERT_TRUE(getReal("u") == 1.0);
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 3.0 * 1.2, getReal("z"));
}

void test_aSetAfterTheStep_givesOutputsOfTheInputsAsSet(void)
{
    /* a read after a set (outside the standard's call sequence) brings the
       outputs up to date with the inputs as they are set */
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, 2.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));

    setReal("w", 7.0);

    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 3.0 * 1.0, getReal("z"));
}

void test_onlyInputsWithADerivative_move(void)
{
    /* w has no derivative: the step leaves it bit for bit, also -0.0 */
    initialized();
    setReal("w", -0.0);
    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, 2.0));

    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));

    double w = getReal("w");
    TEST_ASSERT_TRUE(w == 0.0 && signbit(w));
}

void test_resetClearsTheDerivatives(void)
{
    instantiateFmu();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, 2.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2Reset(fmu));
    enterInitialization();
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2ExitInitializationMode(fmu));

    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));

    TEST_ASSERT_DOUBLE_WITHIN(1e-15, rampIntegral(0.0, 1.0, 0.0), getReal("y"));
}

void test_derivativeThatIsNotFinite_discardsTheStep(void)
{
    /* like an input that is set to NaN: the state is not finite */
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, NAN));

    TEST_ASSERT_EQUAL_INT(fmi2Discard, step(0));

    TEST_ASSERT_TRUE(getReal("y") == 0.0);
    TEST_ASSERT_TRUE(getReal("u") == 1.0);
}

/***************************************************
 * The FMU state
 ***************************************************/

void test_fmuStateBetweenSetAndStep_repeatsTheStep(void)
{
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    setReal("u", 2.0);
    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, -4.0));
    fmi2FMUstate state = NULL;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetFMUstate(fmu, &state));

    TEST_ASSERT_EQUAL_INT(fmi2OK, step(1));
    size_t size = 0;
    fmi2Byte* first = serializedState(&size);

    /* the step clears the derivatives; the FMU state brings them back */
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetFMUstate(fmu, state));
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(1));
    size_t againSize = 0;
    fmi2Byte* again = serializedState(&againSize);

    TEST_ASSERT_EQUAL_size_t(size, againSize);
    TEST_ASSERT_EQUAL_MEMORY(first, again, size);

    free(first);
    free(again);
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2FreeFMUstate(fmu, &state));
}

void test_serializedFmuStateBetweenSetAndStep_repeatsTheStep(void)
{
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, 2.0));
    size_t size = 0;
    fmi2Byte* bytes = serializedState(&size);

    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    double first = getReal("y");

    fmi2FMUstate state = NULL;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2DeSerializeFMUstate(fmu, bytes, size, &state));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetFMUstate(fmu, state));
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));

    TEST_ASSERT_TRUE(getReal("y") == first);
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, rampIntegral(0.0, 1.0, 2.0), first);

    free(bytes);
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2FreeFMUstate(fmu, &state));
}

/***************************************************
 * Derivatives of the outputs
 ***************************************************/

static double directionalDerivativeOfZ(void)
{
    fmi2ValueReference unknown = vr("z");
    fmi2ValueReference known = vr("u");
    fmi2Real seed = 1.0;
    fmi2Real result = -1.0;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetDirectionalDerivative(fmu, &unknown, 1, &known, 1, &seed, &result));
    return result;
}

void test_directionalDerivative_isTheSameWithDerivativesSet(void)
{
    /* its finite differences move the inputs themselves */
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    double without = directionalDerivativeOfZ();

    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, 2.0));

    TEST_ASSERT_TRUE(directionalDerivativeOfZ() == without);
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 3.0, without);
}

static double outputDerivative(const char* name)
{
    fmi2ValueReference reference = vr(name);
    fmi2Integer order = 1;
    fmi2Real value = -1.0;
    TEST_ASSERT_EQUAL_INT_MESSAGE(fmi2OK, fmi2GetRealOutputDerivatives(fmu, &reference, 1, &order, &value),
                                  lastMessage);
    return value;
}

void test_outputDerivatives_afterTheStep_holdTheInputs(void)
{
    /* the derivatives are 0 after the step: dz/dt = gain * 0 */
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, 2.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 0.0, outputDerivative("z"));
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, outputDerivative("y"));
}

void test_outputDerivatives_withDerivativesSet_includeTheInputsPart(void)
{
    /* Outside the standard's call sequence (a get after a set between
       steps): dz/dt = gain * du/dt = 6; y = x has no feedthrough, dy/dt = u */
    initialized();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    size_t size = 0;
    TEST_ASSERT_EQUAL_INT(fmi2OK, setDerivative("u", 1, 2.0));
    fmi2Byte* before = serializedState(&size);

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE * 6.0, 6.0, outputDerivative("z"));
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, outputDerivative("y"));

    /* the call changes nothing, and the step still uses the derivatives */
    size_t afterSize = 0;
    fmi2Byte* after = serializedState(&afterSize);
    TEST_ASSERT_EQUAL_MEMORY(before, after, size);
    double x = getReal("y");
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(1));
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, rampIntegral(x, 1.0, 2.0), getReal("y"));

    free(before);
    free(after);
}

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_setWhenInstantiated_actsInTheFirstStep);
    RUN_TEST(test_setInInitializationMode_actsInTheFirstStep);
    RUN_TEST(test_setBetweenSteps_actsInTheNextStep);
    RUN_TEST(test_stepFailed_terminatedAndError_areIllegalCallSequences);

    RUN_TEST(test_orderZeroAndBelow_areNotAllowed);
    RUN_TEST(test_higherOrder_isIgnoredWithAWarning);
    RUN_TEST(test_firstAndHigherOrderInOneCall_setTheFirst);
    RUN_TEST(test_variablesThatAreNoRealInputs_areRefused);
    RUN_TEST(test_missingArrays_areRefused);
    RUN_TEST(test_noVariables_isAllowed);

    RUN_TEST(test_derivatives_holdForOneStep);
    RUN_TEST(test_afterTheStep_theInputsReadAsSet_andTheOutputsSeeTheInterpolatedInputs);
    RUN_TEST(test_aSetAfterTheStep_givesOutputsOfTheInputsAsSet);
    RUN_TEST(test_onlyInputsWithADerivative_move);
    RUN_TEST(test_resetClearsTheDerivatives);
    RUN_TEST(test_derivativeThatIsNotFinite_discardsTheStep);

    RUN_TEST(test_fmuStateBetweenSetAndStep_repeatsTheStep);
    RUN_TEST(test_serializedFmuStateBetweenSetAndStep_repeatsTheStep);

    RUN_TEST(test_directionalDerivative_isTheSameWithDerivativesSet);
    RUN_TEST(test_outputDerivatives_afterTheStep_holdTheInputs);
    RUN_TEST(test_outputDerivatives_withDerivativesSet_includeTheInputsPart);

    return UNITY_END();
}
