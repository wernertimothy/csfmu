/**
 * Test of algebraic variables (VAR_ALGEBRAIC) through the FMI wrapper: their
 * start value is a guess that can be set only before the initialization
 * (initial="approx"), a read in Initialization Mode solves the algebraic
 * equations for the current values, the instantiated state keeps the guess,
 * and a solution that fails is an error in a getter and in
 * fmi2ExitInitializationMode and discards a step in fmi2DoStep.
 *
 * The FMI wrapper (src/fmi2Functions.c) is linked against the model
 * definition below instead of a real model, as in test_fmi2_locals.c, so the
 * test is built for every model and runs in the sanitizer job.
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

/***************************************************
 * Test model: a resistor network (see tests/unit/test_algebraics.c)
 *
 *     C*dv_C/dt = (v_n - v_C)/R2
 *             0 = (u - v_n)/R1 - (v_n - v_C)/R2 - v_n/R3
 *
 * with R1 = R2 = R3 = 1 and C = 1, so v_n = (u + v_C)/3. The residual is NaN
 * after the time t_fail, a tunable parameter.
 ***************************************************/

typedef struct { double t_fail; } Params;
typedef struct { double u; } Inputs;
typedef struct { double node; } Outputs;
typedef struct { double v_C; } States;
typedef struct { double v_n; } Algebraics;

static void stateEquation(modelInstance* m)
{
    const Algebraics* w = (const Algebraics*)m->algebraics;
    m->stateDerivatives[0] = w->v_n - m->states[0];
}

static void outputEquation(modelInstance* m)
{
    ((Outputs*)m->outputs)->node = ((const Algebraics*)m->algebraics)->v_n;
}

static void residual(modelInstance* m)
{
    const Params*     p  = m->params;
    const Inputs*     in = m->inputs;
    const Algebraics* w  = (const Algebraics*)m->algebraics;
    double vC = m->states[0];

    m->algebraicResiduals[0] = (m->time > p->t_fail) ? NAN : (in->u - w->v_n) - (w->v_n - vC) - w->v_n;
}

static const modelVariable VARIABLES[] = {
    { PARAM(t_fail),    .start = 1e9, .description = "Time after which the residual is NaN" },
    { INPUT(u),         .start = 1.0, .description = "Source voltage" },
    { OUTPUT(node),     .dependsOn = "u", .description = "The node voltage" },
    { STATE(v_C),       .start = 0.0, .description = "Capacitor voltage" },
    { ALGEBRAIC(v_n),   .start = 0.0, .description = "Node voltage" },
};

const modelDefinition MODEL_DEFINITION = {
    .name        = "algebraics",
    .guid        = "{00000000-0000-0000-0000-000000000008}",
    .description = "Fixture for the test of algebraic variables",

    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),

    .sizeOfParams       = sizeof(Params),
    .sizeOfInputs       = sizeof(Inputs),
    .sizeOfOutputs      = sizeof(Outputs),
    .numberOfStates     = NUMBER_OF_DOUBLES(States),
    .numberOfAlgebraics = NUMBER_OF_DOUBLES(Algebraics),

    .getStateDerivatives  = stateEquation,
    .getOutputs           = outputEquation,
    .getAlgebraicResidual = residual,
    .integrator           = &RUNGE_KUTTA_4,
    .maxStepSize          = STEP_SIZE / 2,  /* two sub-steps per step */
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

/* The memory callbacks: calloc and free behind functions of this program
   (see test_fmi2_locals.c, MSVC C4232) */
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

static void instantiateFmu(void)
{
    fmu = fmi2Instantiate("algebraics", fmi2CoSimulation, MODEL_DEFINITION.guid, "", &CALLBACKS, fmi2False,
                          fmi2True);
    TEST_ASSERT_NOT_NULL(fmu);
}

static void enterInitializationMode(void)
{
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetupExperiment(fmu, fmi2False, 0.0, 0.0, fmi2False, 0.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2EnterInitializationMode(fmu));
}

static void initializeFmu(void)
{
    instantiateFmu();
    enterInitializationMode();
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2ExitInitializationMode(fmu));
}

static fmi2Status step(int k)
{
    return fmi2DoStep(fmu, k * STEP_SIZE, STEP_SIZE, fmi2False);
}

void setUp(void)
{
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

void test_algebraicVariable_holdsItsGuess_inTheInstantiatedState(void)
{
    /* The model is not initialized there: the algebraic variable holds its
       start value, or the value the master set, and the outputs are computed
       with it (FMI 2.0.5, section 2.2.7, initial: "approx: The variable is an
       iteration variable of an algebraic loop and the iteration at
       initialization starts with the start value") */
    instantiateFmu();

    TEST_ASSERT_EQUAL_DOUBLE(0.0, getReal("v_n"));
    TEST_ASSERT_EQUAL_DOUBLE(0.0, getReal("node"));

    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("v_n", 0.7));
    TEST_ASSERT_EQUAL_DOUBLE(0.7, getReal("v_n"));
    TEST_ASSERT_EQUAL_DOUBLE(0.7, getReal("node"));
}

void test_algebraicVariable_cannotBeSet_inInitializationMode(void)
{
    instantiateFmu();
    enterInitializationMode();

    TEST_ASSERT_EQUAL_INT(fmi2Error, setReal("v_n", 0.7));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "algebraic variable"));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "before fmi2EnterInitializationMode"));
}

void test_algebraicVariable_cannotBeSet_afterTheInitialization(void)
{
    initializeFmu();

    TEST_ASSERT_EQUAL_INT(fmi2Error, setReal("v_n", 0.7));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "algebraic variable"));
}

void test_readInInitializationMode_solvesForTheCurrentValues(void)
{
    instantiateFmu();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("v_n", 0.7));  /* the guess */
    enterInitializationMode();

    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 1.0 / 3.0, getReal("node"));
    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("u", 2.0));
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 2.0 / 3.0, getReal("v_n"));
    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("v_C", 1.0));
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 1.0, getReal("node"));

    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2ExitInitializationMode(fmu));
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 1.0, getReal("v_n"));
}

void test_theAlgebraicVariable_followsTheStates_afterAStep(void)
{
    initializeFmu();

    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));

    TEST_ASSERT_DOUBLE_WITHIN(1e-15, (1.0 + getReal("v_C")) / 3.0, getReal("node"));
}

void test_aFailedSolution_inAGetter_isAnError(void)
{
    /* Tests what csfmu accepts beyond FMI 2.0.5, section 4.2.4: a read after
       a set in Step Complete, without fmi2DoStep in between */
    initializeFmu();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("t_fail", -1.0));

    fmi2ValueReference r = vr("node");
    fmi2Real value = 0.0;
    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2GetReal(fmu, &r, 1, &value));

    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "The outputs could not be computed"));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "Residual 0"));
}

void test_aFailedSolution_failsTheInitialization(void)
{
    instantiateFmu();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("t_fail", -1.0));
    enterInitializationMode();

    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2ExitInitializationMode(fmu));

    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "Initialization failed"));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "Residual 0"));
}

void test_aFailedSolution_discardsTheStep_andRollsBack(void)
{
    initializeFmu();
    TEST_ASSERT_EQUAL_INT(fmi2OK, step(0));
    double vC = getReal("v_C");
    double vN = getReal("v_n");

    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("t_fail", 0.15));
    TEST_ASSERT_EQUAL_INT(fmi2Discard, step(1));

    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "Residual 0"));
    fmi2Real lastSuccessfulTime = -1.0;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetRealStatus(fmu, fmi2LastSuccessfulTime, &lastSuccessfulTime));
    TEST_ASSERT_EQUAL_DOUBLE(STEP_SIZE, lastSuccessfulTime);
    TEST_ASSERT_EQUAL_DOUBLE(vC, getReal("v_C"));
    TEST_ASSERT_EQUAL_DOUBLE(vN, getReal("v_n"));
}

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_algebraicVariable_holdsItsGuess_inTheInstantiatedState);
    RUN_TEST(test_algebraicVariable_cannotBeSet_inInitializationMode);
    RUN_TEST(test_algebraicVariable_cannotBeSet_afterTheInitialization);
    RUN_TEST(test_readInInitializationMode_solvesForTheCurrentValues);
    RUN_TEST(test_theAlgebraicVariable_followsTheStates_afterAStep);
    RUN_TEST(test_aFailedSolution_inAGetter_isAnError);
    RUN_TEST(test_aFailedSolution_failsTheInitialization);
    RUN_TEST(test_aFailedSolution_discardsTheStep_andRollsBack);

    return UNITY_END();
}
