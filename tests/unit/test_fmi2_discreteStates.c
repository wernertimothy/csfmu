/**
 * Test of discrete states (VAR_DISCRETE_STATE) and sample hits through the
 * FMI wrapper: discrete states of every type are read with the getters, set
 * like states (before the simulation; with initial="approx" only before the
 * initialization), updated at the sample hits of fmi2DoStep (a hit at a
 * communication point by the step that starts there), and part of the FMU
 * state and of fmi2Reset, together with the pending hit.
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
 * Test model: dx/dt = u_c, y = x; at every hit (every 0.1) u_c = r, n = n + 1
 ***************************************************/

typedef struct { double r; } Inputs;
typedef struct { double y; } Outputs;
typedef struct { double x; } States;
typedef struct { double u_c; int n; bool armed; } DiscreteStates;

/* The initialization makes u_c NaN */
static bool poisonInitialization = false;

static void stateEquation(modelInstance* m)
{
    m->stateDerivatives[0] = ((const DiscreteStates*)m->discreteStates)->u_c;
}

static void outputEquation(modelInstance* m)
{
    ((Outputs*)m->outputs)->y = m->states[0];
}

/* Arms the controller (armed has initial = approx: its start value is a guess) */
static simStatus initialize(modelInstance* m)
{
    DiscreteStates* xd = m->discreteStates;
    xd->armed = true;
    if (poisonInitialization) {
        xd->u_c = NAN;
    }
    return SIM_OK;
}

static simStatus update(modelInstance* m)
{
    DiscreteStates* xd = m->discreteStates;
    xd->u_c = ((const Inputs*)m->inputs)->r;
    xd->n++;
    return SIM_OK;
}

static const modelVariable VARIABLES[] = {
    { INPUT(r),              .start = 1.0, .description = "Value sampled at every hit" },
    { OUTPUT(y),             .dependsOn = "", .description = "The state" },
    { STATE(x),              .start = 0.0, .description = "Ramp with the sampled slope" },
    { DISCRETE_STATE(u_c),   .start = 0.0, .description = "Sampled value of r" },
    { DISCRETE_STATE(n),     .start = 0, .description = "Number of samples" },
    { DISCRETE_STATE(armed), .start = 0, .initial = VAR_APPROX, .description = "Set by the initialization" },
};

const modelDefinition MODEL_DEFINITION = {
    .name        = "discrete_states",
    .guid        = "{00000000-0000-0000-0000-000000000032}",
    .description = "Fixture for the test of discrete states",

    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),

    .sizeOfInputs         = sizeof(Inputs),
    .sizeOfOutputs        = sizeof(Outputs),
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    .numberOfStates       = NUMBER_OF_DOUBLES(States),

    .getStateDerivatives = stateEquation,
    .getOutputs          = outputEquation,
    .integrator          = &FORWARD_EULER,
    .maxStepSize         = STEP_SIZE,  /* every step is a single sub-step */

    .initialize = initialize,

    .discreteUpdate = update,
    .sampleTime     = STEP_SIZE,  /* every communication point is a hit */
    .sampleOffset   = 0.0,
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

static int getInteger(const char* name)
{
    fmi2ValueReference r = vr(name);
    fmi2Integer value = -1;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetInteger(fmu, &r, 1, &value));
    return value;
}

static bool getBoolean(const char* name)
{
    fmi2ValueReference r = vr(name);
    fmi2Boolean value = fmi2False;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetBoolean(fmu, &r, 1, &value));
    return value != fmi2False;
}

static fmi2Status setReal(const char* name, double value)
{
    fmi2ValueReference r = vr(name);
    return fmi2SetReal(fmu, &r, 1, &value);
}

static fmi2Status setInteger(const char* name, int value)
{
    fmi2ValueReference r = vr(name);
    fmi2Integer v = value;
    return fmi2SetInteger(fmu, &r, 1, &v);
}

static fmi2Status setBoolean(const char* name, bool value)
{
    fmi2ValueReference r = vr(name);
    fmi2Boolean v = value ? fmi2True : fmi2False;
    return fmi2SetBoolean(fmu, &r, 1, &v);
}

/* Instantiated FMU with logging switched on */
static void instantiateFmu(void)
{
    fmu = fmi2Instantiate("discrete_states", fmi2CoSimulation, MODEL_DEFINITION.guid, "", &CALLBACKS, fmi2False,
                          fmi2True);
    TEST_ASSERT_NOT_NULL(fmu);
}

/* Experiment from time 0, through initialization mode */
static void initializeExperiment(void)
{
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetupExperiment(fmu, fmi2False, 0.0, 0.0, fmi2False, 0.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2EnterInitializationMode(fmu));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2ExitInitializationMode(fmu));
}

/* Instantiated and initialized FMU, starting at time 0 */
static void initializeFmu(void)
{
    instantiateFmu();
    initializeExperiment();
}

/* Communication steps number first ... last, step k from k * STEP_SIZE to (k + 1) * STEP_SIZE */
static void steps(int first, int last)
{
    for (int k = first; k <= last; k++) {
        TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2DoStep(fmu, k * STEP_SIZE, STEP_SIZE, fmi2False));
    }
}

void setUp(void)
{
    poisonInitialization = false;
    lastMessage[0] = '\0';
    fmu = NULL;
}

void tearDown(void)
{
    fmi2FreeInstance(fmu);
    fmu = NULL;
}

/***************************************************
 * Variable access
 ***************************************************/

void test_discreteStates_ofAllTypes_canBeRead(void)
{
    instantiateFmu();

    TEST_ASSERT_EQUAL_DOUBLE(0.0, getReal("u_c"));
    TEST_ASSERT_EQUAL_INT(0, getInteger("n"));
    TEST_ASSERT_FALSE(getBoolean("armed"));
}

void test_discreteStates_canBeSetUntilTheInitializationEnds(void)
{
    instantiateFmu();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("u_c", 2.5));
    TEST_ASSERT_EQUAL_INT(fmi2OK, setInteger("n", 7));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetupExperiment(fmu, fmi2False, 0.0, 0.0, fmi2False, 0.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2EnterInitializationMode(fmu));
    TEST_ASSERT_EQUAL_INT(fmi2OK, setInteger("n", 8));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2ExitInitializationMode(fmu));

    TEST_ASSERT_EQUAL_DOUBLE(2.5, getReal("u_c"));
    TEST_ASSERT_EQUAL_INT(8, getInteger("n"));
}

void test_approxDiscreteState_isAGuess_setOnlyBeforeTheInitialization(void)
{
    instantiateFmu();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setBoolean("armed", false));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetupExperiment(fmu, fmi2False, 0.0, 0.0, fmi2False, 0.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2EnterInitializationMode(fmu));

    /* what the master reads in initialization mode is already initialized */
    TEST_ASSERT_TRUE(getBoolean("armed"));

    TEST_ASSERT_EQUAL_INT(fmi2Error, setBoolean("armed", false));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "initial=\"approx\""));
}

void test_discreteStates_cannotBeSetAfterTheInitialization(void)
{
    initializeFmu();

    TEST_ASSERT_EQUAL_INT(fmi2Error, setReal("u_c", 2.5));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "can only be set before the simulation starts"));
}

void test_nonFiniteDiscreteState_failsTheInitialization(void)
{
    poisonInitialization = true;
    instantiateFmu();
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetupExperiment(fmu, fmi2False, 0.0, 0.0, fmi2False, 0.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2EnterInitializationMode(fmu));

    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2ExitInitializationMode(fmu));
    TEST_ASSERT_NOT_NULL(strstr(lastMessage, "discrete state 'u_c' is not finite"));
}

/***************************************************
 * Sample hits of fmi2DoStep
 ***************************************************/

void test_doStep_processesTheHitAtItsStart_withTheInputsSetThere(void)
{
    initializeFmu();
    TEST_ASSERT_EQUAL_INT(0, getInteger("n"));  /* the hit at 0 is the first step's */

    steps(0, 4);
    TEST_ASSERT_EQUAL_INT(5, getInteger("n"));  /* hits 0 ... 0.4; 0.5 is the next step's */
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.5, getReal("y"));

    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("r", 3.0));
    steps(5, 5);

    TEST_ASSERT_EQUAL_INT(6, getInteger("n"));
    TEST_ASSERT_EQUAL_DOUBLE(3.0, getReal("u_c"));               /* the hit at 0.5 sampled r = 3 */
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.5 + 0.3, getReal("y"));  /* and the step used it */
}

void test_FMUstate_keepsThePendingHit(void)
{
    initializeFmu();
    steps(0, 2);

    fmi2FMUstate state = NULL;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetFMUstate(fmu, &state));
    steps(3, 3);
    double y = getReal("y");
    TEST_ASSERT_EQUAL_INT(4, getInteger("n"));

    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetFMUstate(fmu, state));
    TEST_ASSERT_EQUAL_INT(3, getInteger("n"));
    steps(3, 3);

    TEST_ASSERT_EQUAL_INT(4, getInteger("n"));
    TEST_ASSERT_TRUE(y == getReal("y"));  /* bit for bit */
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2FreeFMUstate(fmu, &state));
}

void test_serializedFMUstate_carriesTheDiscreteStatesAndThePendingHit(void)
{
    initializeFmu();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("r", 2.0));
    steps(0, 2);

    fmi2FMUstate state = NULL;
    size_t size = 0;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetFMUstate(fmu, &state));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SerializedFMUstateSize(fmu, state, &size));
    fmi2Byte* bytes = malloc(size);
    TEST_ASSERT_NOT_NULL(bytes);
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SerializeFMUstate(fmu, state, bytes, size));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2FreeFMUstate(fmu, &state));

    /* Start over in a new instance */
    fmi2FreeInstance(fmu);
    initializeFmu();
    TEST_ASSERT_EQUAL_INT(0, getInteger("n"));

    fmi2FMUstate restored = NULL;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2DeSerializeFMUstate(fmu, bytes, size, &restored));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetFMUstate(fmu, restored));
    TEST_ASSERT_EQUAL_INT(3, getInteger("n"));
    TEST_ASSERT_EQUAL_DOUBLE(2.0, getReal("u_c"));

    /* the hit at 0.3 is still to come, exactly once */
    steps(3, 3);
    TEST_ASSERT_EQUAL_INT(4, getInteger("n"));

    free(bytes);
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2FreeFMUstate(fmu, &restored));
}

void test_reset_restartsTheDiscreteStates_andTheHitAtTheStartTime(void)
{
    initializeFmu();
    TEST_ASSERT_EQUAL_INT(fmi2OK, setReal("r", 2.0));
    steps(0, 2);

    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2Reset(fmu));
    TEST_ASSERT_EQUAL_INT(0, getInteger("n"));
    TEST_ASSERT_EQUAL_DOUBLE(0.0, getReal("u_c"));
    TEST_ASSERT_FALSE(getBoolean("armed"));

    initializeExperiment();
    steps(0, 0);
    TEST_ASSERT_EQUAL_INT(1, getInteger("n"));     /* the hit at 0 again */
    TEST_ASSERT_EQUAL_DOUBLE(1.0, getReal("u_c"));  /* with the start value of r */
}

int main(void)
{
    UNITY_BEGIN();
    RUN_TEST(test_discreteStates_ofAllTypes_canBeRead);
    RUN_TEST(test_discreteStates_canBeSetUntilTheInitializationEnds);
    RUN_TEST(test_approxDiscreteState_isAGuess_setOnlyBeforeTheInitialization);
    RUN_TEST(test_discreteStates_cannotBeSetAfterTheInitialization);
    RUN_TEST(test_nonFiniteDiscreteState_failsTheInitialization);
    RUN_TEST(test_doStep_processesTheHitAtItsStart_withTheInputsSetThere);
    RUN_TEST(test_FMUstate_keepsThePendingHit);
    RUN_TEST(test_serializedFMUstate_carriesTheDiscreteStatesAndThePendingHit);
    RUN_TEST(test_reset_restartsTheDiscreteStates_andTheHitAtTheStartTime);
    return UNITY_END();
}
