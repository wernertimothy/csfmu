/**
 * Test of the internals block (modelDefinition.sizeOfInternals) through the
 * FMI wrapper: the internals are part of the FMU state, of the serialized FMU
 * state and of the rollback of a discarded step, and fmi2Reset zeroes them.
 *
 * The FMI wrapper (src/fmi2Functions.c) is linked against the model
 * definition below instead of a real model, as in
 * test_fmi2_integratorContract.c, so the test is built for every model and
 * runs in the sanitizer job.
 *
 * The internals are not published, so the test reads them through the model
 * instance the fixture's functions were last called with (fixtureModel).
 */

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "fmi2Functions.h"
#include "model.h"

/* Communication step size, and the number of sub-steps fmi2DoStep divides it into */
#define STEP_SIZE 0.1
#define SUBSTEPS  2

/***************************************************
 * Test model: dx/dt = -x, y = x, steps = number of integrator sub-steps
 ***************************************************/

typedef struct { double y; int steps; } Outputs;
typedef struct { double x; } States;
typedef struct { int steps; } Internals;

/* The integrator fails (NaN state) when it reaches this sub-step, 0 = never */
static int failAtStep = 0;

/* Model instance the fixture's functions were last called with */
static modelInstance* fixtureModel = NULL;

static void stateEquation(modelInstance* m)
{
    fixtureModel = m;
    m->stateDerivatives[0] = -m->states[0];
}

/* The output equation only reads the internals */
static void outputEquation(modelInstance* m)
{
    const Internals* internals = m->internals;
    Outputs* out = m->outputs;

    fixtureModel = m;
    out->y = m->states[0];
    out->steps = internals->steps;
}

/* Explicit Euler that counts its sub-steps in the internals. The test
 * integrator writes the internals because the hooks that write them in a
 * real model (initialization, discrete and event updates) do not exist yet;
 * a model's own state and output equations only read them */
static simStatus integratorStep(modelInstance* m, double stepSize, double* stepTaken)
{
    Internals* internals = m->internals;
    double t0 = m->time;

    fixtureModel = m;
    internals->steps++;
    m->states[0] += stepSize * m->stateDerivatives[0];
    if (internals->steps == failAtStep) {
        m->states[0] = NAN;
    }
    m->time = t0 + stepSize;
    *stepTaken = stepSize;
    return SIM_OK;
}

static const integratorDef TEST_INTEGRATOR = {
    .name  = "explicit Euler that counts its steps",
    .step  = integratorStep,
    .order = 1,
};

static const modelVariable VARIABLES[] = {
    { OUTPUT(y),     .dependsOn = "", .description = "The state" },
    { OUTPUT(steps), .dependsOn = "", .description = "Number of integrator sub-steps, copied from the internals" },
    { STATE(x),      .start = 1.0,    .description = "Decaying state" },
};

const modelDefinition MODEL_DEFINITION = {
    .name        = "internals",
    .guid        = "{00000000-0000-0000-0000-000000000002}",
    .description = "Fixture for the test of the internals block",

    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),

    .sizeOfOutputs   = sizeof(Outputs),
    .sizeOfInternals = sizeof(Internals),
    .numberOfStates  = NUMBER_OF_DOUBLES(States),

    .getStateDerivatives = stateEquation,
    .getOutputs          = outputEquation,
    .integrator          = &TEST_INTEGRATOR,
    .maxStepSize         = STEP_SIZE / SUBSTEPS,
};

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

static int getInteger(const char* name)
{
    fmi2ValueReference r = vr(name);
    fmi2Integer value = -1;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetInteger(fmu, &r, 1, &value));
    return value;
}

/* Value of the internals of the FMU's model instance */
static int internalSteps(void)
{
    TEST_ASSERT_NOT_NULL(fixtureModel);
    return ((const Internals*)fixtureModel->internals)->steps;
}

/* Set up and initialize an instantiated FMU, starting at time 0 */
static void initializeExperiment(void)
{
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetupExperiment(fmu, fmi2False, 0.0, 0.0, fmi2False, 0.0));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2EnterInitializationMode(fmu));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2ExitInitializationMode(fmu));
}

/* Instantiated and initialized FMU, starting at time 0 */
static void initializeFmu(void)
{
    fmu = fmi2Instantiate("internals", fmi2CoSimulation, MODEL_DEFINITION.guid, "", &CALLBACKS, fmi2False, fmi2False);
    TEST_ASSERT_NOT_NULL(fmu);
    initializeExperiment();
}

/* Communication step number k, from k * STEP_SIZE to (k + 1) * STEP_SIZE */
static fmi2Status step(int k)
{
    return fmi2DoStep(fmu, k * STEP_SIZE, STEP_SIZE, fmi2False);
}

/* Communication steps first, ..., last, each of which must succeed */
static void steps(int first, int last)
{
    for (int k = first; k <= last; k++) {
        TEST_ASSERT_EQUAL_INT(fmi2OK, step(k));
    }
}

void setUp(void)
{
    failAtStep = 0;
    fixtureModel = NULL;
    fmu = NULL;
}

void tearDown(void)
{
    fmi2FreeInstance(fmu);
}

/***************************************************
 * Tests
 ***************************************************/

void test_internals_areZeroAfterInitialization(void)
{
    initializeFmu();

    TEST_ASSERT_EQUAL_INT(0, internalSteps());
    TEST_ASSERT_EQUAL_INT(0, getInteger("steps"));
}

void test_internals_keepTheirValueFromStepToStep(void)
{
    initializeFmu();

    steps(0, 2);

    TEST_ASSERT_EQUAL_INT(3 * SUBSTEPS, internalSteps());
    TEST_ASSERT_EQUAL_INT(3 * SUBSTEPS, getInteger("steps"));
}

void test_setFMUstate_restoresTheInternals(void)
{
    initializeFmu();
    steps(0, 1);

    fmi2FMUstate state = NULL;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetFMUstate(fmu, &state));
    steps(2, 3);
    int first = getInteger("steps");

    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetFMUstate(fmu, state));
    TEST_ASSERT_EQUAL_INT(2 * SUBSTEPS, internalSteps());

    /* Stepping again repeats the trajectory, also in the output computed from the internals */
    steps(2, 3);
    TEST_ASSERT_EQUAL_INT(first, getInteger("steps"));

    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2FreeFMUstate(fmu, &state));
}

void test_serializedFMUstate_carriesTheInternals(void)
{
    initializeFmu();
    steps(0, 2);

    /* Serialize a snapshot taken after three steps */
    fmi2FMUstate state = NULL;
    size_t size = 0;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2GetFMUstate(fmu, &state));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SerializedFMUstateSize(fmu, state, &size));
    fmi2Byte* bytes = malloc(size);
    TEST_ASSERT_NOT_NULL(bytes);
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SerializeFMUstate(fmu, state, bytes, size));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2FreeFMUstate(fmu, &state));

    /* Start over: the internals are zero again */
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2Reset(fmu));
    initializeExperiment();
    TEST_ASSERT_EQUAL_INT(0, internalSteps());

    /* The deserialized snapshot brings the internals back */
    fmi2FMUstate restored = NULL;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2DeSerializeFMUstate(fmu, bytes, size, &restored));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2SetFMUstate(fmu, restored));
    TEST_ASSERT_EQUAL_INT(3 * SUBSTEPS, internalSteps());

    /* ... and the simulation continues from them */
    steps(3, 3);
    TEST_ASSERT_EQUAL_INT(4 * SUBSTEPS, getInteger("steps"));

    free(bytes);
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2FreeFMUstate(fmu, &restored));
}

/* The bytes of a snapshot of the FMU taken now; free() them */
static fmi2Byte* serializedSnapshot(size_t* size)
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

void test_deserializedFMUstate_mustBeInExactlyOneState(void)
{
    initializeFmu();
    steps(0, 1);

    /* Two snapshots that differ in nothing but the state of the state
       machine: Step Complete, and Terminated (fmi2Terminate changes nothing
       else). Their differing bytes are that field, wherever it is */
    size_t size = 0;
    size_t sizeTerminated = 0;
    fmi2Byte* stepComplete = serializedSnapshot(&size);
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2Terminate(fmu));
    fmi2Byte* terminated = serializedSnapshot(&sizeTerminated);
    TEST_ASSERT_EQUAL_size_t(size, sizeTerminated);

    /* Both states at once, as damaged or crafted bytes could have them */
    fmi2Byte* both = malloc(size);
    TEST_ASSERT_NOT_NULL(both);
    size_t differing = 0;
    for (size_t k = 0; k < size; k++) {
        both[k] = (fmi2Byte)(stepComplete[k] | terminated[k]);
        differing += (stepComplete[k] != terminated[k]) ? 1 : 0;
    }
    TEST_ASSERT_TRUE(differing >= 1 && differing <= sizeof(unsigned int));

    /* Each snapshot on its own is accepted, the mix of both is refused */
    fmi2FMUstate restored = NULL;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2DeSerializeFMUstate(fmu, terminated, size, &restored));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2FreeFMUstate(fmu, &restored));
    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2DeSerializeFMUstate(fmu, both, size, &restored));
    TEST_ASSERT_NULL(restored);

    free(stepComplete);
    free(terminated);
    free(both);
}

void test_deserializedFMUstate_mustHaveTheLayoutOfThisBuild(void)
{
    initializeFmu();
    steps(0, 1);

    /* The serialized state of this build holds the layout hash of its model
       data; changing one bit of it makes the bytes look like the state of a
       build whose variables lie elsewhere, with the same size and GUID */
    size_t size = 0;
    fmi2Byte* bytes = serializedSnapshot(&size);
    uint32_t layoutHash = modelDataLayoutHash(&MODEL_DEFINITION);
    size_t position = 0;
    while (position + sizeof(layoutHash) <= size && memcmp(bytes + position, &layoutHash, sizeof(layoutHash)) != 0) {
        position++;
    }
    TEST_ASSERT_TRUE_MESSAGE(position + sizeof(layoutHash) <= size, "the layout hash is in the bytes");

    fmi2FMUstate restored = NULL;
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2DeSerializeFMUstate(fmu, bytes, size, &restored));
    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2FreeFMUstate(fmu, &restored));

    bytes[position] = (fmi2Byte)(bytes[position] ^ 1);
    TEST_ASSERT_EQUAL_INT(fmi2Error, fmi2DeSerializeFMUstate(fmu, bytes, size, &restored));
    TEST_ASSERT_NULL(restored);

    free(bytes);
}

void test_reset_zeroesTheInternals(void)
{
    initializeFmu();
    steps(0, 1);

    TEST_ASSERT_EQUAL_INT(fmi2OK, fmi2Reset(fmu));
    TEST_ASSERT_EQUAL_INT(0, internalSteps());

    initializeExperiment();
    TEST_ASSERT_EQUAL_INT(0, getInteger("steps"));
}

/* The last sub-step of the third communication step fails. Its earlier
 * sub-steps have already advanced the internals, and the rollback to the
 * communication point takes them back as well */
void test_discardedStep_rollsBackTheInternals(void)
{
    initializeFmu();
    steps(0, 1);
    failAtStep = 3 * SUBSTEPS;

    TEST_ASSERT_EQUAL_INT(fmi2Discard, step(2));

    TEST_ASSERT_EQUAL_INT(2 * SUBSTEPS, internalSteps());
}

int main(void)
{
    UNITY_BEGIN();
    RUN_TEST(test_internals_areZeroAfterInitialization);
    RUN_TEST(test_internals_keepTheirValueFromStepToStep);
    RUN_TEST(test_setFMUstate_restoresTheInternals);
    RUN_TEST(test_serializedFMUstate_carriesTheInternals);
    RUN_TEST(test_deserializedFMUstate_mustBeInExactlyOneState);
    RUN_TEST(test_deserializedFMUstate_mustHaveTheLayoutOfThisBuild);
    RUN_TEST(test_reset_zeroesTheInternals);
    RUN_TEST(test_discardedStep_rollsBackTheInternals);
    return UNITY_END();
}
