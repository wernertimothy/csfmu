/**
 * The cost of the adaptive methods through simulateTo(), the path of
 * fmi2DoStep, with the communication steps of a HiL master: steps of
 * maxStepSize = 1e-3, simulateTo((k + 1) * 1e-3) for k = 0, 1, ...
 *
 *     dx/dt = -x,  x(0) = 1
 *
 * The error estimate never limits a step of 1e-3 on this model, so every call
 * costs exactly one integration step: 7 evaluations of f for DORMAND_PRINCE_5
 * (f at the start of the call, 6 stages: first same as last), 6 for ROS34PW2
 * with one state (f at the start, one finite-difference column of the
 * Jacobian, df/dt by a finite difference in time, 3 stages).
 *
 * Two things used to break that (P3P.1):
 * - In about half of the calls (k + 1) * 1e-3 - k * 1e-3 is one rounding step
 *   longer than 1e-3. A full step then left a step of about 1e-15 s, and the
 *   step-size guess it left (5 times that) took about 18 steps to grow back.
 * - A step that the end of an interval cuts short (here a time event 0.05 ms
 *   before a communication point) left a guess of 5 times its own length, so
 *   the next call took more than one step.
 *
 * The integrator is fixed per FMU at build time (ROADMAP D4), so both methods
 * are checked here, on two definitions that differ only in their integrator
 * (the work memory is sized for one descriptor).
 */

#include <math.h>
#include <stdio.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"
#include "simulation.h"

#define STEP  1e-3   /* communication step and maxStepSize */
#define CALLS 5000

typedef struct { double x; } States;

/* What the model records, and its time event (INFINITY: none) */
static int evaluations;
static double eventTime;

static void decay(modelInstance* m)
{
    evaluations++;
    m->stateDerivatives[0] = -m->states[0];
}

static void nothing(modelInstance* m)
{
    (void)m;
}

static double nextTimeEvent(modelInstance* m)
{
    return (m->time < eventTime) ? eventTime : INFINITY;
}

static simStatus noUpdate(modelInstance* m)
{
    (void)m;
    return SIM_OK;
}

static const modelVariable VARIABLES[] = {
    { STATE(x), .start = 1.0 },
};

#define DECAY_MODEL(modelName, method)                     \
    {                                                      \
        .name                = modelName,                  \
        .variables           = VARIABLES,                  \
        .numberOfVariables   = ARRAY_LEN(VARIABLES),       \
        .numberOfStates      = NUMBER_OF_DOUBLES(States),  \
        .getStateDerivatives = decay,                      \
        .getOutputs          = nothing,                    \
        .integrator          = &(method),                  \
        .maxStepSize         = STEP,                       \
        .getNextTimeEvent    = nextTimeEvent,              \
        .eventUpdate         = noUpdate,                   \
    }

static const modelDefinition WITH_DOPRI5 = DECAY_MODEL("decay_dopri5", DORMAND_PRINCE_5);
static const modelDefinition WITH_ROS34PW2 = DECAY_MODEL("decay_ros34pw2", ROS34PW2);

/* Each method with the evaluations of f of one integration step */
static const struct {
    const modelDefinition* definition;
    int perStep;
} CASES[] = {
    { &WITH_DOPRI5, 7 },
    { &WITH_ROS34PW2, 6 },
};

static modelInstance* model;

void setUp(void)
{
    evaluations = 0;
    eventTime = INFINITY;
    model = NULL;
}

void tearDown(void)
{
    freeModel(model);
}

/* Simulates one communication step to (k + 1) * STEP and returns the
   evaluations of f it took */
static int costOfCall(int k)
{
    evaluations = 0;
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, simulateTo(model, (double)(k + 1) * STEP), model->message);
    return evaluations;
}

void test_communicationStepsOfMaxStepSize_costOneStepEach(void)
{
    for (size_t i = 0; i < ARRAY_LEN(CASES); i++) {
        freeModel(model);
        model = newModel(CASES[i].definition);

        /* the first call may estimate its starting step size */
        int expensive = 0;
        int worst = 0;
        int worstCall = 0;
        for (int k = 0; k < CALLS; k++) {
            int cost = costOfCall(k);
            if (k > 0 && cost != CASES[i].perStep) {
                expensive++;
            }
            if (k > 0 && cost > worst) {
                worst = cost;
                worstCall = k;
            }
        }

        char message[160];
        snprintf(message, sizeof(message), "%s: %d of %d calls do not cost %d evaluations, the worst %d (call %d)",
                 CASES[i].definition->name, expensive, CALLS - 1, CASES[i].perStep, worst, worstCall);
        TEST_MESSAGE(message);
        TEST_ASSERT_EQUAL_INT_MESSAGE(0, expensive, message);
        TEST_ASSERT_DOUBLE_WITHIN(1e-6 * exp(-5.0), exp(-5.0), model->states[0]);
    }
}

void test_aStepCutShortBeforeACommunicationPoint_leavesTheStepSizeOfTheNextCall(void)
{
    /* The call to 0.011 is cut by the time event into steps of 0.95 ms and
       0.05 ms; the calls after it take one step of 1 ms each again */
    for (size_t i = 0; i < ARRAY_LEN(CASES); i++) {
        freeModel(model);
        model = newModel(CASES[i].definition);
        eventTime = 0.01095;

        int costs[20];
        for (int k = 0; k < (int)ARRAY_LEN(costs); k++) {
            costs[k] = costOfCall(k);
        }

        char message[160];
        snprintf(message, sizeof(message), "%s: the call with the event costs %d, the next ones %d %d %d",
                 CASES[i].definition->name, costs[10], costs[11], costs[12], costs[13]);
        TEST_MESSAGE(message);
        TEST_ASSERT_EQUAL_INT_MESSAGE(2 * CASES[i].perStep, costs[10], message);
        for (int k = 11; k < (int)ARRAY_LEN(costs); k++) {
            TEST_ASSERT_EQUAL_INT_MESSAGE(CASES[i].perStep, costs[k], message);
        }
    }
}

// ============ Test Runner ============

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_communicationStepsOfMaxStepSize_costOneStepEach);
    RUN_TEST(test_aStepCutShortBeforeACommunicationPoint_leavesTheStepSizeOfTheNextCall);

    return UNITY_END();
}
