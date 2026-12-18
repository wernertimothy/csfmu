/**
 * The counts of the work of the simulation (model->statistics, see
 * modelStatistics in model.h): the cost of a step of every built-in method,
 * as the table "Cost of a step" in docs/csfmu_gettingStarted.md states it,
 * and the three sets of counts (the total, the last call, the largest call).
 *
 * The model is a damped oscillator, linear, with its own Jacobian and
 * zeroTimeDerivative (it does not read the time):
 *
 *     dx1/dt = x2
 *     dx2/dt = -stiffness * x1 - 0.5 * x2
 *
 * A stiffness raised between two calls makes the step-size guess of an
 * adaptive method far too long, so it rejects attempts. After t > failAfter
 * the state equation is NaN, so a step there is discarded.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"
#include "simulation.h"
#include "evaluate.h"

typedef struct { double stiffness; double failAfter; } Params;
typedef struct { double x1; double x2; } States;

static void oscillatorSystem(modelInstance* m)
{
    const Params* p  = m->params;
    const States* x  = (const States*)m->states;
    States*       dx = (States*)m->stateDerivatives;

    dx->x1 = x->x2;
    dx->x2 = (m->time > p->failAfter) ? NAN : -p->stiffness * x->x1 - 0.5 * x->x2;
}

static void oscillatorJacobian(modelInstance* m)
{
    const Params* p = m->params;
    double*       J = m->jacobian;

    J[0] = 0.0;
    J[1] = 1.0;
    J[2] = -p->stiffness;
    J[3] = -0.5;
}

static void nothing(modelInstance* m)
{
    (void)m;
}

static const modelVariable VARIABLES[] = {
    { PARAM(stiffness), .start = 1.0 },
    { PARAM(failAfter), .start = INFINITY },
    { STATE(x1), .start = 1.0 },
    { STATE(x2), .start = 0.0 },
};

static const modelDefinition OSCILLATOR = {
    .name                = "oscillator",
    .variables           = VARIABLES,
    .numberOfVariables   = ARRAY_LEN(VARIABLES),
    .sizeOfParams        = sizeof(Params),
    .numberOfStates      = NUMBER_OF_DOUBLES(States),
    .getStateDerivatives = oscillatorSystem,
    .getOutputs          = nothing,
    .getJacobian         = oscillatorJacobian,
    .getTimeDerivative   = zeroTimeDerivative,
    .integrator          = &RUNGE_KUTTA_4,
    .maxStepSize         = 0.01,
};

static modelInstance* model;

/* The oscillator with another integrator and maxStepSize (static: the model
   keeps a pointer to it until it is freed; the work memory is sized for one
   descriptor) */
static void useMethod(const integratorDef* integrator, double maxStepSize)
{
    static modelDefinition definition;
    freeModel(model);
    definition = OSCILLATOR;
    definition.integrator = integrator;
    definition.maxStepSize = maxStepSize;
    model = newModel(&definition);
    TEST_ASSERT_NOT_NULL(model);
}

/* ... with steps of 0.01 */
static void useIntegrator(const integratorDef* integrator)
{
    useMethod(integrator, 0.01);
}

/* Raises the stiffness 10^4 times, to an angular frequency of 100 */
static void stiffen(void)
{
    ((Params*)model->params)->stiffness = 1e4;
}

/* A call of simulateTo() that must succeed; returns its counts */
static const modelCounts* simulate(double tEnd)
{
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, simulateTo(model, tEnd), model->message);
    return &model->statistics.lastCall;
}

void setUp(void)
{
    model = NULL;
}

void tearDown(void)
{
    freeModel(model);
    model = NULL;
}

/***************************************************
 * The cost of a step, method by method
 ***************************************************/

void test_forwardEuler_evaluatesOncePerStep(void)
{
    /* f at the start of every step, which simulateTo() evaluates */
    useIntegrator(&FORWARD_EULER);
    const modelCounts* call = simulate(0.1);

    TEST_ASSERT_EQUAL_UINT64(10, call->steps);
    TEST_ASSERT_EQUAL_UINT64(10, call->derivatives);
    TEST_ASSERT_EQUAL_UINT64(0, call->jacobians);
    TEST_ASSERT_EQUAL_UINT64(0, call->decompositions);
}

void test_rungeKutta4_evaluatesFourTimesPerStep(void)
{
    /* f at the start and 3 stages */
    useIntegrator(&RUNGE_KUTTA_4);
    const modelCounts* call = simulate(0.1);

    TEST_ASSERT_EQUAL_UINT64(10, call->steps);
    TEST_ASSERT_EQUAL_UINT64(40, call->derivatives);
    TEST_ASSERT_EQUAL_UINT64(0, call->rejectedSteps);
}

void test_dormandPrince5_evaluatesSixTimesPerAttempt(void)
{
    /* First same as last: f at the start of the first step of a call, then 6
       stages per attempt; the first call also evaluates f once for the
       starting step size. Calls of 0.5 s with steps of up to 1 s; the
       stiffness raised after 5 s makes it reject attempts */
    useMethod(&DORMAND_PRINCE_5, 1.0);
    uint64_t rejected = 0;
    for (int k = 1; k <= 20; k++) {
        if (k == 11) {
            stiffen();
        }
        const modelCounts* call = simulate(0.5 * k);
        TEST_ASSERT_EQUAL_UINT64((k == 1) + 1 + 6 * (call->steps + call->rejectedSteps), call->derivatives);
        TEST_ASSERT_EQUAL_UINT64(0, call->jacobians);
        rejected += call->rejectedSteps;
    }
    TEST_ASSERT_TRUE_MESSAGE(rejected > 0, "no attempt was rejected: the identity is not tested on them");
}

void test_ros34pw2_evaluatesThreeTimesPerAttempt(void)
{
    /* f at the start of every step, the Jacobian once per step, and per
       attempt 3 stages and one LU decomposition; the first call also
       evaluates f once for the starting step size. Calls of 0.5 s with steps
       of up to 1 s; the stiffness raised after 5 s makes it reject attempts */
    useMethod(&ROS34PW2, 1.0);
    uint64_t rejected = 0;
    for (int k = 1; k <= 20; k++) {
        if (k == 11) {
            stiffen();
        }
        const modelCounts* call = simulate(0.5 * k);
        uint64_t attempts = call->steps + call->rejectedSteps;
        TEST_ASSERT_EQUAL_UINT64((k == 1) + call->steps + 3 * attempts, call->derivatives);
        TEST_ASSERT_EQUAL_UINT64(call->steps, call->jacobians);
        TEST_ASSERT_EQUAL_UINT64(attempts, call->decompositions);
        rejected += call->rejectedSteps;
    }
    TEST_ASSERT_TRUE_MESSAGE(rejected > 0, "no attempt was rejected: the identity is not tested on them");
}

void test_backwardEuler_takesTheJacobianAndADecompositionPerNewtonIteration(void)
{
    /* f at the start of every step, and per Newton iteration f, the
       model's Jacobian and one LU decomposition */
    useIntegrator(&BACKWARD_EULER);
    const modelCounts* call = simulate(0.1);

    TEST_ASSERT_EQUAL_UINT64(10, call->steps);
    TEST_ASSERT_TRUE(call->newtonIterations >= call->steps);
    TEST_ASSERT_EQUAL_UINT64(call->newtonIterations, call->jacobians);
    TEST_ASSERT_EQUAL_UINT64(call->newtonIterations, call->decompositions);
    TEST_ASSERT_EQUAL_UINT64(call->steps + call->newtonIterations, call->derivatives);
}

void test_ros34pw2Fixed_costsTheSameInEveryStep(void)
{
    /* f at the start and 3 stages, the Jacobian and one LU decomposition */
    useIntegrator(&ROS34PW2_FIXED);
    const modelCounts* call = simulate(0.1);

    TEST_ASSERT_EQUAL_UINT64(10, call->steps);
    TEST_ASSERT_EQUAL_UINT64(40, call->derivatives);
    TEST_ASSERT_EQUAL_UINT64(10, call->jacobians);
    TEST_ASSERT_EQUAL_UINT64(10, call->decompositions);
}

void test_linearlyImplicitEuler_evaluatesOncePerStep(void)
{
    /* f at the start, the Jacobian and one LU decomposition */
    useIntegrator(&LINEARLY_IMPLICIT_EULER);
    const modelCounts* call = simulate(0.1);

    TEST_ASSERT_EQUAL_UINT64(10, call->steps);
    TEST_ASSERT_EQUAL_UINT64(10, call->derivatives);
    TEST_ASSERT_EQUAL_UINT64(10, call->jacobians);
    TEST_ASSERT_EQUAL_UINT64(10, call->decompositions);
    TEST_ASSERT_EQUAL_UINT64(0, call->newtonIterations);
}

/***************************************************
 * The three sets
 ***************************************************/

void test_lastCall_isTheWorkOfTheCall_maximumTheLargest_totalTheSum(void)
{
    useIntegrator(&RUNGE_KUTTA_4);
    simulate(0.1);   /* 10 steps */
    simulate(0.15);  /* 5 steps */

    const modelStatistics* s = &model->statistics;
    TEST_ASSERT_EQUAL_UINT64(5, s->lastCall.steps);
    TEST_ASSERT_EQUAL_UINT64(20, s->lastCall.derivatives);
    TEST_ASSERT_EQUAL_UINT64(10, s->maximum.steps);
    TEST_ASSERT_EQUAL_UINT64(40, s->maximum.derivatives);
    TEST_ASSERT_EQUAL_UINT64(15, s->total.steps);
    TEST_ASSERT_EQUAL_UINT64(60, s->total.derivatives);
}

void test_refusedCall_countsNothing(void)
{
    useIntegrator(&RUNGE_KUTTA_4);
    simulate(0.1);
    modelStatistics before = model->statistics;

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 0.05));  /* before the start */

    modelCounts zero;
    memset(&zero, 0, sizeof(zero));
    TEST_ASSERT_EQUAL_MEMORY(&zero, &model->statistics.lastCall, sizeof(zero));
    TEST_ASSERT_EQUAL_MEMORY(&before.total, &model->statistics.total, sizeof(modelCounts));
    TEST_ASSERT_EQUAL_MEMORY(&before.maximum, &model->statistics.maximum, sizeof(modelCounts));
}

void test_discardedCall_keepsTheWorkItDid(void)
{
    /* f is NaN after t = 0.0505: the step from 0.05 evaluates its stages
       after it and ends at states that are not finite, so the call is
       discarded and the model rolled back to the start, but the work was
       done: 5 steps accepted, and 6 steps of 4 evaluations each */
    useIntegrator(&RUNGE_KUTTA_4);
    ((Params*)model->params)->failAfter = 0.0505;

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 0.1));
    TEST_ASSERT_TRUE(model->time == 0.0);

    const modelStatistics* s = &model->statistics;
    TEST_ASSERT_EQUAL_UINT64(5, s->lastCall.steps);
    TEST_ASSERT_EQUAL_UINT64(6 * 4, s->lastCall.derivatives);
    TEST_ASSERT_EQUAL_MEMORY(&s->total, &s->lastCall, sizeof(modelCounts));
    TEST_ASSERT_EQUAL_MEMORY(&s->total, &s->maximum, sizeof(modelCounts));
}

void test_workOutsideTheCalls_countsInTheTotalOnly(void)
{
    useIntegrator(&RUNGE_KUTTA_4);
    simulate(0.1);
    modelStatistics before = model->statistics;

    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateDerivatives(model));

    TEST_ASSERT_EQUAL_UINT64(before.total.derivatives + 1, model->statistics.total.derivatives);
    TEST_ASSERT_EQUAL_MEMORY(&before.lastCall, &model->statistics.lastCall, sizeof(modelCounts));
    TEST_ASSERT_EQUAL_MEMORY(&before.maximum, &model->statistics.maximum, sizeof(modelCounts));
}

void test_restoredSnapshot_leavesTheCountsAsTheyAre(void)
{
    /* The counts are not model data: the work after the snapshot was done */
    useIntegrator(&RUNGE_KUTTA_4);
    void* snapshot = malloc(modelDataSize(model->def));
    TEST_ASSERT_NOT_NULL(snapshot);
    saveModelData(model, snapshot);
    simulate(0.1);
    modelStatistics after = model->statistics;

    restoreModelData(model, snapshot);
    free(snapshot);

    TEST_ASSERT_TRUE(model->time == 0.0);
    TEST_ASSERT_EQUAL_MEMORY(&after, &model->statistics, sizeof(modelStatistics));
}

void test_resetModel_zeroesTheCounts(void)
{
    useIntegrator(&RUNGE_KUTTA_4);
    simulate(0.1);

    resetModel(model);

    modelStatistics zero;
    memset(&zero, 0, sizeof(zero));
    TEST_ASSERT_EQUAL_MEMORY(&zero, &model->statistics, sizeof(zero));
}

// ============ Test Runner ============

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_forwardEuler_evaluatesOncePerStep);
    RUN_TEST(test_rungeKutta4_evaluatesFourTimesPerStep);
    RUN_TEST(test_dormandPrince5_evaluatesSixTimesPerAttempt);
    RUN_TEST(test_ros34pw2_evaluatesThreeTimesPerAttempt);
    RUN_TEST(test_backwardEuler_takesTheJacobianAndADecompositionPerNewtonIteration);
    RUN_TEST(test_ros34pw2Fixed_costsTheSameInEveryStep);
    RUN_TEST(test_linearlyImplicitEuler_evaluatesOncePerStep);

    RUN_TEST(test_lastCall_isTheWorkOfTheCall_maximumTheLargest_totalTheSum);
    RUN_TEST(test_refusedCall_countsNothing);
    RUN_TEST(test_discardedCall_keepsTheWorkItDid);
    RUN_TEST(test_workOutsideTheCalls_countsInTheTotalOnly);
    RUN_TEST(test_restoredSnapshot_leavesTheCountsAsTheyAre);
    RUN_TEST(test_resetModel_zeroesTheCounts);

    return UNITY_END();
}
