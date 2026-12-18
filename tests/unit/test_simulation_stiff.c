/**
 * Stiffness through simulateTo(), the path of fmi2DoStep: the van der Pol
 * oscillator with mu = 1000 and maxStepSize = 1, once with an explicit and
 * once with a stiff integrator.
 *
 *     dx1/dt = x2
 *     dx2/dt = mu * (1 - x1^2) * x2 - x1
 *
 * On its slow branches the Jacobian has the eigenvalue mu*(1 - x1^2), about
 * -3000 at x1 = 2, so RUNGE_KUTTA_4 is stable only for steps below about
 * 1e-3, while the solution changes over hundreds of seconds (the period is
 * 1614.40, SciPy's Radau at rtol = 1e-9). With steps of 1 it blows up and
 * the step is discarded; ROS34PW2 completes the period in fewer than
 * 1e4 steps. The integrator is fixed per FMU at build time, so
 * the two are compared here, on two definitions that differ only in their
 * integrator (the work memory is sized for one descriptor).
 *
 * The fixed-step stiff methods LINEARLY_IMPLICIT_EULER and ROS34PW2_FIXED
 * complete the period in steps of 0.01, where RUNGE_KUTTA_4 discards
 * (h*|lambda| = 30 against its limit of 2.785), with the same number of
 * evaluations of f in every step, and get more accurate with a shorter step.
 *
 * The van der Pol oscillator of this test is a copy of the equations, not
 * the shipped model src/models/van_der_pol (unit tests use definitions of
 * their own).
 */

#include <math.h>
#include <stdio.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"
#include "simulation.h"
#include "evaluate.h"

#define MU     1000.0
#define PERIOD 1614.40

typedef struct { double mu; } Params;
typedef struct { double x1; double x2; } States;

/* Evaluations of the state equation */
static long evaluations;

static void vanDerPolSystem(modelInstance* m)
{
    evaluations++;
    const Params* p  = m->params;
    const States* x  = (const States*)m->states;
    States*       dx = (States*)m->stateDerivatives;

    dx->x1 = x->x2;
    dx->x2 = p->mu * (1.0 - x->x1 * x->x1) * x->x2 - x->x1;
}

static void vanDerPolJacobian(modelInstance* m)
{
    const Params* p = m->params;
    const States* x = (const States*)m->states;
    double*       J = m->jacobian;

    J[0] = 0.0;
    J[1] = 1.0;
    J[2] = -2.0 * p->mu * x->x1 * x->x2 - 1.0;
    J[3] = p->mu * (1.0 - x->x1 * x->x1);
}

static void nothing(modelInstance* m)
{
    (void)m;
}

/* ROS34PW2 that counts its steps: a copy of the descriptor with another
   step function, made at run time (the fields of ROS34PW2 are no constant
   expressions) */
static int steps;
static integratorDef COUNTING_ROS34PW2;

static simStatus countingStep(modelInstance* m, double hMax, double* hTaken)
{
    steps++;
    return ROS34PW2.step(m, hMax, hTaken);
}

static const modelVariable VARIABLES[] = {
    { PARAM(mu), .start = MU },
    { STATE(x1), .start = 2.0 },
    { STATE(x2), .start = 0.0 },
};

static const modelDefinition EXPLICIT = {
    .name                = "van_der_pol_explicit",
    .variables           = VARIABLES,
    .numberOfVariables   = ARRAY_LEN(VARIABLES),
    .sizeOfParams        = sizeof(Params),
    .numberOfStates      = NUMBER_OF_DOUBLES(States),
    .getStateDerivatives = vanDerPolSystem,
    .getOutputs          = nothing,
    .getJacobian         = vanDerPolJacobian,
    .integrator          = &RUNGE_KUTTA_4,
    .maxStepSize         = 1.0,
};

static const modelDefinition STIFF = {
    .name                = "van_der_pol_stiff",
    .variables           = VARIABLES,
    .numberOfVariables   = ARRAY_LEN(VARIABLES),
    .sizeOfParams        = sizeof(Params),
    .numberOfStates      = NUMBER_OF_DOUBLES(States),
    .getStateDerivatives = vanDerPolSystem,
    .getOutputs          = nothing,
    .getJacobian         = vanDerPolJacobian,
    .integrator          = &COUNTING_ROS34PW2,
    .maxStepSize         = 1.0,
};

static modelInstance* model;

void setUp(void)
{
    COUNTING_ROS34PW2 = ROS34PW2;
    COUNTING_ROS34PW2.step = countingStep;
    steps = 0;
    evaluations = 0;
    model = NULL;
}

void tearDown(void)
{
    freeModel(model);
}

void test_explicitMethod_beyondItsStabilityLimit_isDiscarded(void)
{
    model = newModel(&EXPLICIT);

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 10.0));
    TEST_ASSERT_NOT_NULL(strstr(model->message, "is not finite"));

    /* rolled back to the start */
    TEST_ASSERT_TRUE(model->time == 0.0);
    TEST_ASSERT_TRUE(model->states[0] == 2.0);
    TEST_ASSERT_TRUE(model->states[1] == 0.0);
}

void test_stiffMethod_completesAPeriod_inFewerThan10000Steps(void)
{
    /* One call over the whole period, so the error estimate alone sets the
     * steps (at most maxStepSize = 1, hence at least 1615 of them). Measured:
     * 3936 steps, ending at (2.000001, -0.000667), back at the start (2, 0)
     * of the cycle */
    model = newModel(&STIFF);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, PERIOD));

    TEST_ASSERT_TRUE(isfinite(model->states[0]) && isfinite(model->states[1]));
    TEST_ASSERT_TRUE(steps >= 1615);
    TEST_ASSERT_TRUE_MESSAGE(steps < 10000, "too many steps for one period");

    /* The core counts the same steps and evaluations */
    TEST_ASSERT_EQUAL_UINT64((uint64_t)steps, model->statistics.lastCall.steps);
    TEST_ASSERT_EQUAL_UINT64((uint64_t)evaluations, model->statistics.lastCall.derivatives);
}

/* The stiff model with another integrator, maxStepSize, Jacobian and time
   derivative (static: the model keeps a pointer to it until it is freed) */
static void useMethod(const integratorDef* integrator, double maxStepSize, jacobianFn jacobian,
                      timeDerivativeFn timeDerivative)
{
    static modelDefinition definition;
    freeModel(model);
    definition = STIFF;
    definition.integrator = integrator;
    definition.maxStepSize = maxStepSize;
    definition.getJacobian = jacobian;
    definition.getTimeDerivative = timeDerivative;
    model = newModel(&definition);
}

/* ... with the model's Jacobian and the time derivative by a finite
   difference */
static void useIntegrator(const integratorDef* integrator, double maxStepSize)
{
    useMethod(integrator, maxStepSize, vanDerPolJacobian, NULL);
}

/* x1 at t = CHECK_TIME, on the slow branch before the first jump (at about
   807) */
#define CHECK_TIME 500.0

static double x1AtCheckTime(const integratorDef* integrator, double maxStepSize, double relTol)
{
    useIntegrator(integrator, maxStepSize);
    if (relTol > 0.0) {
        model->relTol = relTol;
    }
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, simulateTo(model, CHECK_TIME), model->message);
    return model->states[0];
}

void test_fixedStepStiffMethods_completeAPeriod_whereRungeKutta4AtTheSameStepDiscards(void)
{
    useIntegrator(&RUNGE_KUTTA_4, 0.01);
    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, PERIOD));

    const integratorDef* methods[] = { &LINEARLY_IMPLICIT_EULER, &ROS34PW2_FIXED };
    for (size_t i = 0; i < ARRAY_LEN(methods); i++) {
        useIntegrator(methods[i], 0.01);
        TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, simulateTo(model, PERIOD), model->message);
        TEST_ASSERT_TRUE(isfinite(model->states[0]) && isfinite(model->states[1]));
    }
}

void test_fixedStepStiffMethods_costTheSameInEveryStep(void)
{
    /* Communication steps of maxStepSize, so every call is one step, through
     * the slow branches and the jumps alike: f at the start, df/dt by a
     * finite difference in time (with the model's Jacobian), and three
     * stages for ROS34PW2_FIXED. With the Jacobian by finite differences and
     * zeroTimeDerivative instead, the linearly implicit Euler method takes
     * f at the start and one evaluation per state, 1 + nx = 3. The core
     * counts the same evaluations, and one step, one Jacobian and one LU
     * decomposition per call */
    static const struct {
        const integratorDef* integrator;
        jacobianFn jacobian;
        timeDerivativeFn timeDerivative;
        long perStep;
    } CASES[] = {
        { &LINEARLY_IMPLICIT_EULER, vanDerPolJacobian, NULL, 2 },
        { &ROS34PW2_FIXED, vanDerPolJacobian, NULL, 5 },
        { &LINEARLY_IMPLICIT_EULER, NULL, zeroTimeDerivative, 3 },
    };
    for (size_t i = 0; i < ARRAY_LEN(CASES); i++) {
        useMethod(CASES[i].integrator, 0.01, CASES[i].jacobian, CASES[i].timeDerivative);
        long calls = (long)(PERIOD / 0.01);
        long other = 0;
        for (long k = 0; k < calls; k++) {
            evaluations = 0;
            TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, simulateTo(model, (double)(k + 1) * 0.01), model->message);
            const modelCounts* call = &model->statistics.lastCall;
            other += (evaluations != CASES[i].perStep) || (call->derivatives != (uint64_t)evaluations) ||
                     (call->steps != 1) || (call->jacobians != 1) || (call->decompositions != 1);
        }
        TEST_ASSERT_EQUAL_INT_MESSAGE(0, other, CASES[i].integrator->name);
    }
}

void test_fixedStepStiffMethods_getMoreAccurateWithAShorterStep(void)
{
    /* Against ROS34PW2 with step-size control at relTol 1e-11 (within 3e-12
     * of itself at 1e-10). Measured errors of x1 at t = 500 with steps of 0.1
     * and 0.05: 2.24e-5 and 1.12e-5 (linearly implicit Euler, order 1),
     * 4.69e-9 and 1.12e-9 (ROS34PW2_FIXED: order 2 on this stiff model, the
     * order reduction of Rosenbrock methods; 3 on a non-stiff one). The
     * bounds are about 5 times the errors at 0.1 */
    static const struct {
        const integratorDef* integrator;
        double bound;    /* on the error with a step of 0.1 */
        double ratio;    /* the error with 0.1 over the one with 0.05 is at least this */
    } CASES[] = {
        { &LINEARLY_IMPLICIT_EULER, 1e-4, 1.8 },
        { &ROS34PW2_FIXED, 2.5e-8, 3.5 },
    };
    double reference = x1AtCheckTime(&COUNTING_ROS34PW2, 1.0, 1e-11);

    for (size_t i = 0; i < ARRAY_LEN(CASES); i++) {
        double longer = fabs(x1AtCheckTime(CASES[i].integrator, 0.1, 0.0) - reference);
        double shorter = fabs(x1AtCheckTime(CASES[i].integrator, 0.05, 0.0) - reference);

        char message[160];
        snprintf(message, sizeof(message), "%s: error %.3g with steps of 0.1, %.3g with 0.05",
                 CASES[i].integrator->name, longer, shorter);
        TEST_MESSAGE(message);
        TEST_ASSERT_TRUE_MESSAGE(longer < CASES[i].bound, message);
        TEST_ASSERT_TRUE_MESSAGE(longer > CASES[i].ratio * shorter, message);
    }
}

void test_ros34pw2_takesFourEvaluationsPerStep_withTheModelsJacobianAndZeroTimeDerivative(void)
{
    /* Calls of 1 s over 0 to 3000 s, as an FMU with communication steps of
     * maxStepSize: a step evaluates f at its start (the method is not first
     * same as last) and in 3 stages per attempt, the Jacobian once and the LU
     * decomposition once per attempt. The first call also evaluates f once
     * for the starting step size; later calls start from the step-size guess
     * of the one before. So the evaluations per step are 4 plus 3 per
     * rejected attempt */
    useMethod(&ROS34PW2, 1.0, vanDerPolJacobian, zeroTimeDerivative);
    for (int k = 0; k < 3000; k++) {
        TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, simulateTo(model, (double)(k + 1)), model->message);
    }

    const modelCounts* total = &model->statistics.total;
    char message[200];
    snprintf(message, sizeof(message), "%llu steps, %llu rejected, %llu evaluations: %.4f per step",
             (unsigned long long)total->steps, (unsigned long long)total->rejectedSteps,
             (unsigned long long)total->derivatives, (double)total->derivatives / (double)total->steps);
    TEST_MESSAGE(message);

    TEST_ASSERT_EQUAL_UINT64_MESSAGE(4 * total->steps + 3 * total->rejectedSteps + 1, total->derivatives, message);
    TEST_ASSERT_EQUAL_UINT64_MESSAGE(total->steps, total->jacobians, message);
    TEST_ASSERT_EQUAL_UINT64_MESSAGE(total->steps + total->rejectedSteps, total->decompositions, message);
    double perStep = (double)total->derivatives / (double)total->steps;
    TEST_ASSERT_TRUE_MESSAGE(perStep >= 4.0 && perStep <= 4.02, message);
}

// ============ Test Runner ============

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_explicitMethod_beyondItsStabilityLimit_isDiscarded);
    RUN_TEST(test_stiffMethod_completesAPeriod_inFewerThan10000Steps);
    RUN_TEST(test_fixedStepStiffMethods_completeAPeriod_whereRungeKutta4AtTheSameStepDiscards);
    RUN_TEST(test_fixedStepStiffMethods_costTheSameInEveryStep);
    RUN_TEST(test_fixedStepStiffMethods_getMoreAccurateWithAShorterStep);
    RUN_TEST(test_ros34pw2_takesFourEvaluationsPerStep_withTheModelsJacobianAndZeroTimeDerivative);

    return UNITY_END();
}
