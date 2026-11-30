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
 * the step is discarded (P0.3); ROS34PW2 completes the period in fewer than
 * 1e4 steps. The integrator is fixed per FMU at build time (ROADMAP D4), so
 * the two are compared here, on two definitions that differ only in their
 * integrator (the work memory is sized for one descriptor).
 *
 * The van der Pol oscillator of this test is a copy of the equations, not
 * the shipped model src/models/van_der_pol (unit tests use definitions of
 * their own).
 */

#include <math.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"
#include "simulation.h"

#define MU     1000.0
#define PERIOD 1614.40

typedef struct { double mu; } Params;
typedef struct { double x1; double x2; } States;

static void vanDerPolSystem(modelInstance* m)
{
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
}

// ============ Test Runner ============

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_explicitMethod_beyondItsStabilityLimit_isDiscarded);
    RUN_TEST(test_stiffMethod_completesAPeriod_inFewerThan10000Steps);

    return UNITY_END();
}
