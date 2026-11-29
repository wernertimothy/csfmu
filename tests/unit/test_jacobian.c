/**
 * Test of the Jacobian of the state equation (evaluateJacobian, see
 * include/evaluate.h): the model's own Jacobian, and the finite differences
 * that replace it, checked against the analytic Jacobian of van der Pol.
 *
 * The van der Pol oscillator of this test is a copy of the equations, not
 * the shipped model src/models/van_der_pol (unit tests use definitions of
 * their own):
 *
 *     dx1/dt = x2
 *     dx2/dt = mu * (1 - x1^2) * x2 - x1
 *
 *     J = [ 0                     1               ]
 *         [ -2*mu*x1*x2 - 1       mu * (1 - x1^2) ]
 */

#include <math.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"
#include "evaluate.h"
#include "linalg.h"

/* Agreement of finite differences and the analytic Jacobian, relative to
 * the largest entry. Forward differences reach about 1e-8 (measured at
 * most 6e-8 at the points of this test) */
#define JACOBIAN_TOLERANCE 1e-6

/***************************************************
 * Van der Pol
 ***************************************************/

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

static void nothing(modelInstance* m) { (void)m; }

static const modelVariable VAN_DER_POL_VARIABLES[] = {
    { PARAM(mu), .start = 1.0 },
    { STATE(x1), .start = 2.0 },
    { STATE(x2), .start = 0.0 },
};

static const modelDefinition VAN_DER_POL = {
    .name                = "van_der_pol",
    .variables           = VAN_DER_POL_VARIABLES,
    .numberOfVariables   = ARRAY_LEN(VAN_DER_POL_VARIABLES),
    .sizeOfParams        = sizeof(Params),
    .numberOfStates      = NUMBER_OF_DOUBLES(States),
    .getStateDerivatives = vanDerPolSystem,
    .getOutputs          = nothing,
    .getJacobian         = vanDerPolJacobian,
    .integrator          = &RUNGE_KUTTA_4,
    .maxStepSize         = 0.01,
};

/***************************************************
 * A model that records the states it is evaluated at
 *
 *     dx1/dt = x1^2,  dx2/dt = x2^2
 *
 * x1 has a nominal, x2 none (nominal 1). The forward difference of x^2 at
 * x = 0 is ((0 + delta)^2 - 0) / delta = delta, so there the Jacobian is
 * the increment itself.
 ***************************************************/

#define MAX_CALLS 8

static States calls[MAX_CALLS];
static size_t numberOfCalls;

static void recordingSystem(modelInstance* m)
{
    const States* x  = (const States*)m->states;
    States*       dx = (States*)m->stateDerivatives;

    if (numberOfCalls < MAX_CALLS) {
        calls[numberOfCalls] = *x;
    }
    numberOfCalls++;

    dx->x1 = x->x1 * x->x1;
    dx->x2 = x->x2 * x->x2;
}

static const modelVariable RECORDING_VARIABLES[] = {
    { STATE(x1), .nominal = 300.0 },
    { STATE(x2) },
};

static const modelDefinition RECORDING = {
    .name                = "recording",
    .variables           = RECORDING_VARIABLES,
    .numberOfVariables   = ARRAY_LEN(RECORDING_VARIABLES),
    .numberOfStates      = NUMBER_OF_DOUBLES(States),
    .getStateDerivatives = recordingSystem,
    .getOutputs          = nothing,
    .integrator          = &FORWARD_EULER,
    .maxStepSize         = 0.01,
};

/* A model without states */
static const modelDefinition NO_STATES = {
    .name                = "no_states",
    .getStateDerivatives = nothing,
    .getOutputs          = nothing,
    .integrator          = &FORWARD_EULER,
    .maxStepSize         = 0.01,
};

static modelInstance* model;

void setUp(void)
{
    model = newModel(&VAN_DER_POL);
    numberOfCalls = 0;
}

void tearDown(void)
{
    freeModel(model);
}

/* Sets mu and the states of the van der Pol instance */
static void setPoint(double mu, double x1, double x2)
{
    ((Params*)model->params)->mu = mu;
    model->states[0] = x1;
    model->states[1] = x2;
}

/* max_ij |J_ij - expected_ij| / max_ij |expected_ij| for a 2 x 2 Jacobian */
static double normwiseError(const double* J, const double* expected)
{
    double error = 0.0;
    double largest = 0.0;
    for (size_t k = 0; k < 4; k++) {
        error = fmax(error, fabs(J[k] - expected[k]));
        largest = fmax(largest, fabs(expected[k]));
    }
    return error / largest;
}

/***************************************************
 * The model's own Jacobian
 ***************************************************/

void test_newModel_bindsTheModelsJacobian(void)
{
    TEST_ASSERT_TRUE(model->getJacobian == vanDerPolJacobian);
    TEST_ASSERT_NOT_NULL(model->jacobian);
}

void test_evaluateJacobian_usesTheModelsJacobian(void)
{
    setPoint(1.0, 2.0, 0.5);

    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateJacobian(model));

    /* bit for bit the formula: no finite differences involved */
    const double expected[] = { 0.0, 1.0, -2.0 * 1.0 * 2.0 * 0.5 - 1.0, 1.0 * (1.0 - 2.0 * 2.0) };
    TEST_ASSERT_EQUAL_MEMORY(expected, model->jacobian, sizeof(expected));
}

void test_evaluateJacobian_leavesTheDerivativesWithTheModelsJacobian(void)
{
    setPoint(1.0, 2.0, 0.5);
    model->stateDerivatives[0] = model->stateDerivatives[1] = NAN;

    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateJacobian(model));

    /* f(t, x) = (x2, mu*(1 - x1^2)*x2 - x1) = (0.5, -3.5) */
    TEST_ASSERT_EQUAL_DOUBLE(0.5, model->stateDerivatives[0]);
    TEST_ASSERT_EQUAL_DOUBLE(-3.5, model->stateDerivatives[1]);
}

/***************************************************
 * Finite differences
 ***************************************************/

void test_finiteDifferences_matchTheAnalyticJacobian(void)
{
    /* On and near the limit cycles of mu = 1 and mu = 1000, including
     * x1 = 1.0001, where df2/dx2 = mu*(1 - x1^2) is close to 0: there the
     * error of that entry is large relative to the entry itself, but not
     * relative to the Jacobian, which is what a solver sees */
    static const double MUS[] = { 1.0, 1000.0 };
    static const double POINTS[][2] = {
        { 2.0, 0.0 }, { 1.0, 1.0 }, { -1.5, 0.3 }, { 0.3, -2.5 }, { 1.0001, 0.7 }, { 0.5, -1000.0 },
    };

    for (size_t m = 0; m < ARRAY_LEN(MUS); m++) {
        for (size_t k = 0; k < ARRAY_LEN(POINTS); k++) {
            setPoint(MUS[m], POINTS[k][0], POINTS[k][1]);

            model->getJacobian = vanDerPolJacobian;
            TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateJacobian(model));
            double analytic[4];
            memcpy(analytic, model->jacobian, sizeof(analytic));

            model->getJacobian = NULL;
            TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateJacobian(model));

            TEST_ASSERT_TRUE_MESSAGE(normwiseError(model->jacobian, analytic) <= JACOBIAN_TOLERANCE,
                                     "finite differences differ from the analytic Jacobian");
        }
    }
}

void test_finiteDifferences_leaveStatesTimeAndDerivativesAsTheyWere(void)
{
    setPoint(1000.0, 0.3, -2.5);
    model->time = 0.7;
    model->getJacobian = NULL;

    double states[2];
    memcpy(states, model->states, sizeof(states));
    evaluateDerivatives(model);
    double derivatives[2];
    memcpy(derivatives, model->stateDerivatives, sizeof(derivatives));
    model->stateDerivatives[0] = model->stateDerivatives[1] = NAN;

    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateJacobian(model));

    TEST_ASSERT_EQUAL_MEMORY(states, model->states, sizeof(states));
    TEST_ASSERT_EQUAL_DOUBLE(0.7, model->time);
    TEST_ASSERT_EQUAL_MEMORY(derivatives, model->stateDerivatives, sizeof(derivatives));
}

void test_finiteDifferences_perturbOneStateAtATime(void)
{
    modelInstance* recording = newModel(&RECORDING);
    recording->states[0] = 1e3;
    recording->states[1] = -50.0;

    TEST_ASSERT_NULL(recording->getJacobian);
    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateJacobian(recording));

    /* f at the states, then once per state, with one state perturbed by its
     * increment: above its nominal, the increment follows the state */
    TEST_ASSERT_EQUAL_size_t(3, numberOfCalls);
    TEST_ASSERT_EQUAL_DOUBLE(1e3, calls[0].x1);
    TEST_ASSERT_EQUAL_DOUBLE(-50.0, calls[0].x2);
    TEST_ASSERT_TRUE(calls[1].x1 - 1e3 == finiteDifferenceIncrement(1e3, 300.0));
    TEST_ASSERT_EQUAL_DOUBLE(-50.0, calls[1].x2);
    TEST_ASSERT_EQUAL_DOUBLE(1e3, calls[2].x1);
    TEST_ASSERT_TRUE(calls[2].x2 - (-50.0) == finiteDifferenceIncrement(-50.0, 1.0));

    freeModel(recording);
}

void test_finiteDifferences_scaleTheIncrementWithTheNominal(void)
{
    modelInstance* recording = newModel(&RECORDING);
    recording->states[0] = recording->states[1] = 0.0;

    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateJacobian(recording));

    /* At 0 the increment is scaled by the nominal: 300 for x1, 1 for x2
     * (no nominal). The Jacobian of x^2 at 0 by forward differences is the
     * increment, and the states do not depend on each other */
    TEST_ASSERT_TRUE(calls[1].x1 == finiteDifferenceIncrement(0.0, 300.0));
    TEST_ASSERT_TRUE(calls[2].x2 == finiteDifferenceIncrement(0.0, 1.0));
    TEST_ASSERT_DOUBLE_WITHIN(1e-20, finiteDifferenceIncrement(0.0, 300.0), recording->jacobian[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-20, finiteDifferenceIncrement(0.0, 1.0), recording->jacobian[3]);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, recording->jacobian[1]);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, recording->jacobian[2]);

    freeModel(recording);
}

void test_evaluateJacobian_handlesAModelWithoutStates(void)
{
    modelInstance* m = newModel(&NO_STATES);

    TEST_ASSERT_NULL(m->jacobian);
    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateJacobian(m));

    freeModel(m);
}

/***************************************************
 * The Jacobian in a linear solve
 ***************************************************/

void test_jacobian_solvesTheSystemOfABackwardEulerStep(void)
{
    /* (I - h*J) * dx = h*f, the linear system of a Newton step of backward
     * Euler: the Jacobian, LU and solve together, with the instance's work
     * memory. The solution satisfies the system up to rounding */
    setPoint(1000.0, 2.0, 0.0);
    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateJacobian(model));

    double h = 1.0;
    double a[4];
    for (size_t k = 0; k < 4; k++) {
        a[k] = ((k == 0 || k == 3) ? 1.0 : 0.0) - h * model->jacobian[k];
    }
    double matrix[4];
    memcpy(matrix, a, sizeof(matrix));
    double dx[2] = { h * model->stateDerivatives[0], h * model->stateDerivatives[1] };
    double rhs[2] = { dx[0], dx[1] };

    TEST_ASSERT_EQUAL_size_t(2, luDecompose(2, a, model->pivots));
    luSolve(2, a, model->pivots, dx);

    for (size_t i = 0; i < 2; i++) {
        double residual = matrix[i * 2] * dx[0] + matrix[i * 2 + 1] * dx[1] - rhs[i];
        TEST_ASSERT_DOUBLE_WITHIN(1e-12, 0.0, residual);
    }
}

// ============ Test Runner ============

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_newModel_bindsTheModelsJacobian);
    RUN_TEST(test_evaluateJacobian_usesTheModelsJacobian);
    RUN_TEST(test_evaluateJacobian_leavesTheDerivativesWithTheModelsJacobian);

    RUN_TEST(test_finiteDifferences_matchTheAnalyticJacobian);
    RUN_TEST(test_finiteDifferences_leaveStatesTimeAndDerivativesAsTheyWere);
    RUN_TEST(test_finiteDifferences_perturbOneStateAtATime);
    RUN_TEST(test_finiteDifferences_scaleTheIncrementWithTheNominal);
    RUN_TEST(test_evaluateJacobian_handlesAModelWithoutStates);

    RUN_TEST(test_jacobian_solvesTheSystemOfABackwardEulerStep);

    return UNITY_END();
}
