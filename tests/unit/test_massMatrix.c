/**
 * Test of the mass matrix M(t, x)*dx/dt = f(t, x, u) (massMatrixFn in
 * model.h), which evaluateDerivatives() solves for dx/dt (see
 * include/evaluate.h): the solution against equations solved by hand, the
 * finite-difference Jacobian through it, simulateTo() with an explicit and an
 * implicit method, the failures, the order after the algebraic equations and
 * the work memory.
 *
 * The models are copies of the pendulum on a cart of src/models/pendulum_on_cart
 * (unit tests use definitions of their own), written twice. Once with the
 * explicit equations of src/models/pendulum_on_cart/equations.cpp, solved for
 * the accelerations by hand:
 *
 *     x''  = (F + m*sin(th)*(l*w^2 + g*cos(th))) / (M + m*sin^2(th))
 *     th'' = (-F*cos(th) - m*l*w^2*cos(th)*sin(th) - (M+m)*g*sin(th)) / (l*(M + m*sin^2(th)))
 *
 * and once with the mass matrix, as Lagrange's equations give them:
 *
 *     [ M+m          m*l*cos(th) ] [ x''  ]   [ F + m*l*sin(th)*w^2 ]
 *     [ m*l*cos(th)  m*l^2       ] [ th'' ] = [ -m*g*l*sin(th)      ]
 *
 * with the states (x, th, v, w) and the unit rows dx/dt = v, dth/dt = w. The
 * parameter scale multiplies the 2x2 block, so a test can make the mass matrix
 * singular (0) or not finite (NaN).
 */

#include <math.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"
#include "evaluate.h"
#include "simulation.h"

/* The solution with the LU decomposition against the formulas solved by
 * hand, relative to the largest derivative: rounding (measured 3.9e-16) */
#define SOLUTION_TOLERANCE 1e-14

/* RK4 of both forms over 10 s: rounding that the steps carry on (measured
 * 8.2e-13 in the states) */
#define TRAJECTORY_TOLERANCE 1e-10

/* Agreement of the two finite-difference Jacobians, relative to the largest
 * entry, as in test_jacobian.c (measured 7.7e-8) */
#define JACOBIAN_TOLERANCE 1e-6

/* ROS34PW2 at the default tolerance 1e-6 against RK4 at 1e-3, over 2 s
 * (measured 1.0e-6) */
#define ROS34PW2_TOLERANCE 5e-6

typedef struct { double M; double m; double l; double g; double scale; } Params;
typedef struct { double F; } Inputs;
typedef struct { double position; } Outputs;
typedef struct { double x; double theta; double v; double omega; } States;
typedef struct { double w; } Algebraics;

/***************************************************
 * The pendulum on a cart, twice
 ***************************************************/

static int massMatrixCalls;  /* calls of the mass matrix since the last reset of the counter */

static void explicitSystem(modelInstance* m)
{
    const Params* p  = m->params;
    const Inputs* in = m->inputs;
    const States* x  = (const States*)m->states;
    States*       dx = (States*)m->stateDerivatives;

    double s = sin(x->theta);
    double c = cos(x->theta);
    double denom = p->M + p->m * s * s;

    dx->x     = x->v;
    dx->theta = x->omega;
    dx->v     = (in->F + p->m * s * (p->l * x->omega * x->omega + p->g * c)) / denom;
    dx->omega = (-in->F * c - p->m * p->l * x->omega * x->omega * c * s - (p->M + p->m) * p->g * s) / (p->l * denom);
}

/* The right-hand side f of M*dx/dt = f */
static void rightHandSide(modelInstance* m)
{
    const Params* p  = m->params;
    const Inputs* in = m->inputs;
    const States* x  = (const States*)m->states;
    States*       f  = (States*)m->stateDerivatives;

    f->x     = x->v;
    f->theta = x->omega;
    f->v     = in->F + p->m * p->l * sin(x->theta) * x->omega * x->omega;
    f->omega = -p->m * p->g * p->l * sin(x->theta);
}

static void massMatrix(modelInstance* m)
{
    const Params* p = m->params;
    const States* x = (const States*)m->states;
    double* M = m->massMatrix;
    double coupling = p->m * p->l * cos(x->theta);

    massMatrixCalls++;
    for (size_t k = 0; k < 16; k++) {
        M[k] = 0.0;
    }
    M[0 * 4 + 0] = 1.0;
    M[1 * 4 + 1] = 1.0;
    M[2 * 4 + 2] = p->scale * (p->M + p->m);
    M[2 * 4 + 3] = p->scale * coupling;
    M[3 * 4 + 2] = p->scale * coupling;
    M[3 * 4 + 3] = p->scale * p->m * p->l * p->l;
}

static void pendulumOutputs(modelInstance* m)
{
    ((Outputs*)m->outputs)->position = ((const States*)m->states)->x;
}

/* An integrator that asks for the work memory of the Jacobian
   (.needsJacobian), for the tests that never take a step */
static simStatus noStep(modelInstance* m, double hMax, double* hTaken)
{
    (void)m;
    *hTaken = hMax;
    return SIM_ERROR;
}

static const integratorDef WITH_JACOBIAN = {
    .name          = "with Jacobian",
    .step          = noStep,
    .needsJacobian = true,
};

static const modelVariable PENDULUM_VARIABLES[] = {
    { PARAM(M),         .start = 1.0 },
    { PARAM(m),         .start = 0.1 },
    { PARAM(l),         .start = 0.5 },
    { PARAM(g),         .start = 9.81 },
    { PARAM(scale),     .start = 1.0 },
    { INPUT(F),         .start = 0.0 },
    { OUTPUT(position) },
    { STATE(x),         .start = 0.0 },
    { STATE(theta),     .start = 2.5 },
    { STATE(v),         .start = 0.0 },
    { STATE(omega),     .start = 0.0 },
};

#define PENDULUM_FIELDS                                   \
    .variables         = PENDULUM_VARIABLES,              \
    .numberOfVariables = ARRAY_LEN(PENDULUM_VARIABLES),   \
    .sizeOfParams      = sizeof(Params),                  \
    .sizeOfInputs      = sizeof(Inputs),                  \
    .sizeOfOutputs     = sizeof(Outputs),                 \
    .numberOfStates    = NUMBER_OF_DOUBLES(States),       \
    .getOutputs        = pendulumOutputs

/* RK4 with the step of src/models/pendulum_on_cart */
static const modelDefinition EXPLICIT = {
    .name                = "explicit",
    PENDULUM_FIELDS,
    .getStateDerivatives = explicitSystem,
    .integrator          = &RUNGE_KUTTA_4,
    .maxStepSize         = 1e-3,
};

static const modelDefinition MASS_MATRIX = {
    .name                = "mass_matrix",
    PENDULUM_FIELDS,
    .getStateDerivatives = rightHandSide,
    .getMassMatrix       = massMatrix,
    .integrator          = &RUNGE_KUTTA_4,
    .maxStepSize         = 1e-3,
};

/* For the finite-difference Jacobians: never stepped */
static const modelDefinition EXPLICIT_WITH_JACOBIAN = {
    .name                = "explicit_with_jacobian",
    PENDULUM_FIELDS,
    .getStateDerivatives = explicitSystem,
    .integrator          = &WITH_JACOBIAN,
    .maxStepSize         = 1e-3,
};

static const modelDefinition MASS_MATRIX_WITH_JACOBIAN = {
    .name                = "mass_matrix_with_jacobian",
    PENDULUM_FIELDS,
    .getStateDerivatives = rightHandSide,
    .getMassMatrix       = massMatrix,
    .integrator          = &WITH_JACOBIAN,
    .maxStepSize         = 1e-3,
};

/* Stepped by ROS34PW2 without a Jacobian of its own: finite differences of
   the solved dx/dt */
static const modelDefinition MASS_MATRIX_ROS34PW2 = {
    .name                = "mass_matrix_ros34pw2",
    PENDULUM_FIELDS,
    .getStateDerivatives = rightHandSide,
    .getMassMatrix       = massMatrix,
    .integrator          = &ROS34PW2,
    .maxStepSize         = 0.1,
};

/***************************************************
 * A mass matrix that reads an algebraic variable:
 *     w*dx/dt = 4,  0 = w - 2  =>  dx/dt = 2
 * from the guess w = 0, where the mass matrix is singular
 ***************************************************/

static void fourSystem(modelInstance* m)
{
    m->stateDerivatives[0] = 4.0;
}

static void algebraicMassMatrix(modelInstance* m)
{
    m->massMatrix[0] = ((const Algebraics*)m->algebraics)->w;
}

static void twoResidual(modelInstance* m)
{
    m->algebraicResiduals[0] = ((const Algebraics*)m->algebraics)->w - 2.0;
}

static void noOutputs(modelInstance* m)
{
    (void)m;
}

static const modelVariable ALGEBRAIC_VARIABLES[] = {
    { STATE(x),     .start = 0.0 },
    { ALGEBRAIC(w), .start = 0.0 },
};

static const modelDefinition WITH_ALGEBRAIC_MASS = {
    .name                 = "with_algebraic_mass",
    .variables            = ALGEBRAIC_VARIABLES,
    .numberOfVariables    = ARRAY_LEN(ALGEBRAIC_VARIABLES),
    .numberOfStates       = 1,
    .numberOfAlgebraics   = NUMBER_OF_DOUBLES(Algebraics),
    .getStateDerivatives  = fourSystem,
    .getOutputs           = noOutputs,
    .getAlgebraicResidual = twoResidual,
    .getMassMatrix        = algebraicMassMatrix,
    .integrator           = &RUNGE_KUTTA_4,
    .maxStepSize          = 0.1,
};

/***************************************************
 * Helpers
 ***************************************************/

static void setState(modelInstance* m, double x, double theta, double v, double omega, double force)
{
    States* s = (States*)m->states;
    s->x = x;
    s->theta = theta;
    s->v = v;
    s->omega = omega;
    ((Inputs*)m->inputs)->F = force;
}

static double largestDifference(const double* a, const double* b, size_t n)
{
    double largest = 0.0;
    for (size_t i = 0; i < n; i++) {
        largest = fmax(largest, fabs(a[i] - b[i]));
    }
    return largest;
}

static double largestMagnitude(const double* a, size_t n)
{
    double largest = 0.0;
    for (size_t i = 0; i < n; i++) {
        largest = fmax(largest, fabs(a[i]));
    }
    return largest;
}

static modelInstance* model;

void setUp(void)
{
    model = newModel(&MASS_MATRIX);
    massMatrixCalls = 0;
}

void tearDown(void)
{
    freeModel(model);
}

/***************************************************
 * The solution against the explicit equations
 ***************************************************/

void test_evaluateDerivatives_reproducesTheExplicitEquations(void)
{
    modelInstance* reference = newModel(&EXPLICIT);
    const double angles[] = { 0.0, 0.1, 1.5707963267948966, 2.5, 3.0, -1.2 };

    for (size_t k = 0; k < ARRAY_LEN(angles); k++) {
        setState(model, 0.3, angles[k], -0.7, 1.9, 2.0);
        setState(reference, 0.3, angles[k], -0.7, 1.9, 2.0);
        massMatrixCalls = 0;

        TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(model));
        TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(reference));

        TEST_ASSERT_EQUAL(1, massMatrixCalls);
        double difference = largestDifference(model->stateDerivatives, reference->stateDerivatives, 4);
        TEST_ASSERT_LESS_OR_EQUAL_DOUBLE(SOLUTION_TOLERANCE * largestMagnitude(reference->stateDerivatives, 4),
                                         difference);
    }
    freeModel(reference);
}

void test_simulateTo_reproducesTheExplicitTrajectory(void)
{
    /* A large swing and a force on the cart, 10 s in communication steps of
       0.01 with RK4 at maxStepSize 1e-3, as src/models/pendulum_on_cart */
    modelInstance* reference = newModel(&EXPLICIT);
    ((Inputs*)model->inputs)->F = 0.5;
    ((Inputs*)reference->inputs)->F = 0.5;
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(model));
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(reference));

    for (int k = 1; k <= 1000; k++) {
        double t = 0.01 * k;
        TEST_ASSERT_EQUAL(SIM_OK, simulateTo(model, t));
        TEST_ASSERT_EQUAL(SIM_OK, simulateTo(reference, t));
        TEST_ASSERT_LESS_OR_EQUAL_DOUBLE(TRAJECTORY_TOLERANCE,
                                         largestDifference(model->states, reference->states, 4));
    }
    freeModel(reference);
}

/***************************************************
 * Finite differences through the solution
 ***************************************************/

void test_finiteDifferences_throughTheSolution_matchTheExplicitJacobian(void)
{
    modelInstance* m = newModel(&MASS_MATRIX_WITH_JACOBIAN);
    modelInstance* reference = newModel(&EXPLICIT_WITH_JACOBIAN);
    const double angles[] = { 0.0, 0.1, 1.5707963267948966, 2.5, 3.0 };

    for (size_t k = 0; k < ARRAY_LEN(angles); k++) {
        setState(m, 0.3, angles[k], -0.7, 1.9, 2.0);
        setState(reference, 0.3, angles[k], -0.7, 1.9, 2.0);

        TEST_ASSERT_EQUAL(SIM_OK, evaluateJacobian(m));
        TEST_ASSERT_EQUAL(SIM_OK, evaluateJacobian(reference));

        TEST_ASSERT_LESS_OR_EQUAL_DOUBLE(JACOBIAN_TOLERANCE * largestMagnitude(reference->jacobian, 16),
                                         largestDifference(m->jacobian, reference->jacobian, 16));
    }
    freeModel(reference);
    freeModel(m);
}

void test_ros34pw2_throughTheSolution_followsTheExplicitTrajectory(void)
{
    /* ROS34PW2 without a Jacobian of its own differentiates the solved dx/dt
       in every step; the reference is RK4 of the explicit equations at 1e-3 */
    modelInstance* m = newModel(&MASS_MATRIX_ROS34PW2);
    modelInstance* reference = newModel(&EXPLICIT);
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(reference));

    for (int k = 1; k <= 20; k++) {
        double t = 0.1 * k;
        TEST_ASSERT_EQUAL(SIM_OK, simulateTo(m, t));
        TEST_ASSERT_EQUAL(SIM_OK, simulateTo(reference, t));
        TEST_ASSERT_LESS_OR_EQUAL_DOUBLE(ROS34PW2_TOLERANCE, largestDifference(m->states, reference->states, 4));
    }
    freeModel(reference);
    freeModel(m);
}

/***************************************************
 * Failures
 ***************************************************/

void test_evaluateDerivatives_discardsASingularMassMatrix_andLeavesTheRightHandSide(void)
{
    setState(model, 0.0, 0.5, 0.0, 2.0, 1.0);
    ((Params*)model->params)->scale = 0.0;

    TEST_ASSERT_EQUAL(SIM_DISCARD, evaluateDerivatives(model));

    TEST_ASSERT_NOT_NULL(strstr(model->message, "mass matrix is singular or not finite"));
    TEST_ASSERT_NOT_NULL(strstr(model->message, "pivot 2"));
    TEST_ASSERT_EQUAL_DOUBLE(0.0, model->stateDerivatives[0]);  /* f = (v, w, ...), not solved */
    TEST_ASSERT_EQUAL_DOUBLE(2.0, model->stateDerivatives[1]);
}

void test_evaluateDerivatives_discardsAMassMatrixThatIsNotFinite(void)
{
    ((Params*)model->params)->scale = NAN;

    TEST_ASSERT_EQUAL(SIM_DISCARD, evaluateDerivatives(model));

    TEST_ASSERT_NOT_NULL(strstr(model->message, "mass matrix is singular or not finite"));
}

void test_simulateTo_discardsASingularMassMatrix_andRollsBack(void)
{
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(model));
    TEST_ASSERT_EQUAL(SIM_OK, simulateTo(model, 1.0));
    double states[4];
    memcpy(states, model->states, sizeof(states));

    ((Params*)model->params)->scale = 0.0;
    TEST_ASSERT_EQUAL(SIM_DISCARD, simulateTo(model, 2.0));

    TEST_ASSERT_NOT_NULL(strstr(model->message, "mass matrix is singular"));
    TEST_ASSERT_EQUAL_DOUBLE(1.0, model->time);
    TEST_ASSERT_EQUAL_MEMORY(states, model->states, sizeof(states));
}

void test_evaluateDerivatives_refusesAnInstanceWithoutItsMemory(void)
{
    modelInstance* m = newModel(&EXPLICIT);
    m->def = &MASS_MATRIX;  /* an instance of another definition */

    TEST_ASSERT_EQUAL(SIM_ERROR, evaluateDerivatives(m));

    TEST_ASSERT_NOT_NULL(strstr(m->message, "no memory for the mass matrix"));
    m->def = &EXPLICIT;
    freeModel(m);
}

/***************************************************
 * Order and memory
 ***************************************************/

void test_massMatrix_seesTheSolvedAlgebraicVariables(void)
{
    /* At the guess w = 0 the mass matrix would be singular: it is built after
       the algebraic equations are solved, so it sees w = 2 */
    modelInstance* m = newModel(&WITH_ALGEBRAIC_MASS);

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(m));

    TEST_ASSERT_DOUBLE_WITHIN(1e-12, 2.0, m->algebraics[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-12, 2.0, m->stateDerivatives[0]);
    freeModel(m);
}

void test_newModel_allocatesTheMassMatrix_onlyForAModelWithOne(void)
{
    modelInstance* plain = newModel(&EXPLICIT);

    TEST_ASSERT_NULL(plain->massMatrix);
    TEST_ASSERT_NULL(plain->massMatrixPivots);
    TEST_ASSERT_NOT_NULL(model->massMatrix);
    TEST_ASSERT_NOT_NULL(model->massMatrixPivots);

    TEST_ASSERT_EQUAL(modelDataSize(&EXPLICIT), modelDataSize(&MASS_MATRIX));  /* work memory only */
    freeModel(plain);
}

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_evaluateDerivatives_reproducesTheExplicitEquations);
    RUN_TEST(test_simulateTo_reproducesTheExplicitTrajectory);

    RUN_TEST(test_finiteDifferences_throughTheSolution_matchTheExplicitJacobian);
    RUN_TEST(test_ros34pw2_throughTheSolution_followsTheExplicitTrajectory);

    RUN_TEST(test_evaluateDerivatives_discardsASingularMassMatrix_andLeavesTheRightHandSide);
    RUN_TEST(test_evaluateDerivatives_discardsAMassMatrixThatIsNotFinite);
    RUN_TEST(test_simulateTo_discardsASingularMassMatrix_andRollsBack);
    RUN_TEST(test_evaluateDerivatives_refusesAnInstanceWithoutItsMemory);

    RUN_TEST(test_massMatrix_seesTheSolvedAlgebraicVariables);
    RUN_TEST(test_newModel_allocatesTheMassMatrix_onlyForAModelWithOne);

    return UNITY_END();
}
