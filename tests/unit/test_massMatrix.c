/**
 * Test of the mass matrix M(t, x)*dx/dt = f(t, x, u) (massMatrixFn in
 * model.h), which evaluateDerivatives() solves for dx/dt (see
 * include/evaluate.h): the solution against equations solved by hand, the
 * finite-difference Jacobian and the time derivative of the outputs through
 * it, the model's own partial derivatives of the right-hand side with the
 * part of M^-1 added, simulateTo() with an explicit and an implicit method,
 * the failures, the order after the algebraic equations and the work
 * memory.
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
 * singular (0) or not finite (NaN). The mass-matrix model is written a second
 * time with massMatrixFirstState = 2: it writes only the 2x2 block and NaN
 * everywhere else, and must give what the whole matrix gives.
 *
 * A decay whose trial stages overshoot into NaN, written once without and once
 * with a mass matrix, checks that a NaN that comes in with the states is
 * passed on as without a mass matrix, and not reported as a failure of M.
 */

#include <math.h>
#include <stdio.h>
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
 * entry, as in test_jacobian.c (measured 7.2e-8), and of the model's own
 * partial with the part of M^-1 added (measured 2.4e-8) */
#define JACOBIAN_TOLERANCE 1e-6

/* The Jacobian and the time derivative of (2 + sin t)*dx/dt = -x + cos t
 * against their formulas, relative to the larger of |df/dt| and |dx/dt|:
 * the Jacobian exact (M does not depend on x), the time derivative measured
 * at most 2.1e-8 */
#define TIME_MASS_TOLERANCE 2e-7

/* ROS34PW2 at the default tolerance 1e-6 against RK4 at 1e-3, over 2 s
 * (measured 1.0e-6) */
#define ROS34PW2_TOLERANCE 5e-6

/* The time derivative of the outputs through the solution against the
 * explicit equations, relative to max(|derivative|, 1) (measured at most
 * 1.4e-8) */
#define OUTPUT_DERIVATIVE_TOLERANCE 1e-7

typedef struct { double M; double m; double l; double g; double scale; } Params;
typedef struct { double F; } Inputs;
typedef struct { double position; double angularVelocity; } Outputs;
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

/* The partial derivatives of the right-hand side f with respect to the
   states (x, th, v, w), at fixed M */
static void rightHandSideJacobian(modelInstance* m)
{
    const Params* p = m->params;
    const States* x = (const States*)m->states;
    double* J = m->jacobian;

    for (size_t k = 0; k < 16; k++) {
        J[k] = 0.0;
    }
    J[0 * 4 + 2] = 1.0;
    J[1 * 4 + 3] = 1.0;
    J[2 * 4 + 1] = p->m * p->l * cos(x->theta) * x->omega * x->omega;
    J[2 * 4 + 3] = 2.0 * p->m * p->l * sin(x->theta) * x->omega;
    J[3 * 4 + 1] = -p->m * p->g * p->l * cos(x->theta);
}

static void pendulumOutputs(modelInstance* m)
{
    ((Outputs*)m->outputs)->position = ((const States*)m->states)->x;
    ((Outputs*)m->outputs)->angularVelocity = ((const States*)m->states)->omega;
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
    { OUTPUT(angularVelocity) },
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

/* With its own Jacobian and time derivative, those of the right-hand side:
   the core adds the part of M^-1 */
static const modelDefinition MASS_MATRIX_WITH_OWN_JACOBIAN = {
    .name                = "mass_matrix_with_own_jacobian",
    PENDULUM_FIELDS,
    .getStateDerivatives = rightHandSide,
    .getMassMatrix       = massMatrix,
    .getJacobian         = rightHandSideJacobian,
    .getTimeDerivative   = zeroTimeDerivative,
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
 * The same mass matrix from the first state of its block on
 * (massMatrixFirstState = 2): x and th have unit rows, and only the block
 * of v and w is written, at its indices in the whole matrix. The other 12
 * entries are NaN, so a read of any of them shows in the results
 ***************************************************/

static void blockMassMatrix(modelInstance* m)
{
    const Params* p = m->params;
    const States* x = (const States*)m->states;
    double* M = m->massMatrix;
    double coupling = p->m * p->l * cos(x->theta);

    massMatrixCalls++;
    for (size_t k = 0; k < 16; k++) {
        M[k] = NAN;
    }
    M[2 * 4 + 2] = p->scale * (p->M + p->m);
    M[2 * 4 + 3] = p->scale * coupling;
    M[3 * 4 + 2] = p->scale * coupling;
    M[3 * 4 + 3] = p->scale * p->m * p->l * p->l;
}

#define BLOCK_FIELDS(first)                   \
    PENDULUM_FIELDS,                          \
    .getStateDerivatives  = rightHandSide,    \
    .getMassMatrix        = blockMassMatrix,  \
    .massMatrixFirstState = (first)

static const modelDefinition BLOCK = {
    .name        = "block",
    BLOCK_FIELDS(2),
    .integrator  = &RUNGE_KUTTA_4,
    .maxStepSize = 1e-3,
};

static const modelDefinition BLOCK_WITH_JACOBIAN = {
    .name        = "block_with_jacobian",
    BLOCK_FIELDS(2),
    .integrator  = &WITH_JACOBIAN,
    .maxStepSize = 1e-3,
};

static const modelDefinition BLOCK_WITH_OWN_JACOBIAN = {
    .name              = "block_with_own_jacobian",
    BLOCK_FIELDS(2),
    .getJacobian       = rightHandSideJacobian,
    .getTimeDerivative = zeroTimeDerivative,
    .integrator        = &WITH_JACOBIAN,
    .maxStepSize       = 1e-3,
};

static const modelDefinition BLOCK_ROS34PW2 = {
    .name        = "block_ros34pw2",
    BLOCK_FIELDS(2),
    .integrator  = &ROS34PW2,
    .maxStepSize = 0.1,
};

/* A block that starts after the last state: a definition that the checks of
   the build would refuse */
static const modelDefinition BLOCK_OUTSIDE = {
    .name        = "block_outside",
    BLOCK_FIELDS(4),
    .integrator  = &WITH_JACOBIAN,
    .maxStepSize = 1e-3,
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
 * A mass matrix that depends on the time:
 *     (2 + sin t)*dx/dt = -x + cos t
 * dx/dt = a = (-x + cos t)/(2 + sin t), whose Jacobian is -1/(2 + sin t)
 * and whose time derivative is (-sin t - a*cos t)/(2 + sin t). M is NaN
 * from t = timeMassEnd on
 ***************************************************/

static double timeMassEnd;  /* INFINITY: never */

static void timeMassSystem(modelInstance* m)
{
    m->stateDerivatives[0] = -m->states[0] + cos(m->time);
}

static void timeMassMatrix(modelInstance* m)
{
    m->massMatrix[0] = (m->time >= timeMassEnd) ? NAN : 2.0 + sin(m->time);
}

/* The partials of the right-hand side -x + cos t */
static void timeMassJacobian(modelInstance* m)
{
    m->jacobian[0] = -1.0;
}

static void timeMassTimeDerivative(modelInstance* m)
{
    m->timeDerivative[0] = -sin(m->time);
}

static const modelVariable TIME_MASS_VARIABLES[] = {
    { .name = "x", .type = VAR_REAL, .role = VAR_STATE, .offset = 0, .size = sizeof(double), .start = 0.0 },
};

#define TIME_MASS_FIELDS                                   \
    .variables           = TIME_MASS_VARIABLES,            \
    .numberOfVariables   = ARRAY_LEN(TIME_MASS_VARIABLES), \
    .numberOfStates      = 1,                              \
    .getStateDerivatives = timeMassSystem,                 \
    .getOutputs          = noOutputs,                      \
    .getMassMatrix       = timeMassMatrix,                 \
    .integrator          = &WITH_JACOBIAN,                 \
    .maxStepSize         = 0.1

static const modelDefinition TIME_MASS = { .name = "time_mass", TIME_MASS_FIELDS };
static const modelDefinition TIME_MASS_WITH_OWN_DERIVATIVES = { .name = "time_mass_with_own_derivatives",
                                                                TIME_MASS_FIELDS,
                                                                .getJacobian = timeMassJacobian,
                                                                .getTimeDerivative = timeMassTimeDerivative };

/***************************************************
 * A decay whose trial stages overshoot into NaN:
 *     dx/dt = -k*sqrt(x)^2 = -k*x for x >= 0, NaN for x < 0
 * once as an ODE and once with the mass matrix M = 1 + 0*x, which is 1 at
 * every finite x (so the solution leaves f as it is, bit for bit) and NaN at
 * a state that is not finite. With steps of up to 1 s the integrators try
 * stages beyond x = 0: their f is NaN, and the stages after them have NaN
 * states
 ***************************************************/

#define DECAY_RATE 10.0

static int decayMassMatrixCalls;           /* calls of the decay's mass matrix */
static int decayMassMatrixCallsNotFinite;  /* the calls among them at a state that is not finite */

static void decaySystem(modelInstance* m)
{
    double root = sqrt(m->states[0]);
    m->stateDerivatives[0] = -DECAY_RATE * root * root;
}

static void decayMassMatrix(modelInstance* m)
{
    decayMassMatrixCalls++;
    if (!isfinite(m->states[0])) {
        decayMassMatrixCallsNotFinite++;
    }
    m->massMatrix[0] = 1.0 + 0.0 * m->states[0];
}

static const modelVariable DECAY_VARIABLES[] = {
    { .name = "x", .type = VAR_REAL, .role = VAR_STATE, .offset = 0, .size = sizeof(double), .start = 1.0 },
};

#define DECAY_FIELDS                                   \
    .variables           = DECAY_VARIABLES,            \
    .numberOfVariables   = ARRAY_LEN(DECAY_VARIABLES), \
    .numberOfStates      = 1,                          \
    .getStateDerivatives = decaySystem,                \
    .getOutputs          = noOutputs,                  \
    .maxStepSize         = 1.0

static const modelDefinition DECAY_DORMAND_PRINCE_5 = { .name = "decay_dopri5", DECAY_FIELDS,
                                                        .integrator = &DORMAND_PRINCE_5 };
static const modelDefinition DECAY_DORMAND_PRINCE_5_MASS = { .name = "decay_dopri5_mass", DECAY_FIELDS,
                                                             .getMassMatrix = decayMassMatrix,
                                                             .integrator = &DORMAND_PRINCE_5 };
static const modelDefinition DECAY_ROS34PW2 = { .name = "decay_ros34pw2", DECAY_FIELDS, .integrator = &ROS34PW2 };
static const modelDefinition DECAY_ROS34PW2_MASS = { .name = "decay_ros34pw2_mass", DECAY_FIELDS,
                                                     .getMassMatrix = decayMassMatrix, .integrator = &ROS34PW2 };
static const modelDefinition DECAY_RUNGE_KUTTA_4 = { .name = "decay_rk4", DECAY_FIELDS,
                                                     .integrator = &RUNGE_KUTTA_4 };
static const modelDefinition DECAY_RUNGE_KUTTA_4_MASS = { .name = "decay_rk4_mass", DECAY_FIELDS,
                                                          .getMassMatrix = decayMassMatrix,
                                                          .integrator = &RUNGE_KUTTA_4 };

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

/* The same values entry by entry: equal as doubles, so up to the sign of a
   zero */
static void assertSameValues(const double* expected, const double* actual, size_t n, const char* what)
{
    for (size_t i = 0; i < n; i++) {
        TEST_ASSERT_TRUE_MESSAGE(expected[i] == actual[i], what);
    }
}

static modelInstance* model;

void setUp(void)
{
    model = newModel(&MASS_MATRIX);
    massMatrixCalls = 0;
    timeMassEnd = INFINITY;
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

void test_ownPartialJacobian_getsThePartOfTheMassMatrixAdded(void)
{
    /* The model's Jacobian of the right-hand side, with the part of M^-1
       that the core adds, against the finite differences of the explicit
       equations */
    modelInstance* m = newModel(&MASS_MATRIX_WITH_OWN_JACOBIAN);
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

void test_jacobian_decomposesTheMassMatrixOnce(void)
{
    /* With dx/dt at the start: M at the unperturbed point, decomposed, and at
       each of the 4 perturbed states, only differenced: 5 calls, by finite
       differences and with the model's own partial. The state equation
       without M counts once per perturbed point and once at the start, or
       only at the start with the model's own partial */
    const modelDefinition* definitions[] = { &MASS_MATRIX_WITH_JACOBIAN, &MASS_MATRIX_WITH_OWN_JACOBIAN };
    const uint64_t expectedDerivatives[] = { 1 + 4, 1 };

    for (size_t k = 0; k < ARRAY_LEN(definitions); k++) {
        modelInstance* m = newModel(definitions[k]);
        setState(m, 0.3, 2.5, -0.7, 1.9, 2.0);
        TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(m));
        massMatrixCalls = 0;
        uint64_t derivatives = m->statistics.total.derivatives;

        TEST_ASSERT_EQUAL(SIM_OK, evaluateJacobianWithCurrentDerivatives(m));

        TEST_ASSERT_EQUAL_INT_MESSAGE(4 + 1, massMatrixCalls, definitions[k]->name);
        TEST_ASSERT_EQUAL_UINT64_MESSAGE(expectedDerivatives[k], m->statistics.total.derivatives - derivatives,
                                         definitions[k]->name);
        freeModel(m);
    }
}

void test_timeDerivative_ofTheAutonomousPendulum_isExactlyZero(void)
{
    /* Neither f nor M reads the time: f and M at t + delta are those at t
       bit for bit, so both differences are exactly 0, by finite differences
       and with the model's own partial 0 */
    const modelDefinition* definitions[] = { &MASS_MATRIX_WITH_JACOBIAN, &MASS_MATRIX_WITH_OWN_JACOBIAN };

    for (size_t k = 0; k < ARRAY_LEN(definitions); k++) {
        modelInstance* m = newModel(definitions[k]);
        setState(m, 0.3, 2.5, -0.7, 1.9, 2.0);
        m->time = 0.7;

        TEST_ASSERT_EQUAL(SIM_OK, evaluateTimeDerivative(m));

        for (size_t i = 0; i < 4; i++) {
            TEST_ASSERT_TRUE_MESSAGE(m->timeDerivative[i] == 0.0, definitions[k]->name);
        }
        freeModel(m);
    }
}

void test_timeDependentMassMatrix_jacobianAndTimeDerivative_matchTheirFormulas(void)
{
    /* Not near t = 0, where the increment in time is 4.7e-11 and its
       rounding about 1e-6 relative (see timeDifferenceIncrement()) */
    const modelDefinition* definitions[] = { &TIME_MASS, &TIME_MASS_WITH_OWN_DERIVATIVES };
    const double times[] = { 0.4, 2.0, 4.5 };

    for (size_t k = 0; k < ARRAY_LEN(definitions); k++) {
        modelInstance* m = newModel(definitions[k]);
        for (size_t i = 0; i < ARRAY_LEN(times); i++) {
            double t = times[i];
            m->time = t;
            m->states[0] = 0.8;

            TEST_ASSERT_EQUAL(SIM_OK, evaluateJacobian(m));
            TEST_ASSERT_EQUAL(SIM_OK, evaluateTimeDerivative(m));

            double mass = 2.0 + sin(t);
            double a = (-0.8 + cos(t)) / mass;
            double jacobian = -1.0 / mass;
            double timeDerivative = (-sin(t) - a * cos(t)) / mass;
            TEST_ASSERT_DOUBLE_WITHIN_MESSAGE(TIME_MASS_TOLERANCE * fabs(jacobian), jacobian, m->jacobian[0],
                                              definitions[k]->name);
            TEST_ASSERT_DOUBLE_WITHIN_MESSAGE(TIME_MASS_TOLERANCE * fmax(fabs(timeDerivative), fabs(a)),
                                              timeDerivative, m->timeDerivative[0], definitions[k]->name);
            TEST_ASSERT_DOUBLE_WITHIN_MESSAGE(1e-15, a, m->stateDerivatives[0], definitions[k]->name);
        }
        freeModel(m);
    }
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

void test_outputDerivatives_throughTheSolution_areTheExplicitAccelerations(void)
{
    /* d(position)/dt = v from a unit row, d(angularVelocity)/dt = th'' from
       the solution with M */
    modelInstance* reference = newModel(&EXPLICIT);
    unsigned int outputs[] = { 6, 7 };  /* position, angularVelocity in PENDULUM_VARIABLES */
    const double angles[] = { 0.0, 1.5707963267948966, 2.5, -1.2 };

    for (size_t k = 0; k < ARRAY_LEN(angles); k++) {
        setState(model, 0.3, angles[k], -0.7, 1.9, 2.0);
        setState(reference, 0.3, angles[k], -0.7, 1.9, 2.0);
        double results[2];

        TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputDerivatives(model, outputs, 2, results));
        TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(reference));

        const States* expected = (const States*)reference->stateDerivatives;
        TEST_ASSERT_DOUBLE_WITHIN(OUTPUT_DERIVATIVE_TOLERANCE * fmax(fabs(expected->x), 1.0), expected->x,
                                  results[0]);
        TEST_ASSERT_DOUBLE_WITHIN(OUTPUT_DERIVATIVE_TOLERANCE * fmax(fabs(expected->omega), 1.0), expected->omega,
                                  results[1]);
    }
    freeModel(reference);
}

/***************************************************
 * The block from a first state on
 ***************************************************/

void test_block_evaluateDerivatives_equalsTheWholeMatrix(void)
{
    /* The LU of the whole matrix has pivots 1 and multipliers 0 in the
       columns of the unit rows, so it computes what the LU of the block
       computes; the block's NaN entries are never read */
    modelInstance* block = newModel(&BLOCK);
    const double angles[] = { 0.0, 0.1, 1.5707963267948966, 2.5, 3.0, -1.2 };

    for (size_t k = 0; k < ARRAY_LEN(angles); k++) {
        setState(model, 0.3, angles[k], -0.7, 1.9, 2.0);
        setState(block, 0.3, angles[k], -0.7, 1.9, 2.0);

        TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(model));
        TEST_ASSERT_EQUAL_MESSAGE(SIM_OK, evaluateDerivatives(block), block->message);

        assertSameValues(model->stateDerivatives, block->stateDerivatives, 4, "dx/dt");
    }
    freeModel(block);
}

void test_block_jacobianAndTimeDerivative_equalTheWholeMatrix(void)
{
    /* By finite differences and with the model's own partial: the products
       with M, its finiteness check and the solutions with the LU of M at the
       unperturbed point read only the block */
    const modelDefinition* whole[] = { &MASS_MATRIX_WITH_JACOBIAN, &MASS_MATRIX_WITH_OWN_JACOBIAN };
    const modelDefinition* blocks[] = { &BLOCK_WITH_JACOBIAN, &BLOCK_WITH_OWN_JACOBIAN };
    const double angles[] = { 0.0, 0.1, 1.5707963267948966, 2.5, 3.0 };

    for (size_t k = 0; k < ARRAY_LEN(whole); k++) {
        modelInstance* reference = newModel(whole[k]);
        modelInstance* block = newModel(blocks[k]);
        for (size_t i = 0; i < ARRAY_LEN(angles); i++) {
            setState(reference, 0.3, angles[i], -0.7, 1.9, 2.0);
            setState(block, 0.3, angles[i], -0.7, 1.9, 2.0);

            TEST_ASSERT_EQUAL(SIM_OK, evaluateJacobian(reference));
            TEST_ASSERT_EQUAL_MESSAGE(SIM_OK, evaluateJacobian(block), block->message);
            TEST_ASSERT_EQUAL(SIM_OK, evaluateTimeDerivative(reference));
            TEST_ASSERT_EQUAL_MESSAGE(SIM_OK, evaluateTimeDerivative(block), block->message);

            assertSameValues(reference->jacobian, block->jacobian, 16, blocks[k]->name);
            assertSameValues(reference->timeDerivative, block->timeDerivative, 4, blocks[k]->name);
        }
        freeModel(block);
        freeModel(reference);
    }
}

void test_block_simulateTo_rungeKutta4_followsTheWholeMatrix(void)
{
    /* The large swing of test_simulateTo_reproducesTheExplicitTrajectory */
    modelInstance* block = newModel(&BLOCK);
    ((Inputs*)model->inputs)->F = 0.5;
    ((Inputs*)block->inputs)->F = 0.5;
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(model));
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(block));

    for (int k = 1; k <= 1000; k++) {
        double t = 0.01 * k;
        TEST_ASSERT_EQUAL(SIM_OK, simulateTo(model, t));
        TEST_ASSERT_EQUAL_MESSAGE(SIM_OK, simulateTo(block, t), block->message);
        assertSameValues(model->states, block->states, 4, "states");
    }
    freeModel(block);
}

void test_block_simulateTo_ros34pw2_followsTheWholeMatrix(void)
{
    /* ROS34PW2 takes the Jacobian and the time derivative through the
       solution in every step */
    modelInstance* reference = newModel(&MASS_MATRIX_ROS34PW2);
    modelInstance* block = newModel(&BLOCK_ROS34PW2);
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(reference));
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(block));

    for (int k = 1; k <= 20; k++) {
        double t = 0.1 * k;
        TEST_ASSERT_EQUAL(SIM_OK, simulateTo(reference, t));
        TEST_ASSERT_EQUAL_MESSAGE(SIM_OK, simulateTo(block, t), block->message);
        assertSameValues(reference->states, block->states, 4, "states");
    }
    TEST_ASSERT_EQUAL_UINT64(reference->statistics.total.steps, block->statistics.total.steps);
    freeModel(block);
    freeModel(reference);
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

void test_block_singularBlock_isDiscarded_namingItsPivotAmongTheStates(void)
{
    /* The first pivot of the block is pivot 2 of the states, as the whole
       matrix names it: from the state derivatives, and from a derivative
       with the current ones, which decomposes M itself */
    simStatus (*const evaluations[])(modelInstance*) = { evaluateDerivatives,
                                                        evaluateJacobianWithCurrentDerivatives };

    for (size_t k = 0; k < ARRAY_LEN(evaluations); k++) {
        modelInstance* block = newModel(&BLOCK_WITH_JACOBIAN);
        setState(block, 0.0, 0.5, 0.0, 2.0, 1.0);
        ((Params*)block->params)->scale = 0.0;

        TEST_ASSERT_EQUAL(SIM_DISCARD, evaluations[k](block));

        TEST_ASSERT_NOT_NULL(strstr(block->message, "mass matrix is singular or not finite"));
        TEST_ASSERT_NOT_NULL_MESSAGE(strstr(block->message, "pivot 2,"), block->message);
        TEST_ASSERT_EQUAL_DOUBLE(0.0, block->stateDerivatives[0]);  /* f = (v, w, ...), not solved */
        TEST_ASSERT_EQUAL_DOUBLE(2.0, block->stateDerivatives[1]);
        freeModel(block);
    }
}

void test_block_outsideTheModel_isAnError_beforeTheMassMatrix(void)
{
    /* massMatrixFirstState = 4 in a model of 4 states, for a definition
       that bypasses the checks of the build: from the state derivatives and
       from a derivative with the current ones, before M is evaluated */
    simStatus (*const evaluations[])(modelInstance*) = { evaluateDerivatives,
                                                        evaluateJacobianWithCurrentDerivatives };

    for (size_t k = 0; k < ARRAY_LEN(evaluations); k++) {
        modelInstance* m = newModel(&BLOCK_OUTSIDE);
        massMatrixCalls = 0;

        TEST_ASSERT_EQUAL(SIM_ERROR, evaluations[k](m));

        TEST_ASSERT_NOT_NULL_MESSAGE(strstr(m->message, "massMatrixFirstState"), m->message);
        TEST_ASSERT_NOT_NULL_MESSAGE(strstr(m->message, "has 4 states"), m->message);
        TEST_ASSERT_EQUAL(0, massMatrixCalls);
        freeModel(m);
    }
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

void test_evaluateDerivatives_atStatesThatAreNotFinite_givesNaN_withoutTheMassMatrix(void)
{
    /* The states of a trial stage that overshot: the NaN comes in with them,
       so it is passed on as the state equation alone would, and M is neither
       evaluated nor blamed */
    setState(model, 0.0, NAN, 0.0, 2.0, 1.0);

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(model));

    TEST_ASSERT_EQUAL(0, massMatrixCalls);
    TEST_ASSERT_EQUAL_STRING("", model->message);
    for (size_t i = 0; i < 4; i++) {
        TEST_ASSERT_TRUE(isnan(model->stateDerivatives[i]));
    }
}

/* One call of both forms of the decay over [0, tEnd] at the tolerance rtol:
   the same status, message, time and states, bit for bit, and the mass
   matrix is evaluated, but never at a state that is not finite. Returns the
   instance with the mass matrix, for the checks of the caller */
static modelInstance* simulateDecayInBothForms(const modelDefinition* ode, const modelDefinition* withMass,
                                               double rtol, double tEnd)
{
    modelInstance* plain = newModel(ode);
    modelInstance* m = newModel(withMass);
    plain->relTol = rtol;
    m->relTol = rtol;
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(plain));
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));
    decayMassMatrixCalls = 0;
    decayMassMatrixCallsNotFinite = 0;

    simStatus status = simulateTo(plain, tEnd);
    simStatus statusWithMass = simulateTo(m, tEnd);

    char context[2 * MODEL_MESSAGE_SIZE + 64];
    snprintf(context, sizeof(context), "%s at rtol %g: '%s' without, '%s' with the mass matrix", withMass->name,
             rtol, plain->message, m->message);
    TEST_ASSERT_EQUAL_INT_MESSAGE(status, statusWithMass, context);
    TEST_ASSERT_EQUAL_STRING_MESSAGE(plain->message, m->message, context);
    TEST_ASSERT_TRUE_MESSAGE(plain->time == m->time, context);
    TEST_ASSERT_EQUAL_MEMORY_MESSAGE(plain->states, m->states, sizeof(double), context);
    TEST_ASSERT_TRUE_MESSAGE(decayMassMatrixCalls > 0, context);
    TEST_ASSERT_EQUAL_INT_MESSAGE(0, decayMassMatrixCallsNotFinite, context);

    freeModel(plain);
    return m;
}

/* The adaptive methods reject the attempts whose stages overshoot, and the
   solution decays to x(3) = exp(-30), within the absolute tolerance
   0.01 * rtol * nominal (1) */
static void assertDecayCompletesAsWithoutAMassMatrix(const modelDefinition* ode, const modelDefinition* withMass,
                                                     double rtol)
{
    modelInstance* m = simulateDecayInBothForms(ode, withMass, rtol, 3.0);

    TEST_ASSERT_EQUAL_STRING_MESSAGE("", m->message, withMass->name);
    TEST_ASSERT_TRUE_MESSAGE(m->time == 3.0, withMass->name);
    TEST_ASSERT_TRUE_MESSAGE(m->states[0] >= 0.0, withMass->name);
    TEST_ASSERT_DOUBLE_WITHIN_MESSAGE(0.01 * rtol, exp(-3.0 * DECAY_RATE), m->states[0], withMass->name);
    freeModel(m);
}

void test_simulateTo_adaptive_stageThatOvershoots_behavesAsWithoutAMassMatrix(void)
{
    assertDecayCompletesAsWithoutAMassMatrix(&DECAY_DORMAND_PRINCE_5, &DECAY_DORMAND_PRINCE_5_MASS, 1e-3);
    assertDecayCompletesAsWithoutAMassMatrix(&DECAY_DORMAND_PRINCE_5, &DECAY_DORMAND_PRINCE_5_MASS, 1e-4);
    assertDecayCompletesAsWithoutAMassMatrix(&DECAY_ROS34PW2, &DECAY_ROS34PW2_MASS, 1e-3);
    assertDecayCompletesAsWithoutAMassMatrix(&DECAY_ROS34PW2, &DECAY_ROS34PW2_MASS, 1e-4);
}

void test_simulateTo_rungeKutta4_stageThatOvershoots_discardsAsWithoutAMassMatrix(void)
{
    /* One step of 1 s: stage 2 is at x = 1 - 0.5 * 10 = -4, where f is NaN,
       and stages 3 and 4 have NaN states. A fixed step has no shorter step to
       try, so the step ends with a state that is not finite, and the call is
       rolled back, with the reason of the model without a mass matrix */
    modelInstance* m = simulateDecayInBothForms(&DECAY_RUNGE_KUTTA_4, &DECAY_RUNGE_KUTTA_4_MASS, 1e-6, 1.0);

    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(m->message, "State 'x' is not finite at t = 1."), m->message);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, m->time);
    TEST_ASSERT_EQUAL_DOUBLE(1.0, m->states[0]);
    freeModel(m);
}

void test_timeDerivative_discardsAMassMatrixThatIsNotFiniteAtTheLaterTime(void)
{
    /* M is NaN from t = 1 on: at t = 1 - 1e-9 the difference in time
       reaches it (delta = 1.5e-8). M is not decomposed there, so only its
       entries are checked, and the failure is reported as one of M, not as
       a derivative that is not finite. The time and the state are as they
       were */
    const modelDefinition* definitions[] = { &TIME_MASS, &TIME_MASS_WITH_OWN_DERIVATIVES };

    for (size_t k = 0; k < ARRAY_LEN(definitions); k++) {
        modelInstance* m = newModel(definitions[k]);
        timeMassEnd = 1.0;
        m->time = 1.0 - 1e-9;
        m->states[0] = 0.8;

        TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_DISCARD, evaluateTimeDerivative(m), definitions[k]->name);

        TEST_ASSERT_NOT_NULL_MESSAGE(strstr(m->message, "mass matrix is not finite"), m->message);
        TEST_ASSERT_TRUE(m->time == 1.0 - 1e-9);
        TEST_ASSERT_TRUE(m->states[0] == 0.8);
        freeModel(m);
    }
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
    RUN_TEST(test_ownPartialJacobian_getsThePartOfTheMassMatrixAdded);
    RUN_TEST(test_jacobian_decomposesTheMassMatrixOnce);
    RUN_TEST(test_timeDerivative_ofTheAutonomousPendulum_isExactlyZero);
    RUN_TEST(test_timeDependentMassMatrix_jacobianAndTimeDerivative_matchTheirFormulas);
    RUN_TEST(test_ros34pw2_throughTheSolution_followsTheExplicitTrajectory);
    RUN_TEST(test_outputDerivatives_throughTheSolution_areTheExplicitAccelerations);

    RUN_TEST(test_block_evaluateDerivatives_equalsTheWholeMatrix);
    RUN_TEST(test_block_jacobianAndTimeDerivative_equalTheWholeMatrix);
    RUN_TEST(test_block_simulateTo_rungeKutta4_followsTheWholeMatrix);
    RUN_TEST(test_block_simulateTo_ros34pw2_followsTheWholeMatrix);

    RUN_TEST(test_evaluateDerivatives_discardsASingularMassMatrix_andLeavesTheRightHandSide);
    RUN_TEST(test_block_singularBlock_isDiscarded_namingItsPivotAmongTheStates);
    RUN_TEST(test_evaluateDerivatives_discardsAMassMatrixThatIsNotFinite);
    RUN_TEST(test_simulateTo_discardsASingularMassMatrix_andRollsBack);
    RUN_TEST(test_evaluateDerivatives_atStatesThatAreNotFinite_givesNaN_withoutTheMassMatrix);
    RUN_TEST(test_simulateTo_adaptive_stageThatOvershoots_behavesAsWithoutAMassMatrix);
    RUN_TEST(test_simulateTo_rungeKutta4_stageThatOvershoots_discardsAsWithoutAMassMatrix);
    RUN_TEST(test_timeDerivative_discardsAMassMatrixThatIsNotFiniteAtTheLaterTime);
    RUN_TEST(test_evaluateDerivatives_refusesAnInstanceWithoutItsMemory);
    RUN_TEST(test_block_outsideTheModel_isAnError_beforeTheMassMatrix);

    RUN_TEST(test_massMatrix_seesTheSolvedAlgebraicVariables);
    RUN_TEST(test_newModel_allocatesTheMassMatrix_onlyForAModelWithOne);

    return UNITY_END();
}
