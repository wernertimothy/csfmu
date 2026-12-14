/**
 * Tests of diagonallyImplicitRungeKuttaStep() (src/integrator.c), the engine
 * of diagonally implicit Runge-Kutta methods with Newton's method, and of
 * BACKWARD_EULER, through simulateTo(), the path of fmi2DoStep.
 *
 * Besides the built-in backward Euler, the engine runs three tableaus that
 * are test fixtures, not built-in methods (as the methods of
 * test_rungeKutta.c, ROADMAP D23), chosen for the paths they exercise:
 *
 *     implicit midpoint   1 stage, a_11 = 1/2 at c_1 = 1/2         order 2
 *     trapezoidal rule    an explicit first stage, then implicit    order 2, A- but not L-stable
 *     SDIRK2 (Alexander)  2 implicit stages with the same a_ii      order 2, L-stable
 *
 * The models are local definitions (unit tests use definitions of their
 * own): a forced decay with an analytic solution, a stiff linear decay, the
 * stiff second-order reaction dA/dt = -k*A^2, the Robertson reactions, a
 * stiff Prothero-Robinson problem, and a model on which Newton's method
 * cannot converge.
 */

#include <math.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"
#include "evaluate.h"
#include "simulation.h"

/***************************************************
 * Fixture tableaus
 ***************************************************/

static const double MIDPOINT_A[] = { 0.5 };
static const double MIDPOINT_B[] = { 1.0 };
static const double MIDPOINT_C[] = { 0.5 };
static const butcherTableau IMPLICIT_MIDPOINT_TABLEAU = {
    .stages = 1, .a = MIDPOINT_A, .b = MIDPOINT_B, .c = MIDPOINT_C,
};

static const double TRAPEZOIDAL_A[] = { 0.0, 0.0, 0.5, 0.5 };
static const double TRAPEZOIDAL_B[] = { 0.5, 0.5 };
static const double TRAPEZOIDAL_C[] = { 0.0, 1.0 };
static const butcherTableau TRAPEZOIDAL_TABLEAU = {
    .stages = 2, .a = TRAPEZOIDAL_A, .b = TRAPEZOIDAL_B, .c = TRAPEZOIDAL_C,
};

/* gamma = 1 - sqrt(2)/2 (R. Alexander, SIAM J. Numer. Anal. 14 (1977) 1006) */
#define SDIRK2_GAMMA 0.29289321881345247560
static const double SDIRK2_A[] = { SDIRK2_GAMMA, 0.0, 1.0 - SDIRK2_GAMMA, SDIRK2_GAMMA };
static const double SDIRK2_B[] = { 1.0 - SDIRK2_GAMMA, SDIRK2_GAMMA };
static const double SDIRK2_C[] = { SDIRK2_GAMMA, 1.0 };
static const butcherTableau SDIRK2_TABLEAU = {
    .stages = 2, .a = SDIRK2_A, .b = SDIRK2_B, .c = SDIRK2_C,
};

static simStatus midpointStep(modelInstance* model, double hMax, double* hTaken)
{
    *hTaken = hMax;
    return diagonallyImplicitRungeKuttaStep(model, &IMPLICIT_MIDPOINT_TABLEAU, hMax);
}

static simStatus trapezoidalStep(modelInstance* model, double hMax, double* hTaken)
{
    *hTaken = hMax;
    return diagonallyImplicitRungeKuttaStep(model, &TRAPEZOIDAL_TABLEAU, hMax);
}

static simStatus sdirk2Step(modelInstance* model, double hMax, double* hTaken)
{
    *hTaken = hMax;
    return diagonallyImplicitRungeKuttaStep(model, &SDIRK2_TABLEAU, hMax);
}

static const integratorDef IMPLICIT_MIDPOINT = {
    .name = "implicit midpoint", .step = midpointStep, .order = 2, .needsJacobian = true,
    .scratchVectors = DIAGONALLY_IMPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(1),
};
static const integratorDef TRAPEZOIDAL = {
    .name = "trapezoidal rule", .step = trapezoidalStep, .order = 2, .needsJacobian = true,
    .scratchVectors = DIAGONALLY_IMPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(2),
};
static const integratorDef SDIRK2 = {
    .name = "SDIRK2", .step = sdirk2Step, .order = 2, .needsJacobian = true,
    .scratchVectors = DIAGONALLY_IMPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(2),
};

/* Room for any tableau of this test, but without the work memory of the
   Jacobian, so that only that refusal is reached */
static const integratorDef WITHOUT_JACOBIAN = {
    .name = "without Jacobian", .step = midpointStep, .order = 2,
    .scratchVectors = DIAGONALLY_IMPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(4),
};

/* Room for any tableau of this test, with the work memory of the Jacobian */
static const integratorDef ROOMY = {
    .name = "roomy", .step = midpointStep, .order = 2, .needsJacobian = true,
    .scratchVectors = DIAGONALLY_IMPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(4),
};

/***************************************************
 * Models
 ***************************************************/

static int jacobianCalls;

/* dx/dt = -x + cos(t), x(0) = 0:  x(t) = (cos t + sin t)/2 - exp(-t)/2 */
static void forcedDecay(modelInstance* m)
{
    m->stateDerivatives[0] = -m->states[0] + cos(m->time);
}

static void forcedDecayJacobian(modelInstance* m)
{
    jacobianCalls++;
    m->jacobian[0] = -1.0;
}

static double forcedDecaySolution(double t)
{
    return 0.5 * (cos(t) + sin(t)) - 0.5 * exp(-t);
}

/* dx/dt = LAMBDA * x: stiff and linear */
#define LAMBDA -1e3

static void linearDecay(modelInstance* m)
{
    m->stateDerivatives[0] = LAMBDA * m->states[0];
}

static void linearDecayJacobian(modelInstance* m)
{
    jacobianCalls++;
    m->jacobian[0] = LAMBDA;
}

/* dA/dt = -K * A^2: stiff where K*A is large, A(t) = A0 / (1 + K*A0*t) */
#define K 1e4

static void reaction(modelInstance* m)
{
    m->stateDerivatives[0] = -K * m->states[0] * m->states[0];
}

static void reactionJacobian(modelInstance* m)
{
    jacobianCalls++;
    m->jacobian[0] = -2.0 * K * m->states[0];
}

/* Robertson: y1 + y2 + y3 is constant, and the column sums of J are 0 */
static void robertson(modelInstance* m)
{
    const double* y = m->states;
    double*       dy = m->stateDerivatives;
    dy[0] = -0.04 * y[0] + 1e4 * y[1] * y[2];
    dy[1] = 0.04 * y[0] - 1e4 * y[1] * y[2] - 3e7 * y[1] * y[1];
    dy[2] = 3e7 * y[1] * y[1];
}

static void robertsonJacobian(modelInstance* m)
{
    const double* y = m->states;
    double*       J = m->jacobian;
    J[0] = -0.04; J[1] = 1e4 * y[2];                 J[2] = 1e4 * y[1];
    J[3] = 0.04;  J[4] = -1e4 * y[2] - 6e7 * y[1];   J[5] = -1e4 * y[1];
    J[6] = 0.0;   J[7] = 6e7 * y[1];                 J[8] = 0.0;
}

/* Prothero-Robinson: dx/dt = -1e6 * (x - cos t) - sin t, solution cos t
   once the fast transient has died out */
static void protheroRobinson(modelInstance* m)
{
    m->stateDerivatives[0] = -1e6 * (m->states[0] - cos(m->time)) - sin(m->time);
}

/* dx/dt = -x^3 + sin(t): nonlinear, so Newton's method needs several
   iterations, whose last increments are at the rounding of x */
static void forcedCubic(modelInstance* m)
{
    double x = m->states[0];
    m->stateDerivatives[0] = -x * x * x + sin(m->time);
}

static void forcedCubicJacobian(modelInstance* m)
{
    jacobianCalls++;
    m->jacobian[0] = -3.0 * m->states[0] * m->states[0];
}

/* dx/dt = -1e8 * atan(x): from x = 10 with h = 0.01 the Newton iterates
   jump between about +-1.6e6 and never converge */
static void arctangent(modelInstance* m)
{
    m->stateDerivatives[0] = -1e8 * atan(m->states[0]);
}

static void noOutputs(modelInstance* m)
{
    (void)m;
}

static const modelVariable ONE_STATE[] = {
    { .name = "x", .type = VAR_REAL, .role = VAR_STATE, .offset = 0, .size = sizeof(double) },
};

static const modelVariable THREE_STATES[] = {
    { .name = "y1", .type = VAR_REAL, .role = VAR_STATE, .offset = 0, .size = sizeof(double) },
    { .name = "y2", .type = VAR_REAL, .role = VAR_STATE, .offset = sizeof(double), .size = sizeof(double) },
    { .name = "y3", .type = VAR_REAL, .role = VAR_STATE, .offset = 2 * sizeof(double), .size = sizeof(double) },
};

/* The model of a test: one definition, filled in by instantiate() (static:
   the instance keeps a pointer to it until tearDown()) */
static modelDefinition definition;
static modelInstance* model;

static modelInstance* instantiate(stateDerivativesFn equation, jacobianFn jacobian, const integratorDef* integrator,
                                  double maxStepSize)
{
    memset(&definition, 0, sizeof(definition));
    definition.name                = "implicit_test";
    definition.variables           = ONE_STATE;
    definition.numberOfVariables   = ARRAY_LEN(ONE_STATE);
    definition.numberOfStates      = 1;
    definition.getStateDerivatives = equation;
    definition.getOutputs          = noOutputs;
    definition.getJacobian         = jacobian;
    definition.integrator          = integrator;
    definition.maxStepSize         = maxStepSize;
    freeModel(model);
    model = newModel(&definition);
    return model;
}

void setUp(void)
{
    model = NULL;
    jacobianCalls = 0;
}

void tearDown(void)
{
    freeModel(model);
    model = NULL;
}

/***************************************************
 * Accuracy
 ***************************************************/

/* Error at t = 1 of the forced decay with steps of h */
static double forcedDecayError(const integratorDef* integrator, double h)
{
    instantiate(forcedDecay, forcedDecayJacobian, integrator, h);
    model->states[0] = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));
    return fabs(model->states[0] - forcedDecaySolution(1.0));
}

static void assertConvergenceOrder(const integratorDef* integrator, double order)
{
    static const double STEPS[] = { 0.1, 0.05, 0.025, 0.0125 };
    double previous = forcedDecayError(integrator, STEPS[0]);
    for (size_t k = 1; k < ARRAY_LEN(STEPS); k++) {
        double error = forcedDecayError(integrator, STEPS[k]);
        double slope = log(previous / error) / log(STEPS[k - 1] / STEPS[k]);
        TEST_ASSERT_DOUBLE_WITHIN_MESSAGE(0.3, order, slope, integrator->name);
        previous = error;
    }
}

void test_convergenceOrders_onATimeDependentModel(void)
{
    /* The cos(t) forcing makes a stage at a wrong time lose the order */
    assertConvergenceOrder(&BACKWARD_EULER, 1.0);
    assertConvergenceOrder(&IMPLICIT_MIDPOINT, 2.0);
    assertConvergenceOrder(&TRAPEZOIDAL, 2.0);
    assertConvergenceOrder(&SDIRK2, 2.0);
}

void test_backwardEuler_onALinearModel_isTheExactRecursion(void)
{
    /* x(t + h) = x(t) / (1 - h*lambda): Newton's method solves the linear
     * stage in its first iteration; the second one confirms it */
    instantiate(linearDecay, linearDecayJacobian, &BACKWARD_EULER, 0.01);
    model->states[0] = 1.0;

    double expected = 1.0;
    for (int k = 1; k <= 10; k++) {
        jacobianCalls = 0;
        TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.01 * k));
        expected /= 1.0 - 0.01 * LAMBDA;
        TEST_ASSERT_DOUBLE_WITHIN(1e-14 * expected, expected, model->states[0]);
        TEST_ASSERT_EQUAL_INT(2, jacobianCalls);
    }
}

void test_backwardEuler_onANonlinearStiffModel_isTheExactRecursion(void)
{
    /* A(t + h) = 2*A / (1 + sqrt(1 + 4*h*K*A)), the root of
     * A(t + h) = A + h*f(A(t + h)); h*K*A = 100 at the start, where the full
     * Newton method needs up to 8 iterations (measured). Also with the
     * Jacobian by finite differences */
    static const jacobianFn JACOBIANS[] = { reactionJacobian, NULL };

    for (size_t j = 0; j < ARRAY_LEN(JACOBIANS); j++) {
        instantiate(reaction, JACOBIANS[j], &BACKWARD_EULER, 0.01);
        model->states[0] = 1.0;

        double expected = 1.0;
        double worst = 0.0;
        for (int k = 1; k <= 100; k++) {
            TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.01 * k));
            expected = 2.0 * expected / (1.0 + sqrt(1.0 + 4.0 * 0.01 * K * expected));
            worst = fmax(worst, fabs(model->states[0] - expected) / expected);
        }
        TEST_ASSERT_TRUE_MESSAGE(worst <= 1e-12, "backward Euler differs from its exact recursion");
    }
}

void test_backwardEuler_isTheEngineWithItsTableau(void)
{
    instantiate(reaction, reactionJacobian, &BACKWARD_EULER, 0.01);
    model->states[0] = 1.0;
    evaluateDerivatives(model);
    TEST_ASSERT_EQUAL_INT(SIM_OK, diagonallyImplicitRungeKuttaStep(model, &BACKWARD_EULER_TABLEAU, 0.01));
    double engine = model->states[0];

    model->time = 0.0;
    model->states[0] = 1.0;
    evaluateDerivatives(model);
    double hTaken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, BACKWARD_EULER.step(model, 0.01, &hTaken));

    TEST_ASSERT_TRUE(hTaken == 0.01);
    TEST_ASSERT_TRUE(model->states[0] == engine);
    TEST_ASSERT_TRUE(model->time == 0.01);
}

/***************************************************
 * Stability and invariants
 ***************************************************/

static double protheroRobinsonError(const integratorDef* integrator)
{
    /* x(0) = 2: a fast transient of size 1 on top of cos(t) */
    instantiate(protheroRobinson, NULL, integrator, 0.1);
    model->states[0] = 2.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));
    return fabs(model->states[0] - cos(1.0));
}

void test_lStableMethods_dampTheFastTransientInOneStep(void)
{
    /* h*lambda = -1e5: an L-stable method (R(inf) = 0) removes the
     * transient, the trapezoidal rule (R(inf) = -1) keeps it, flipping its
     * sign every step */
    TEST_ASSERT_TRUE(protheroRobinsonError(&BACKWARD_EULER) < 1e-6);
    TEST_ASSERT_TRUE(protheroRobinsonError(&SDIRK2) < 1e-6);
    TEST_ASSERT_TRUE(protheroRobinsonError(&TRAPEZOIDAL) > 0.9);
}

void test_robertson_keepsItsLinearInvariant(void)
{
    /* Steps of 0.01: the first one, from y2 = 0 to its quasi-steady value
     * 3.5e-5, takes 9 Newton iterations (measured; with steps of 0.1 it
     * would take 12, more than the 10 allowed, and be discarded) */
    instantiate(robertson, robertsonJacobian, &BACKWARD_EULER, 0.01);
    definition.variables = THREE_STATES;
    definition.numberOfVariables = ARRAY_LEN(THREE_STATES);
    definition.numberOfStates = 3;
    freeModel(model);
    model = newModel(&definition);
    model->states[0] = 1.0;

    double worst = 0.0;
    for (int k = 1; k <= 400; k++) {
        TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, simulateTo(model, 0.1 * k), model->message);
        double sum = model->states[0] + model->states[1] + model->states[2];
        worst = fmax(worst, fabs(sum - 1.0));
    }
    /* the column sums of the Jacobian are 0, so every Newton increment keeps
     * the sum: it drifts by rounding only (measured: 9.8e-15) */
    TEST_ASSERT_TRUE(worst <= 1e-13);
}

/* x(10) of dx/dt = -x^3 + sin(t), x(0) = 1, backward Euler in steps of 0.01
   at the tolerance rtol */
static double forcedCubicAt10(double rtol)
{
    instantiate(forcedCubic, forcedCubicJacobian, &BACKWARD_EULER, 0.01);
    model->states[0] = 1.0;
    model->relTol = rtol;
    simStatus status = simulateTo(model, 10.0);
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, status, model->message);
    return model->states[0];
}

void test_backwardEuler_atTolerancesBelowTheRoundingOfTheNewtonBound_converges(void)
{
    /* Without the floor of the Newton bound the step at t = 0.91 did not
       converge in 10 iterations at 1e-13, and every step did at 2e-13
       (measured). 1e-16 is used as 100 * DBL_EPSILON. Measured with the
       floor: x(10) at 1e-13 and 1e-16 equal to x(10) at 1e-12 */
    double reference = forcedCubicAt10(1e-12);
    TEST_ASSERT_DOUBLE_WITHIN(1e-10, reference, forcedCubicAt10(1e-13));
    TEST_ASSERT_DOUBLE_WITHIN(1e-10, reference, forcedCubicAt10(1e-16));
}

/***************************************************
 * Failures and refusals
 ***************************************************/

void test_newtonThatDoesNotConverge_isDiscardedAndRolledBack(void)
{
    instantiate(arctangent, NULL, &BACKWARD_EULER, 0.01);
    model->states[0] = 10.0;

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 0.01));
    TEST_ASSERT_NOT_NULL(strstr(model->message, "Newton iteration of stage 1"));
    TEST_ASSERT_TRUE(model->states[0] == 10.0);
    TEST_ASSERT_TRUE(model->time == 0.0);
}

void test_stateEquationThatIsNotFinite_isDiscarded(void)
{
    instantiate(linearDecay, linearDecayJacobian, &BACKWARD_EULER, 0.01);
    model->states[0] = NAN;

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 0.01));
    TEST_ASSERT_TRUE(model->time == 0.0);
}

static void assertRefused(const butcherTableau* tableau, const char* reason)
{
    model->time = 0.25;
    model->states[0] = 1.5;
    evaluateDerivatives(model);
    model->message[0] = '\0';

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, diagonallyImplicitRungeKuttaStep(model, tableau, 0.1));
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(model->message, reason), model->message);
    TEST_ASSERT_TRUE(model->time == 0.25);
    TEST_ASSERT_TRUE(model->states[0] == 1.5);
}

void test_tableauThatIsNotDiagonallyImplicit_isRefused(void)
{
    static const double UPPER_A[] = { 0.5, 0.5, 0.0, 0.5 };  /* a_12 != 0 */
    static const butcherTableau UPPER = { .stages = 2, .a = UPPER_A, .b = TRAPEZOIDAL_B, .c = TRAPEZOIDAL_C };

    instantiate(linearDecay, linearDecayJacobian, &ROOMY, 0.01);
    assertRefused(&UPPER, "row 1, column 2");
    assertRefused(&UPPER, "not diagonally implicit");
}

void test_incompleteTableau_isRefused(void)
{
    static const butcherTableau NO_WEIGHTS = { .stages = 1, .a = MIDPOINT_A, .c = MIDPOINT_C };

    instantiate(linearDecay, linearDecayJacobian, &ROOMY, 0.01);
    assertRefused(NULL, "missing or incomplete");
    assertRefused(&NO_WEIGHTS, "missing or incomplete");
}

void test_tooLittleWorkMemory_isRefused(void)
{
    instantiate(linearDecay, linearDecayJacobian, &IMPLICIT_MIDPOINT, 0.01);
    assertRefused(&SDIRK2_TABLEAU, "DIAGONALLY_IMPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(2)");
}

void test_integratorWithoutTheJacobian_isRefused(void)
{
    instantiate(linearDecay, linearDecayJacobian, &WITHOUT_JACOBIAN, 0.01);
    TEST_ASSERT_NULL(model->jacobian);
    assertRefused(&BACKWARD_EULER_TABLEAU, ".needsJacobian = true");
}

void test_modelWithoutStates_onlyAdvancesTheTime(void)
{
    instantiate(noOutputs, NULL, &BACKWARD_EULER, 0.01);
    definition.variables = NULL;
    definition.numberOfVariables = 0;
    definition.numberOfStates = 0;
    freeModel(model);
    model = newModel(&definition);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.05));
    TEST_ASSERT_TRUE(model->time == 0.05);
}

// ============ Test Runner ============

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_convergenceOrders_onATimeDependentModel);
    RUN_TEST(test_backwardEuler_onALinearModel_isTheExactRecursion);
    RUN_TEST(test_backwardEuler_onANonlinearStiffModel_isTheExactRecursion);
    RUN_TEST(test_backwardEuler_isTheEngineWithItsTableau);

    RUN_TEST(test_lStableMethods_dampTheFastTransientInOneStep);
    RUN_TEST(test_robertson_keepsItsLinearInvariant);
    RUN_TEST(test_backwardEuler_atTolerancesBelowTheRoundingOfTheNewtonBound_converges);

    RUN_TEST(test_newtonThatDoesNotConverge_isDiscardedAndRolledBack);
    RUN_TEST(test_stateEquationThatIsNotFinite_isDiscarded);
    RUN_TEST(test_tableauThatIsNotDiagonallyImplicit_isRefused);
    RUN_TEST(test_incompleteTableau_isRefused);
    RUN_TEST(test_tooLittleWorkMemory_isRefused);
    RUN_TEST(test_integratorWithoutTheJacobian_isRefused);
    RUN_TEST(test_modelWithoutStates_onlyAdvancesTheTime);

    return UNITY_END();
}
