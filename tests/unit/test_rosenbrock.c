/**
 * Tests of rosenbrockStep() (src/integrator.c), the engine of Rosenbrock
 * methods with step-size control, and of ROS34PW2, through simulateTo(), the
 * path of fmi2DoStep.
 *
 * - The coefficients of ROS34PW2: the order conditions of Rosenbrock methods
 *   (Hairer, Wanner, Solving ODEs II, section IV.7, Table 7.1) up to order 3
 *   for b and 2 for b^, R(inf) = 0 (L-stable), stiff accuracy, and the
 *   property that its solution does not depend on df/dt on models that are
 *   linear in x
 * - Fixed steps (the step-size guess preset and a tolerance far above the
 *   error) show order 3 on dx/dt = -x + cos(t), also with J = 0: a W-method
 * - The nonlinear Prothero-Robinson problem shows what df/dt is for
 * - The step-size control, the failures and the refusals
 *
 * The models are local definitions (unit tests use definitions of their own).
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"
#include "evaluate.h"
#include "linalg.h"
#include "simulation.h"

#define OMEGA 6.283185307179586

/***************************************************
 * Coefficients
 ***************************************************/

#define S 4

static double alpha(size_t i, size_t j) { return ROS34PW2_METHOD.alpha[i * S + j]; }
static double gammaIJ(size_t i, size_t j) { return ROS34PW2_METHOD.gamma[i * S + j]; }
static double beta(size_t i, size_t j) { return alpha(i, j) + gammaIJ(i, j); }  /* incl. the diagonal */

/* alpha_i = sum_j alpha_ij and beta'_i = sum_(j<i) beta_ij */
static double alphaSum(size_t i)
{
    double sum = 0.0;
    for (size_t j = 0; j < S; j++) {
        sum += alpha(i, j);
    }
    return sum;
}

static double betaPrime(size_t i)
{
    double sum = 0.0;
    for (size_t j = 0; j < i; j++) {
        sum += beta(i, j);
    }
    return sum;
}

/* Residuals of the order conditions 1, 2, 3a and 3b for the weights w */
static void orderConditions(const double* w, double residuals[4])
{
    double g = ROS34PW2_METHOD.gamma[0];
    double sums[4] = { 0.0, 0.0, 0.0, 0.0 };
    for (size_t i = 0; i < S; i++) {
        double inner = 0.0;
        for (size_t k = 0; k < i; k++) {
            inner += beta(i, k) * betaPrime(k);
        }
        sums[0] += w[i];
        sums[1] += w[i] * betaPrime(i);
        sums[2] += w[i] * alphaSum(i) * alphaSum(i);
        sums[3] += w[i] * inner;
    }
    residuals[0] = sums[0] - 1.0;
    residuals[1] = sums[1] - (0.5 - g);
    residuals[2] = sums[2] - 1.0 / 3.0;
    residuals[3] = sums[3] - (1.0 / 6.0 - g + g * g);
}

void test_coefficients_haveOrder3_andTheEmbeddedOrder2(void)
{
    double residuals[4];
    orderConditions(ROS34PW2_METHOD.b, residuals);
    for (size_t k = 0; k < 4; k++) {
        TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.0, residuals[k]);
    }

    orderConditions(ROS34PW2_METHOD.bHat, residuals);
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.0, residuals[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.0, residuals[1]);
    TEST_ASSERT_TRUE(fabs(residuals[2]) > 1e-3);  /* order 2 exactly, not 3 */
}

void test_coefficients_areLStable_andStifflyAccurate(void)
{
    /* R(z) = 1 + z * b^T (I - z*B)^-1 * 1 with B = alpha + Gamma, so
     * R(inf) = 1 - b^T B^-1 1 */
    double matrix[S * S];
    double ones[S] = { 1.0, 1.0, 1.0, 1.0 };
    size_t pivots[S];
    for (size_t i = 0; i < S; i++) {
        for (size_t j = 0; j < S; j++) {
            matrix[i * S + j] = beta(i, j);
        }
    }
    TEST_ASSERT_EQUAL_size_t(S, luDecompose(S, matrix, pivots));
    luSolve(S, matrix, pivots, ones);
    double rInfinity = 1.0;
    for (size_t i = 0; i < S; i++) {
        rInfinity -= ROS34PW2_METHOD.b[i] * ones[i];
    }
    TEST_ASSERT_DOUBLE_WITHIN(1e-14, 0.0, rInfinity);

    /* the last row of beta is b, and the last stage is at t + h */
    for (size_t j = 0; j < S; j++) {
        TEST_ASSERT_DOUBLE_WITHIN(1e-15, ROS34PW2_METHOD.b[j], beta(S - 1, j));
    }
    TEST_ASSERT_TRUE(alphaSum(S - 1) == 1.0);
}

void test_coefficients_makeTheSolutionOfALinearModelIndependentOfTheTimeDerivative(void)
{
    /* On dx/dt = lambda*x + g(t) the term gamma_i*h^2*df/dt adds
     * h^2 * df/dt * b^T (I - z*B)^-1 gamma to x(t + h), with gamma the row
     * sums of Gamma: b^T B^k gamma = 0 for every k, so it adds nothing. The
     * same holds for b^ (the error estimate). Only a model that is nonlinear
     * in x shows df/dt (see the Prothero-Robinson tests below) */
    double gammaSums[S] = { 0.0, 0.0, 0.0, 0.0 };
    for (size_t i = 0; i < S; i++) {
        for (size_t j = 0; j <= i; j++) {
            gammaSums[i] += gammaIJ(i, j);
        }
    }

    double power[S];
    memcpy(power, gammaSums, sizeof(power));
    for (int k = 0; k < S; k++) {
        double weight = 0.0, embedded = 0.0;
        for (size_t i = 0; i < S; i++) {
            weight += ROS34PW2_METHOD.b[i] * power[i];
            embedded += ROS34PW2_METHOD.bHat[i] * power[i];
        }
        TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.0, weight);
        TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.0, embedded);

        double next[S] = { 0.0, 0.0, 0.0, 0.0 };
        for (size_t i = 0; i < S; i++) {
            for (size_t j = 0; j <= i; j++) {
                next[i] += beta(i, j) * power[j];
            }
        }
        memcpy(power, next, sizeof(power));
    }
}

/***************************************************
 * Models
 ***************************************************/

static int evaluations;
static double evaluationTimes[16];

static void noOutputs(modelInstance* m)
{
    (void)m;
}

/* dx/dt = -x + cos(t), x(0) = 0:  x(t) = (cos t + sin t)/2 - exp(-t)/2 */
static void forcedDecay(modelInstance* m)
{
    if (evaluations < 16) {
        evaluationTimes[evaluations] = m->time;
    }
    evaluations++;
    m->stateDerivatives[0] = -m->states[0] + cos(m->time);
}

static void forcedDecayJacobian(modelInstance* m)
{
    m->jacobian[0] = -1.0;
}

static void zeroJacobian(modelInstance* m)
{
    memset(m->jacobian, 0, m->def->numberOfStates * m->def->numberOfStates * sizeof(double));
}

static void forcedDecayTimeDerivative(modelInstance* m)
{
    m->timeDerivative[0] = -sin(m->time);
}

static double forcedDecaySolution(double t)
{
    return 0.5 * (cos(t) + sin(t)) - 0.5 * exp(-t);
}

/* Prothero-Robinson with a cubic term, d = x - sin(omega*t):
 *     dx/dt = -PR_K * (d + PR_C*d^3) + omega*cos(omega*t)
 *     d(t) = d0*exp(-PR_K*t) / sqrt(1 + PR_C*d0^2*(1 - exp(-2*PR_K*t)))
 * PR_C = 0 is the classic, linear problem */
#define PR_K 1e4
static double PR_C;

static void protheroRobinson(modelInstance* m)
{
    double d = m->states[0] - sin(OMEGA * m->time);
    m->stateDerivatives[0] = -PR_K * (d + PR_C * d * d * d) + OMEGA * cos(OMEGA * m->time);
}

static void protheroRobinsonJacobian(modelInstance* m)
{
    double d = m->states[0] - sin(OMEGA * m->time);
    m->jacobian[0] = -PR_K * (1.0 + 3.0 * PR_C * d * d);
}

static void protheroRobinsonTimeDerivative(modelInstance* m)
{
    double d = m->states[0] - sin(OMEGA * m->time);
    m->timeDerivative[0] = PR_K * (1.0 + 3.0 * PR_C * d * d) * OMEGA * cos(OMEGA * m->time) -
                           OMEGA * OMEGA * sin(OMEGA * m->time);
}

static void noTimeDerivative(modelInstance* m)
{
    m->timeDerivative[0] = 0.0;
}

static double protheroRobinsonSolution(double t, double d0)
{
    double decay = exp(-PR_K * t);
    return sin(OMEGA * t) + d0 * decay / sqrt(1.0 + PR_C * d0 * d0 * (1.0 - decay * decay));
}

/* dx/dt = cos(omega*t): a quadrature, J = 0 */
static void quadrature(modelInstance* m)
{
    m->stateDerivatives[0] = cos(OMEGA * m->time);
}

/* dx/dt = LAMBDA*x with LAMBDA = 1/(0.1*gamma): I/(h*gamma) - J is singular
   for h = 0.1 */
static double LAMBDA;

static void growth(modelInstance* m)
{
    m->stateDerivatives[0] = LAMBDA * m->states[0];
}

static void growthJacobian(modelInstance* m)
{
    m->jacobian[0] = LAMBDA;
}

static void nanJacobian(modelInstance* m)
{
    m->jacobian[0] = NAN;
}

static void nanTimeDerivative(modelInstance* m)
{
    m->timeDerivative[0] = NAN;
}

/* The forced decay with a mass matrix, for evaluations that fail with a
   status (as in test_embeddedRungeKutta.c). M = 1 leaves f as it is, bit for
   bit. M is NaN at the evaluation discardAtCall (counted from 1 with
   massMatrixCalls) and for x < discardBelow, so the evaluation returns
   SIM_DISCARD. A bound in x, not in t: the forward differences of the
   Jacobian and of df/dt move x and t upwards, so they never reach a region
   below the states, while a stage of a falling x does. At the evaluation
   errorAtCall (counted with evaluations) the state equation takes the work
   memory of M away, so the evaluation returns SIM_ERROR; tearDown() gives it
   back */
static int massMatrixCalls;
static int discardAtCall;    /* 0: never */
static double discardBelow;  /* -INFINITY: never */
static int errorAtCall;     /* 0: never */
static size_t* takenPivots;

static void forcedDecayWithMassMatrix(modelInstance* m)
{
    forcedDecay(m);
    if (evaluations == errorAtCall) {
        takenPivots = m->massMatrixPivots;
        m->massMatrixPivots = NULL;
    }
}

static void unitMassMatrix(modelInstance* m)
{
    massMatrixCalls++;
    m->massMatrix[0] = (massMatrixCalls == discardAtCall || m->states[0] < discardBelow) ? NAN : 1.0;
}

static const modelVariable ONE_STATE[] = {
    { .name = "x", .type = VAR_REAL, .role = VAR_STATE, .offset = 0, .size = sizeof(double) },
};

/* Descriptors for the refusals */
static simStatus ros34pw2Copy(modelInstance* m, double hMax, double* hTaken)
{
    return rosenbrockStep(m, &ROS34PW2_METHOD, hMax, hTaken);
}

static const integratorDef TOO_LITTLE_SCRATCH = {
    .name = "too little scratch", .step = ros34pw2Copy, .order = 3, .adaptive = true, .needsJacobian = true,
    .scratchVectors = ROSENBROCK_SCRATCH_VECTORS(3), .sizeOfState = sizeof(embeddedRungeKuttaState),
};
static const integratorDef WITHOUT_STATE = {
    .name = "without state", .step = ros34pw2Copy, .order = 3, .adaptive = true, .needsJacobian = true,
    .scratchVectors = ROSENBROCK_SCRATCH_VECTORS(8),
};
static const integratorDef WITHOUT_JACOBIAN = {
    .name = "without Jacobian", .step = ros34pw2Copy, .order = 3, .adaptive = true,
    .scratchVectors = ROSENBROCK_SCRATCH_VECTORS(8), .sizeOfState = sizeof(embeddedRungeKuttaState),
};
static const integratorDef MARKED_FIRST_SAME_AS_LAST = {
    .name = "marked FSAL", .step = ros34pw2Copy, .order = 3, .adaptive = true, .needsJacobian = true,
    .firstSameAsLast = true, .scratchVectors = ROSENBROCK_SCRATCH_VECTORS(8),
    .sizeOfState = sizeof(embeddedRungeKuttaState),
};
static simStatus fixedRos34pw2Copy(modelInstance* m, double hMax, double* hTaken)
{
    *hTaken = hMax;
    return rosenbrockFixedStep(m, &ROS34PW2_METHOD, hMax);
}

static const integratorDef FIXED_TOO_LITTLE_SCRATCH = {
    .name = "fixed, too little scratch", .step = fixedRos34pw2Copy, .order = 3, .needsJacobian = true,
    .scratchVectors = ROSENBROCK_SCRATCH_VECTORS(3),
};
static const integratorDef FIXED_WITHOUT_JACOBIAN = {
    .name = "fixed, without Jacobian", .step = fixedRos34pw2Copy, .order = 3,
    .scratchVectors = ROSENBROCK_SCRATCH_VECTORS(4),
};
static const integratorDef ROOMY = {
    .name = "roomy", .step = ros34pw2Copy, .order = 3, .adaptive = true, .needsJacobian = true,
    .scratchVectors = ROSENBROCK_SCRATCH_VECTORS(8), .sizeOfState = sizeof(embeddedRungeKuttaState),
};

static modelDefinition definition;
static modelInstance* model;

static modelInstance* instantiate(stateDerivativesFn equation, jacobianFn jacobian, timeDerivativeFn timeDerivative,
                                  const integratorDef* integrator, double maxStepSize)
{
    memset(&definition, 0, sizeof(definition));
    definition.name                = "rosenbrock_test";
    definition.variables           = ONE_STATE;
    definition.numberOfVariables   = ARRAY_LEN(ONE_STATE);
    definition.numberOfStates      = 1;
    definition.getStateDerivatives = equation;
    definition.getOutputs          = noOutputs;
    definition.getJacobian         = jacobian;
    definition.getTimeDerivative   = timeDerivative;
    definition.integrator          = integrator;
    definition.maxStepSize         = maxStepSize;
    freeModel(model);
    model = newModel(&definition);
    return model;
}

/* The forced decay with a mass matrix and ROS34PW2. Its own Jacobian and
   df/dt are those of the right-hand side, and each adds the part of M^-1:
   one evaluation of f and of M at the start, and M at x + delta (the
   Jacobian) or at t + delta (df/dt). So evaluation 4 of f, and call 6 of M,
   is the second stage of the first attempt */
static modelInstance* instantiateWithMassMatrix(void)
{
    instantiate(forcedDecayWithMassMatrix, forcedDecayJacobian, forcedDecayTimeDerivative, &ROS34PW2, 1.0);
    definition.getMassMatrix = unitMassMatrix;
    freeModel(model);
    model = newModel(&definition);
    return model;
}

static double* stepSizeGuess(void)
{
    return &((embeddedRungeKuttaState*)model->integratorState)->stepSizeGuess;
}

void setUp(void)
{
    model = NULL;
    evaluations = 0;
    PR_C = 1.0;
    massMatrixCalls = 0;
    discardAtCall = 0;
    discardBelow = -INFINITY;
    errorAtCall = 0;
    takenPivots = NULL;
}

void tearDown(void)
{
    if (takenPivots) {
        model->massMatrixPivots = takenPivots;
    }
    freeModel(model);
    model = NULL;
}

/***************************************************
 * Order
 ***************************************************/

/* Error at t = 1 of the forced decay in steps of exactly h (maxStepSize = h).
   For an adaptive method the guess is preset to hMax and the tolerance is far
   above the error, so every attempt is taken whole */
static double forcedDecayError(const integratorDef* integrator, jacobianFn jacobian, timeDerivativeFn timeDerivative,
                               double h)
{
    instantiate(forcedDecay, jacobian, timeDerivative, integrator, h);
    if (integrator->adaptive) {
        model->relTol = 1e6;
        *stepSizeGuess() = h;
    }
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));
    return fabs(model->states[0] - forcedDecaySolution(1.0));
}

/* The slopes of the error between successive steps are order +- 10 % */
static void assertOrder(const integratorDef* integrator, jacobianFn jacobian, timeDerivativeFn timeDerivative,
                        const double* steps, size_t count, double order, const char* message)
{
    double previous = forcedDecayError(integrator, jacobian, timeDerivative, steps[0]);
    for (size_t k = 1; k < count; k++) {
        double error = forcedDecayError(integrator, jacobian, timeDerivative, steps[k]);
        double slope = log(previous / error) / log(steps[k - 1] / steps[k]);
        TEST_ASSERT_DOUBLE_WITHIN_MESSAGE(0.1 * order, order, slope, message);
        previous = error;
    }
}

static const double ORDER3_STEPS[] = { 0.1, 0.05, 0.025, 0.0125 };

static void assertOrder3(jacobianFn jacobian, timeDerivativeFn timeDerivative, const char* message)
{
    assertOrder(&ROS34PW2, jacobian, timeDerivative, ORDER3_STEPS, ARRAY_LEN(ORDER3_STEPS), 3.0, message);
}

void test_fixedSteps_convergeWithOrder3(void)
{
    assertOrder3(forcedDecayJacobian, forcedDecayTimeDerivative, "exact Jacobian and df/dt");
    assertOrder3(NULL, NULL, "finite differences");
}

void test_fixedSteps_convergeWithOrder3_alsoWithAZeroJacobian(void)
{
    /* A W-method keeps its order with any matrix in place of J */
    assertOrder3(zeroJacobian, forcedDecayTimeDerivative, "J = 0");
}

void test_ros34pw2Fixed_convergesWithOrder3(void)
{
    assertOrder(&ROS34PW2_FIXED, forcedDecayJacobian, forcedDecayTimeDerivative, ORDER3_STEPS,
                ARRAY_LEN(ORDER3_STEPS), 3.0, "fixed: exact Jacobian and df/dt");
    assertOrder(&ROS34PW2_FIXED, NULL, NULL, ORDER3_STEPS, ARRAY_LEN(ORDER3_STEPS), 3.0,
                "fixed: finite differences");
}

void test_linearlyImplicitEuler_convergesWithOrder1(void)
{
    /* Steps where the slopes are close to 1 (measured in a Python model of
       the method: 0.983, 0.992, 0.996; from 0.1 to 0.05 only 0.912) */
    static const double STEPS[] = { 0.02, 0.01, 0.005, 0.0025 };
    assertOrder(&LINEARLY_IMPLICIT_EULER, forcedDecayJacobian, forcedDecayTimeDerivative, STEPS, ARRAY_LEN(STEPS),
                1.0, "linearly implicit Euler: exact Jacobian and df/dt");
    assertOrder(&LINEARLY_IMPLICIT_EULER, NULL, NULL, STEPS, ARRAY_LEN(STEPS), 1.0,
                "linearly implicit Euler: finite differences");
}

void test_linearlyImplicitEuler_isTheOneStageRosenbrockMethod(void)
{
    /* (I - h*J) * k = h*f + h^2*df/dt, x(t + h) = x(t) + k, with J = -1 */
    const double t = 0.3, x = 0.2, h = 0.1;
    instantiate(forcedDecay, forcedDecayJacobian, forcedDecayTimeDerivative, &LINEARLY_IMPLICIT_EULER, h);
    model->time = t;
    model->states[0] = x;
    evaluateDerivatives(model);

    double hTaken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, LINEARLY_IMPLICIT_EULER.step(model, h, &hTaken));

    double f = -x + cos(t);
    double timeDerivative = -sin(t);
    TEST_ASSERT_TRUE(hTaken == h);
    TEST_ASSERT_TRUE(model->time == t + h);
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, x + (h * f + h * h * timeDerivative) / (1.0 + h), model->states[0]);
}

/***************************************************
 * The time derivative
 ***************************************************/

/* Largest error at the communication points 0.01, 0.02, ... 2 against the
   analytic solution, from x(0) = 1 + d0 */
static double protheroRobinsonError(timeDerivativeFn timeDerivative, double relTol, double d0)
{
    instantiate(protheroRobinson, protheroRobinsonJacobian, timeDerivative, &ROS34PW2, 0.1);
    model->relTol = relTol;
    model->states[0] = d0;
    double worst = 0.0;
    for (int k = 1; k <= 200; k++) {
        TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.01 * k));
        worst = fmax(worst, fabs(model->states[0] - protheroRobinsonSolution(0.01 * k, d0)));
    }
    return worst;
}

void test_protheroRobinson_needsTheTimeDerivative(void)
{
    /* Nonlinear in x (PR_C = 1), stiff (PR_K = 1e4) and time-dependent.
     * Measured largest errors at the tolerances 1e-4 and 1e-6: 1.4e-7 and
     * 1.1e-7 with the model's df/dt, the same with finite differences in
     * time, and 6.2e-5 and 1.1e-6 (444 and 10 times more) without df/dt */
    static const double TOLERANCES[] = { 1e-4, 1e-6 };
    for (size_t k = 0; k < ARRAY_LEN(TOLERANCES); k++) {
        double exact = protheroRobinsonError(protheroRobinsonTimeDerivative, TOLERANCES[k], 1.0);
        double differences = protheroRobinsonError(NULL, TOLERANCES[k], 1.0);
        double without = protheroRobinsonError(noTimeDerivative, TOLERANCES[k], 1.0);

        TEST_ASSERT_TRUE(exact < 1e-6);
        TEST_ASSERT_DOUBLE_WITHIN(0.01 * exact, exact, differences);
        TEST_ASSERT_TRUE_MESSAGE(without > 5.0 * exact, "df/dt makes no difference");
    }
}

void test_linearProtheroRobinson_doesNotDependOnTheTimeDerivative(void)
{
    /* PR_C = 0: the term of df/dt cancels in the solution and in the error
     * estimate (see the test of the coefficients), but only up to rounding,
     * which differs per platform (fused multiply-adds, libm). Measured at
     * 1e-6: |without - exact| <= 1e-9 * exact, while weights gamma_i off by
     * 1e-6, so that the term no longer cancels, move the error by 78 % */
    PR_C = 0.0;
    double exact = protheroRobinsonError(protheroRobinsonTimeDerivative, 1e-6, 1.0);
    double without = protheroRobinsonError(noTimeDerivative, 1e-6, 1.0);

    TEST_ASSERT_TRUE(exact < 1e-6);
    TEST_ASSERT_DOUBLE_WITHIN(0.01 * exact, exact, without);
}

void test_quadrature_isControlledToo(void)
{
    /* dx/dt = cos(omega*t) in one communication step over 5 periods: the
     * error estimate is not 0 on a quadrature (as it is for some Rosenbrock
     * methods), so the steps follow the tolerance (measured: 9.0e-9 at
     * 1e-6, 7.0e-11 at 1e-8) */
    static const double TOLERANCES[] = { 1e-6, 1e-8 };
    for (size_t k = 0; k < ARRAY_LEN(TOLERANCES); k++) {
        instantiate(quadrature, zeroJacobian, NULL, &ROS34PW2, 5.0);
        model->relTol = TOLERANCES[k];
        TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 5.0));
        TEST_ASSERT_TRUE(fabs(model->states[0] - sin(OMEGA * 5.0) / OMEGA) < 0.1 * TOLERANCES[k]);
    }
}

/***************************************************
 * Step-size control
 ***************************************************/

void test_stepSizeGuess_isZeroAfterReset_andSetAfterAStep(void)
{
    instantiate(forcedDecay, forcedDecayJacobian, forcedDecayTimeDerivative, &ROS34PW2, 1.0);
    TEST_ASSERT_TRUE(*stepSizeGuess() == 0.0);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));
    TEST_ASSERT_TRUE(*stepSizeGuess() > 0.0);

    resetModel(model);
    TEST_ASSERT_TRUE(*stepSizeGuess() == 0.0);
}

void test_step_evaluatesTheStagesAtTheirTimes(void)
{
    /* f at the start (simulateTo(), here the test), f at t + delta (df/dt by
     * finite differences), then stages 2 to 4 at t + alpha_i*h: 5 evaluations
     * of f for a step that is taken at once. The Jacobian and df/dt take the
     * f at the start as it is (evaluate...WithCurrentDerivatives()) instead
     * of evaluating it twice more */
    instantiate(forcedDecay, forcedDecayJacobian, NULL, &ROS34PW2, 0.1);
    model->relTol = 1e6;
    *stepSizeGuess() = 0.1;
    model->time = 0.3;
    model->states[0] = 0.2;
    evaluateDerivatives(model);

    double hTaken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, ROS34PW2.step(model, 0.1, &hTaken));

    TEST_ASSERT_TRUE(hTaken == 0.1);
    TEST_ASSERT_TRUE(model->time == 0.3 + 0.1);
    TEST_ASSERT_EQUAL_INT(5, evaluations);
    TEST_ASSERT_TRUE(evaluationTimes[0] == 0.3);
    TEST_ASSERT_TRUE(evaluationTimes[1] == 0.3 + timeDifferenceIncrement(0.3));
    for (size_t i = 1; i < S; i++) {
        TEST_ASSERT_TRUE(evaluationTimes[1 + i] == 0.3 + alphaSum(i) * 0.1);
    }
}

void test_step_withATimeDerivative_evaluatesOnlyTheStages(void)
{
    /* With the model's df/dt there is no finite difference in time: f at the
     * start and stages 2 to 4, the 4 evaluations of a 4-stage method */
    instantiate(forcedDecay, forcedDecayJacobian, forcedDecayTimeDerivative, &ROS34PW2, 0.1);
    model->relTol = 1e6;
    *stepSizeGuess() = 0.1;
    model->time = 0.3;
    model->states[0] = 0.2;
    evaluateDerivatives(model);

    double hTaken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, ROS34PW2.step(model, 0.1, &hTaken));

    TEST_ASSERT_TRUE(hTaken == 0.1);
    TEST_ASSERT_EQUAL_INT(4, evaluations);
    TEST_ASSERT_TRUE(evaluationTimes[0] == 0.3);
    for (size_t i = 1; i < S; i++) {
        TEST_ASSERT_TRUE(evaluationTimes[i] == 0.3 + alphaSum(i) * 0.1);
    }
}

void test_ros34pw2_isTheEngineWithItsMethod(void)
{
    instantiate(forcedDecay, forcedDecayJacobian, forcedDecayTimeDerivative, &ROS34PW2, 0.1);
    evaluateDerivatives(model);
    double engineStep = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, rosenbrockStep(model, &ROS34PW2_METHOD, 0.1, &engineStep));
    double engineState = model->states[0];

    resetModel(model);
    evaluateDerivatives(model);
    double hTaken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, ROS34PW2.step(model, 0.1, &hTaken));

    TEST_ASSERT_TRUE(hTaken == engineStep);
    TEST_ASSERT_TRUE(model->states[0] == engineState);
}

void test_fixedStep_equalsAnAdaptiveAttemptTakenWhole_bitForBit(void)
{
    /* The same attempt, without the error estimate */
    instantiate(forcedDecay, forcedDecayJacobian, NULL, &ROS34PW2, 0.1);
    model->relTol = 1e6;
    *stepSizeGuess() = 0.1;
    model->time = 0.3;
    model->states[0] = 0.2;
    evaluateDerivatives(model);
    double hTaken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, ROS34PW2.step(model, 0.1, &hTaken));
    TEST_ASSERT_TRUE(hTaken == 0.1);
    double adaptiveState = model->states[0];
    double adaptiveTime = model->time;

    instantiate(forcedDecay, forcedDecayJacobian, NULL, &ROS34PW2_FIXED, 0.1);
    model->time = 0.3;
    model->states[0] = 0.2;
    evaluateDerivatives(model);
    TEST_ASSERT_EQUAL_INT(SIM_OK, ROS34PW2_FIXED.step(model, 0.1, &hTaken));

    TEST_ASSERT_TRUE(hTaken == 0.1);
    TEST_ASSERT_EQUAL_MEMORY(&adaptiveState, &model->states[0], sizeof(double));
    TEST_ASSERT_TRUE(model->time == adaptiveTime);
}

void test_fixedStep_evaluatesAFixedNumberOfStages(void)
{
    /* ROS34PW2_FIXED: f at the start, df/dt by a finite difference in time,
     * stages 2 to 4 at t + alpha_i*h, the evaluations of the adaptive attempt.
     * Linearly implicit Euler: f at the start and df/dt, or f alone with the
     * model's df/dt */
    instantiate(forcedDecay, forcedDecayJacobian, NULL, &ROS34PW2_FIXED, 0.1);
    model->time = 0.3;
    model->states[0] = 0.2;
    evaluateDerivatives(model);
    double hTaken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, ROS34PW2_FIXED.step(model, 0.1, &hTaken));
    TEST_ASSERT_EQUAL_INT(5, evaluations);
    TEST_ASSERT_TRUE(evaluationTimes[0] == 0.3);
    TEST_ASSERT_TRUE(evaluationTimes[1] == 0.3 + timeDifferenceIncrement(0.3));
    for (size_t i = 1; i < S; i++) {
        TEST_ASSERT_TRUE(evaluationTimes[1 + i] == 0.3 + alphaSum(i) * 0.1);
    }

    instantiate(forcedDecay, forcedDecayJacobian, NULL, &LINEARLY_IMPLICIT_EULER, 0.1);
    evaluations = 0;
    evaluateDerivatives(model);
    TEST_ASSERT_EQUAL_INT(SIM_OK, LINEARLY_IMPLICIT_EULER.step(model, 0.1, &hTaken));
    TEST_ASSERT_EQUAL_INT(2, evaluations);

    instantiate(forcedDecay, forcedDecayJacobian, forcedDecayTimeDerivative, &LINEARLY_IMPLICIT_EULER, 0.1);
    evaluations = 0;
    evaluateDerivatives(model);
    TEST_ASSERT_EQUAL_INT(SIM_OK, LINEARLY_IMPLICIT_EULER.step(model, 0.1, &hTaken));
    TEST_ASSERT_EQUAL_INT(1, evaluations);
}

void test_restoredModelData_repeatTheSameSteps(void)
{
    instantiate(protheroRobinson, protheroRobinsonJacobian, protheroRobinsonTimeDerivative, &ROS34PW2, 0.1);
    model->states[0] = 1.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.37));

    void* snapshot = malloc(modelDataSize(&definition));
    TEST_ASSERT_NOT_NULL(snapshot);
    saveModelData(model, snapshot);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));
    double first = model->states[0];
    double firstGuess = *stepSizeGuess();

    restoreModelData(model, snapshot);
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));
    free(snapshot);

    TEST_ASSERT_TRUE(model->states[0] == first);
    TEST_ASSERT_TRUE(*stepSizeGuess() == firstGuess);
}

void test_singularMatrix_isRepeatedWithASmallerStep(void)
{
    /* J = 1/(0.1*gamma): I/(h*gamma) - J is exactly 0 for h = 0.1, so the
     * attempt is rejected and repeated with 0.2 * h */
    LAMBDA = 1.0 / (0.1 * ROS34PW2_METHOD.gamma[0]);
    instantiate(growth, growthJacobian, NULL, &ROS34PW2, 0.1);
    model->relTol = 1e6;
    *stepSizeGuess() = 0.1;
    model->states[0] = 1.0;
    evaluateDerivatives(model);

    double hTaken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, ROS34PW2.step(model, 0.1, &hTaken));
    TEST_ASSERT_TRUE(hTaken == 0.1 * 0.2);
    TEST_ASSERT_TRUE(model->time == 0.1 * 0.2);
}

void test_stepShortenedByHMax_keepsTheLargerEarlierGuess(void)
{
    /* hMax cuts the step to 0.001 (the end of an interval, an event); with a
       tolerance far above the error it would grow by more than the factor 5,
       so the guess of the steps before stands, instead of 5 * 0.001 */
    instantiate(forcedDecay, forcedDecayJacobian, forcedDecayTimeDerivative, &ROS34PW2, 1.0);
    model->relTol = 1e6;
    *stepSizeGuess() = 1.0;
    evaluateDerivatives(model);

    double hTaken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, ROS34PW2.step(model, 0.001, &hTaken));
    TEST_ASSERT_TRUE(hTaken == 0.001);
    TEST_ASSERT_TRUE(*stepSizeGuess() == 1.0);
}

/***************************************************
 * Failures and refusals
 ***************************************************/

static void assertDiscarded(const char* reason)
{
    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 0.1));
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(model->message, reason), model->message);
    TEST_ASSERT_TRUE(model->time == 0.0);
}

void test_derivativeThatIsNotFiniteAtTheStart_isDiscardedAtOnce(void)
{
    instantiate(forcedDecay, forcedDecayJacobian, forcedDecayTimeDerivative, &ROS34PW2, 0.1);
    model->states[0] = NAN;
    assertDiscarded("where the step starts");
}

void test_jacobianThatIsNotFinite_isDiscardedAtOnce(void)
{
    instantiate(forcedDecay, nanJacobian, forcedDecayTimeDerivative, &ROS34PW2, 0.1);
    assertDiscarded("The Jacobian of the state equation is not finite");
}

void test_timeDerivativeThatIsNotFinite_isDiscardedAtOnce(void)
{
    instantiate(forcedDecay, forcedDecayJacobian, nanTimeDerivative, &ROS34PW2, 0.1);
    assertDiscarded("The time derivative");
}

void test_discardedStage_isARejectionWithTheSmallestFactor(void)
{
    /* The attempt of 0.1 fails at its second stage (call 6 of M, see
       instantiateWithMassMatrix()): it is repeated with 0.2 * 0.1, the
       smallest factor, as one whose error is not finite. The repetition is
       the step a fresh start with that guess takes, bit for bit */
    instantiateWithMassMatrix();
    model->relTol = 1e-3;
    *stepSizeGuess() = 0.1 * 0.2;
    evaluateDerivatives(model);
    double takenDirectly = 0.0;
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, ROS34PW2.step(model, 1.0, &takenDirectly), model->message);
    TEST_ASSERT_TRUE(takenDirectly == 0.1 * 0.2);
    double direct = model->states[0];

    instantiateWithMassMatrix();
    model->relTol = 1e-3;
    *stepSizeGuess() = 0.1;
    massMatrixCalls = 0;
    discardAtCall = 6;
    evaluateDerivatives(model);
    double taken = 0.0;
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, ROS34PW2.step(model, 1.0, &taken), model->message);

    TEST_ASSERT_TRUE(taken == 0.1 * 0.2);
    TEST_ASSERT_EQUAL_MEMORY(&direct, &model->states[0], sizeof(double));
    TEST_ASSERT_TRUE(model->time == taken);
    TEST_ASSERT_TRUE(*stepSizeGuess() <= taken);   /* no growth right after a repetition */
    TEST_ASSERT_EQUAL_STRING("", model->message);  /* the rescued stage leaves no message */
}

void test_stageDiscardedFromAPointOn_endsInStepSizeUnderflow_namingTheStage(void)
{
    /* From x(0) = 2 the forced decay falls, x(t) = (cos t + sin t)/2 +
       1.5 exp(-t), through x = 1.5 at t = 0.63. A step that gets close
       has a stage below 1.5, so no step gets past it: the steps shrink until
       they are below what the time resolves */
    instantiateWithMassMatrix();
    void* before = malloc(modelDataSize(model->def));
    void* after = malloc(modelDataSize(model->def));
    model->states[0] = 2.0;
    discardBelow = 1.5;
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 1.0));
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(model->message, "step size fell below"), model->message);
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(model->message, "a stage of the step cannot be evaluated"), model->message);
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(model->message, "mass matrix is singular or not finite"), model->message);

    saveModelData(model, after);
    TEST_ASSERT_EQUAL_MEMORY(before, after, modelDataSize(model->def));

    free(before);
    free(after);
}

void test_stageError_isPassedOnAtOnce(void)
{
    /* SIM_ERROR is no numerical failure: no repetition (evaluation 4, the
       second stage, is the last one) */
    instantiateWithMassMatrix();
    *stepSizeGuess() = 0.1;
    evaluateDerivatives(model);
    errorAtCall = 4;
    double taken = -1.0;

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, ROS34PW2.step(model, 1.0, &taken));
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(model->message, "no memory for the mass matrix"), model->message);
    TEST_ASSERT_EQUAL_INT(4, evaluations);
}

static void assertRefused(const rosenbrockMethod* method, const char* reason)
{
    model->time = 0.25;
    model->states[0] = 1.5;
    evaluateDerivatives(model);
    model->message[0] = '\0';

    double hTaken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_ERROR, rosenbrockStep(model, method, 0.1, &hTaken));
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(model->message, reason), model->message);
    TEST_ASSERT_TRUE(model->time == 0.25);
    TEST_ASSERT_TRUE(model->states[0] == 1.5);
}

void test_methodThatIsMissingOrIncomplete_isRefused(void)
{
    rosenbrockMethod noWeights = ROS34PW2_METHOD;
    noWeights.b = NULL;
    rosenbrockMethod tooManyStages = ROS34PW2_METHOD;
    tooManyStages.stages = ROSENBROCK_MAX_STAGES + 1;
    rosenbrockMethod noEmbedded = ROS34PW2_METHOD;
    noEmbedded.bHat = NULL;

    instantiate(forcedDecay, forcedDecayJacobian, NULL, &ROOMY, 0.1);
    assertRefused(NULL, "missing or incomplete");
    assertRefused(&noWeights, "missing or incomplete");
    assertRefused(&tooManyStages, "more than the 8");
    assertRefused(&noEmbedded, "no embedded method");
}

void test_methodThatIsNotLinearlyImplicit_isRefused(void)
{
    static const double HALF[] = { 0.5 };
    static const double ONE[] = { 1.0 };
    static const double ZEROS[] = { 0.0, 0.0, 0.0, 0.0 };
    static const double UPPER_GAMMA[] = { 0.5, 0.1, 0.0, 0.5 };
    static const double TWO_GAMMAS[] = { 0.5, 0.0, 0.0, 0.6 };
    static const double WEIGHTS[] = { 0.5, 0.5 };
    const rosenbrockMethod diagonalAlpha = { .stages = 1, .alpha = HALF, .gamma = HALF, .b = ONE, .bHat = ONE,
                                             .embeddedOrder = 1 };
    const rosenbrockMethod upperGamma = { .stages = 2, .alpha = ZEROS, .gamma = UPPER_GAMMA, .b = WEIGHTS,
                                          .bHat = WEIGHTS, .embeddedOrder = 1 };
    const rosenbrockMethod twoGammas = { .stages = 2, .alpha = ZEROS, .gamma = TWO_GAMMAS, .b = WEIGHTS,
                                         .bHat = WEIGHTS, .embeddedOrder = 1 };
    const rosenbrockMethod zeroGamma = { .stages = 1, .alpha = ZEROS, .gamma = ZEROS, .b = ONE, .bHat = ONE,
                                         .embeddedOrder = 1 };

    instantiate(forcedDecay, forcedDecayJacobian, NULL, &ROOMY, 0.1);
    assertRefused(&diagonalAlpha, "alpha_ij in row 1, column 1");
    assertRefused(&upperGamma, "gamma_ij in row 1, column 2");
    assertRefused(&twoGammas, "the same gamma_ii");
    assertRefused(&zeroGamma, "greater than 0");
}

void test_instanceWithoutTheMemory_isRefused(void)
{
    instantiate(forcedDecay, forcedDecayJacobian, NULL, &TOO_LITTLE_SCRATCH, 0.1);
    assertRefused(&ROS34PW2_METHOD, "ROSENBROCK_SCRATCH_VECTORS(4)");

    instantiate(forcedDecay, forcedDecayJacobian, NULL, &WITHOUT_STATE, 0.1);
    assertRefused(&ROS34PW2_METHOD, "sizeof(embeddedRungeKuttaState)");

    instantiate(forcedDecay, forcedDecayJacobian, NULL, &WITHOUT_JACOBIAN, 0.1);
    TEST_ASSERT_NULL(model->jacobian);
    assertRefused(&ROS34PW2_METHOD, ".needsJacobian = true");
}

void test_integratorMarkedFirstSameAsLast_isRefused(void)
{
    instantiate(forcedDecay, forcedDecayJacobian, NULL, &MARKED_FIRST_SAME_AS_LAST, 0.1);
    assertRefused(&ROS34PW2_METHOD, "firstSameAsLast");
}

void test_fixedStep_singularMatrix_isDiscarded(void)
{
    /* Linearly implicit Euler, gamma = 1: with J = 1/h the matrix I/h - J is
     * exactly 0, and a fixed step has no shorter step to try */
    LAMBDA = 1.0 / 0.1;
    instantiate(growth, growthJacobian, NULL, &LINEARLY_IMPLICIT_EULER, 0.1);
    model->states[0] = 1.0;
    assertDiscarded("singular");
}

void test_fixedStep_jacobianThatIsNotFinite_isDiscarded(void)
{
    instantiate(forcedDecay, nanJacobian, forcedDecayTimeDerivative, &ROS34PW2_FIXED, 0.1);
    assertDiscarded("The Jacobian of the state equation is not finite");
}

static void assertFixedRefused(const rosenbrockMethod* method, const char* reason)
{
    model->time = 0.25;
    model->states[0] = 1.5;
    evaluateDerivatives(model);
    model->message[0] = '\0';

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, rosenbrockFixedStep(model, method, 0.1));
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(model->message, reason), model->message);
    TEST_ASSERT_TRUE(model->time == 0.25);
    TEST_ASSERT_TRUE(model->states[0] == 1.5);
}

void test_fixedStep_needsNoEmbeddedMethodAndNoState_butItsWorkMemory(void)
{
    /* The linearly implicit Euler method has no embedded weights, and the
     * fixed descriptors keep no integrator state: they take their steps */
    TEST_ASSERT_NULL(LINEARLY_IMPLICIT_EULER_METHOD.bHat);
    TEST_ASSERT_EQUAL_size_t(0, LINEARLY_IMPLICIT_EULER.sizeOfState);
    TEST_ASSERT_EQUAL_size_t(0, ROS34PW2_FIXED.sizeOfState);
    instantiate(forcedDecay, forcedDecayJacobian, NULL, &LINEARLY_IMPLICIT_EULER, 0.1);
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));

    instantiate(forcedDecay, forcedDecayJacobian, NULL, &FIXED_TOO_LITTLE_SCRATCH, 0.1);
    assertFixedRefused(&ROS34PW2_METHOD, "ROSENBROCK_SCRATCH_VECTORS(4)");

    instantiate(forcedDecay, forcedDecayJacobian, NULL, &FIXED_WITHOUT_JACOBIAN, 0.1);
    TEST_ASSERT_NULL(model->jacobian);
    assertFixedRefused(&ROS34PW2_METHOD, ".needsJacobian = true");
}

void test_modelWithoutStates_onlyAdvancesTheTime(void)
{
    instantiate(noOutputs, NULL, NULL, &ROS34PW2, 0.01);
    definition.variables = NULL;
    definition.numberOfVariables = 0;
    definition.numberOfStates = 0;
    freeModel(model);
    model = newModel(&definition);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.05));
    TEST_ASSERT_TRUE(model->time == 0.05);
}

/***************************************************
 * Test Runner
 ***************************************************/

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_coefficients_haveOrder3_andTheEmbeddedOrder2);
    RUN_TEST(test_coefficients_areLStable_andStifflyAccurate);
    RUN_TEST(test_coefficients_makeTheSolutionOfALinearModelIndependentOfTheTimeDerivative);

    RUN_TEST(test_fixedSteps_convergeWithOrder3);
    RUN_TEST(test_fixedSteps_convergeWithOrder3_alsoWithAZeroJacobian);
    RUN_TEST(test_ros34pw2Fixed_convergesWithOrder3);
    RUN_TEST(test_linearlyImplicitEuler_convergesWithOrder1);
    RUN_TEST(test_linearlyImplicitEuler_isTheOneStageRosenbrockMethod);

    RUN_TEST(test_protheroRobinson_needsTheTimeDerivative);
    RUN_TEST(test_linearProtheroRobinson_doesNotDependOnTheTimeDerivative);
    RUN_TEST(test_quadrature_isControlledToo);

    RUN_TEST(test_stepSizeGuess_isZeroAfterReset_andSetAfterAStep);
    RUN_TEST(test_step_evaluatesTheStagesAtTheirTimes);
    RUN_TEST(test_step_withATimeDerivative_evaluatesOnlyTheStages);
    RUN_TEST(test_ros34pw2_isTheEngineWithItsMethod);
    RUN_TEST(test_fixedStep_equalsAnAdaptiveAttemptTakenWhole_bitForBit);
    RUN_TEST(test_fixedStep_evaluatesAFixedNumberOfStages);
    RUN_TEST(test_restoredModelData_repeatTheSameSteps);
    RUN_TEST(test_singularMatrix_isRepeatedWithASmallerStep);
    RUN_TEST(test_stepShortenedByHMax_keepsTheLargerEarlierGuess);

    RUN_TEST(test_derivativeThatIsNotFiniteAtTheStart_isDiscardedAtOnce);
    RUN_TEST(test_jacobianThatIsNotFinite_isDiscardedAtOnce);
    RUN_TEST(test_timeDerivativeThatIsNotFinite_isDiscardedAtOnce);
    RUN_TEST(test_discardedStage_isARejectionWithTheSmallestFactor);
    RUN_TEST(test_stageDiscardedFromAPointOn_endsInStepSizeUnderflow_namingTheStage);
    RUN_TEST(test_stageError_isPassedOnAtOnce);
    RUN_TEST(test_methodThatIsMissingOrIncomplete_isRefused);
    RUN_TEST(test_methodThatIsNotLinearlyImplicit_isRefused);
    RUN_TEST(test_instanceWithoutTheMemory_isRefused);
    RUN_TEST(test_integratorMarkedFirstSameAsLast_isRefused);
    RUN_TEST(test_fixedStep_singularMatrix_isDiscarded);
    RUN_TEST(test_fixedStep_jacobianThatIsNotFinite_isDiscarded);
    RUN_TEST(test_fixedStep_needsNoEmbeddedMethodAndNoState_butItsWorkMemory);
    RUN_TEST(test_modelWithoutStates_onlyAdvancesTheTime);

    return UNITY_END();
}
