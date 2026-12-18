/**
 * Tests of embeddedRungeKuttaStep() (src/integrator.c), the step-size
 * control of embedded Runge-Kutta methods, and of DORMAND_PRINCE_5 through
 * simulateTo(), the path of fmi2DoStep.
 *
 * The test model is a local copy of the forced_pt1 equation, which has an
 * analytic solution:
 *
 *     tau * dx/dt = -x + a*sin(omega*t),  x(0) = 0
 *     x(t) = a / (1 + (omega*tau)^2) * [sin(omega*t) - omega*tau*cos(omega*t) + omega*tau*exp(-t/tau)]
 *
 * The forced_pt1 FMU itself is integrated with RUNGE_KUTTA_4; the integrator
 * is fixed per FMU at build time, so the adaptive method is checked here on
 * its equation. maxStepSize is 5, so the step size is chosen
 * by the error estimate and not capped.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"
#include "evaluate.h"
#include "simulation.h"

#define TAU   0.5
#define A     1.0
#define OMEGA 6.283185307179586

static double exactSolution(double t)
{
    double wt = OMEGA * TAU;
    return A / (1.0 + wt * wt) * (sin(OMEGA * t) - wt * cos(OMEGA * t) + wt * exp(-t / TAU));
}

/* What the state equation records, and where it fails */
static int evaluations;
static double failFrom;  /* f is NaN for t >= failFrom (INFINITY: never) */

static void forcedPt1(modelInstance* m)
{
    evaluations++;
    m->stateDerivatives[0] = (m->time >= failFrom) ? NAN : (-m->states[0] + A * sin(OMEGA * m->time)) / TAU;
}

static void noOutputs(modelInstance* m)
{
    (void)m;
}

/* The variant with a mass matrix, for evaluations that fail with a status
   (a model without algebraic variables or mass matrix cannot fail that way).
   M = 1 leaves f as it is, bit for bit. M is NaN at the evaluation
   discardAtCall (counted from 1 with massMatrixCalls) and for
   t >= discardFrom: solveMassMatrix() discards it at finite states, so the
   evaluation returns SIM_DISCARD, as for algebraic equations without a
   solution. At the evaluation errorAtCall (counted with evaluations) the
   state equation takes the work memory of M away, so the evaluation returns
   SIM_ERROR; tearDown() gives it back */
static int massMatrixCalls;
static int discardAtCall;   /* 0: never */
static double discardFrom;  /* INFINITY: never */
static int errorAtCall;     /* 0: never */
static size_t* takenPivots;

static void forcedPt1WithMassMatrix(modelInstance* m)
{
    forcedPt1(m);
    if (evaluations == errorAtCall) {
        takenPivots = m->massMatrixPivots;
        m->massMatrixPivots = NULL;
    }
}

static void unitMassMatrix(modelInstance* m)
{
    massMatrixCalls++;
    m->massMatrix[0] = (massMatrixCalls == discardAtCall || m->time >= discardFrom) ? NAN : 1.0;
}

/* Heun-Euler 2(1): the smallest embedded method, not first same as last
   (its last row of a is not b), and the example of
   docs/csfmu_gettingStarted.md. A test fixture, not a built-in method, as
   the methods of test_rungeKutta.c */
static const double HEUN_EULER_A[]     = { 0.0, 0.0, 1.0, 0.0 };
static const double HEUN_EULER_B[]     = { 0.5, 0.5 };
static const double HEUN_EULER_B_HAT[] = { 1.0, 0.0 };
static const double HEUN_EULER_C[]     = { 0.0, 1.0 };

static const butcherTableau HEUN_EULER_TABLEAU = {
    .stages        = 2,
    .a             = HEUN_EULER_A,
    .b             = HEUN_EULER_B,
    .c             = HEUN_EULER_C,
    .bHat          = HEUN_EULER_B_HAT,
    .embeddedOrder = 1,
};

static simStatus heunEulerStep(modelInstance* model, double hMax, double* hTaken)
{
    return embeddedRungeKuttaStep(model, &HEUN_EULER_TABLEAU, hMax, hTaken);
}

static const integratorDef HEUN_EULER = {
    .name           = "Heun-Euler 2(1)",
    .step           = heunEulerStep,
    .scratchVectors = EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(2),
    .order          = 2,
    .adaptive       = true,
    .sizeOfState    = sizeof(embeddedRungeKuttaState),
};

/* Enough work memory and state for any tableau of this test, not first same
   as last, so that the refusals of the engine are reached */
static const integratorDef PLAIN_ADAPTIVE = {
    .name           = "plain adaptive",
    .step           = heunEulerStep,
    .scratchVectors = EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(7),
    .order          = 2,
    .adaptive       = true,
    .sizeOfState    = sizeof(embeddedRungeKuttaState),
};

/* Dormand-Prince without room for its step-size guess */
static const integratorDef WITHOUT_STATE = {
    .name           = "Dormand-Prince without state",
    .step           = heunEulerStep,
    .scratchVectors = EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(7),
    .order          = 5,
    .adaptive       = true,
};

static const modelVariable VARIABLES[] = {
    { .name = "x", .type = VAR_REAL, .role = VAR_STATE, .offset = 0, .size = sizeof(double) },
};

static const modelDefinition FORCED_PT1 = {
    .name                = "forced_pt1_copy",
    .variables           = VARIABLES,
    .numberOfVariables   = ARRAY_LEN(VARIABLES),
    .numberOfStates      = 1,
    .getStateDerivatives = forcedPt1,
    .getOutputs          = noOutputs,
    .integrator          = &DORMAND_PRINCE_5,
    .maxStepSize         = 5.0,
};

static modelInstance* model;

void setUp(void)
{
    evaluations = 0;
    failFrom = INFINITY;
    massMatrixCalls = 0;
    discardAtCall = 0;
    discardFrom = INFINITY;
    errorAtCall = 0;
    takenPivots = NULL;
    model = newModel(&FORCED_PT1);
}

void tearDown(void)
{
    if (takenPivots) {
        model->massMatrixPivots = takenPivots;
    }
    freeModel(model);
}

/* The model of this test with another integrator (static: the model keeps a
   pointer to it until tearDown()) */
static void useIntegrator(const integratorDef* integrator)
{
    static modelDefinition definition;
    definition = FORCED_PT1;
    definition.integrator = integrator;
    freeModel(model);
    model = newModel(&definition);
}

/* A fresh model of the variant with a mass matrix, with DORMAND_PRINCE_5 */
static void useMassMatrix(void)
{
    static modelDefinition definition;
    definition = FORCED_PT1;
    definition.name = "forced_pt1_copy_with_mass_matrix";
    definition.getStateDerivatives = forcedPt1WithMassMatrix;
    definition.getMassMatrix = unitMassMatrix;
    freeModel(model);
    model = newModel(&definition);
}

static double stepSizeGuess(const modelInstance* m)
{
    return ((const embeddedRungeKuttaState*)m->integratorState)->stepSizeGuess;
}

/* Largest error at the communication points 1, 2, ..., 5 of a fresh model */
static double largestError(const integratorDef* integrator, double relTol)
{
    useIntegrator(integrator);
    model->relTol = relTol;
    double largest = 0.0;
    for (int k = 1; k <= 5; k++) {
        TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, simulateTo(model, (double)k), model->message);
        largest = fmax(largest, fabs(model->states[0] - exactSolution((double)k)));
    }
    return largest;
}

/***************************************************
 * Accuracy
 ***************************************************/

void test_forcedPt1_errorStaysBelow100TimesTheTolerance(void)
{
    const double tolerances[] = { 1e-3, 1e-4, 1e-6, 1e-8, 1e-10 };
    double previous = INFINITY;
    for (size_t k = 0; k < ARRAY_LEN(tolerances); k++) {
        double error = largestError(&DORMAND_PRINCE_5, tolerances[k]);
        char message[128];
        snprintf(message, sizeof(message), "relTol %g: error %.3g", tolerances[k], error);
        TEST_MESSAGE(message);
        TEST_ASSERT_TRUE_MESSAGE(error < 100.0 * tolerances[k], message);
        TEST_ASSERT_TRUE_MESSAGE(error < previous, message);  /* a tighter tolerance is more accurate */
        previous = error;
    }
}

void test_methodThatIsNotFirstSameAsLast_isControlledToo(void)
{
    /* Heun-Euler 2(1) works through the same engine, and also gets more
       accurate with the tolerance */
    double loose = largestError(&HEUN_EULER, 1e-3);
    double tight = largestError(&HEUN_EULER, 1e-6);

    char message[128];
    snprintf(message, sizeof(message), "Heun-Euler: error %.3g at 1e-3, %.3g at 1e-6", loose, tight);
    TEST_MESSAGE(message);
    TEST_ASSERT_TRUE_MESSAGE(tight < loose / 100.0, message);
}

void test_toleranceBelowWhatAStepCanReach_stillCompletes(void)
{
    /* used as 100 * DBL_EPSILON, so the steps do not shrink to nothing */
    model->relTol = 1e-20;
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, simulateTo(model, 1.0), model->message);
    TEST_ASSERT_DOUBLE_WITHIN(1e-12, exactSolution(1.0), model->states[0]);
}

/***************************************************
 * The step size and its guess
 ***************************************************/

void test_stepSizeGuess_isZeroAfterReset_andSetAfterAStep(void)
{
    TEST_ASSERT_EQUAL_DOUBLE(0.0, stepSizeGuess(model));

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));
    TEST_ASSERT_TRUE(stepSizeGuess(model) > 0.0);

    resetModel(model);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, stepSizeGuess(model));
}

void test_firstStep_estimatesItsSizeWithOneMoreEvaluation(void)
{
    /* without a guess: one evaluation for the starting step size, then 6 per
       attempt (the first stage comes from the caller) */
    evaluateDerivatives(model);
    evaluations = 0;
    double taken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, DORMAND_PRINCE_5.step(model, 1.0, &taken));
    TEST_ASSERT_EQUAL_INT(1, evaluations % 6);

    /* with a guess: 6 per attempt */
    evaluateDerivatives(model);
    evaluations = 0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, DORMAND_PRINCE_5.step(model, 1.0, &taken));
    TEST_ASSERT_EQUAL_INT(0, evaluations % 6);
}

void test_rejectedAttempt_isRepeatedWithASmallerStep(void)
{
    model->relTol = 1e-10;
    ((embeddedRungeKuttaState*)model->integratorState)->stepSizeGuess = 1.0;  /* far too long */
    evaluateDerivatives(model);
    evaluations = 0;

    double taken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, DORMAND_PRINCE_5.step(model, 1.0, &taken));

    TEST_ASSERT_TRUE(taken < 1.0);
    TEST_ASSERT_TRUE(evaluations >= 12);  /* at least two attempts */
    TEST_ASSERT_EQUAL_INT(0, evaluations % 6);
    /* the time is where the taken step ends, not where an attempt did */
    TEST_ASSERT_TRUE(model->time == 0.0 + taken);
    /* right after a repetition the step does not grow */
    TEST_ASSERT_TRUE(stepSizeGuess(model) <= taken);
}

void test_step_isNeverLongerThanOffered(void)
{
    ((embeddedRungeKuttaState*)model->integratorState)->stepSizeGuess = 1.0;
    evaluateDerivatives(model);

    double taken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, DORMAND_PRINCE_5.step(model, 0.01, &taken));
    TEST_ASSERT_TRUE(taken == 0.01);
}

void test_guessWithinOnePercentOfTheOfferedStep_takesAllOfIt(void)
{
    /* no step of a millionth of the offered one is left before the end */
    ((embeddedRungeKuttaState*)model->integratorState)->stepSizeGuess = 0.0099999;
    evaluateDerivatives(model);

    double taken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, DORMAND_PRINCE_5.step(model, 0.01, &taken));
    TEST_ASSERT_TRUE(taken == 0.01);
}

void test_stepShortenedByHMax_keepsTheLargerEarlierGuess(void)
{
    /* hMax cuts the step to 0.001 (the end of an interval, an event); its
       error would let it grow by more than the factor 5 (measured: about 50),
       so the guess of the steps before stands, instead of 5 * 0.001 */
    ((embeddedRungeKuttaState*)model->integratorState)->stepSizeGuess = 1.0;
    evaluateDerivatives(model);

    double taken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, DORMAND_PRINCE_5.step(model, 0.001, &taken));
    TEST_ASSERT_TRUE(taken == 0.001);
    TEST_ASSERT_TRUE(stepSizeGuess(model) == 1.0);
}

void test_stepShortenedByHMax_whoseErrorLimitsTheGrowth_setsTheGuessFromTheError(void)
{
    /* At relTol 1e-8 the error of a step of 0.01 lets it grow by about 2
       (measured: guess 0.0200; the steps the error chooses there are about
       0.021): the error tells the step it allows, so the earlier guess of 1
       does not stand */
    model->relTol = 1e-8;
    ((embeddedRungeKuttaState*)model->integratorState)->stepSizeGuess = 1.0;
    evaluateDerivatives(model);

    double taken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, DORMAND_PRINCE_5.step(model, 0.01, &taken));
    TEST_ASSERT_TRUE(taken == 0.01);
    TEST_ASSERT_TRUE(stepSizeGuess(model) > taken);
    TEST_ASSERT_TRUE(stepSizeGuess(model) < 5.0 * taken);
}

void test_lastStage_isTheDerivativeAtTheNewState(void)
{
    /* first same as last: f at t + h and the new states, bit for bit */
    evaluateDerivatives(model);
    double taken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, DORMAND_PRINCE_5.step(model, 1.0, &taken));
    double lastStage = model->stateDerivatives[0];

    evaluateDerivatives(model);
    TEST_ASSERT_EQUAL_MEMORY(&model->stateDerivatives[0], &lastStage, sizeof(double));
}

void test_restoredModelData_repeatTheSameSteps(void)
{
    void* snapshot = malloc(modelDataSize(model->def));
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));
    saveModelData(model, snapshot);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 3.0));
    double first = model->states[0];

    restoreModelData(model, snapshot);
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 3.0));
    TEST_ASSERT_EQUAL_MEMORY(&first, &model->states[0], sizeof(double));

    /* the guess makes the difference: without it the steps are others */
    restoreModelData(model, snapshot);
    ((embeddedRungeKuttaState*)model->integratorState)->stepSizeGuess = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 3.0));
    TEST_ASSERT_FALSE(first == model->states[0]);

    free(snapshot);
}

/***************************************************
 * Numerical failure
 ***************************************************/

void test_equationUndefinedFromAPointOn_isDiscardedByStepSizeUnderflow(void)
{
    /* the steps approach t = 0.55 until they are below what the time resolves */
    void* before = malloc(modelDataSize(model->def));
    void* after = malloc(modelDataSize(model->def));
    failFrom = 0.55;
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 1.0));
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(model->message, "step size fell below"), model->message);
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(model->message, "not finite"), model->message);

    /* rolled back to the start, bit for bit, the step-size guess included */
    saveModelData(model, after);
    TEST_ASSERT_EQUAL_MEMORY(before, after, modelDataSize(model->def));

    free(before);
    free(after);
}

void test_derivativeThatIsNotFiniteAtTheStart_isDiscardedAtOnce(void)
{
    failFrom = 0.0;

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 1.0));
    TEST_ASSERT_EQUAL_STRING("The derivative of state 'x' is not finite at t = 0, where the step starts.",
                             model->message);
    TEST_ASSERT_EQUAL_INT(1, evaluations);  /* only the one simulateTo() did */
}

void test_shortStepOfTheCaller_isTakenAsItIs(void)
{
    /* 1e-9 at t = 1e6 is below 1e-14 * |t|, but the caller asks for it: no underflow */
    model->time = 1.0e6;
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, simulateTo(model, 1.0e6 + 1.0e-9), model->message);
    TEST_ASSERT_TRUE(model->time == 1.0e6 + 1.0e-9);
}

/***************************************************
 * Stages that cannot be evaluated
 ***************************************************/

void test_discardedStage_isARejectionWithTheSmallestFactor(void)
{
    /* The attempt of 0.1 fails at its second stage (evaluation 2, after f at
       the start): it is repeated with 0.2 * 0.1, the smallest factor, as one
       whose error is not finite. The repetition is the step a fresh start
       with that guess takes, bit for bit */
    useMassMatrix();
    model->relTol = 1e-3;
    ((embeddedRungeKuttaState*)model->integratorState)->stepSizeGuess = 0.1 * 0.2;
    evaluateDerivatives(model);
    double takenDirectly = 0.0;
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, DORMAND_PRINCE_5.step(model, 1.0, &takenDirectly), model->message);
    TEST_ASSERT_TRUE(takenDirectly == 0.1 * 0.2);
    double direct = model->states[0];

    useMassMatrix();
    model->relTol = 1e-3;
    ((embeddedRungeKuttaState*)model->integratorState)->stepSizeGuess = 0.1;
    massMatrixCalls = 0;
    discardAtCall = 2;
    evaluateDerivatives(model);
    double taken = 0.0;
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, DORMAND_PRINCE_5.step(model, 1.0, &taken), model->message);

    TEST_ASSERT_TRUE(taken == 0.1 * 0.2);
    TEST_ASSERT_EQUAL_MEMORY(&direct, &model->states[0], sizeof(double));
    TEST_ASSERT_TRUE(model->time == taken);
    TEST_ASSERT_TRUE(stepSizeGuess(model) <= taken);  /* no growth right after a repetition */
    TEST_ASSERT_EQUAL_STRING("", model->message);     /* the rescued stage leaves no message */
}

void test_discardedTrialOfTheStartingStepSize_startsWithTheFirstGuess(void)
{
    /* Without a guess, evaluation 2 is the trial of Hairer's starting step
       size. Discarded, it gives no estimate, and the step starts with the
       first guess h0: 1e-6, since x(0) = 0 (with the estimate it would be
       100 * h0) */
    useMassMatrix();
    discardAtCall = 2;
    evaluateDerivatives(model);
    double taken = 0.0;
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, DORMAND_PRINCE_5.step(model, 1.0, &taken), model->message);

    TEST_ASSERT_TRUE(taken == 1e-6);
    TEST_ASSERT_EQUAL_STRING("", model->message);
}

void test_stageDiscardedFromAPointOn_endsInStepSizeUnderflow_namingTheStage(void)
{
    /* as test_equationUndefinedFromAPointOn_isDiscardedByStepSizeUnderflow,
       with a stage that is discarded instead of NaN: the message says why */
    useMassMatrix();
    void* before = malloc(modelDataSize(model->def));
    void* after = malloc(modelDataSize(model->def));
    discardFrom = 0.55;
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
    /* SIM_ERROR is no numerical failure: no repetition (evaluation 2 is the
       last one) */
    useMassMatrix();
    ((embeddedRungeKuttaState*)model->integratorState)->stepSizeGuess = 0.1;
    evaluateDerivatives(model);
    errorAtCall = 2;
    double taken = -1.0;

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, DORMAND_PRINCE_5.step(model, 1.0, &taken));
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(model->message, "no memory for the mass matrix"), model->message);
    TEST_ASSERT_EQUAL_INT(2, evaluations);
}

/***************************************************
 * Refused steps: SIM_ERROR, nothing changed
 ***************************************************/

static void assertRefused(const butcherTableau* tableau, const char* reason)
{
    model->time = 0.25;
    model->states[0] = 1.5;
    evaluateDerivatives(model);
    double taken = -1.0;

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, embeddedRungeKuttaStep(model, tableau, 0.1, &taken));
    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(model->message, reason), model->message);
    TEST_ASSERT_EQUAL_DOUBLE(0.25, model->time);
    TEST_ASSERT_EQUAL_DOUBLE(1.5, model->states[0]);
    TEST_ASSERT_EQUAL_DOUBLE(-1.0, taken);
}

void test_tableauWithoutEmbeddedWeights_isRefused(void)
{
    useIntegrator(&PLAIN_ADAPTIVE);
    assertRefused(&RUNGE_KUTTA_4_TABLEAU, "no embedded method");
}

void test_instanceWithoutRoomForTheGuess_isRefused(void)
{
    useIntegrator(&WITHOUT_STATE);
    assertRefused(&DORMAND_PRINCE_5_TABLEAU, "sizeof(embeddedRungeKuttaState)");
}

void test_tableauThatIsNotExplicit_isRefused(void)
{
    /* the checks of explicitRungeKuttaStep() apply too */
    static const double ONE[] = { 1.0 };
    static const butcherTableau IMPLICIT_TABLEAU = {  /* backward Euler with embedded weights */
        .stages = 1, .a = ONE, .b = ONE, .c = ONE, .bHat = ONE, .embeddedOrder = 1,
    };
    useIntegrator(&PLAIN_ADAPTIVE);
    assertRefused(&IMPLICIT_TABLEAU, "not explicit");
}

void test_tableauOfOneStage_isRefused(void)
{
    /* explicit Euler with embedded weights: with one stage both weights are
       1, so the error estimate would always be 0. Its descriptor asks for
       the work memory of one stage, which is none: the step needs two
       vectors (the states at the start and the first stage) */
    static const double ZERO[] = { 0.0 };
    static const double ONE[] = { 1.0 };
    static const butcherTableau EULER_WITH_EMBEDDED_WEIGHTS = {
        .stages = 1, .a = ZERO, .b = ONE, .c = ZERO, .bHat = ONE, .embeddedOrder = 1,
    };
    static const integratorDef ONE_STAGE = {
        .name           = "one stage",
        .step           = heunEulerStep,
        .scratchVectors = EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(1),
        .order          = 1,
        .adaptive       = true,
        .sizeOfState    = sizeof(embeddedRungeKuttaState),
    };
    useIntegrator(&ONE_STAGE);
    assertRefused(&EULER_WITH_EMBEDDED_WEIGHTS, "at least 2 stages");
}

void test_modelWithoutStates_onlyAdvancesTheTime(void)
{
    static const modelDefinition NO_STATES = {
        .numberOfStates = 0, .getOutputs = noOutputs, .integrator = &DORMAND_PRINCE_5, .maxStepSize = 1.0,
    };
    freeModel(model);
    model = newModel(&NO_STATES);
    model->time = 1.0;

    double taken = 0.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, DORMAND_PRINCE_5.step(model, 0.25, &taken));
    TEST_ASSERT_EQUAL_DOUBLE(0.25, taken);
    TEST_ASSERT_EQUAL_DOUBLE(1.25, model->time);
}

int main(void)
{
    UNITY_BEGIN();

    // Accuracy
    RUN_TEST(test_forcedPt1_errorStaysBelow100TimesTheTolerance);
    RUN_TEST(test_methodThatIsNotFirstSameAsLast_isControlledToo);
    RUN_TEST(test_toleranceBelowWhatAStepCanReach_stillCompletes);

    // The step size and its guess
    RUN_TEST(test_stepSizeGuess_isZeroAfterReset_andSetAfterAStep);
    RUN_TEST(test_firstStep_estimatesItsSizeWithOneMoreEvaluation);
    RUN_TEST(test_rejectedAttempt_isRepeatedWithASmallerStep);
    RUN_TEST(test_step_isNeverLongerThanOffered);
    RUN_TEST(test_guessWithinOnePercentOfTheOfferedStep_takesAllOfIt);
    RUN_TEST(test_stepShortenedByHMax_keepsTheLargerEarlierGuess);
    RUN_TEST(test_stepShortenedByHMax_whoseErrorLimitsTheGrowth_setsTheGuessFromTheError);
    RUN_TEST(test_lastStage_isTheDerivativeAtTheNewState);
    RUN_TEST(test_restoredModelData_repeatTheSameSteps);

    // Numerical failure
    RUN_TEST(test_equationUndefinedFromAPointOn_isDiscardedByStepSizeUnderflow);
    RUN_TEST(test_derivativeThatIsNotFiniteAtTheStart_isDiscardedAtOnce);
    RUN_TEST(test_shortStepOfTheCaller_isTakenAsItIs);

    // Stages that cannot be evaluated
    RUN_TEST(test_discardedStage_isARejectionWithTheSmallestFactor);
    RUN_TEST(test_discardedTrialOfTheStartingStepSize_startsWithTheFirstGuess);
    RUN_TEST(test_stageDiscardedFromAPointOn_endsInStepSizeUnderflow_namingTheStage);
    RUN_TEST(test_stageError_isPassedOnAtOnce);

    // Refused steps
    RUN_TEST(test_tableauWithoutEmbeddedWeights_isRefused);
    RUN_TEST(test_instanceWithoutRoomForTheGuess_isRefused);
    RUN_TEST(test_tableauThatIsNotExplicit_isRefused);
    RUN_TEST(test_tableauOfOneStage_isRefused);
    RUN_TEST(test_modelWithoutStates_onlyAdvancesTheTime);

    return UNITY_END();
}
