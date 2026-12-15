/**
 * Test of the directional derivatives of the outputs
 * (evaluateDirectionalDerivative, see include/evaluate.h) and of the two
 * helpers they use, modelVariableNominal() and modelOutputDependsOn(): the
 * forward differences and their increments, the exact zeros of the declared
 * dependencies, the columns that are not computed, the initialization run of
 * every column, the knowns and unknowns that are refused, and the model data,
 * which every call leaves unchanged.
 *
 * The test model has a variable of every role. Its outputs are chosen so that
 * each test sees one property:
 *
 *     squares = u^2 + v^2         (dependsOn " u  v ")
 *     gained  = gain*u + u2       (dependsOn "u": reads u2, but does not declare it)
 *     shifted = x + offset        (dependsOn "")
 *     started = z                 (dependsOn ""), z = 3*u + held + x by initialize
 *     sum     = u + v + u2        (no dependsOn: all inputs)
 *
 * The forward difference of u^2 at u = 0 is ((0 + delta)^2 - 0)/delta =
 * delta, so there a column is the increment itself.
 *
 * A second definition gives the same model its own derivative of the outputs
 * (see outputDirectionalDerivativeFn), the exact one with the declared zeros,
 * to test that it replaces the columns after the initialization only.
 *
 * The derivative of a model with algebraic equations is tested in
 * test_algebraics.c, with its resistor network.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"
#include "evaluate.h"
#include "linalg.h"

/* Agreement of a finite difference of a linear function with its slope:
 * forward differences reach about 1e-8 relative */
#define SLOPE_TOLERANCE 1e-7

/* A value results never get from the function, to see that it left them */
#define UNTOUCHED 42.0

typedef struct { double gain; double offset; double scale; int mode; } Params;
typedef struct { double u; double v; double u2; } Inputs;
typedef struct { double squares; double gained; double shifted; double started; double sum; int count; } Outputs;
typedef struct { double ratio; } Locals;
typedef struct { double x; double z; } States;
typedef struct { double held; double guess; } DiscreteStates;

/***************************************************
 * The test model, with counters
 ***************************************************/

static int outputCalls;      /* calls of the output equation since setUp() */
static int initializeCalls;  /* calls of initialize since setUp() */
static double initializeLimit;  /* initialize refuses an input u above this */

static void nothing(modelInstance* m) { (void)m; }

static void outputs(modelInstance* m)
{
    const Params* p  = m->params;
    const Inputs* in = m->inputs;
    const States* x  = (const States*)m->states;
    Outputs*      y  = m->outputs;

    outputCalls++;
    y->squares = in->u * in->u + in->v * in->v;
    y->gained  = p->gain * in->u + in->u2;
    y->shifted = x->x + p->offset;
    y->started = x->z;
    y->sum     = in->u + in->v + in->u2;
    y->count   = outputCalls;
    ((Locals*)m->locals)->ratio = in->u / p->gain;
}

static void calculateParameters(modelInstance* m)
{
    Params* p = m->params;
    p->scale = 2.0 * p->gain;
}

static simStatus initialize(modelInstance* m)
{
    const Inputs*         in = m->inputs;
    const DiscreteStates* d  = m->discreteStates;
    States*               x  = (States*)m->states;

    initializeCalls++;
    if (in->u > initializeLimit) {
        return modelError(m, "initialize refuses u = %g.", in->u);
    }
    x->z = 3.0 * in->u + d->held + x->x;
    return SIM_OK;
}

enum { GAIN, OFFSET, SCALE, MODE, U, V, U2, SQUARES, GAINED, SHIFTED, STARTED, SUM, COUNT, RATIO, X, Z, HELD,
       GUESS, NUMBER_OF_VARIABLES };

static const modelVariable VARIABLES[NUMBER_OF_VARIABLES] = {
    [GAIN]    = { PARAM(gain), .start = 2.0, .nominal = 4.0 },
    [OFFSET]  = { PARAM(offset), .start = 0.5 },
    [SCALE]   = { CALCULATED_PARAM(scale) },
    [MODE]    = { PARAM(mode), .start = 1 },
    [U]       = { INPUT(u), .start = 0.0, .nominal = 100.0 },
    [V]       = { INPUT(v), .start = 0.0 },
    [U2]      = { INPUT(u2), .start = 0.0 },
    [SQUARES] = { OUTPUT(squares), .dependsOn = " u  v " },
    [GAINED]  = { OUTPUT(gained), .dependsOn = "u" },
    [SHIFTED] = { OUTPUT(shifted), .dependsOn = "" },
    [STARTED] = { OUTPUT(started), .dependsOn = "" },
    [SUM]     = { OUTPUT(sum) },
    [COUNT]   = { OUTPUT(count), .dependsOn = "" },
    [RATIO]   = { LOCAL(ratio) },
    [X]       = { STATE(x), .start = 1.0, .nominal = 300.0 },
    [Z]       = { STATE(z), .initial = VAR_APPROX },
    [HELD]    = { DISCRETE_STATE(held), .start = 0.25 },
    [GUESS]   = { DISCRETE_STATE(guess), .initial = VAR_APPROX },
};

static const modelDefinition MODEL = {
    .name                 = "directional",
    .variables            = VARIABLES,
    .numberOfVariables    = NUMBER_OF_VARIABLES,
    .sizeOfParams         = sizeof(Params),
    .sizeOfInputs         = sizeof(Inputs),
    .sizeOfOutputs        = sizeof(Outputs),
    .sizeOfLocals         = sizeof(Locals),
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    .numberOfStates       = NUMBER_OF_DOUBLES(States),
    .getStateDerivatives  = nothing,
    .getOutputs           = outputs,
    .calculateParameters  = calculateParameters,
    .initialize           = initialize,
    .integrator           = &FORWARD_EULER,
    .maxStepSize          = 0.1,
};

/* The model's own derivative of the outputs: exact, with the declared zeros
   (gained reads u2 but does not declare it). It counts its calls and keeps
   the direction it was given, and whether the derivative block was zeroed
   for it */
static int ownCalls;
static Inputs ownDirection;
static bool ownBlockWasZero;

static void ownDerivative(modelInstance* m)
{
    const Params* p  = m->params;
    const Inputs* in = m->inputs;
    const Inputs* du = m->inputDirection;
    Outputs*      dy = m->outputDirectionalDerivative;
    Outputs       zero;

    memset(&zero, 0, sizeof(zero));
    ownCalls++;
    ownDirection = *du;
    ownBlockWasZero = memcmp(dy, &zero, sizeof(zero)) == 0;
    dy->squares = 2.0 * in->u * du->u + 2.0 * in->v * du->v;
    dy->gained  = p->gain * du->u;
    dy->shifted = 0.0;
    dy->started = 0.0;
    dy->sum     = du->u + du->v + du->u2;
}

static modelDefinition withOwnDerivative;  /* MODEL with ownDerivative, see useOwnDerivative() */

static modelInstance* model;
static void* before;  /* model data before a call */
static void* after;   /* model data after it */

void setUp(void)
{
    model = newModel(&MODEL);
    TEST_ASSERT_NOT_NULL(model);
    before = malloc(modelDataSize(&MODEL));
    after = malloc(modelDataSize(&MODEL));
    TEST_ASSERT_NOT_NULL(before);
    TEST_ASSERT_NOT_NULL(after);
    initializeLimit = INFINITY;
}

void tearDown(void)
{
    free(before);
    free(after);
    freeModel(model);
}

/* The model as after the initialization: calculated parameters, initialize
   and the outputs computed, as the FMU leaves it. The counters start here */
static void initialized(void)
{
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(model));
    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputs(model));
    outputCalls = 0;
    initializeCalls = 0;
    ownCalls = 0;
}

/* Replaces the instance of setUp() with one of the test model with its own
   derivative, at the inputs u = 1.5, v = -0.5 and u2 = 4; tearDown() frees it */
static void useOwnDerivative(void)
{
    withOwnDerivative = MODEL;
    withOwnDerivative.getOutputDirectionalDerivative = ownDerivative;
    freeModel(model);
    model = newModel(&withOwnDerivative);
    TEST_ASSERT_NOT_NULL(model);

    Inputs* in = model->inputs;
    in->u = 1.5;
    in->v = -0.5;
    in->u2 = 4.0;
}

/* The derivative of one unknown with respect to one known, seed 1 */
static double derivative(bool initialization, unsigned int unknown, unsigned int known)
{
    double seed = 1.0;
    double result = UNTOUCHED;

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, initialization, &unknown, 1, &known, 1, &seed,
                                                            &result));
    return result;
}

/* The model data now and after the call that follows must be equal */
static void keepModelData(void)
{
    saveModelData(model, before);
}

static void assertModelDataUnchanged(void)
{
    saveModelData(model, after);
    TEST_ASSERT_EQUAL_MEMORY(before, after, modelDataSize(&MODEL));
}

/***************************************************
 * The helpers
 ***************************************************/

void test_variableNominal_isTheNominalOrOne(void)
{
    TEST_ASSERT_EQUAL_DOUBLE(100.0, modelVariableNominal(&MODEL, U));
    TEST_ASSERT_EQUAL_DOUBLE(4.0, modelVariableNominal(&MODEL, GAIN));
    TEST_ASSERT_EQUAL_DOUBLE(300.0, modelVariableNominal(&MODEL, X));
    TEST_ASSERT_EQUAL_DOUBLE(1.0, modelVariableNominal(&MODEL, V));  /* not set */
    TEST_ASSERT_EQUAL_DOUBLE(1.0, modelVariableNominal(&MODEL, NUMBER_OF_VARIABLES));
    TEST_ASSERT_EQUAL_DOUBLE(1.0, modelVariableNominal(NULL, U));
}

void test_variableNominal_ofADefinitionThatBypassesTheBuild_isOne(void)
{
    /* the build refuses a negative nominal; one that is set anyway gives 1 */
    modelVariable variables[NUMBER_OF_VARIABLES];
    memcpy(variables, VARIABLES, sizeof(VARIABLES));
    modelDefinition def = MODEL;
    def.variables = variables;

    variables[U].nominal = -5.0;
    TEST_ASSERT_EQUAL_DOUBLE(1.0, modelVariableNominal(&def, U));
    variables[U].nominal = NAN;
    TEST_ASSERT_EQUAL_DOUBLE(1.0, modelVariableNominal(&def, U));
}

void test_outputDependsOn_theInputsItNames(void)
{
    TEST_ASSERT_TRUE(modelOutputDependsOn(&MODEL, SQUARES, U));
    TEST_ASSERT_TRUE(modelOutputDependsOn(&MODEL, SQUARES, V));
    TEST_ASSERT_FALSE(modelOutputDependsOn(&MODEL, SQUARES, U2));
    TEST_ASSERT_TRUE(modelOutputDependsOn(&MODEL, GAINED, U));
    TEST_ASSERT_FALSE(modelOutputDependsOn(&MODEL, GAINED, U2));  /* "u" names u only, not u2 */
}

void test_outputDependsOn_noInputWithAnEmptyList(void)
{
    TEST_ASSERT_FALSE(modelOutputDependsOn(&MODEL, SHIFTED, U));
    TEST_ASSERT_FALSE(modelOutputDependsOn(&MODEL, SHIFTED, V));
    TEST_ASSERT_FALSE(modelOutputDependsOn(&MODEL, SHIFTED, U2));
}

void test_outputDependsOn_everyInputWithoutAList(void)
{
    TEST_ASSERT_TRUE(modelOutputDependsOn(&MODEL, SUM, U));
    TEST_ASSERT_TRUE(modelOutputDependsOn(&MODEL, SUM, V));
    TEST_ASSERT_TRUE(modelOutputDependsOn(&MODEL, SUM, U2));
}

void test_outputDependsOn_onlyAnOutputOnAnInput(void)
{
    TEST_ASSERT_FALSE(modelOutputDependsOn(&MODEL, RATIO, U));   /* a local */
    TEST_ASSERT_FALSE(modelOutputDependsOn(&MODEL, SUM, GAIN));  /* a parameter */
    TEST_ASSERT_FALSE(modelOutputDependsOn(&MODEL, SUM, NUMBER_OF_VARIABLES));
    TEST_ASSERT_FALSE(modelOutputDependsOn(&MODEL, NUMBER_OF_VARIABLES, U));
    TEST_ASSERT_FALSE(modelOutputDependsOn(NULL, SUM, U));
}

/***************************************************
 * After the initialization
 ***************************************************/

void test_columnIsTheForwardDifferenceWithTheIncrementOfTheNominal(void)
{
    initialized();

    /* squares = u^2 + v^2 at u = v = 0: a column is the increment itself */
    TEST_ASSERT_EQUAL_DOUBLE(finiteDifferenceIncrement(0.0, 100.0), derivative(false, SQUARES, U));
    TEST_ASSERT_EQUAL_DOUBLE(finiteDifferenceIncrement(0.0, 1.0), derivative(false, SQUARES, V));
}

void test_derivativeOfALinearOutputIsItsSlope(void)
{
    initialized();
    ((Inputs*)model->inputs)->u = 3.5;

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 2.0, derivative(false, GAINED, U));
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, derivative(false, SUM, U2));
}

void test_resultsAreTheColumnsTimesTheSeeds(void)
{
    initialized();
    unsigned int unknowns[] = { GAINED, SUM };
    unsigned int knowns[] = { U, V, U };  /* u twice: its column counts twice */
    double seeds[] = { 1.5, -2.0, 0.5 };
    double results[2];

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, false, unknowns, 2, knowns, 3, seeds, results));

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 2.0 * (1.5 + 0.5), results[0]);
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.5 - 2.0 + 0.5, results[1]);
}

void test_undeclaredDependencyIsExactlyZero(void)
{
    /* gained reads u2, but declares only u: the published dependencies hold */
    initialized();
    unsigned int unknowns[] = { GAINED, SUM };
    unsigned int known = U2;
    double seed = 1.0;
    double results[2];

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, false, unknowns, 2, &known, 1, &seed, results));

    TEST_ASSERT_TRUE(results[0] == 0.0);
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, results[1]);
}

void test_costIsOneEvaluationPlusOnePerColumn(void)
{
    initialized();
    unsigned int unknowns[] = { GAINED, SUM };
    unsigned int knowns[] = { U, V, U2 };
    double seeds[] = { 1.0, 1.0, 1.0 };
    double results[2];

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, false, unknowns, 2, knowns, 3, seeds, results));

    TEST_ASSERT_EQUAL_INT(1 + 3, outputCalls);
    TEST_ASSERT_EQUAL_INT(0, initializeCalls);
}

void test_zeroSeedCostsNothing(void)
{
    initialized();
    unsigned int unknown = SUM;
    unsigned int knowns[] = { U, V, U2 };
    double seeds[] = { 0.0, 1.0, 0.0 };
    double result;

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, false, &unknown, 1, knowns, 3, seeds, &result));

    TEST_ASSERT_EQUAL_INT(1 + 1, outputCalls);
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, result);
}

void test_columnThatNoUnknownDependsOnCostsNothing(void)
{
    initialized();

    TEST_ASSERT_TRUE(derivative(false, SHIFTED, U) == 0.0);  /* dependsOn "" */
    TEST_ASSERT_TRUE(derivative(false, GAINED, V) == 0.0);   /* dependsOn "u" */

    TEST_ASSERT_EQUAL_INT(0, outputCalls);
}

void test_withoutUnknownsOrKnownsNothingIsEvaluated(void)
{
    initialized();
    unsigned int index = U;
    double seed = 1.0;
    double result = UNTOUCHED;

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, false, NULL, 0, &index, 1, &seed, NULL));
    index = SUM;
    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, false, &index, 1, NULL, 0, NULL, &result));

    TEST_ASSERT_EQUAL_DOUBLE(0.0, result);
    TEST_ASSERT_EQUAL_INT(0, outputCalls);
}

void test_modelDataAreUnchangedBitForBit(void)
{
    initialized();
    ((Inputs*)model->inputs)->u = 0.1;  /* the outputs are stale now, and stay so */
    keepModelData();
    unsigned int unknowns[] = { SQUARES, GAINED, SHIFTED, STARTED, SUM };
    unsigned int knowns[] = { U, V, U2 };
    double seeds[] = { 1.0, -1.0, 0.25 };
    double results[5];

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, false, unknowns, 5, knowns, 3, seeds, results));

    assertModelDataUnchanged();
}

/***************************************************
 * During the initialization
 ***************************************************/

void test_initialization_derivativesFollowInitializeAndTheCalculatedParameters(void)
{
    initialized();

    /* started = z = 3*u + held + x, computed by initialize */
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 3.0, derivative(true, STARTED, U));
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, derivative(true, STARTED, HELD));
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, derivative(true, STARTED, X));
    /* scale = 2*gain, computed by calculateParameters */
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 2.0, derivative(true, SCALE, GAIN));
    TEST_ASSERT_TRUE(derivative(true, SCALE, OFFSET) == 0.0);
    /* shifted = x + offset */
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, derivative(true, SHIFTED, OFFSET));
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, derivative(true, SHIFTED, X));
}

void test_initialization_hasNoDeclaredZeros(void)
{
    /* the initial unknowns depend on all knowns, whatever dependsOn says:
       gained reads u2, and started follows u through initialize */
    initialized();

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, derivative(true, GAINED, U2));
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 3.0, derivative(true, STARTED, U));

    /* after the initialization, both are exact zeros */
    TEST_ASSERT_TRUE(derivative(false, GAINED, U2) == 0.0);
    TEST_ASSERT_TRUE(derivative(false, STARTED, U) == 0.0);
}

void test_initialization_runsInitializeForEveryColumn(void)
{
    initialized();
    unsigned int unknowns[] = { STARTED, SCALE };
    unsigned int knowns[] = { U, GAIN, X, HELD };
    double seeds[] = { 1.0, 1.0, 0.0, 1.0 };
    double results[2];

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, true, unknowns, 2, knowns, 4, seeds, results));

    TEST_ASSERT_EQUAL_INT(1 + 3, initializeCalls);
    TEST_ASSERT_EQUAL_INT(1 + 3, outputCalls);
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 3.0 + 1.0, results[0]);
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 2.0, results[1]);
}

void test_initialization_modelDataAreUnchangedBitForBit(void)
{
    initialized();
    keepModelData();
    unsigned int unknowns[] = { STARTED, SCALE, SHIFTED };
    unsigned int knowns[] = { U, GAIN, X, HELD, OFFSET };
    double seeds[] = { 1.0, 2.0, 3.0, 4.0, 5.0 };
    double results[3];

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, true, unknowns, 3, knowns, 5, seeds, results));

    assertModelDataUnchanged();
}

void test_initialization_beforeTheFirstRunEveryColumnStartsTheSameWay(void)
{
    /* without a run before, the guesses are taken by the first run of every
       column, as by the first initialization of the FMU */
    keepModelData();

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 3.0, derivative(true, STARTED, U));

    assertModelDataUnchanged();
}

void test_initialization_failedColumnPassesTheStatusOnAndRestoresTheModelData(void)
{
    initialized();
    ((Inputs*)model->inputs)->u = 1.0;
    initializeLimit = 1.0;  /* the unperturbed run passes, the column fails */
    keepModelData();
    unsigned int unknown = STARTED;
    unsigned int known = U;
    double seed = 1.0;
    double result;

    TEST_ASSERT_EQUAL(SIM_ERROR, evaluateDirectionalDerivative(model, true, &unknown, 1, &known, 1, &seed, &result));

    TEST_ASSERT_NOT_NULL(strstr(model->message, "initialize refuses"));
    TEST_ASSERT_EQUAL_INT(2, initializeCalls);
    assertModelDataUnchanged();
}

/***************************************************
 * The model's own derivative
 ***************************************************/

void test_own_directionAndDerivativeAreAllocatedOnlyForAModelWithItsOwn(void)
{
    TEST_ASSERT_NULL(model->getOutputDirectionalDerivative);
    TEST_ASSERT_NULL(model->inputDirection);
    TEST_ASSERT_NULL(model->outputDirectionalDerivative);

    useOwnDerivative();
    TEST_ASSERT_TRUE(model->getOutputDirectionalDerivative == ownDerivative);
    TEST_ASSERT_NOT_NULL(model->inputDirection);
    TEST_ASSERT_NOT_NULL(model->outputDirectionalDerivative);
    TEST_ASSERT_EQUAL(modelDataSize(&MODEL), modelDataSize(&withOwnDerivative));  /* work memory only */

    /* bound on the instance, like the output equation */
    model->getOutputDirectionalDerivative = NULL;
    resetModel(model);
    TEST_ASSERT_TRUE(model->getOutputDirectionalDerivative == ownDerivative);
}

void test_own_isCalledOnceInsteadOfTheColumns(void)
{
    useOwnDerivative();
    initialized();
    unsigned int unknowns[] = { SQUARES, GAINED, SUM };
    unsigned int knowns[] = { U, V, U2 };
    double seeds[] = { 1.0, 2.0, 3.0 };
    double results[3];

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, false, unknowns, 3, knowns, 3, seeds, results));

    TEST_ASSERT_EQUAL(1, ownCalls);
    TEST_ASSERT_EQUAL(0, outputCalls);
    TEST_ASSERT_EQUAL_DOUBLE(2.0 * 1.5 * 1.0 + 2.0 * -0.5 * 2.0, results[0]);
    TEST_ASSERT_EQUAL_DOUBLE(2.0 * 1.0, results[1]);
    TEST_ASSERT_EQUAL_DOUBLE(1.0 + 2.0 + 3.0, results[2]);
}

void test_own_directionHoldsTheSeedsOfTheColumns_andBothBlocksAreZeroedFirst(void)
{
    useOwnDerivative();
    initialized();
    memset(model->inputDirection, 0xFF, sizeof(Inputs));  /* what an earlier call might leave */
    memset(model->outputDirectionalDerivative, 0xFF, sizeof(Outputs));

    /* u twice (the seeds add up), v with the seed 0, and u2, which the only
       unknown does not depend on, so a finite difference takes no column */
    unsigned int unknown = GAINED;
    unsigned int knowns[] = { U, V, U, U2 };
    double seeds[] = { 1.0, 0.0, 2.0, 5.0 };
    double result = UNTOUCHED;

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, false, &unknown, 1, knowns, 4, seeds, &result));

    TEST_ASSERT_EQUAL(1, ownCalls);
    TEST_ASSERT_TRUE(ownBlockWasZero);
    TEST_ASSERT_TRUE(ownDirection.u == 3.0);
    TEST_ASSERT_TRUE(ownDirection.v == 0.0);
    TEST_ASSERT_TRUE(ownDirection.u2 == 0.0);
    TEST_ASSERT_EQUAL_DOUBLE(2.0 * 3.0, result);
}

void test_own_agreesWithTheFiniteDifferences(void)
{
    useOwnDerivative();
    initialized();
    unsigned int unknowns[] = { GAINED, SHIFTED, SUM };
    unsigned int knowns[] = { U, V, U2 };
    double seeds[] = { 1.0, 2.0, 3.0 };
    double own[3];
    double differences[3];

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, false, unknowns, 3, knowns, 3, seeds, own));
    model->getOutputDirectionalDerivative = NULL;  /* the same instance by finite differences */
    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, false, unknowns, 3, knowns, 3, seeds,
                                                            differences));

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE * fabs(own[0]), own[0], differences[0]);
    TEST_ASSERT_TRUE(own[1] == 0.0 && differences[1] == 0.0);
    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE * fabs(own[2]), own[2], differences[2]);
}

void test_own_isNotUsedDuringTheInitialization(void)
{
    useOwnDerivative();
    initialized();

    TEST_ASSERT_DOUBLE_WITHIN(SLOPE_TOLERANCE, 1.0, derivative(true, SUM, U2));
    TEST_ASSERT_EQUAL(0, ownCalls);
    TEST_ASSERT_EQUAL(2, initializeCalls);  /* the unperturbed point and the column */
}

void test_own_isNotCalledWithoutAColumn(void)
{
    useOwnDerivative();
    initialized();
    unsigned int unknown = SUM;
    unsigned int known = U;
    double seed = 0.0;
    double result = UNTOUCHED;

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, false, &unknown, 1, &known, 1, &seed, &result));
    TEST_ASSERT_TRUE(result == 0.0);
    TEST_ASSERT_TRUE(derivative(false, SHIFTED, U) == 0.0);  /* shifted depends on no input */
    TEST_ASSERT_EQUAL(0, ownCalls);
}

void test_own_modelDataAreUnchangedBitForBit(void)
{
    useOwnDerivative();
    initialized();
    keepModelData();

    derivative(false, SQUARES, U);

    TEST_ASSERT_EQUAL(1, ownCalls);
    assertModelDataUnchanged();
}

void test_own_withoutItsWorkMemoryIsRefused(void)
{
    /* the instance of a definition without it gets it set afterwards: newModel()
       allocated no direction and no derivative */
    initialized();
    model->getOutputDirectionalDerivative = ownDerivative;
    keepModelData();
    unsigned int unknown = SUM;
    unsigned int known = U;
    double seed = 1.0;
    double result = UNTOUCHED;

    TEST_ASSERT_EQUAL(SIM_ERROR, evaluateDirectionalDerivative(model, false, &unknown, 1, &known, 1, &seed, &result));
    TEST_ASSERT_NOT_NULL(strstr(model->message, "work memory"));
    TEST_ASSERT_EQUAL(0, ownCalls);
    assertModelDataUnchanged();
}

/***************************************************
 * Refused unknowns and knowns
 ***************************************************/

/* A call that refuses the unknown or the known: an error that names it, and
   neither an evaluation nor a change of the results or the model data */
static void assertRefused(bool initialization, unsigned int unknown, unsigned int known, const char* name)
{
    double seed = 1.0;
    double result = UNTOUCHED;

    keepModelData();
    model->message[0] = '\0';

    TEST_ASSERT_EQUAL(SIM_ERROR, evaluateDirectionalDerivative(model, initialization, &unknown, 1, &known, 1, &seed,
                                                               &result));

    TEST_ASSERT_NOT_NULL_MESSAGE(strstr(model->message, name), model->message);
    TEST_ASSERT_EQUAL_DOUBLE(UNTOUCHED, result);
    TEST_ASSERT_EQUAL_INT(0, outputCalls);
    TEST_ASSERT_EQUAL_INT(0, initializeCalls);
    assertModelDataUnchanged();
}

void test_afterTheInitialization_onlyRealOutputsAreUnknowns(void)
{
    initialized();

    assertRefused(false, X, U, "'x'");
    assertRefused(false, SCALE, U, "'scale'");   /* an initial unknown only */
    assertRefused(false, RATIO, U, "'ratio'");   /* a local */
    assertRefused(false, COUNT, U, "'count'");   /* an Integer output */
    assertRefused(false, U, U, "'u'");
}

void test_afterTheInitialization_onlyRealInputsAreKnowns(void)
{
    initialized();

    assertRefused(false, SUM, GAIN, "'gain'");   /* a known of the initialization only */
    assertRefused(false, SUM, X, "'x'");
    assertRefused(false, SUM, HELD, "'held'");
    assertRefused(false, SUM, SUM, "'sum'");
}

void test_initialization_onlyRealOutputsAndCalculatedParametersAreUnknowns(void)
{
    initialized();

    assertRefused(true, X, U, "'x'");
    assertRefused(true, RATIO, U, "'ratio'");
    assertRefused(true, COUNT, U, "'count'");
    assertRefused(true, GAIN, U, "'gain'");
}

void test_initialization_onlyRealInputsParametersAndExactStatesAreKnowns(void)
{
    initialized();

    assertRefused(true, SUM, Z, "'z'");          /* a state with initial approx: a guess */
    assertRefused(true, SUM, GUESS, "'guess'");  /* a discrete state with initial approx */
    assertRefused(true, SUM, SCALE, "'scale'");  /* a calculated parameter */
    assertRefused(true, SUM, MODE, "'mode'");    /* an Integer parameter */
    assertRefused(true, SUM, SQUARES, "'squares'");
    assertRefused(true, SUM, RATIO, "'ratio'");
}

void test_indexThatIsNoVariableIsRefused(void)
{
    initialized();

    assertRefused(false, NUMBER_OF_VARIABLES, U, "Variable 18 does not exist");
    assertRefused(true, SUM, 1000, "Variable 1000 does not exist");
}

void test_refusalComesBeforeAnyEvaluation(void)
{
    /* a valid column first, then a refused known: nothing is evaluated */
    initialized();
    unsigned int unknown = SUM;
    unsigned int knowns[] = { U, GAIN };
    double seeds[] = { 1.0, 1.0 };
    double result = UNTOUCHED;
    keepModelData();

    TEST_ASSERT_EQUAL(SIM_ERROR, evaluateDirectionalDerivative(model, false, &unknown, 1, knowns, 2, seeds, &result));

    TEST_ASSERT_EQUAL_DOUBLE(UNTOUCHED, result);
    TEST_ASSERT_EQUAL_INT(0, outputCalls);
    assertModelDataUnchanged();
}

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_variableNominal_isTheNominalOrOne);
    RUN_TEST(test_variableNominal_ofADefinitionThatBypassesTheBuild_isOne);
    RUN_TEST(test_outputDependsOn_theInputsItNames);
    RUN_TEST(test_outputDependsOn_noInputWithAnEmptyList);
    RUN_TEST(test_outputDependsOn_everyInputWithoutAList);
    RUN_TEST(test_outputDependsOn_onlyAnOutputOnAnInput);

    RUN_TEST(test_columnIsTheForwardDifferenceWithTheIncrementOfTheNominal);
    RUN_TEST(test_derivativeOfALinearOutputIsItsSlope);
    RUN_TEST(test_resultsAreTheColumnsTimesTheSeeds);
    RUN_TEST(test_undeclaredDependencyIsExactlyZero);
    RUN_TEST(test_costIsOneEvaluationPlusOnePerColumn);
    RUN_TEST(test_zeroSeedCostsNothing);
    RUN_TEST(test_columnThatNoUnknownDependsOnCostsNothing);
    RUN_TEST(test_withoutUnknownsOrKnownsNothingIsEvaluated);
    RUN_TEST(test_modelDataAreUnchangedBitForBit);

    RUN_TEST(test_initialization_derivativesFollowInitializeAndTheCalculatedParameters);
    RUN_TEST(test_initialization_hasNoDeclaredZeros);
    RUN_TEST(test_initialization_runsInitializeForEveryColumn);
    RUN_TEST(test_initialization_modelDataAreUnchangedBitForBit);
    RUN_TEST(test_initialization_beforeTheFirstRunEveryColumnStartsTheSameWay);
    RUN_TEST(test_initialization_failedColumnPassesTheStatusOnAndRestoresTheModelData);

    RUN_TEST(test_own_directionAndDerivativeAreAllocatedOnlyForAModelWithItsOwn);
    RUN_TEST(test_own_isCalledOnceInsteadOfTheColumns);
    RUN_TEST(test_own_directionHoldsTheSeedsOfTheColumns_andBothBlocksAreZeroedFirst);
    RUN_TEST(test_own_agreesWithTheFiniteDifferences);
    RUN_TEST(test_own_isNotUsedDuringTheInitialization);
    RUN_TEST(test_own_isNotCalledWithoutAColumn);
    RUN_TEST(test_own_modelDataAreUnchangedBitForBit);
    RUN_TEST(test_own_withoutItsWorkMemoryIsRefused);

    RUN_TEST(test_afterTheInitialization_onlyRealOutputsAreUnknowns);
    RUN_TEST(test_afterTheInitialization_onlyRealInputsAreKnowns);
    RUN_TEST(test_initialization_onlyRealOutputsAndCalculatedParametersAreUnknowns);
    RUN_TEST(test_initialization_onlyRealInputsParametersAndExactStatesAreKnowns);
    RUN_TEST(test_indexThatIsNoVariableIsRefused);
    RUN_TEST(test_refusalComesBeforeAnyEvaluation);

    return UNITY_END();
}
