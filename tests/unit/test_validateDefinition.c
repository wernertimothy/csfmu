/**
 * Test of the checks of the model definition in the modelDescription.xml
 * generator (validateDefinition in src/fmi2ModelDescription.c).
 *
 * The generator is included as source, so that its static functions can be
 * called; its main() is renamed. Every test starts from a valid definition,
 * injects exactly one mistake and expects exactly one problem, so a test
 * fails if its check does not fire or if another one fires instead.
 *
 * That the generator exits with an error, and thereby stops the build, is
 * tested by test_modelDescription_rejectsWrongIdentifier (CMakeLists.txt).
 */

#define main generator_main
#include "../../src/fmi2ModelDescription.c"
#undef main

#include <limits.h>
#include <math.h>
#include "unity.h"
#include "integrator.h"

#define IDENTIFIER "validation_model"

typedef struct { double gain; double scaled; int choice; char name[MODEL_STRING_SIZE]; int mode; } Params;
typedef struct { double u; double w; } Inputs;
typedef struct { double y; } Outputs;
typedef struct { double ratio; int level; } Locals;
typedef struct { double x1; double x2; } States;
typedef struct { double held; bool armed; } DiscreteStates;
typedef struct { double node; double branch; } Algebraics;

static void stateEquation(modelInstance* m) { (void)m; }
static void outputEquation(modelInstance* m) { (void)m; }
static void calculateParameters(modelInstance* m) { (void)m; }
static simStatus initialize(modelInstance* m) { (void)m; return SIM_OK; }
static simStatus discreteUpdate(modelInstance* m) { (void)m; return SIM_OK; }
static double nextTimeEvent(modelInstance* m) { (void)m; return INFINITY; }
static simStatus eventUpdate(modelInstance* m) { (void)m; return SIM_OK; }
static void eventIndicators(modelInstance* m) { (void)m; }
static void algebraicResidual(modelInstance* m) { (void)m; }
static void massMatrix(modelInstance* m) { (void)m; }

/* Enumeration type of the parameter choice (items with a gap) */
static const modelEnumerationItem CHOICE_ITEMS[] = {
    { .name = "one",   .value = 1 },
    { .name = "three", .value = 3 },
};
static const modelEnumeration CHOICE = {
    .name = "Choice", .items = CHOICE_ITEMS, .numberOfItems = ARRAY_LEN(CHOICE_ITEMS),
};

/* Indices into the variable table; X2 is last, so it can be left out */
enum { GAIN, MODE, CHOICE_VAR, NAME, SCALED, U, W, Y, RATIO, LEVEL, HELD, ARMED, NODE, BRANCH, X1, X2,
       NUMBER_OF_VARIABLES };

static const modelVariable VARIABLES[NUMBER_OF_VARIABLES] = {
    [GAIN]   = { PARAM(gain), .start = 1.0, .min = SOME(0.0), .max = SOME(10.0) },
    [MODE]   = { PARAM(mode), .start = 1 },
    [CHOICE_VAR] = { PARAM(choice), .declaredType = &CHOICE, .start = 3 },
    [NAME]   = { PARAM(name), .startString = "table.csv" },
    [SCALED] = { CALCULATED_PARAM(scaled) },
    [U]      = { INPUT(u) },
    [W]      = { INPUT(w) },
    [Y]      = { OUTPUT(y), .dependsOn = "u w" },
    [RATIO]  = { LOCAL(ratio) },
    [LEVEL]  = { LOCAL(level) },
    [HELD]   = { DISCRETE_STATE(held), .start = 0.5 },
    [ARMED]  = { DISCRETE_STATE(armed) },
    [NODE]   = { ALGEBRAIC(node), .start = 0.5 },
    [BRANCH] = { ALGEBRAIC(branch) },
    [X1]     = { STATE(x1), .initial = VAR_APPROX },
    [X2]     = { STATE(x2) },
};

static const modelUnit UNITS[] = {
    { .name = "1" },
};

/* The valid definition every test starts from (also used by generator_main) */
const modelDefinition MODEL_DEFINITION = {
    .name                = IDENTIFIER,
    .guid                = "{00000000-0000-0000-0000-000000000002}",
    .variables           = VARIABLES,
    .numberOfVariables   = ARRAY_LEN(VARIABLES),
    .units               = UNITS,
    .numberOfUnits       = ARRAY_LEN(UNITS),
    .sizeOfParams        = sizeof(Params),
    .sizeOfInputs        = sizeof(Inputs),
    .sizeOfOutputs       = sizeof(Outputs),
    .sizeOfLocals        = sizeof(Locals),
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    .numberOfStates      = NUMBER_OF_DOUBLES(States),
    .getStateDerivatives = stateEquation,
    .getOutputs          = outputEquation,
    .integrator          = &FORWARD_EULER,
    .maxStepSize         = 1e-3,
    .calculateParameters = calculateParameters,
    .initialize          = initialize,
    .discreteUpdate      = discreteUpdate,
    .sampleTime          = 0.1,
    .sampleOffset        = 0.05,
    .getNextTimeEvent    = nextTimeEvent,
    .eventUpdate         = eventUpdate,
    .numberOfEventIndicators = 2,
    .getEventIndicators  = eventIndicators,
    .numberOfAlgebraics  = NUMBER_OF_DOUBLES(Algebraics),
    .getAlgebraicResidual = algebraicResidual,
};

/* Mutable copies of the definition and its tables */
static modelDefinition def;
static modelVariable variables[NUMBER_OF_VARIABLES];
static modelUnit units[ARRAY_LEN(UNITS)];
static modelEnumerationItem choiceItems[ARRAY_LEN(CHOICE_ITEMS)];
static modelEnumeration choice;

void setUp(void)
{
    memcpy(variables, VARIABLES, sizeof(VARIABLES));
    memcpy(units, UNITS, sizeof(UNITS));
    memcpy(choiceItems, CHOICE_ITEMS, sizeof(CHOICE_ITEMS));
    choice = CHOICE;
    choice.items = choiceItems;
    def = MODEL_DEFINITION;
    def.variables = variables;
    def.units = units;
    variables[CHOICE_VAR].declaredType = &choice;
}

void tearDown(void) {}

static int problems(void)
{
    return validateDefinition(&def, IDENTIFIER);
}

/***************************************************
 * The definition as a whole
 ***************************************************/

void test_validDefinitionHasNoProblem(void)
{
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsMissingName(void)
{
    def.name = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsMissingGuid(void)
{
    def.guid = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsNameThatIsNoIdentifier(void)
{
    /* the identifier is the same, so only the identifier check can fire */
    def.name = "2fast";
    TEST_ASSERT_EQUAL_INT(1, validateDefinition(&def, "2fast"));
    def.name = "my-model";
    TEST_ASSERT_EQUAL_INT(1, validateDefinition(&def, "my-model"));
}

void test_rejectsNameThatDiffersFromTheIdentifier(void)
{
    TEST_ASSERT_EQUAL_INT(1, validateDefinition(&def, "another_name"));
}

void test_rejectsMissingEquations(void)
{
    def.getStateDerivatives = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    def.getOutputs = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    def.integrator = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());

    /* an integrator descriptor without a step function */
    static const integratorDef NO_STEP = { .name = "no step", .scratchVectors = 0, .order = 1 };
    setUp();
    def.integrator = &NO_STEP;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsFirstSameAsLastWithoutAdaptive(void)
{
    /* only used in this test, so they need not outlive it */
    const integratorDef FIXED_FSAL = {
        .name = "fixed-step FSAL", .step = FORWARD_EULER.step, .order = 1, .firstSameAsLast = true,
    };
    const integratorDef ADAPTIVE_FSAL = {
        .name = "adaptive FSAL", .step = FORWARD_EULER.step, .order = 1, .adaptive = true, .firstSameAsLast = true,
    };

    def.integrator = &FIXED_FSAL;
    TEST_ASSERT_EQUAL_INT(1, problems());
    def.integrator = &ADAPTIVE_FSAL;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsMaxStepSizeThatIsNotPositive(void)
{
    def.maxStepSize = 0.0;
    TEST_ASSERT_EQUAL_INT(1, problems());
    def.maxStepSize = -1e-3;
    TEST_ASSERT_EQUAL_INT(1, problems());
    def.maxStepSize = NAN;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsUnitWithoutName(void)
{
    units[0].name = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

/***************************************************
 * Variables
 ***************************************************/

void test_rejectsVariableWithoutName(void)
{
    variables[MODE].name = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsNameUsedTwice(void)
{
    variables[MODE].name = "gain";
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsVariableOutsideItsStorageBlock(void)
{
    /* mode (the last field) no longer fits, gain and scaled still do */
    def.sizeOfParams = offsetof(Params, mode);
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsLocalOutsideItsStorageBlock(void)
{
    /* level (an int at offset 8) no longer fits, ratio still does */
    def.sizeOfLocals = sizeof(double);
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsLocalNameUsedTwice(void)
{
    variables[LEVEL].name = "y";
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsCalculatedParameterOutsideTheParameterBlock(void)
{
    variables[SCALED].offset = sizeof(Params);
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsCalculatedParameterWithoutCalculateParameters(void)
{
    def.calculateParameters = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsBoundsOnVariablesWithoutStartValue(void)
{
    /* outputs, locals and calculated parameters publish no start value, so
     * the start value of the table (0) is not checked against the bounds */
    variables[SCALED].min = (optReal)SOME(1.0);
    variables[Y].min = (optReal)SOME(1.0);
    variables[RATIO].max = (optReal)SOME(-1.0);
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsStartValueOutsideTheBounds(void)
{
    variables[GAIN].start = -1.0;
    TEST_ASSERT_EQUAL_INT(1, problems());
    variables[GAIN].start = 11.0;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsStartValueOnTheBounds(void)
{
    variables[GAIN].start = 0.0;
    TEST_ASSERT_EQUAL_INT(0, problems());
    variables[GAIN].start = 10.0;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

/***************************************************
 * Numbers: finite Reals, Integers that an int holds
 ***************************************************/

void test_rejectsStartOfARealVariableThatIsNotFinite(void)
{
    /* the modelDescription.xml cannot hold inf or nan (xs:double spells them INF, NaN) */
    variables[U].start = NAN;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[U].start = INFINITY;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[X1].start = -INFINITY;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsBoundsOfARealVariableThatAreNotFinite(void)
{
    variables[U].min = (optReal)SOME(-INFINITY);
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[GAIN].max = (optReal)SOME(NAN);
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[Y].max = (optReal)SOME(INFINITY);  /* bounds are published in every role */
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsNominalOfARealVariableThatIsNotFinite(void)
{
    variables[U].nominal = INFINITY;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[RATIO].nominal = NAN;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsNominalOfARealVariableThatIsNegative(void)
{
    /* FMI 2.0 schema (fmi2AttributeGroups.xsd): "nominal > 0.0 required";
       the directional derivatives scale their increments by it */
    variables[U].nominal = -1.0;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[GAIN].nominal = -0.5;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[Y].nominal = -2.0;  /* checked in every role */
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[RATIO].nominal = -INFINITY;  /* one problem, not two */
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsPositiveOrNoNominalOfARealVariable(void)
{
    variables[U].nominal = 0.0;  /* not set: nominal 1 */
    variables[GAIN].nominal = 1e-3;
    variables[Y].nominal = 100.0;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_acceptsAnyStartOfARealVariableWithoutStartValue(void)
{
    /* an output publishes no start value, and a Real needs no conversion */
    variables[Y].start = NAN;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsIntegerValueThatIsNoWholeNumber(void)
{
    variables[MODE].start = 1.5;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[MODE].min = (optReal)SOME(0.5);
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[MODE].max = (optReal)SOME(2.5);
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsIntegerValueOutsideTheRangeOfInt(void)
{
    variables[MODE].start = 3e9;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[MODE].min = (optReal)SOME(-3e9);
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[MODE].start = NAN;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsIntegerStartOutsideTheRangeOfInt_inEveryRole(void)
{
    /* resetModel() converts the start value of every variable with (int),
     * also of a local, which publishes none */
    variables[LEVEL].start = 1e10;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsTheLimitsOfInt(void)
{
    variables[MODE].start = (double)INT_MAX;
    variables[MODE].min = (optReal)SOME((double)INT_MIN);
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsEnumerationStartThatIsNoWholeNumber_once(void)
{
    /* reported as no whole number, not as no item: (int) is not applied */
    variables[CHOICE_VAR].start = 3.5;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[CHOICE_VAR].start = 1e10;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

/***************************************************
 * States
 ***************************************************/

void test_rejectsApproxOnAVariableThatIsNoState(void)
{
    variables[GAIN].initial = VAR_APPROX;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsApproxStateWithoutInitialize(void)
{
    def.initialize = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsExactStatesWithoutInitialize(void)
{
    variables[X1].initial = VAR_EXACT;
    def.initialize = NULL;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsStateNotAlignedToTheStateVector(void)
{
    variables[X2].offset = sizeof(double) / 2;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsStateDeclaredTwice(void)
{
    variables[X2].offset = variables[X1].offset;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsUndeclaredState(void)
{
    def.numberOfVariables = NUMBER_OF_VARIABLES - 1;  /* without x2 */
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsNumberOfStatesThatDiffersFromTheTable(void)
{
    def.numberOfStates = 3;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsNominalOfAStateThatIsNotPositive(void)
{
    /* FMI 2.0.5, section 3.2.2: "it is required that x_nominal[i] > 0.0" */
    variables[X2].nominal = -1.0;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[X2].nominal = NAN;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[X2].nominal = INFINITY;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsPositiveOrNoNominalOfAState(void)
{
    variables[X2].nominal = 0.0;  /* not set: nominal 1 */
    TEST_ASSERT_EQUAL_INT(0, problems());
    variables[X2].nominal = 300.0;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

/***************************************************
 * Discrete states and sample hits
 ***************************************************/

void test_acceptsApproxOnADiscreteState(void)
{
    variables[ARMED].initial = VAR_APPROX;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsApproxDiscreteStateWithoutInitialize(void)
{
    variables[X1].initial = VAR_EXACT;
    variables[ARMED].initial = VAR_APPROX;
    def.initialize = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsDiscreteStateOutsideItsStorageBlock(void)
{
    variables[HELD].offset = sizeof(DiscreteStates);
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsDiscreteUpdateWithoutAValidSampleTime(void)
{
    double sampleTimes[] = { 0.0, -0.1, NAN, INFINITY };
    for (size_t k = 0; k < ARRAY_LEN(sampleTimes); k++) {
        setUp();
        def.sampleTime = sampleTimes[k];
        def.sampleOffset = 0.0;
        TEST_ASSERT_EQUAL_INT_MESSAGE(1, problems(), "sample time");
    }
}

void test_rejectsSampleOffsetOutsideTheSamplePeriod(void)
{
    double offsets[] = { -0.01, 0.1, 0.2, NAN };
    for (size_t k = 0; k < ARRAY_LEN(offsets); k++) {
        setUp();
        def.sampleOffset = offsets[k];
        TEST_ASSERT_EQUAL_INT_MESSAGE(1, problems(), "sample offset");
    }
}

void test_acceptsTheEndsOfTheSamplePeriodThatBelongToIt(void)
{
    def.sampleOffset = 0.0;
    TEST_ASSERT_EQUAL_INT(0, problems());
    def.sampleOffset = nextafter(0.1, 0.0);
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_acceptsDiscreteStatesWithoutDiscreteUpdate(void)
{
    def.discreteUpdate = NULL;
    def.sampleTime = 0.0;
    def.sampleOffset = 0.0;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsSampleTimeOrOffsetWithoutDiscreteUpdate(void)
{
    def.discreteUpdate = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());  /* sampleTime 0.1 and sampleOffset 0.05 */
    def.sampleTime = 0.0;
    TEST_ASSERT_EQUAL_INT(1, problems());  /* sampleOffset 0.05 */
}

/***************************************************
 * Time events and event indicators
 ***************************************************/

static void withoutEventIndicators(void)
{
    def.numberOfEventIndicators = 0;
    def.getEventIndicators = NULL;
}

void test_rejectsTimeEventsWithoutEventUpdate(void)
{
    withoutEventIndicators();
    def.eventUpdate = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsEventUpdateWithoutTimeEventsOrEventIndicators(void)
{
    withoutEventIndicators();
    def.getNextTimeEvent = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsAModelWithoutEvents(void)
{
    withoutEventIndicators();
    def.getNextTimeEvent = NULL;
    def.eventUpdate = NULL;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_acceptsEventIndicatorsWithoutTimeEvents(void)
{
    def.getNextTimeEvent = NULL;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsEventIndicatorsWithoutEventUpdate(void)
{
    def.getNextTimeEvent = NULL;
    def.eventUpdate = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsANumberOfEventIndicatorsWithoutTheirFunction(void)
{
    def.getEventIndicators = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsAnEventIndicatorFunctionWithoutTheirNumber(void)
{
    def.numberOfEventIndicators = 0;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsEventsAtTheStepEndWithAFixedStepIntegrator(void)
{
    def.eventLocation = EVENT_AT_STEP_END;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsAnEventLocationThatIsNoMode(void)
{
    def.eventLocation = (eventLocationMode)2;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsEventsAtTheStepEndWithoutEventIndicators(void)
{
    withoutEventIndicators();
    def.eventLocation = EVENT_AT_STEP_END;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsEventsAtTheStepEndWithAnAdaptiveIntegrator(void)
{
    def.integrator = &DORMAND_PRINCE_5;
    def.eventLocation = EVENT_AT_STEP_END;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

/***************************************************
 * Algebraic variables
 ***************************************************/

void test_rejectsANumberOfAlgebraicsWithoutTheirResidual(void)
{
    def.getAlgebraicResidual = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsAnAlgebraicResidualWithoutTheirNumber(void)
{
    /* the table without algebraic variables: they become local variables
       (doubles at the offsets 0 and 8, which lie inside the struct Locals) */
    variables[NODE].role = VAR_LOCAL;
    variables[BRANCH].role = VAR_LOCAL;
    def.numberOfAlgebraics = 0;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsAlgebraicNotAlignedToItsVector(void)
{
    variables[BRANCH].offset = sizeof(double) / 2;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsAlgebraicDeclaredTwice(void)
{
    variables[BRANCH].offset = variables[NODE].offset;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsAlgebraicOutsideItsVector(void)
{
    variables[BRANCH].offset = 2 * sizeof(double);
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsNumberOfAlgebraicsThatDiffersFromTheTable(void)
{
    def.numberOfAlgebraics = 3;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsNominalOfAnAlgebraicThatIsNotPositive(void)
{
    variables[BRANCH].nominal = -1.0;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[BRANCH].nominal = NAN;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[BRANCH].nominal = INFINITY;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsPositiveOrNoNominalOfAnAlgebraic(void)
{
    variables[BRANCH].nominal = 0.0;  /* not set: nominal 1 */
    TEST_ASSERT_EQUAL_INT(0, problems());
    variables[BRANCH].nominal = 1e-3;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_acceptsAlgebraicsWithoutInitialize_whateverTheirInitial(void)
{
    /* an algebraic variable is always published with initial="approx": the
       solution of the algebraic equations replaces its start value, no
       initialize function is needed */
    variables[X1].initial = VAR_EXACT;
    def.initialize = NULL;
    variables[NODE].initial = VAR_APPROX;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsAlgebraicStartValueOutsideItsBounds(void)
{
    variables[NODE].max = (optReal)SOME(0.25);
    TEST_ASSERT_EQUAL_INT(1, problems());
}

/***************************************************
 * Mass matrix (the valid definition has none, and 2 states)
 ***************************************************/

void test_rejectsAMassMatrixFirstStateWithoutAMassMatrix(void)
{
    def.massMatrixFirstState = 1;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsAMassMatrixFirstStateThatIsNoState(void)
{
    def.getMassMatrix = massMatrix;
    def.massMatrixFirstState = 2;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsTheLastStateAsMassMatrixFirstState(void)
{
    def.getMassMatrix = massMatrix;
    def.massMatrixFirstState = 1;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

/***************************************************
 * Enumerations
 ***************************************************/

void test_rejectsDeclaredTypeOnAVariableThatIsNoInteger(void)
{
    variables[GAIN].declaredType = &choice;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsEnumerationWithoutName(void)
{
    choice.name = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsEnumerationWithoutItems(void)
{
    choice.numberOfItems = 0;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsItemWithoutName(void)
{
    choiceItems[1].name = NULL;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsItemNameUsedTwice(void)
{
    choiceItems[1].name = "one";
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsItemValueUsedTwice(void)
{
    choiceItems[0].value = 3;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsTwoTypesWithTheSameName(void)
{
    static const modelEnumerationItem items[] = { { .name = "first", .value = 1 } };
    static const modelEnumeration sameName = { .name = "Choice", .items = items, .numberOfItems = 1 };

    variables[MODE].declaredType = &sameName;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsOneTypeUsedByTwoVariables(void)
{
    variables[MODE].declaredType = &choice;  /* mode starts at 1, an item */
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsStartValueThatIsNoItem(void)
{
    variables[CHOICE_VAR].start = 2;  /* between the items */
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsBoundsOnAnEnumerationVariable(void)
{
    variables[CHOICE_VAR].max = (optReal)SOME(3);
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsComputedEnumerationWithoutStartValue(void)
{
    /* a local publishes no start value, so its start (0, no item) is not checked */
    variables[LEVEL].declaredType = &choice;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

/***************************************************
 * Descriptions
 ***************************************************/

void test_rejectsControlCharacterInADescription(void)
{
    /* an XML parser turns a line break in an attribute into a space */
    def.description = "first line\nsecond line";
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[U].description = "a\tb";
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    choice.description = "\x01";
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    choiceItems[1].description = "x\ry\n";  /* one problem, also for several */
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsNonAsciiDescription(void)
{
    def.description = "Temperatur in \xc2\xb0" "C, W\xc3\xa4rmestrom in W";
    variables[U].description = "\xce\xbc = 0.5";
    TEST_ASSERT_EQUAL_INT(0, problems());
}

/***************************************************
 * Strings
 ***************************************************/

/* A start text of the given length: "aaa...a" */
static char startText[MODEL_STRING_SIZE + 1];
static const char* startTextOfLength(size_t length)
{
    memset(startText, 'a', length);
    startText[length] = '\0';
    return startText;
}

void test_acceptsStringWithoutStartText(void)
{
    variables[NAME].startString = NULL;
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsStringThatIsNoParameter(void)
{
    /* a calculated parameter lives in the parameter block too, so only the role is wrong */
    variables[NAME].role = VAR_CALCULATED_PARAMETER;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsStringOfAnotherSize(void)
{
    variables[NAME].size = MODEL_STRING_SIZE / 2;  /* char name[128] */
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[NAME].size = sizeof(char*);  /* char* name: a pointer, no storage */
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsUnitBoundsNominalAndNumericStartOnAString(void)
{
    variables[NAME].unit = "1";
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[NAME].min = (optReal)SOME(0.0);
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[NAME].max = (optReal)SOME(1.0);
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[NAME].nominal = 1.0;
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[NAME].start = 1.0;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsDeclaredTypeOnAString(void)
{
    variables[NAME].declaredType = &choice;
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsTheLongestStartText(void)
{
    variables[NAME].startString = startTextOfLength(MODEL_STRING_SIZE - 1);
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsStartTextThatDoesNotFit(void)
{
    variables[NAME].startString = startTextOfLength(MODEL_STRING_SIZE);
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsControlCharacterInTheStartText(void)
{
    variables[NAME].startString = "table\t.csv";
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[NAME].startString = "table\n.csv";
    TEST_ASSERT_EQUAL_INT(1, problems());
    setUp();
    variables[NAME].startString = "\x01\x02";  /* one problem, also for several */
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsNonAsciiStartText(void)
{
    /* UTF-8 bytes are >= 0x80 and must not be mistaken for control characters */
    variables[NAME].startString = "Tabelle_\xc3\xa4\xc3\xb6\xc3\xbc.csv";
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_rejectsStartTextOnAVariableThatIsNoString(void)
{
    variables[GAIN].startString = "1.0";
    TEST_ASSERT_EQUAL_INT(1, problems());
}

/***************************************************
 * dependsOn
 ***************************************************/

void test_rejectsDependsOnOfAVariableThatIsNoOutput(void)
{
    variables[U].dependsOn = "w";
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsDependsOnOfALocal(void)
{
    /* locals are not part of the ModelStructure, so they have no dependencies */
    variables[RATIO].dependsOn = "u";
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsDependencyOnALocal(void)
{
    variables[Y].dependsOn = "u ratio";
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsDependsOnOfACalculatedParameter(void)
{
    variables[SCALED].dependsOn = "u";
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsDependencyOnACalculatedParameter(void)
{
    variables[Y].dependsOn = "u scaled";
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsDependencyOnUnknownName(void)
{
    variables[Y].dependsOn = "u no_such_input";
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsDependencyOnAVariableThatIsNoInput(void)
{
    variables[Y].dependsOn = "gain";
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_rejectsDependencyListedTwice(void)
{
    variables[Y].dependsOn = "u w u";
    TEST_ASSERT_EQUAL_INT(1, problems());
}

void test_acceptsEmptyDependencyList(void)
{
    variables[Y].dependsOn = "";
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_acceptsExtraSpacesInTheDependencyList(void)
{
    variables[Y].dependsOn = "  w   u ";
    TEST_ASSERT_EQUAL_INT(0, problems());
}

void test_doesNotMatchAPrefixOfAnInput(void)
{
    /* "u" is an input, "uw" is not */
    variables[Y].dependsOn = "uw";
    TEST_ASSERT_EQUAL_INT(1, problems());
}

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_validDefinitionHasNoProblem);
    RUN_TEST(test_rejectsMissingName);
    RUN_TEST(test_rejectsMissingGuid);
    RUN_TEST(test_rejectsNameThatIsNoIdentifier);
    RUN_TEST(test_rejectsNameThatDiffersFromTheIdentifier);
    RUN_TEST(test_rejectsMissingEquations);
    RUN_TEST(test_rejectsFirstSameAsLastWithoutAdaptive);
    RUN_TEST(test_rejectsMaxStepSizeThatIsNotPositive);
    RUN_TEST(test_rejectsUnitWithoutName);

    RUN_TEST(test_rejectsVariableWithoutName);
    RUN_TEST(test_rejectsNameUsedTwice);
    RUN_TEST(test_rejectsVariableOutsideItsStorageBlock);
    RUN_TEST(test_rejectsLocalOutsideItsStorageBlock);
    RUN_TEST(test_rejectsLocalNameUsedTwice);
    RUN_TEST(test_rejectsCalculatedParameterOutsideTheParameterBlock);
    RUN_TEST(test_rejectsCalculatedParameterWithoutCalculateParameters);
    RUN_TEST(test_acceptsBoundsOnVariablesWithoutStartValue);
    RUN_TEST(test_rejectsStartValueOutsideTheBounds);
    RUN_TEST(test_acceptsStartValueOnTheBounds);

    RUN_TEST(test_rejectsStartOfARealVariableThatIsNotFinite);
    RUN_TEST(test_rejectsBoundsOfARealVariableThatAreNotFinite);
    RUN_TEST(test_rejectsNominalOfARealVariableThatIsNotFinite);
    RUN_TEST(test_rejectsNominalOfARealVariableThatIsNegative);
    RUN_TEST(test_acceptsPositiveOrNoNominalOfARealVariable);
    RUN_TEST(test_acceptsAnyStartOfARealVariableWithoutStartValue);
    RUN_TEST(test_rejectsIntegerValueThatIsNoWholeNumber);
    RUN_TEST(test_rejectsIntegerValueOutsideTheRangeOfInt);
    RUN_TEST(test_rejectsIntegerStartOutsideTheRangeOfInt_inEveryRole);
    RUN_TEST(test_acceptsTheLimitsOfInt);
    RUN_TEST(test_rejectsEnumerationStartThatIsNoWholeNumber_once);

    RUN_TEST(test_rejectsApproxOnAVariableThatIsNoState);
    RUN_TEST(test_rejectsApproxStateWithoutInitialize);
    RUN_TEST(test_acceptsExactStatesWithoutInitialize);
    RUN_TEST(test_rejectsStateNotAlignedToTheStateVector);
    RUN_TEST(test_rejectsStateDeclaredTwice);
    RUN_TEST(test_rejectsUndeclaredState);
    RUN_TEST(test_rejectsNumberOfStatesThatDiffersFromTheTable);
    RUN_TEST(test_rejectsNominalOfAStateThatIsNotPositive);
    RUN_TEST(test_acceptsPositiveOrNoNominalOfAState);
    RUN_TEST(test_acceptsApproxOnADiscreteState);
    RUN_TEST(test_rejectsApproxDiscreteStateWithoutInitialize);
    RUN_TEST(test_rejectsDiscreteStateOutsideItsStorageBlock);
    RUN_TEST(test_rejectsDiscreteUpdateWithoutAValidSampleTime);
    RUN_TEST(test_rejectsSampleOffsetOutsideTheSamplePeriod);
    RUN_TEST(test_acceptsTheEndsOfTheSamplePeriodThatBelongToIt);
    RUN_TEST(test_acceptsDiscreteStatesWithoutDiscreteUpdate);
    RUN_TEST(test_rejectsSampleTimeOrOffsetWithoutDiscreteUpdate);
    RUN_TEST(test_rejectsTimeEventsWithoutEventUpdate);
    RUN_TEST(test_rejectsEventUpdateWithoutTimeEventsOrEventIndicators);
    RUN_TEST(test_acceptsAModelWithoutEvents);
    RUN_TEST(test_acceptsEventIndicatorsWithoutTimeEvents);
    RUN_TEST(test_rejectsEventIndicatorsWithoutEventUpdate);
    RUN_TEST(test_rejectsANumberOfEventIndicatorsWithoutTheirFunction);
    RUN_TEST(test_rejectsAnEventIndicatorFunctionWithoutTheirNumber);
    RUN_TEST(test_acceptsEventsAtTheStepEndWithAFixedStepIntegrator);
    RUN_TEST(test_rejectsAnEventLocationThatIsNoMode);
    RUN_TEST(test_rejectsEventsAtTheStepEndWithoutEventIndicators);
    RUN_TEST(test_rejectsEventsAtTheStepEndWithAnAdaptiveIntegrator);
    RUN_TEST(test_rejectsANumberOfAlgebraicsWithoutTheirResidual);
    RUN_TEST(test_rejectsAnAlgebraicResidualWithoutTheirNumber);
    RUN_TEST(test_rejectsAlgebraicNotAlignedToItsVector);
    RUN_TEST(test_rejectsAlgebraicDeclaredTwice);
    RUN_TEST(test_rejectsAlgebraicOutsideItsVector);
    RUN_TEST(test_rejectsNumberOfAlgebraicsThatDiffersFromTheTable);
    RUN_TEST(test_rejectsNominalOfAnAlgebraicThatIsNotPositive);
    RUN_TEST(test_acceptsPositiveOrNoNominalOfAnAlgebraic);
    RUN_TEST(test_acceptsAlgebraicsWithoutInitialize_whateverTheirInitial);
    RUN_TEST(test_rejectsAlgebraicStartValueOutsideItsBounds);

    RUN_TEST(test_rejectsAMassMatrixFirstStateWithoutAMassMatrix);
    RUN_TEST(test_rejectsAMassMatrixFirstStateThatIsNoState);
    RUN_TEST(test_acceptsTheLastStateAsMassMatrixFirstState);

    RUN_TEST(test_rejectsDeclaredTypeOnAVariableThatIsNoInteger);
    RUN_TEST(test_rejectsEnumerationWithoutName);
    RUN_TEST(test_rejectsEnumerationWithoutItems);
    RUN_TEST(test_rejectsItemWithoutName);
    RUN_TEST(test_rejectsItemNameUsedTwice);
    RUN_TEST(test_rejectsItemValueUsedTwice);
    RUN_TEST(test_rejectsTwoTypesWithTheSameName);
    RUN_TEST(test_acceptsOneTypeUsedByTwoVariables);
    RUN_TEST(test_rejectsStartValueThatIsNoItem);
    RUN_TEST(test_rejectsBoundsOnAnEnumerationVariable);
    RUN_TEST(test_acceptsComputedEnumerationWithoutStartValue);

    RUN_TEST(test_rejectsControlCharacterInADescription);
    RUN_TEST(test_acceptsNonAsciiDescription);

    RUN_TEST(test_acceptsStringWithoutStartText);
    RUN_TEST(test_rejectsStringThatIsNoParameter);
    RUN_TEST(test_rejectsStringOfAnotherSize);
    RUN_TEST(test_rejectsUnitBoundsNominalAndNumericStartOnAString);
    RUN_TEST(test_rejectsDeclaredTypeOnAString);
    RUN_TEST(test_acceptsTheLongestStartText);
    RUN_TEST(test_rejectsStartTextThatDoesNotFit);
    RUN_TEST(test_rejectsControlCharacterInTheStartText);
    RUN_TEST(test_acceptsNonAsciiStartText);
    RUN_TEST(test_rejectsStartTextOnAVariableThatIsNoString);

    RUN_TEST(test_rejectsDependsOnOfAVariableThatIsNoOutput);
    RUN_TEST(test_rejectsDependsOnOfALocal);
    RUN_TEST(test_rejectsDependencyOnALocal);
    RUN_TEST(test_rejectsDependsOnOfACalculatedParameter);
    RUN_TEST(test_rejectsDependencyOnACalculatedParameter);
    RUN_TEST(test_rejectsDependencyOnUnknownName);
    RUN_TEST(test_rejectsDependencyOnAVariableThatIsNoInput);
    RUN_TEST(test_rejectsDependencyListedTwice);
    RUN_TEST(test_acceptsEmptyDependencyList);
    RUN_TEST(test_acceptsExtraSpacesInTheDependencyList);
    RUN_TEST(test_doesNotMatchAPrefixOfAnInput);

    return UNITY_END();
}
