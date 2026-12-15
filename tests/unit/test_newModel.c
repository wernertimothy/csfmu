#include <math.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"

/* A test model that uses every variable type and every role */
typedef struct { double gain; int mode; bool enabled; double internal; } Params;
typedef struct { double u; bool reset; } Inputs;
typedef struct { double y; int count; } Outputs;
typedef struct { double ratio; int level; bool saturated; } Locals;
typedef struct { double x1; double x2; } States;
typedef struct { double cache; int counter; } Internals;

static void stateEquation(modelInstance* m) { (void)m; }
static void outputEquation(modelInstance* m) { (void)m; }

/* Deliberately not grouped by role: the order of the table is free */
static const modelVariable VARIABLES[] = {
    { OUTPUT(y) },
    { PARAM(gain),    .start = 2.5 },
    { STATE(x2),      .start = -1.0, .nominal = 5.0 },
    { INPUT(reset),   .start = 1 },
    { PARAM(mode),    .start = 3 },
    { INPUT(u),       .start = 0.5 },
    { STATE_AS(x1, "first_state"), .start = 4.0 },
    { PARAM(enabled), .start = 1 },
    { OUTPUT(count) },
    { LOCAL_AS(ratio, "ratio_value") },
    { LOCAL(level),   .start = 7 },
    { LOCAL(saturated) },
};

static const modelDefinition DEFINITION = {
    .name                = "test_model",
    .variables           = VARIABLES,
    .numberOfVariables   = ARRAY_LEN(VARIABLES),
    .sizeOfParams        = sizeof(Params),
    .sizeOfInputs        = sizeof(Inputs),
    .sizeOfOutputs       = sizeof(Outputs),
    .sizeOfLocals        = sizeof(Locals),
    .sizeOfInternals     = sizeof(Internals),
    .numberOfStates      = NUMBER_OF_DOUBLES(States),
    .getStateDerivatives = stateEquation,
    .getOutputs          = outputEquation,
    .integrator          = &FORWARD_EULER,
    .defaultExperiment   = { .tolerance = 1e-4 },
};

/* A model without parameters, inputs, outputs, locals and internals */
static const modelDefinition ONLY_STATES = { .numberOfStates = 2 };

/* An integrator that asks for the work memory of the Jacobian (.needsJacobian) */
static simStatus noStep(modelInstance* m, double hMax, double* hTaken) {
    (void)m;
    *hTaken = hMax;
    return SIM_ERROR;
}
static const integratorDef WITH_JACOBIAN = { .name = "with Jacobian", .step = noStep, .needsJacobian = true };
static const modelDefinition JACOBIAN_STATES = { .numberOfStates = 2, .integrator = &WITH_JACOBIAN };
static const modelDefinition JACOBIAN_NO_STATES = { .sizeOfParams = sizeof(Params), .integrator = &WITH_JACOBIAN };

/* A model without states */
static const modelDefinition NO_STATES = { .sizeOfParams = sizeof(Params) };

/* A model that consists of nothing but its internals */
static const modelDefinition ONLY_INTERNALS = { .sizeOfInternals = sizeof(Internals) };

static modelInstance* model;

void setUp(void) {
    model = newModel(&DEFINITION);
}

void tearDown(void) {
    freeModel(model);
}

void test_newModel_allocatesMemory(void) {
    TEST_ASSERT_NOT_NULL(model);
    TEST_ASSERT_NOT_NULL(model->params);
    TEST_ASSERT_NOT_NULL(model->inputs);
    TEST_ASSERT_NOT_NULL(model->outputs);
    TEST_ASSERT_NOT_NULL(model->locals);
    TEST_ASSERT_NOT_NULL(model->internals);
    TEST_ASSERT_NOT_NULL(model->states);
    TEST_ASSERT_NOT_NULL(model->stateDerivatives);
    TEST_ASSERT_NOT_NULL(model->stateNominals);
    /* the work memory is what the integrator needs: FORWARD_EULER needs none
       (RUNGE_KUTTA_4 gets its 4 vectors, see test_rungeKutta4.c) */
    TEST_ASSERT_NULL(model->scratch);
    /* FORWARD_EULER keeps nothing from step to step (an integrator that does
       gets its state, see test_modelData.c) */
    TEST_ASSERT_NULL(model->integratorState);
    /* the work memory of the Jacobian only for an integrator that needs it:
       FORWARD_EULER does not (see test_newModel_allocatesTheJacobianMemory...) */
    TEST_ASSERT_NULL(model->jacobian);
    TEST_ASSERT_NULL(model->iterationMatrix);
    TEST_ASSERT_NULL(model->pivots);
    TEST_ASSERT_NULL(model->jacobianScratch);
    TEST_ASSERT_NULL(model->timeDerivative);
}

void test_newModel_allocatesTheJacobianMemory_onlyForAnIntegratorThatNeedsIt(void) {
    modelInstance* m = newModel(&JACOBIAN_STATES);

    TEST_ASSERT_NOT_NULL(m);
    TEST_ASSERT_NOT_NULL(m->jacobian);
    TEST_ASSERT_NOT_NULL(m->iterationMatrix);
    TEST_ASSERT_NOT_NULL(m->pivots);
    TEST_ASSERT_NOT_NULL(m->jacobianScratch);
    TEST_ASSERT_NOT_NULL(m->timeDerivative);
    /* sized for nx = 2 (the sanitizers check the last elements) */
    m->jacobian[3] = m->iterationMatrix[3] = 1.0;
    m->pivots[1] = 1;
    m->jacobianScratch[1] = m->timeDerivative[1] = 1.0;
    freeModel(m);

    /* nothing to allocate without states */
    m = newModel(&JACOBIAN_NO_STATES);
    TEST_ASSERT_NOT_NULL(m);
    TEST_ASSERT_NULL(m->jacobian);
    TEST_ASSERT_NULL(m->iterationMatrix);
    TEST_ASSERT_NULL(m->timeDerivative);
    freeModel(m);
}

void test_newModel_returnsNullWithoutDefinition(void) {
    TEST_ASSERT_NULL(newModel(NULL));
}

void test_newModel_keepsDefinition(void) {
    TEST_ASSERT_EQUAL_PTR(&DEFINITION, model->def);
}

void test_newModel_bindsFunctionPointers(void) {
    TEST_ASSERT_TRUE(model->getStateDerivatives == stateEquation);
    TEST_ASSERT_TRUE(model->getOutputs == outputEquation);
    TEST_ASSERT_TRUE(model->integrator == &FORWARD_EULER);
    TEST_ASSERT_NULL(model->getJacobian);  /* no Jacobian: finite differences */
    TEST_ASSERT_NULL(model->getTimeDerivative);  /* no time derivative: finite differences */
    TEST_ASSERT_NULL(model->getOutputDirectionalDerivative);  /* none of its own: finite differences */
}

void test_newModel_appliesStartValuesOfAllTypes(void) {
    const Params* p  = model->params;
    const Inputs* in = model->inputs;
    const States* x  = (const States*)model->states;

    TEST_ASSERT_EQUAL_DOUBLE(2.5, p->gain);
    TEST_ASSERT_EQUAL_INT(3, p->mode);
    TEST_ASSERT_TRUE(p->enabled);
    TEST_ASSERT_EQUAL_DOUBLE(0.5, in->u);
    TEST_ASSERT_TRUE(in->reset);
    TEST_ASSERT_EQUAL_DOUBLE(4.0, x->x1);
    TEST_ASSERT_EQUAL_DOUBLE(-1.0, x->x2);
}

void test_newModel_zeroesEverythingWithoutStartValue(void) {
    const Params*    p         = model->params;
    const Outputs*   out       = model->outputs;
    const Locals*    locals    = model->locals;
    const Internals* internals = model->internals;

    TEST_ASSERT_EQUAL_DOUBLE(0.0, model->time);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, p->internal);  /* not published */
    TEST_ASSERT_EQUAL_DOUBLE(0.0, out->y);
    TEST_ASSERT_EQUAL_INT(0, out->count);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, model->stateDerivatives[0]);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, model->stateDerivatives[1]);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, locals->ratio);
    TEST_ASSERT_FALSE(locals->saturated);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, internals->cache);  /* internals have no start values */
    TEST_ASSERT_EQUAL_INT(0, internals->counter);
}

void test_newModel_statesAreAVectorOfDoubles(void) {
    /* The struct States is a view on the state vector */
    TEST_ASSERT_EQUAL_DOUBLE(4.0, model->states[0]);
    TEST_ASSERT_EQUAL_DOUBLE(-1.0, model->states[1]);
}

void test_newModel_handlesEmptyBlocks(void) {
    modelInstance* m = newModel(&ONLY_STATES);

    TEST_ASSERT_NOT_NULL(m);
    TEST_ASSERT_NULL(m->params);
    TEST_ASSERT_NULL(m->inputs);
    TEST_ASSERT_NULL(m->outputs);
    TEST_ASSERT_NULL(m->locals);
    TEST_ASSERT_NULL(m->internals);
    TEST_ASSERT_NOT_NULL(m->states);

    freeModel(m);
}

void test_newModel_handlesModelWithoutStates(void) {
    modelInstance* m = newModel(&NO_STATES);

    TEST_ASSERT_NOT_NULL(m);
    TEST_ASSERT_NOT_NULL(m->params);
    TEST_ASSERT_NULL(m->states);
    TEST_ASSERT_NULL(m->stateDerivatives);
    TEST_ASSERT_NULL(m->stateNominals);
    TEST_ASSERT_NULL(m->scratch);
    TEST_ASSERT_NULL(m->jacobian);
    TEST_ASSERT_NULL(m->iterationMatrix);
    TEST_ASSERT_NULL(m->pivots);
    TEST_ASSERT_NULL(m->jacobianScratch);
    TEST_ASSERT_NULL(m->timeDerivative);

    freeModel(m);
}

void test_resetModel_restoresStartValues(void) {
    Params*    p         = model->params;
    Inputs*    in        = model->inputs;
    Outputs*   out       = model->outputs;
    Locals*    locals    = model->locals;
    Internals* internals = model->internals;

    /* arrange: change everything */
    model->time = 99.0;
    model->relTol = 99.0;
    p->gain = 99.0;
    p->mode = 99;
    p->enabled = false;
    p->internal = 99.0;
    in->u = 99.0;
    out->count = 99;
    model->states[0] = 99.0;
    model->stateDerivatives[1] = 99.0;
    locals->ratio = 99.0;
    locals->level = 99;
    locals->saturated = true;
    internals->cache = 99.0;
    internals->counter = 99;
    model->integrator = NULL;

    /* act */
    resetModel(model);

    /* assert */
    TEST_ASSERT_EQUAL_DOUBLE(0.0, model->time);
    TEST_ASSERT_EQUAL_DOUBLE(1e-4, model->relTol);
    TEST_ASSERT_EQUAL_DOUBLE(2.5, p->gain);
    TEST_ASSERT_EQUAL_INT(3, p->mode);
    TEST_ASSERT_TRUE(p->enabled);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, p->internal);
    TEST_ASSERT_EQUAL_DOUBLE(0.5, in->u);
    TEST_ASSERT_EQUAL_INT(0, out->count);
    TEST_ASSERT_EQUAL_DOUBLE(4.0, model->states[0]);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, model->stateDerivatives[1]);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, locals->ratio);
    TEST_ASSERT_EQUAL_INT(7, locals->level);  /* the start value, like any other variable */
    TEST_ASSERT_FALSE(locals->saturated);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, internals->cache);
    TEST_ASSERT_EQUAL_INT(0, internals->counter);
    TEST_ASSERT_TRUE(model->integrator == &FORWARD_EULER);
}

void test_resetModel_handlesNull(void) {
    resetModel(NULL);
    TEST_ASSERT_TRUE(1);
}

void test_variableMacros_deriveNameTypeAndRole(void) {
    /* { PARAM(mode) } is entry 4 of the table */
    TEST_ASSERT_EQUAL_STRING("mode", VARIABLES[4].name);
    TEST_ASSERT_EQUAL_INT(VAR_INTEGER, VARIABLES[4].type);
    TEST_ASSERT_EQUAL_INT(VAR_PARAMETER, VARIABLES[4].role);

    /* { INPUT(reset) } is entry 3 */
    TEST_ASSERT_EQUAL_INT(VAR_BOOLEAN, VARIABLES[3].type);
    TEST_ASSERT_EQUAL_INT(VAR_INPUT, VARIABLES[3].role);

    /* { STATE_AS(x1, "first_state") } is entry 6 */
    TEST_ASSERT_EQUAL_STRING("first_state", VARIABLES[6].name);
    TEST_ASSERT_EQUAL_INT(VAR_REAL, VARIABLES[6].type);
    TEST_ASSERT_EQUAL_INT(VAR_STATE, VARIABLES[6].role);

    /* { LOCAL_AS(ratio, "ratio_value") } is entry 9, { LOCAL(level) } entry 10,
     * { LOCAL(saturated) } entry 11 */
    TEST_ASSERT_EQUAL_STRING("ratio_value", VARIABLES[9].name);
    TEST_ASSERT_EQUAL_INT(VAR_REAL, VARIABLES[9].type);
    TEST_ASSERT_EQUAL_INT(VAR_LOCAL, VARIABLES[9].role);
    TEST_ASSERT_EQUAL_STRING("level", VARIABLES[10].name);
    TEST_ASSERT_EQUAL_INT(VAR_INTEGER, VARIABLES[10].type);
    TEST_ASSERT_EQUAL_INT(VAR_LOCAL, VARIABLES[10].role);
    TEST_ASSERT_EQUAL_INT(VAR_BOOLEAN, VARIABLES[11].type);
    TEST_ASSERT_EQUAL_INT(VAR_LOCAL, VARIABLES[11].role);
}

void test_modelVariableAddress_pointsToTheStructField(void) {
    Params*  p   = model->params;
    Inputs*  in  = model->inputs;
    Outputs* out = model->outputs;
    Locals*  loc = model->locals;

    TEST_ASSERT_EQUAL_PTR(&out->y,           modelVariableAddress(model, 0));
    TEST_ASSERT_EQUAL_PTR(&p->gain,          modelVariableAddress(model, 1));
    TEST_ASSERT_EQUAL_PTR(&model->states[1], modelVariableAddress(model, 2));
    TEST_ASSERT_EQUAL_PTR(&in->reset,        modelVariableAddress(model, 3));
    TEST_ASSERT_EQUAL_PTR(&p->mode,          modelVariableAddress(model, 4));
    TEST_ASSERT_EQUAL_PTR(&model->states[0], modelVariableAddress(model, 6));
    TEST_ASSERT_EQUAL_PTR(&out->count,       modelVariableAddress(model, 8));
    TEST_ASSERT_EQUAL_PTR(&loc->ratio,       modelVariableAddress(model, 9));
    TEST_ASSERT_EQUAL_PTR(&loc->level,       modelVariableAddress(model, 10));
    TEST_ASSERT_EQUAL_PTR(&loc->saturated,   modelVariableAddress(model, 11));
}

void test_modelVariableAddress_rejectsInvalidArguments(void) {
    TEST_ASSERT_NULL(modelVariableAddress(model, ARRAY_LEN(VARIABLES)));
    TEST_ASSERT_NULL(modelVariableAddress(NULL, 0));
}

void test_newModel_usesTheSuggestedTolerance(void) {
    TEST_ASSERT_EQUAL_DOUBLE(1e-4, model->relTol);
}

void test_newModel_fallsBackToTheDefaultTolerance(void) {
    /* ONLY_STATES suggests no tolerance */
    modelInstance* m = newModel(&ONLY_STATES);

    TEST_ASSERT_EQUAL_DOUBLE(MODEL_DEFAULT_TOLERANCE, m->relTol);

    freeModel(m);
}

void test_modelDefaultTolerance_handlesNull(void) {
    TEST_ASSERT_EQUAL_DOUBLE(MODEL_DEFAULT_TOLERANCE, modelDefaultTolerance(NULL));
}

void test_newModel_allocatesTheRollbackBuffer(void) {
    /* stepStart holds a full copy of the model data, even for a model that
     * consists of nothing but its time and tolerance */
    static const modelDefinition EMPTY = { 0 };
    const modelDefinition* definitions[] = { &DEFINITION, &ONLY_STATES, &NO_STATES, &ONLY_INTERNALS, &EMPTY };

    for (size_t k = 0; k < ARRAY_LEN(definitions); k++) {
        modelInstance* m = newModel(definitions[k]);
        TEST_ASSERT_NOT_NULL(m);
        TEST_ASSERT_NOT_NULL(m->stepStart);

        /* A step can be rolled back through the buffer */
        m->time = 1.0;
        saveModelData(m, m->stepStart);
        m->time = 2.0;
        restoreModelData(m, m->stepStart);
        TEST_ASSERT_EQUAL_DOUBLE(1.0, m->time);

        freeModel(m);
    }
}

void test_modelStateNominal_isTheNominalOfTheState(void) {
    /* x2 is the second double of States */
    TEST_ASSERT_EQUAL_DOUBLE(5.0, modelStateNominal(&DEFINITION, 1));
}

void test_modelStateNominal_isOneWithoutNominal(void) {
    TEST_ASSERT_EQUAL_DOUBLE(1.0, modelStateNominal(&DEFINITION, 0));    /* first_state: no nominal */
    TEST_ASSERT_EQUAL_DOUBLE(1.0, modelStateNominal(&DEFINITION, 2));    /* no such state */
    TEST_ASSERT_EQUAL_DOUBLE(1.0, modelStateNominal(&ONLY_STATES, 0));   /* no variable table */
    TEST_ASSERT_EQUAL_DOUBLE(1.0, modelStateNominal(NULL, 0));
}

void test_modelStateNominal_isOneForANominalThatIsNotPositive(void) {
    /* The build refuses these; a definition that bypasses it gets 1 */
    static const double NOMINALS[] = { -2.0, NAN };
    for (size_t k = 0; k < ARRAY_LEN(NOMINALS); k++) {
        modelVariable variables[] = { { STATE(x1), .nominal = NOMINALS[k] } };
        modelDefinition def = { .variables = variables, .numberOfVariables = 1, .numberOfStates = 1 };
        TEST_ASSERT_EQUAL_DOUBLE(1.0, modelStateNominal(&def, 0));
    }
}

void test_newModel_takesTheNominalOfEveryState(void) {
    /* the nominal of each state as modelStateNominal() gives it: x1 (published
       as first_state) has none, which means 1, x2 has 5 */
    TEST_ASSERT_EQUAL_DOUBLE(1.0, model->stateNominals[0]);
    TEST_ASSERT_EQUAL_DOUBLE(5.0, model->stateNominals[1]);

    /* without a variable table every state has the nominal 1 */
    modelInstance* m = newModel(&ONLY_STATES);
    TEST_ASSERT_NOT_NULL(m);
    TEST_ASSERT_EQUAL_DOUBLE(1.0, m->stateNominals[0]);
    TEST_ASSERT_EQUAL_DOUBLE(1.0, m->stateNominals[1]);
    freeModel(m);
}

void test_resetModel_keepsTheStateNominals(void) {
    /* they follow from the definition, which a reset does not change */
    resetModel(model);

    TEST_ASSERT_EQUAL_DOUBLE(1.0, model->stateNominals[0]);
    TEST_ASSERT_EQUAL_DOUBLE(5.0, model->stateNominals[1]);
}

int main(void) {
    UNITY_BEGIN();

    RUN_TEST(test_newModel_allocatesMemory);
    RUN_TEST(test_newModel_allocatesTheJacobianMemory_onlyForAnIntegratorThatNeedsIt);
    RUN_TEST(test_newModel_returnsNullWithoutDefinition);
    RUN_TEST(test_newModel_keepsDefinition);
    RUN_TEST(test_newModel_bindsFunctionPointers);
    RUN_TEST(test_newModel_appliesStartValuesOfAllTypes);
    RUN_TEST(test_newModel_zeroesEverythingWithoutStartValue);
    RUN_TEST(test_newModel_statesAreAVectorOfDoubles);
    RUN_TEST(test_newModel_handlesEmptyBlocks);
    RUN_TEST(test_newModel_handlesModelWithoutStates);
    RUN_TEST(test_newModel_allocatesTheRollbackBuffer);
    RUN_TEST(test_newModel_usesTheSuggestedTolerance);
    RUN_TEST(test_newModel_fallsBackToTheDefaultTolerance);
    RUN_TEST(test_modelDefaultTolerance_handlesNull);
    RUN_TEST(test_resetModel_restoresStartValues);
    RUN_TEST(test_resetModel_handlesNull);
    RUN_TEST(test_variableMacros_deriveNameTypeAndRole);
    RUN_TEST(test_modelVariableAddress_pointsToTheStructField);
    RUN_TEST(test_modelVariableAddress_rejectsInvalidArguments);
    RUN_TEST(test_modelStateNominal_isTheNominalOfTheState);
    RUN_TEST(test_modelStateNominal_isOneWithoutNominal);
    RUN_TEST(test_modelStateNominal_isOneForANominalThatIsNotPositive);
    RUN_TEST(test_newModel_takesTheNominalOfEveryState);
    RUN_TEST(test_resetModel_keepsTheStateNominals);

    return UNITY_END();
}
