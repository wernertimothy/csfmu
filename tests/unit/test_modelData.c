#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"

/* A test model that uses every variable type and every role */
typedef struct { double gain; int mode; bool enabled; } Params;
typedef struct { double u; bool reset; } Inputs;
typedef struct { double y; int count; } Outputs;
typedef struct { double ratio; int level; bool saturated; } Locals;
typedef struct { double x1; double x2; } States;
typedef struct { double cache; int counter; bool flag; double table[4]; } Internals;

static void stateEquation(modelInstance* m) { (void)m; }
static void outputEquation(modelInstance* m) { (void)m; }

static const modelVariable VARIABLES[] = {
    { PARAM(gain),    .start = 2.5 },
    { PARAM(mode),    .start = 3 },
    { PARAM(enabled), .start = 1 },
    { INPUT(u),       .start = 0.5 },
    { INPUT(reset),   .start = 1 },
    { OUTPUT(y) },
    { OUTPUT(count) },
    { LOCAL(ratio) },
    { LOCAL(level) },
    { LOCAL(saturated) },
    { STATE(x1),      .start = 4.0 },
    { STATE(x2),      .start = -1.0 },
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
};

/* A model without parameters, inputs, outputs, locals and internals */
static const modelDefinition ONLY_STATES = { .numberOfStates = 2 };

/* A model that consists of nothing but its internals */
static const modelDefinition ONLY_INTERNALS = { .sizeOfInternals = sizeof(Internals) };

/* An integrator that keeps memory from step to step (it is never stepped here) */
typedef struct { double stepSizeGuess; int rejections; } IntegratorState;

static const integratorDef WITH_STATE = {
    .name        = "integrator with state",
    .step        = NULL,
    .sizeOfState = sizeof(IntegratorState),
};

/* The model of the other tests, integrated by WITH_STATE */
static const modelDefinition WITH_INTEGRATOR_STATE = {
    .name                = "test_model_with_integrator_state",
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
    .integrator          = &WITH_STATE,
};

/* A model with discrete states of every type: without an update (not
   sampled) and with one (sampled) */
typedef struct { double held; int count; bool armed; } DiscreteStates;

static simStatus discreteUpdate(modelInstance* m) { (void)m; return SIM_OK; }

static const modelVariable DISCRETE_VARIABLES[] = {
    { STATE(x1),             .start = 4.0 },
    { STATE(x2),             .start = -1.0 },
    { DISCRETE_STATE(held),  .start = 0.5 },
    { DISCRETE_STATE(count), .start = 7 },
    { DISCRETE_STATE(armed), .start = 1 },
};

static const modelDefinition WITH_DISCRETE_STATES = {
    .name                 = "test_model_with_discrete_states",
    .variables            = DISCRETE_VARIABLES,
    .numberOfVariables    = ARRAY_LEN(DISCRETE_VARIABLES),
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    .numberOfStates       = NUMBER_OF_DOUBLES(States),
    .getStateDerivatives  = stateEquation,
    .getOutputs           = outputEquation,
    .integrator           = &FORWARD_EULER,
};

static const modelDefinition SAMPLED = {
    .name                 = "test_model_sampled",
    .variables            = DISCRETE_VARIABLES,
    .numberOfVariables    = ARRAY_LEN(DISCRETE_VARIABLES),
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    .numberOfStates       = NUMBER_OF_DOUBLES(States),
    .getStateDerivatives  = stateEquation,
    .getOutputs           = outputEquation,
    .integrator           = &FORWARD_EULER,
    .discreteUpdate       = discreteUpdate,
    .sampleTime           = 0.1,
    .sampleOffset         = 0.05,
};

/* The model with discrete states, sampled and with three event indicators
   (never evaluated here) */
static void eventIndicators(modelInstance* m) { (void)m; }

static const modelDefinition WITH_EVENT_INDICATORS = {
    .name                    = "test_model_with_event_indicators",
    .variables               = DISCRETE_VARIABLES,
    .numberOfVariables       = ARRAY_LEN(DISCRETE_VARIABLES),
    .sizeOfDiscreteStates    = sizeof(DiscreteStates),
    .numberOfStates          = NUMBER_OF_DOUBLES(States),
    .getStateDerivatives     = stateEquation,
    .getOutputs              = outputEquation,
    .integrator              = &FORWARD_EULER,
    .discreteUpdate          = discreteUpdate,
    .sampleTime              = 0.1,
    .sampleOffset            = 0.05,
    .eventUpdate             = discreteUpdate,
    .numberOfEventIndicators = 3,
    .getEventIndicators      = eventIndicators,
};

/* The model with event indicators and two algebraic variables, one with a
   nominal (their equations are never solved here) */
typedef struct { double a1; double a2; } Algebraics;

static void algebraicResidual(modelInstance* m) { (void)m; }

static const modelVariable ALGEBRAIC_VARIABLES[] = {
    { STATE(x1),             .start = 4.0 },
    { STATE(x2),             .start = -1.0 },
    { DISCRETE_STATE(held),  .start = 0.5 },
    { DISCRETE_STATE(count), .start = 7 },
    { DISCRETE_STATE(armed), .start = 1 },
    { ALGEBRAIC(a1),         .start = 0.25 },
    { ALGEBRAIC(a2),         .start = -3.0, .nominal = 100.0 },
};

static const modelDefinition WITH_ALGEBRAICS = {
    .name                    = "test_model_with_algebraic_variables",
    .variables               = ALGEBRAIC_VARIABLES,
    .numberOfVariables       = ARRAY_LEN(ALGEBRAIC_VARIABLES),
    .sizeOfDiscreteStates    = sizeof(DiscreteStates),
    .numberOfStates          = NUMBER_OF_DOUBLES(States),
    .getStateDerivatives     = stateEquation,
    .getOutputs              = outputEquation,
    .integrator              = &FORWARD_EULER,
    .discreteUpdate          = discreteUpdate,
    .sampleTime              = 0.1,
    .sampleOffset            = 0.05,
    .eventUpdate             = discreteUpdate,
    .numberOfEventIndicators = 3,
    .getEventIndicators      = eventIndicators,
    .numberOfAlgebraics      = NUMBER_OF_DOUBLES(Algebraics),
    .getAlgebraicResidual    = algebraicResidual,
};

static modelInstance* model;
static void* buffer;

void setUp(void) {
    model = newModel(&DEFINITION);
    buffer = malloc(modelDataSize(&DEFINITION));
}

void tearDown(void) {
    free(buffer);
    freeModel(model);
}

/* Give every variable a value that differs from its start value */
static void changeEverything(modelInstance* m) {
    Params*  p   = m->params;
    Inputs*  in  = m->inputs;
    Outputs* out = m->outputs;
    Locals*  locals = m->locals;
    Internals* internals = m->internals;

    m->time = 100.0;
    m->relTol = 1e-3;
    p->gain = 99.0;
    p->mode = 98;
    p->enabled = false;
    in->u = 97.0;
    in->reset = false;
    out->y = 96.0;
    out->count = 95;
    locals->ratio = 87.0;
    locals->level = 86;
    locals->saturated = true;
    m->states[0] = 94.0;
    m->states[1] = 93.0;
    m->stateDerivatives[0] = 92.0;
    m->stateDerivatives[1] = 91.0;
    internals->cache = 90.0;
    internals->counter = 89;
    internals->flag = true;
    for (size_t k = 0; k < ARRAY_LEN(internals->table); k++) {
        internals->table[k] = 88.0 - (double)k;
    }
    m->initialGuess[0] = 85.0;
    m->initialGuess[1] = 84.0;
    m->hasInitialGuess = true;
}

/* The internals as changeEverything() leaves them */
static void assertInternalsChanged(const modelInstance* m) {
    const Internals* internals = m->internals;

    TEST_ASSERT_EQUAL_DOUBLE(90.0, internals->cache);
    TEST_ASSERT_EQUAL_INT(89, internals->counter);
    TEST_ASSERT_TRUE(internals->flag);
    for (size_t k = 0; k < ARRAY_LEN(internals->table); k++) {
        TEST_ASSERT_EQUAL_DOUBLE(88.0 - (double)k, internals->table[k]);
    }
}

void test_modelDataSize_isTheSumOfAllBlocks(void) {
    /* time, tolerance, the blocks, states, state derivatives, initial guesses and hasInitialGuess */
    size_t expected = 2 * sizeof(double) + sizeof(Params) + sizeof(Inputs) + sizeof(Outputs) + 3 * sizeof(States) +
                      sizeof(Internals) + sizeof(Locals) + sizeof(bool);
    TEST_ASSERT_EQUAL_size_t(expected, modelDataSize(&DEFINITION));
}

void test_modelDataSize_handlesEmptyBlocks(void) {
    /* time, tolerance, 2 states, 2 state derivatives, 2 initial guesses and hasInitialGuess */
    TEST_ASSERT_EQUAL_size_t(8 * sizeof(double) + sizeof(bool), modelDataSize(&ONLY_STATES));
}

void test_modelDataSize_handlesNull(void) {
    TEST_ASSERT_EQUAL_size_t(0, modelDataSize(NULL));
}

void test_restoreModelData_bringsBackEveryBlock(void) {
    const Params*  p   = model->params;
    const Inputs*  in  = model->inputs;
    const Outputs* out = model->outputs;
    const Locals*  locals = model->locals;

    /* arrange: snapshot of a changed model, then back to start values */
    changeEverything(model);
    saveModelData(model, buffer);
    resetModel(model);

    /* act */
    restoreModelData(model, buffer);

    /* assert */
    TEST_ASSERT_EQUAL_DOUBLE(100.0, model->time);
    TEST_ASSERT_EQUAL_DOUBLE(1e-3, model->relTol);
    TEST_ASSERT_EQUAL_DOUBLE(99.0, p->gain);
    TEST_ASSERT_EQUAL_INT(98, p->mode);
    TEST_ASSERT_FALSE(p->enabled);
    TEST_ASSERT_EQUAL_DOUBLE(97.0, in->u);
    TEST_ASSERT_FALSE(in->reset);
    TEST_ASSERT_EQUAL_DOUBLE(96.0, out->y);
    TEST_ASSERT_EQUAL_INT(95, out->count);
    TEST_ASSERT_EQUAL_DOUBLE(87.0, locals->ratio);
    TEST_ASSERT_EQUAL_INT(86, locals->level);
    TEST_ASSERT_TRUE(locals->saturated);
    TEST_ASSERT_EQUAL_DOUBLE(94.0, model->states[0]);
    TEST_ASSERT_EQUAL_DOUBLE(93.0, model->states[1]);
    TEST_ASSERT_EQUAL_DOUBLE(92.0, model->stateDerivatives[0]);
    TEST_ASSERT_EQUAL_DOUBLE(91.0, model->stateDerivatives[1]);
    assertInternalsChanged(model);
    TEST_ASSERT_EQUAL_DOUBLE(85.0, model->initialGuess[0]);
    TEST_ASSERT_EQUAL_DOUBLE(84.0, model->initialGuess[1]);
    TEST_ASSERT_TRUE(model->hasInitialGuess);
}

void test_saveModelData_doesNotChangeTheModel(void) {
    const Params* p = model->params;

    saveModelData(model, buffer);

    TEST_ASSERT_EQUAL_DOUBLE(2.5, p->gain);
    TEST_ASSERT_EQUAL_DOUBLE(4.0, model->states[0]);
}

void test_modelData_canBeRestoredIntoAnotherInstance(void) {
    modelInstance* other = newModel(&DEFINITION);
    const Params* p = other->params;

    changeEverything(model);
    saveModelData(model, buffer);
    restoreModelData(other, buffer);

    TEST_ASSERT_EQUAL_DOUBLE(100.0, other->time);
    TEST_ASSERT_EQUAL_DOUBLE(1e-3, other->relTol);
    TEST_ASSERT_EQUAL_DOUBLE(99.0, p->gain);
    TEST_ASSERT_EQUAL_DOUBLE(93.0, other->states[1]);
    TEST_ASSERT_EQUAL_INT(86, ((const Locals*)other->locals)->level);
    assertInternalsChanged(other);
    TEST_ASSERT_EQUAL_DOUBLE(84.0, other->initialGuess[1]);
    TEST_ASSERT_TRUE(other->hasInitialGuess);

    freeModel(other);
}

void test_resetModel_zeroesTheInternals(void) {
    const Internals* internals = model->internals;

    changeEverything(model);
    resetModel(model);

    TEST_ASSERT_EQUAL_DOUBLE(0.0, internals->cache);
    TEST_ASSERT_EQUAL_INT(0, internals->counter);
    TEST_ASSERT_FALSE(internals->flag);
    for (size_t k = 0; k < ARRAY_LEN(internals->table); k++) {
        TEST_ASSERT_EQUAL_DOUBLE(0.0, internals->table[k]);
    }
}

void test_resetModel_keepsTheInternalsBlock(void) {
    /* The block is zeroed in place, so pointers to it stay valid */
    void* before = model->internals;

    resetModel(model);

    TEST_ASSERT_EQUAL_PTR(before, model->internals);
}

void test_modelData_handlesAModelWithOnlyInternals(void) {
    modelInstance* m = newModel(&ONLY_INTERNALS);
    void* data = malloc(modelDataSize(&ONLY_INTERNALS));
    Internals* internals = m->internals;

    /* time, tolerance, the internals and hasInitialGuess */
    TEST_ASSERT_EQUAL_size_t(2 * sizeof(double) + sizeof(Internals) + sizeof(bool), modelDataSize(&ONLY_INTERNALS));

    internals->counter = 7;
    internals->table[3] = 0.25;
    saveModelData(m, data);
    resetModel(m);
    TEST_ASSERT_EQUAL_INT(0, internals->counter);
    restoreModelData(m, data);

    TEST_ASSERT_EQUAL_INT(7, internals->counter);
    TEST_ASSERT_EQUAL_DOUBLE(0.25, internals->table[3]);

    free(data);
    freeModel(m);
}

void test_modelData_handlesEmptyBlocks(void) {
    modelInstance* m = newModel(&ONLY_STATES);
    void* data = malloc(modelDataSize(&ONLY_STATES));

    TEST_ASSERT_NULL(m->internals);
    TEST_ASSERT_NULL(m->locals);

    m->time = 0.5;
    m->relTol = 1e-9;
    m->states[0] = 1.0;
    m->states[1] = 2.0;
    saveModelData(m, data);
    m->time = 0.0;
    m->relTol = 0.0;
    m->states[0] = 0.0;
    m->states[1] = 0.0;
    restoreModelData(m, data);

    TEST_ASSERT_EQUAL_DOUBLE(0.5, m->time);
    TEST_ASSERT_EQUAL_DOUBLE(1e-9, m->relTol);
    TEST_ASSERT_EQUAL_DOUBLE(1.0, m->states[0]);
    TEST_ASSERT_EQUAL_DOUBLE(2.0, m->states[1]);

    free(data);
    freeModel(m);
}

void test_modelDataSize_includesTheIntegratorState(void) {
    TEST_ASSERT_EQUAL_size_t(modelDataSize(&DEFINITION) + sizeof(IntegratorState),
                             modelDataSize(&WITH_INTEGRATOR_STATE));
}

void test_integratorState_isPartOfTheModelData(void) {
    modelInstance* m = newModel(&WITH_INTEGRATOR_STATE);
    void* data = malloc(modelDataSize(&WITH_INTEGRATOR_STATE));
    IntegratorState* state = m->integratorState;

    TEST_ASSERT_NOT_NULL(state);
    changeEverything(m);
    state->stepSizeGuess = 0.125;
    state->rejections = 3;
    saveModelData(m, data);
    resetModel(m);
    restoreModelData(m, data);

    TEST_ASSERT_EQUAL_DOUBLE(0.125, state->stepSizeGuess);
    TEST_ASSERT_EQUAL_INT(3, state->rejections);
    /* the blocks before it keep their place: the integrator state comes last */
    TEST_ASSERT_EQUAL_DOUBLE(93.0, m->states[1]);
    assertInternalsChanged(m);
    TEST_ASSERT_TRUE(m->hasInitialGuess);

    free(data);
    freeModel(m);
}

void test_resetModel_zeroesTheIntegratorState(void) {
    modelInstance* m = newModel(&WITH_INTEGRATOR_STATE);
    IntegratorState* state = m->integratorState;

    state->stepSizeGuess = 0.125;
    state->rejections = 3;
    resetModel(m);

    TEST_ASSERT_EQUAL_PTR(state, m->integratorState);  /* zeroed in place */
    TEST_ASSERT_EQUAL_DOUBLE(0.0, state->stepSizeGuess);
    TEST_ASSERT_EQUAL_INT(0, state->rejections);

    freeModel(m);
}

void test_integratorWithoutState_hasNoIntegratorState(void) {
    TEST_ASSERT_NULL(model->integratorState);
}

void test_modelDataSize_includesTheDiscreteStatesAndTheirGuesses(void) {
    /* the blocks of ONLY_STATES, then the discrete states and their initial guesses */
    TEST_ASSERT_EQUAL_size_t(modelDataSize(&ONLY_STATES) + 2 * sizeof(DiscreteStates),
                             modelDataSize(&WITH_DISCRETE_STATES));
}

void test_modelDataSize_includesTheSampleClock_onlyForASampledModel(void) {
    modelDefinition withoutSampleTime = SAMPLED;
    withoutSampleTime.sampleTime = 0.0;

    TEST_ASSERT_TRUE(modelIsSampled(&SAMPLED));
    TEST_ASSERT_FALSE(modelIsSampled(&WITH_DISCRETE_STATES));
    TEST_ASSERT_FALSE(modelIsSampled(&withoutSampleTime));
    TEST_ASSERT_FALSE(modelIsSampled(NULL));
    TEST_ASSERT_EQUAL_size_t(modelDataSize(&WITH_DISCRETE_STATES) + sizeof(int64_t) + sizeof(bool),
                             modelDataSize(&SAMPLED));
    TEST_ASSERT_EQUAL_size_t(modelDataSize(&WITH_DISCRETE_STATES), modelDataSize(&withoutSampleTime));
}

void test_discreteStates_andTheSampleIndex_arePartOfTheModelData(void) {
    modelInstance* m = newModel(&SAMPLED);
    void* data = malloc(modelDataSize(&SAMPLED));
    DiscreteStates* xd = m->discreteStates;
    DiscreteStates* guess = m->discreteInitialGuess;

    xd->held = 9.5;
    xd->count = 3;
    xd->armed = false;
    guess->held = 8.5;
    guess->count = 2;
    m->states[1] = 93.0;
    m->nextSampleIndex = 42;
    m->hasSampleIndex = true;
    saveModelData(m, data);
    resetModel(m);
    restoreModelData(m, data);

    TEST_ASSERT_EQUAL_DOUBLE(9.5, xd->held);
    TEST_ASSERT_EQUAL_INT(3, xd->count);
    TEST_ASSERT_FALSE(xd->armed);
    TEST_ASSERT_EQUAL_DOUBLE(8.5, guess->held);
    TEST_ASSERT_EQUAL_INT(2, guess->count);
    TEST_ASSERT_EQUAL_DOUBLE(93.0, m->states[1]);
    TEST_ASSERT_EQUAL_INT64(42, m->nextSampleIndex);
    TEST_ASSERT_TRUE(m->hasSampleIndex);

    free(data);
    freeModel(m);
}

void test_resetModel_startsTheDiscreteStates_andForgetsTheSampleIndex(void) {
    modelInstance* m = newModel(&SAMPLED);
    DiscreteStates* xd = m->discreteStates;
    DiscreteStates* guess = m->discreteInitialGuess;

    xd->held = 9.5;
    xd->count = 3;
    xd->armed = false;
    guess->count = 2;
    m->nextSampleIndex = 42;
    m->hasSampleIndex = true;
    resetModel(m);

    TEST_ASSERT_EQUAL_PTR(xd, m->discreteStates);  /* set in place */
    TEST_ASSERT_EQUAL_DOUBLE(0.5, xd->held);
    TEST_ASSERT_EQUAL_INT(7, xd->count);
    TEST_ASSERT_TRUE(xd->armed);
    TEST_ASSERT_EQUAL_INT(0, guess->count);
    TEST_ASSERT_EQUAL_INT64(0, m->nextSampleIndex);
    TEST_ASSERT_FALSE(m->hasSampleIndex);

    freeModel(m);
}

void test_modelDataSize_includesTheEventIndicatorReference_onlyForAModelWithEventIndicators(void) {
    /* one bool per indicator and whether they are set, behind the sample clock */
    TEST_ASSERT_EQUAL_size_t(modelDataSize(&SAMPLED) + 3 * sizeof(bool) + sizeof(bool),
                             modelDataSize(&WITH_EVENT_INDICATORS));
}

void test_eventIndicatorReference_isPartOfTheModelData(void) {
    modelInstance* m = newModel(&WITH_EVENT_INDICATORS);
    void* data = malloc(modelDataSize(&WITH_EVENT_INDICATORS));

    m->eventIndicatorReference[0] = true;
    m->eventIndicatorReference[2] = true;
    m->hasEventIndicatorReference = true;
    m->nextSampleIndex = 42;
    m->hasSampleIndex = true;
    saveModelData(m, data);
    resetModel(m);
    restoreModelData(m, data);

    TEST_ASSERT_TRUE(m->eventIndicatorReference[0]);
    TEST_ASSERT_FALSE(m->eventIndicatorReference[1]);
    TEST_ASSERT_TRUE(m->eventIndicatorReference[2]);
    TEST_ASSERT_TRUE(m->hasEventIndicatorReference);
    TEST_ASSERT_EQUAL_INT64(42, m->nextSampleIndex);
    TEST_ASSERT_TRUE(m->hasSampleIndex);

    free(data);
    freeModel(m);
}

void test_resetModel_forgetsTheEventIndicatorReference(void) {
    modelInstance* m = newModel(&WITH_EVENT_INDICATORS);

    m->eventIndicatorReference[1] = true;
    m->hasEventIndicatorReference = true;
    resetModel(m);

    TEST_ASSERT_FALSE(m->eventIndicatorReference[1]);
    TEST_ASSERT_FALSE(m->hasEventIndicatorReference);

    freeModel(m);
}

void test_newModel_allocatesTheMemoryOfTheEventIndicators_onlyForAModelWithThem(void) {
    modelInstance* m = newModel(&WITH_EVENT_INDICATORS);

    TEST_ASSERT_NOT_NULL(m->eventIndicators);
    TEST_ASSERT_NOT_NULL(m->eventIndicatorsLeft);
    TEST_ASSERT_NOT_NULL(m->eventIndicatorsRight);
    TEST_ASSERT_NOT_NULL(m->eventStepStart);
    TEST_ASSERT_NOT_NULL(m->eventStepEnd);
    TEST_ASSERT_NOT_NULL(m->eventBracketEnd);
    TEST_ASSERT_NOT_NULL(m->eventIndicatorReference);
    TEST_ASSERT_NULL(model->eventIndicators);
    TEST_ASSERT_NULL(model->eventIndicatorsLeft);
    TEST_ASSERT_NULL(model->eventIndicatorsRight);
    TEST_ASSERT_NULL(model->eventStepStart);
    TEST_ASSERT_NULL(model->eventStepEnd);
    TEST_ASSERT_NULL(model->eventBracketEnd);
    TEST_ASSERT_NULL(model->eventIndicatorReference);

    freeModel(m);
}

void test_modelVariableAddress_findsTheDiscreteStates(void) {
    modelInstance* m = newModel(&WITH_DISCRETE_STATES);

    TEST_ASSERT_EQUAL_PTR((char*)m->discreteStates + offsetof(DiscreteStates, count), modelVariableAddress(m, 3));

    freeModel(m);
}

void test_modelFirstNonFiniteDiscreteState_findsARealDiscreteState(void) {
    modelInstance* m = newModel(&WITH_DISCRETE_STATES);
    DiscreteStates* xd = m->discreteStates;

    TEST_ASSERT_EQUAL_size_t(ARRAY_LEN(DISCRETE_VARIABLES), modelFirstNonFiniteDiscreteState(m));
    xd->held = NAN;
    TEST_ASSERT_EQUAL_size_t(2, modelFirstNonFiniteDiscreteState(m));
    xd->held = -INFINITY;
    TEST_ASSERT_EQUAL_size_t(2, modelFirstNonFiniteDiscreteState(m));

    freeModel(m);
}

void test_modelWithoutDiscreteStates_hasNoDiscreteStateBlocks(void) {
    TEST_ASSERT_NULL(model->discreteStates);
    TEST_ASSERT_NULL(model->discreteInitialGuess);
    TEST_ASSERT_EQUAL_size_t(ARRAY_LEN(VARIABLES), modelFirstNonFiniteDiscreteState(model));
}

void test_modelData_handlesNull(void) {
    saveModelData(NULL, buffer);
    saveModelData(model, NULL);
    restoreModelData(NULL, buffer);
    restoreModelData(model, NULL);
    TEST_ASSERT_TRUE(1);
}

/* Index of a variable of VARIABLES by name */
static size_t variableIndex(const char* name)
{
    size_t k = 0;
    while (k < ARRAY_LEN(VARIABLES) && strcmp(VARIABLES[k].name, name) != 0) {
        k++;
    }
    TEST_ASSERT_TRUE_MESSAGE(k < ARRAY_LEN(VARIABLES), name);
    return k;
}

void test_modelDataLayoutHash_tellsMovedVariablesApart(void) {
    /* The states x1 and x2 swapped in the struct States: the same blocks of
       the same sizes, so model data of the same size, but each state at the
       place of the other */
    modelVariable variables[ARRAY_LEN(VARIABLES)];
    memcpy(variables, VARIABLES, sizeof(VARIABLES));
    size_t x1 = variableIndex("x1");
    size_t x2 = variableIndex("x2");
    variables[x1].offset = VARIABLES[x2].offset;
    variables[x2].offset = VARIABLES[x1].offset;
    modelDefinition swapped = DEFINITION;
    swapped.variables = variables;

    TEST_ASSERT_EQUAL_size_t(modelDataSize(&DEFINITION), modelDataSize(&swapped));
    TEST_ASSERT_NOT_EQUAL_UINT32(modelDataLayoutHash(&DEFINITION), modelDataLayoutHash(&swapped));
}

void test_modelDataLayoutHash_isTheSameForAnEqualLayout(void) {
    /* A copy of the definition and its table at other addresses, with other
       start values, units and descriptions: no layout changes */
    modelVariable variables[ARRAY_LEN(VARIABLES)];
    memcpy(variables, VARIABLES, sizeof(VARIABLES));
    for (size_t k = 0; k < ARRAY_LEN(variables); k++) {
        variables[k].start += 1.0;
        variables[k].unit = "m";
        variables[k].description = "another description";
    }
    modelDefinition copy = DEFINITION;
    copy.variables = variables;

    TEST_ASSERT_EQUAL_UINT32(modelDataLayoutHash(&DEFINITION), modelDataLayoutHash(&DEFINITION));
    TEST_ASSERT_EQUAL_UINT32(modelDataLayoutHash(&DEFINITION), modelDataLayoutHash(&copy));
}

void test_modelDataLayoutHash_changesWithEveryPartOfTheLayout(void) {
    uint32_t original = modelDataLayoutHash(&DEFINITION);
    size_t mode = variableIndex("mode");

    /* each variant changes one part of the layout of DEFINITION */
    for (int variant = 0; variant < 10; variant++) {
        modelVariable variables[ARRAY_LEN(VARIABLES)];
        memcpy(variables, VARIABLES, sizeof(VARIABLES));
        modelDefinition changed = DEFINITION;
        changed.variables = variables;
        switch (variant) {
            case 0: variables[mode].name = "mode_renamed"; break;
            case 1: variables[mode].type = VAR_BOOLEAN; break;
            case 2: variables[mode].role = VAR_INPUT; break;
            case 3: variables[mode].size = 2 * sizeof(int); break;
            case 4: changed.sizeOfInternals += sizeof(double); break;
            case 5: changed.integrator = &WITH_STATE; break;
            case 6: changed.sizeOfDiscreteStates = sizeof(double); break;
            case 7: changed.discreteUpdate = discreteUpdate; changed.sampleTime = 0.1; break;
            case 8: changed.numberOfEventIndicators = 1; break;
            case 9: changed.numberOfAlgebraics = 1; break;
        }
        TEST_ASSERT_NOT_EQUAL_UINT32_MESSAGE(original, modelDataLayoutHash(&changed), "a changed layout");
    }
}

void test_modelDataLayoutHash_handlesNull(void) {
    TEST_ASSERT_EQUAL_UINT32(0, modelDataLayoutHash(NULL));
}

void test_modelDataLayoutHash_tellsTheNumberOfEventIndicatorsApart(void) {
    modelDefinition fewer = WITH_EVENT_INDICATORS;
    fewer.numberOfEventIndicators = 2;

    TEST_ASSERT_NOT_EQUAL_UINT32(modelDataLayoutHash(&WITH_EVENT_INDICATORS), modelDataLayoutHash(&fewer));
    TEST_ASSERT_NOT_EQUAL_UINT32(modelDataLayoutHash(&SAMPLED), modelDataLayoutHash(&WITH_EVENT_INDICATORS));
}

void test_modelDataSize_includesTheAlgebraicVariablesAndTheirGuesses_onlyForAModelWithThem(void) {
    /* the algebraic variables and their guesses, behind the event indicator reference */
    TEST_ASSERT_EQUAL_size_t(modelDataSize(&WITH_EVENT_INDICATORS) + 2 * 2 * sizeof(double),
                             modelDataSize(&WITH_ALGEBRAICS));
}

void test_algebraicVariables_arePartOfTheModelData(void) {
    modelInstance* m = newModel(&WITH_ALGEBRAICS);
    void* data = malloc(modelDataSize(&WITH_ALGEBRAICS));

    m->algebraics[0] = 11.0;
    m->algebraics[1] = 12.0;
    m->algebraicInitialGuess[0] = 13.0;
    m->algebraicInitialGuess[1] = 14.0;
    m->eventIndicatorReference[2] = true;
    m->hasEventIndicatorReference = true;
    saveModelData(m, data);
    resetModel(m);
    restoreModelData(m, data);

    TEST_ASSERT_EQUAL_DOUBLE(11.0, m->algebraics[0]);
    TEST_ASSERT_EQUAL_DOUBLE(12.0, m->algebraics[1]);
    TEST_ASSERT_EQUAL_DOUBLE(13.0, m->algebraicInitialGuess[0]);
    TEST_ASSERT_EQUAL_DOUBLE(14.0, m->algebraicInitialGuess[1]);
    TEST_ASSERT_TRUE(m->eventIndicatorReference[2]);
    TEST_ASSERT_TRUE(m->hasEventIndicatorReference);

    free(data);
    freeModel(m);
}

void test_resetModel_startsTheAlgebraicVariables_andForgetsTheirGuesses(void) {
    modelInstance* m = newModel(&WITH_ALGEBRAICS);

    m->algebraics[0] = 11.0;
    m->algebraicInitialGuess[1] = 14.0;
    resetModel(m);

    TEST_ASSERT_EQUAL_DOUBLE(0.25, m->algebraics[0]);
    TEST_ASSERT_EQUAL_DOUBLE(-3.0, m->algebraics[1]);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, m->algebraicInitialGuess[0]);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, m->algebraicInitialGuess[1]);

    freeModel(m);
}

void test_newModel_allocatesTheMemoryOfTheAlgebraicVariables_onlyForAModelWithThem(void) {
    modelInstance* m = newModel(&WITH_ALGEBRAICS);

    TEST_ASSERT_NOT_NULL(m->algebraics);
    TEST_ASSERT_NOT_NULL(m->algebraicInitialGuess);
    TEST_ASSERT_NOT_NULL(m->algebraicNominals);
    TEST_ASSERT_NOT_NULL(m->algebraicResiduals);
    TEST_ASSERT_NOT_NULL(m->algebraicJacobian);
    TEST_ASSERT_NOT_NULL(m->algebraicPivots);
    TEST_ASSERT_NOT_NULL(m->algebraicScratch);
    TEST_ASSERT_NULL(model->algebraics);
    TEST_ASSERT_NULL(model->algebraicInitialGuess);
    TEST_ASSERT_NULL(model->algebraicNominals);
    TEST_ASSERT_NULL(model->algebraicResiduals);
    TEST_ASSERT_NULL(model->algebraicJacobian);
    TEST_ASSERT_NULL(model->algebraicPivots);
    TEST_ASSERT_NULL(model->algebraicScratch);

    freeModel(m);
}

void test_newModel_takesTheNominalOfEveryAlgebraicVariable(void) {
    modelInstance* m = newModel(&WITH_ALGEBRAICS);

    TEST_ASSERT_EQUAL_DOUBLE(1.0, m->algebraicNominals[0]);    /* none: 1 */
    TEST_ASSERT_EQUAL_DOUBLE(100.0, m->algebraicNominals[1]);
    TEST_ASSERT_EQUAL_DOUBLE(100.0, modelAlgebraicNominal(&WITH_ALGEBRAICS, 1));
    TEST_ASSERT_EQUAL_DOUBLE(1.0, modelAlgebraicNominal(&WITH_ALGEBRAICS, 2));  /* no such variable */
    TEST_ASSERT_EQUAL_DOUBLE(1.0, modelAlgebraicNominal(NULL, 0));

    freeModel(m);
}

void test_modelVariableAddress_findsTheAlgebraicVariables(void) {
    modelInstance* m = newModel(&WITH_ALGEBRAICS);

    TEST_ASSERT_EQUAL_PTR(&m->algebraics[1], modelVariableAddress(m, 6));

    freeModel(m);
}

void test_modelDataLayoutHash_tellsTheNumberOfAlgebraicVariablesApart(void) {
    modelDefinition fewer = WITH_ALGEBRAICS;
    fewer.numberOfAlgebraics = 1;

    TEST_ASSERT_NOT_EQUAL_UINT32(modelDataLayoutHash(&WITH_ALGEBRAICS), modelDataLayoutHash(&fewer));
}

/***************************************************
 * normalizeModelData(): bools of damaged or crafted model data
 ***************************************************/

/* Writes a byte into every byte of a bool, as damaged or crafted bytes of a
   serialized FMU state could. The bool is never loaded as a bool afterwards:
   a value other than 0 or 1 would be undefined behavior to read */
static void corrupt(void* boolean, unsigned char byte) {
    memset(boolean, byte, sizeof(bool));
}

/* The bytes of a bool are those of the expected value */
static void assertBoolIs(bool expected, const void* boolean) {
    TEST_ASSERT_EQUAL_MEMORY(&expected, boolean, sizeof(bool));
}

void test_normalizeModelData_makesEveryBoolVariableTrueOrFalse(void) {
    Params* p = model->params;
    Inputs* in = model->inputs;
    Locals* locals = model->locals;
    corrupt(&p->enabled, 0x02);
    corrupt(&in->reset, 0xFF);
    corrupt(&locals->saturated, 0x00);
    corrupt(&model->hasInitialGuess, 0x80);

    normalizeModelData(model);

    assertBoolIs(true, &p->enabled);
    assertBoolIs(true, &in->reset);
    assertBoolIs(false, &locals->saturated);
    assertBoolIs(true, &model->hasInitialGuess);
}

void test_normalizeModelData_keepsTheInternals(void) {
    /* their layout belongs to the model: a bool of the internals is taken
       as it is */
    Internals* internals = model->internals;
    corrupt(&internals->flag, 0x02);
    unsigned char expected[sizeof(bool)];
    memset(expected, 0x02, sizeof(expected));

    normalizeModelData(model);

    TEST_ASSERT_EQUAL_MEMORY(expected, &internals->flag, sizeof(bool));
    corrupt(&internals->flag, 0x00);  /* nothing reads it, but leave it valid */
}

void test_normalizeModelData_coversTheDiscreteStatesAndTheFlagsOfTheEngine(void) {
    modelInstance* m = newModel(&WITH_EVENT_INDICATORS);
    DiscreteStates* xd = m->discreteStates;
    DiscreteStates* guess = m->discreteInitialGuess;
    corrupt(&xd->armed, 0x02);
    corrupt(&guess->armed, 0xFF);
    corrupt(&m->hasSampleIndex, 0x40);
    corrupt(&m->eventIndicatorReference[0], 0x02);
    corrupt(&m->eventIndicatorReference[1], 0x00);
    corrupt(&m->eventIndicatorReference[2], 0x01);
    corrupt(&m->hasEventIndicatorReference, 0xFE);

    normalizeModelData(m);

    assertBoolIs(true, &xd->armed);
    assertBoolIs(true, &guess->armed);
    assertBoolIs(true, &m->hasSampleIndex);
    assertBoolIs(true, &m->eventIndicatorReference[0]);
    assertBoolIs(false, &m->eventIndicatorReference[1]);
    assertBoolIs(true, &m->eventIndicatorReference[2]);
    assertBoolIs(true, &m->hasEventIndicatorReference);

    freeModel(m);
}

void test_normalizeModelData_keepsValidData(void) {
    changeEverything(model);
    saveModelData(model, buffer);

    normalizeModelData(model);

    void* after = malloc(modelDataSize(&DEFINITION));
    TEST_ASSERT_NOT_NULL(after);
    saveModelData(model, after);
    TEST_ASSERT_EQUAL_MEMORY(buffer, after, modelDataSize(&DEFINITION));
    free(after);
}

void test_normalizeModelData_handlesNull(void) {
    normalizeModelData(NULL);
}

int main(void) {
    UNITY_BEGIN();

    RUN_TEST(test_modelDataSize_isTheSumOfAllBlocks);
    RUN_TEST(test_modelDataSize_handlesEmptyBlocks);
    RUN_TEST(test_modelDataSize_handlesNull);
    RUN_TEST(test_restoreModelData_bringsBackEveryBlock);
    RUN_TEST(test_saveModelData_doesNotChangeTheModel);
    RUN_TEST(test_modelData_canBeRestoredIntoAnotherInstance);
    RUN_TEST(test_resetModel_zeroesTheInternals);
    RUN_TEST(test_resetModel_keepsTheInternalsBlock);
    RUN_TEST(test_modelData_handlesAModelWithOnlyInternals);
    RUN_TEST(test_modelData_handlesEmptyBlocks);
    RUN_TEST(test_modelDataSize_includesTheIntegratorState);
    RUN_TEST(test_integratorState_isPartOfTheModelData);
    RUN_TEST(test_resetModel_zeroesTheIntegratorState);
    RUN_TEST(test_integratorWithoutState_hasNoIntegratorState);
    RUN_TEST(test_modelDataSize_includesTheDiscreteStatesAndTheirGuesses);
    RUN_TEST(test_modelDataSize_includesTheSampleClock_onlyForASampledModel);
    RUN_TEST(test_discreteStates_andTheSampleIndex_arePartOfTheModelData);
    RUN_TEST(test_resetModel_startsTheDiscreteStates_andForgetsTheSampleIndex);
    RUN_TEST(test_modelDataSize_includesTheEventIndicatorReference_onlyForAModelWithEventIndicators);
    RUN_TEST(test_eventIndicatorReference_isPartOfTheModelData);
    RUN_TEST(test_resetModel_forgetsTheEventIndicatorReference);
    RUN_TEST(test_newModel_allocatesTheMemoryOfTheEventIndicators_onlyForAModelWithThem);
    RUN_TEST(test_modelVariableAddress_findsTheDiscreteStates);
    RUN_TEST(test_modelFirstNonFiniteDiscreteState_findsARealDiscreteState);
    RUN_TEST(test_modelWithoutDiscreteStates_hasNoDiscreteStateBlocks);
    RUN_TEST(test_modelData_handlesNull);
    RUN_TEST(test_modelDataLayoutHash_tellsMovedVariablesApart);
    RUN_TEST(test_modelDataLayoutHash_isTheSameForAnEqualLayout);
    RUN_TEST(test_modelDataLayoutHash_changesWithEveryPartOfTheLayout);
    RUN_TEST(test_modelDataLayoutHash_handlesNull);
    RUN_TEST(test_modelDataLayoutHash_tellsTheNumberOfEventIndicatorsApart);
    RUN_TEST(test_modelDataSize_includesTheAlgebraicVariablesAndTheirGuesses_onlyForAModelWithThem);
    RUN_TEST(test_algebraicVariables_arePartOfTheModelData);
    RUN_TEST(test_resetModel_startsTheAlgebraicVariables_andForgetsTheirGuesses);
    RUN_TEST(test_newModel_allocatesTheMemoryOfTheAlgebraicVariables_onlyForAModelWithThem);
    RUN_TEST(test_newModel_takesTheNominalOfEveryAlgebraicVariable);
    RUN_TEST(test_modelVariableAddress_findsTheAlgebraicVariables);
    RUN_TEST(test_modelDataLayoutHash_tellsTheNumberOfAlgebraicVariablesApart);
    RUN_TEST(test_normalizeModelData_makesEveryBoolVariableTrueOrFalse);
    RUN_TEST(test_normalizeModelData_keepsTheInternals);
    RUN_TEST(test_normalizeModelData_coversTheDiscreteStatesAndTheFlagsOfTheEngine);
    RUN_TEST(test_normalizeModelData_keepsValidData);
    RUN_TEST(test_normalizeModelData_handlesNull);

    return UNITY_END();
}
