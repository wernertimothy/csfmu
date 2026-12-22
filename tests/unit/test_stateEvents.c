/**
 * Tests of the state events of simulateTo() (src/simulation.c): the event
 * update where an event indicator changes its domain, located by stepping
 * again from the start of the integration step, or at the end of that step
 * (EVENT_AT_STEP_END), alone and together with time events and sample hits.
 *
 * The test model is a ramp whose slope is a discrete state, so explicit
 * Euler integrates it exactly and every crossing is known in closed form:
 *
 *     dx/dt = slope (+ wave * sin(10 t)),   z_j = scale_j * (x - level_j) + shift_j * r
 *
 * Its event update records when it runs and what it sees, and can bounce
 * the ramp off a level, make it chatter or stop it; faults can be switched
 * on.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "simulation.h"
#include "integrator.h"

/***************************************************
 * Test model
 ***************************************************/

typedef struct { double level[2]; double scale[2]; double shift[2]; double timeEvent; double wave; } Params;
typedef struct { double r; } Inputs;
typedef struct { double y; } Outputs;
typedef struct { double x; } States;
typedef struct { double slope; int events; } DiscreteStates;
typedef struct { bool timeEventDone; } Internals;

/* What the event update does besides recording */
typedef enum {
    ACTION_NONE,     /* nothing */
    ACTION_BOUNCE,   /* an indicator on its positive side while the ramp moves on: back to its level, slope reversed */
    ACTION_CHATTER,  /* slope towards level[0]: the ramp slides along it */
    ACTION_STOP      /* slope 0 */
} eventAction;

#define MAX_RECORDS 4096

static eventAction action;
static int eventCount;
static double eventTimes[MAX_RECORDS];
static double xAtEvent[MAX_RECORDS];
static double rAtEvent[MAX_RECORDS];
static int outputCallsAtEvent[MAX_RECORDS];
static int hitCount;
static double hitTimes[MAX_RECORDS];
static int outputCallsAtHit[MAX_RECORDS];
static char order[MAX_RECORDS];  /* 'E' event update, 'S' discrete update */
static int orderCount;
static int outputCalls;
static int indicatorCalls;
static int stepCount;
static double stepStarts[MAX_RECORDS];
static double stepSizes[MAX_RECORDS];
static bool nanOffTheGrid;       /* indicator 0 is NaN at times off the grid of 0.1 */
static double nanIndicatorFrom;  /* indicator 0 is NaN from this time on */

static void recordOrder(char kind)
{
    if (orderCount < MAX_RECORDS) {
        order[orderCount] = kind;
    }
    orderCount++;
}

static void stateEquation(modelInstance* m)
{
    const Params* p = m->params;
    const DiscreteStates* xd = m->discreteStates;
    m->stateDerivatives[0] = xd->slope + p->wave * sin(10.0 * m->time);
}

static void outputEquation(modelInstance* m)
{
    outputCalls++;
    ((Outputs*)m->outputs)->y = m->states[0];
}

static bool offTheGrid(double t)
{
    return fabs(t / 0.1 - round(t / 0.1)) > 1e-9;
}

static void eventIndicators(modelInstance* m)
{
    const Params* p = m->params;
    const Inputs* in = m->inputs;
    double x = m->states[0];
    indicatorCalls++;

    for (size_t j = 0; j < m->def->numberOfEventIndicators; j++) {
        m->eventIndicators[j] = p->scale[j] * (x - p->level[j]) + p->shift[j] * in->r;
    }
    if ((nanOffTheGrid && offTheGrid(m->time)) || m->time >= nanIndicatorFrom) {
        m->eventIndicators[0] = NAN;
    }
}

static double nextTimeEvent(modelInstance* m)
{
    const Params* p = m->params;
    const Internals* internals = m->internals;
    return internals->timeEventDone ? INFINITY : p->timeEvent;
}

static simStatus eventUpdate(modelInstance* m)
{
    const Params* p = m->params;
    const Inputs* in = m->inputs;
    DiscreteStates* xd = m->discreteStates;
    Internals* internals = m->internals;
    double x = m->states[0];
    int event = eventCount++;
    recordOrder('E');

    if (event < MAX_RECORDS) {
        eventTimes[event] = m->time;
        xAtEvent[event] = x;
        rAtEvent[event] = in->r;
        outputCallsAtEvent[event] = outputCalls;
    }
    xd->events++;

    /* a time event is due within the tolerance of the time events (model.h, updateFn) */
    if (m->def->getNextTimeEvent && !internals->timeEventDone &&
        p->timeEvent <= m->time + 1e-9 * fmax(1.0, fabs(m->time))) {
        internals->timeEventDone = true;
    }

    switch (action) {
        case ACTION_NONE:
            break;
        case ACTION_BOUNCE:
            for (size_t j = 0; j < m->def->numberOfEventIndicators; j++) {
                if (p->scale[j] * (x - p->level[j]) > 0.0 && p->scale[j] * xd->slope > 0.0) {
                    m->states[0] = p->level[j];
                    xd->slope = -xd->slope;
                    break;
                }
            }
            break;
        case ACTION_CHATTER:
            xd->slope = (x > p->level[0]) ? -1.0 : 1.0;
            break;
        case ACTION_STOP:
            xd->slope = 0.0;
            break;
    }
    return SIM_OK;
}

static simStatus discreteUpdate(modelInstance* m)
{
    int hit = hitCount++;
    recordOrder('S');
    if (hit < MAX_RECORDS) {
        hitTimes[hit] = m->time;
        outputCallsAtHit[hit] = outputCalls;
    }
    return SIM_OK;
}

/* Explicit Euler that records its steps */
static simStatus recordingEuler(modelInstance* m, double hMax, double* hTaken)
{
    if (stepCount < MAX_RECORDS) {
        stepStarts[stepCount] = m->time;
        stepSizes[stepCount] = hMax;
    }
    stepCount++;
    return FORWARD_EULER.step(m, hMax, hTaken);
}

static const integratorDef RECORDING_EULER = {
    .name  = "recording Euler",
    .step  = recordingEuler,
    .order = 1,
};

/* Adaptive explicit Euler that takes every step of at least 0.05 it is
   offered, and of a shorter one at most 0.02: a trial of the location then
   needs more than one step to reach its time */
static simStatus shortEuler(modelInstance* m, double hMax, double* hTaken)
{
    double h = (hMax >= 0.05) ? hMax : fmin(hMax, 0.02);
    if (stepCount < MAX_RECORDS) {
        stepStarts[stepCount] = m->time;
        stepSizes[stepCount] = h;
    }
    stepCount++;
    *hTaken = h;
    return FORWARD_EULER.step(m, h, hTaken);
}

static const integratorDef SHORT_EULER = {
    .name     = "adaptive Euler that falls short",
    .step     = shortEuler,
    .order    = 1,
    .adaptive = true,
};

static const modelVariable VARIABLES[] = {
    { INPUT(r),               .start = 0.0 },
    { OUTPUT(y),              .dependsOn = "" },
    { STATE(x),               .start = 0.0 },
    { DISCRETE_STATE(slope),  .start = 1.0 },
    { DISCRETE_STATE(events), .start = 0 },
};

static const modelDefinition BASE = {
    .name                 = "crossing",
    .guid                 = "{00000000-0000-0000-0000-000000000033}",
    .variables            = VARIABLES,
    .numberOfVariables    = ARRAY_LEN(VARIABLES),
    .sizeOfParams         = sizeof(Params),
    .sizeOfInputs         = sizeof(Inputs),
    .sizeOfOutputs        = sizeof(Outputs),
    .sizeOfInternals      = sizeof(Internals),
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    .numberOfStates       = NUMBER_OF_DOUBLES(States),

    .getStateDerivatives = stateEquation,
    .getOutputs          = outputEquation,
    .integrator          = &RECORDING_EULER,
    .maxStepSize         = 0.1,

    .eventUpdate             = eventUpdate,
    .numberOfEventIndicators = 1,
    .getEventIndicators      = eventIndicators,
};

/* The definition of the instance under test: BASE, changed by the test */
static modelDefinition definition;
static modelInstance* model;
static void* before;
static void* after;

static Params* params(void) { return model->params; }
static Inputs* inputs(void) { return model->inputs; }
static DiscreteStates* discreteStates(void) { return model->discreteStates; }

/* Creates the instance under test for the current definition; indicator 0
   is x - 0.5, indicator 1 (if any) 2*(x - 0.5) */
static void instantiate(void)
{
    freeModel(model);
    free(before);
    free(after);
    model = newModel(&definition);
    before = malloc(modelDataSize(&definition));
    after = malloc(modelDataSize(&definition));
    Params* p = model->params;
    p->level[0] = p->level[1] = 0.5;
    p->scale[0] = 1.0;
    p->scale[1] = 2.0;
    p->timeEvent = INFINITY;
}

/* Whether the model data equal those saved in `before`, bit for bit */
static bool modelDataUnchanged(void)
{
    saveModelData(model, after);
    return memcmp(before, after, modelDataSize(model->def)) == 0;
}

/* The tolerance of the location at time t (src/simulation.c) */
static double locationTolerance(double t)
{
    return fmax(1e-12, 1e-11 * fabs(t));
}

void setUp(void)
{
    action = ACTION_NONE;
    eventCount = hitCount = orderCount = outputCalls = indicatorCalls = stepCount = 0;
    nanOffTheGrid = false;
    nanIndicatorFrom = INFINITY;

    definition = BASE;
    model = NULL;
    before = after = NULL;
    instantiate();
}

void tearDown(void)
{
    freeModel(model);
    free(before);
    free(after);
    model = NULL;
    before = after = NULL;
}

/***************************************************
 * Location
 ***************************************************/

void test_crossing_isLocatedWithinTheTolerance_onItsNewSide(void)
{
    params()->level[0] = 0.3337;  /* off the grid of the steps */

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_TRUE(eventTimes[0] >= 0.3337);  /* at the first point found on the new side */
    TEST_ASSERT_DOUBLE_WITHIN(locationTolerance(0.3337), 0.3337, eventTimes[0]);
    TEST_ASSERT_TRUE(xAtEvent[0] - 0.3337 > 0.0);  /* the update sees z > 0 */
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 1.0, model->states[0]);
    TEST_ASSERT_EQUAL_DOUBLE(1.0, model->time);
}

void test_crossingFromAbove_isLocatedToo(void)
{
    model->states[0] = 1.0;
    discreteStates()->slope = -1.0;
    params()->level[0] = 0.6789;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_DOUBLE_WITHIN(locationTolerance(0.3211), 1.0 - 0.6789, eventTimes[0]);
    TEST_ASSERT_TRUE(xAtEvent[0] <= 0.6789);  /* z <= 0: the new domain */
}

void test_afterTheUpdate_theNewDomainIsTheReference_andNothingChatters(void)
{
    params()->level[0] = 0.25;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 3.0));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_TRUE(model->eventIndicatorReference[0]);
}

void test_bouncingBetweenTwoLevels_findsEveryCrossing_evenWithinOneStep(void)
{
    /* a floor at 0 (z = -x) and a ceiling at 0.03 (z = x - 0.03): the flights
       of 0.03 are shorter than the steps of 0.1, and every reset leaves the
       indicator at exactly 0, in its domain z <= 0 */
    definition.numberOfEventIndicators = 2;
    instantiate();
    action = ACTION_BOUNCE;
    Params* p = params();
    p->level[0] = 0.0;
    p->scale[0] = -1.0;
    p->level[1] = 0.03;
    p->scale[1] = 1.0;
    model->states[0] = 0.015;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    /* up to the ceiling at 0.015, then every 0.03 to the other level */
    TEST_ASSERT_EQUAL_INT(33, eventCount);
    for (int k = 0; k < eventCount; k++) {
        double expected = 0.015 + 0.03 * k;
        /* every event may come up to the tolerance late, and the next flight
           starts there: the delays add up */
        TEST_ASSERT_DOUBLE_WITHIN(1e-9, expected, eventTimes[k]);
        TEST_ASSERT_DOUBLE_WITHIN(1e-9, (k % 2 == 0) ? 0.03 : 0.0, xAtEvent[k]);
    }
    TEST_ASSERT_TRUE(model->states[0] >= 0.0 && model->states[0] <= 0.03);
}

void test_twoIndicatorsChangingAtOneInstant_runOneUpdate(void)
{
    definition.numberOfEventIndicators = 2;  /* x - 0.5137 and 2*(x - 0.5137) */
    instantiate();
    params()->level[0] = params()->level[1] = 0.5137;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_DOUBLE_WITHIN(locationTolerance(0.5137), 0.5137, eventTimes[0]);
    TEST_ASSERT_TRUE(model->eventIndicatorReference[0]);
    TEST_ASSERT_TRUE(model->eventIndicatorReference[1]);
}

void test_ofTwoCrossingsInOneStep_theEarlierComesFirst(void)
{
    definition.numberOfEventIndicators = 2;
    instantiate();
    params()->level[0] = 0.47;
    params()->level[1] = 0.43;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    TEST_ASSERT_EQUAL_INT(2, eventCount);
    TEST_ASSERT_DOUBLE_WITHIN(locationTolerance(0.43), 0.43, eventTimes[0]);
    TEST_ASSERT_DOUBLE_WITHIN(locationTolerance(0.47), 0.47, eventTimes[1]);
}

void test_rungeKutta4_locatesTheCrossing_andRestartsThere(void)
{
    definition.integrator = &RUNGE_KUTTA_4;
    instantiate();
    params()->level[0] = 0.3337;
    action = ACTION_STOP;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_DOUBLE_WITHIN(locationTolerance(0.3337), 0.3337, eventTimes[0]);
    TEST_ASSERT_EQUAL_DOUBLE(xAtEvent[0], model->states[0]);  /* stopped at the event */
}

void test_dormandPrince5_locatesTheCrossing(void)
{
    definition.integrator = &DORMAND_PRINCE_5;
    instantiate();
    params()->level[0] = 0.3337;
    action = ACTION_STOP;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_DOUBLE_WITHIN(locationTolerance(0.3337), 0.3337, eventTimes[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-14, eventTimes[0], model->states[0]);  /* x = t, stopped at the event */
}

void test_adaptiveTrials_reachTheirTime_whenTheMethodFallsShort(void)
{
    definition.integrator = &SHORT_EULER;
    instantiate();
    params()->level[0] = 0.3337;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_DOUBLE_WITHIN(locationTolerance(0.3337), 0.3337, eventTimes[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-14, eventTimes[0], xAtEvent[0]);  /* the ramp reached the trial time */

    /* some trial took more than one step: a step that started after 0.3 and
       before the event, i.e. not at the start of a trial */
    bool insideTrial = false;
    for (int k = 0; k < stepCount && k < MAX_RECORDS; k++) {
        insideTrial = insideTrial || (stepStarts[k] > 0.3 + 1e-12 && stepStarts[k] < eventTimes[0] - 1e-12);
    }
    TEST_ASSERT_TRUE(insideTrial);
}

void test_afterAnEvent_theRestOfTheIntervalIsCutIntoEqualSteps(void)
{
    params()->level[0] = 0.3337;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    /* the last 7 steps cut [t_e, 1] into equal parts */
    double eventTime = eventTimes[0];
    double h = (1.0 - eventTime) / 7.0;
    TEST_ASSERT_TRUE(stepCount >= 7 && stepCount <= MAX_RECORDS);
    for (int k = 0; k < 7; k++) {
        int step = stepCount - 7 + k;
        TEST_ASSERT_EQUAL_DOUBLE(h, stepSizes[step]);
        TEST_ASSERT_EQUAL_DOUBLE(eventTime + (double)k * h, stepStarts[step]);
    }
}

void test_indicatorsThatNeverChange_leaveTheTrajectoryAsWithout_bitForBit(void)
{
    const integratorDef* integrators[] = { &RUNGE_KUTTA_4, &DORMAND_PRINCE_5 };
    for (size_t k = 0; k < ARRAY_LEN(integrators); k++) {
        double results[2];
        for (int withIndicators = 0; withIndicators < 2; withIndicators++) {
            definition = BASE;
            definition.integrator = integrators[k];
            if (!withIndicators) {
                definition.numberOfEventIndicators = 0;
                definition.getEventIndicators = NULL;
                definition.eventUpdate = NULL;
            }
            instantiate();
            params()->level[0] = 100.0;
            params()->wave = 1.0;
            discreteStates()->slope = 0.37;
            model->relTol = 1e-8;
            for (int n = 1; n <= 7; n++) {
                TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.13 * n));
            }
            results[withIndicators] = model->states[0];
        }
        TEST_ASSERT_EQUAL_MEMORY(&results[0], &results[1], sizeof(double));
        TEST_ASSERT_EQUAL_INT(0, eventCount);
    }
}

/***************************************************
 * Between calls (the reference in the model data)
 ***************************************************/

void test_firstCall_takesTheReference_withoutAnEvent(void)
{
    model->states[0] = 1.0;  /* z = 0.5 > 0 at the start */

    TEST_ASSERT_FALSE(model->hasEventIndicatorReference);
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.1));

    TEST_ASSERT_EQUAL_INT(0, eventCount);
    TEST_ASSERT_TRUE(model->hasEventIndicatorReference);
    TEST_ASSERT_TRUE(model->eventIndicatorReference[0]);
}

void test_crossingWithinTheToleranceOfTheEnd_isProcessedByTheNextCall_withTheInputsSetInBetween(void)
{
    params()->level[0] = 0.5 - 1e-10;  /* within 1e-9 of the end */

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));
    TEST_ASSERT_EQUAL_INT(0, eventCount);
    TEST_ASSERT_FALSE(model->eventIndicatorReference[0]);  /* still the old domain */

    inputs()->r = 7.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.6));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.5, eventTimes[0]);  /* at the start of the call */
    TEST_ASSERT_EQUAL_DOUBLE(7.0, rAtEvent[0]);
}

void test_crossingAtTheEnd_isProcessedOnce_also_afterARestoredSnapshot(void)
{
    params()->level[0] = 0.5 - 1e-10;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.6));
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.7));
    TEST_ASSERT_EQUAL_INT(1, eventCount);

    restoreModelData(model, before);
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.6));
    TEST_ASSERT_EQUAL_INT(2, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(eventTimes[0], eventTimes[1]);
}

void test_inputThatMovesAnIndicatorAcross_triggersAnEventAtTheStartOfTheNextCall(void)
{
    discreteStates()->slope = 0.0;
    params()->shift[0] = 1.0;  /* z = x - 0.5 + r */

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.1));
    TEST_ASSERT_EQUAL_INT(0, eventCount);

    inputs()->r = 1.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.2));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.1, eventTimes[0]);
    TEST_ASSERT_EQUAL_INT(2, outputCallsAtEvent[0]);  /* at the end of the first call, then before the update */
    TEST_ASSERT_TRUE(model->eventIndicatorReference[0]);
}

void test_changeAtTheStartOfAnEmptyCall_isLeftToTheNextCall(void)
{
    discreteStates()->slope = 0.0;
    params()->shift[0] = 1.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.1));

    inputs()->r = 1.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.1));
    TEST_ASSERT_EQUAL_INT(0, eventCount);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.2));
    TEST_ASSERT_EQUAL_INT(1, eventCount);
}

void test_resetModel_forgetsTheReference(void)
{
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.1));
    TEST_ASSERT_TRUE(model->hasEventIndicatorReference);

    resetModel(model);
    TEST_ASSERT_FALSE(model->hasEventIndicatorReference);
}

/***************************************************
 * Together with time events and sample hits
 ***************************************************/

void test_stateEventAndSampleHitAtOneInstant_runTheEventUpdateFirst_afterOneEvaluationOfTheOutputs(void)
{
    definition.discreteUpdate = discreteUpdate;
    definition.sampleTime = 0.1;
    instantiate();
    params()->level[0] = 0.3;  /* x reaches it with the hit at 0.3 */

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.35));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.3, eventTimes[0]);  /* at the hit */
    TEST_ASSERT_EQUAL_INT(4, hitCount);           /* 0, 0.1, 0.2, 0.3 */
    TEST_ASSERT_EQUAL_DOUBLE(0.3, hitTimes[3]);
    TEST_ASSERT_EQUAL_INT('E', order[3]);
    TEST_ASSERT_EQUAL_INT('S', order[4]);
    TEST_ASSERT_EQUAL_INT(outputCallsAtEvent[0], outputCallsAtHit[3]);
}

void test_stateEventAndTimeEventAtOneInstant_runOneUpdate(void)
{
    definition.getNextTimeEvent = nextTimeEvent;
    instantiate();
    params()->level[0] = 0.4 - 1e-11;  /* within the tolerance of the time event */
    params()->timeEvent = 0.4;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.4, eventTimes[0]);
    TEST_ASSERT_TRUE(((const Internals*)model->internals)->timeEventDone);
}

void test_stateEventBeforeATimeEvent_isProcessedFirst(void)
{
    definition.getNextTimeEvent = nextTimeEvent;
    instantiate();
    params()->level[0] = 0.33;
    params()->timeEvent = 0.71;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    TEST_ASSERT_EQUAL_INT(2, eventCount);
    TEST_ASSERT_DOUBLE_WITHIN(locationTolerance(0.33), 0.33, eventTimes[0]);
    TEST_ASSERT_EQUAL_DOUBLE(0.71, eventTimes[1]);
}

void test_timeEventBeforeAStateEvent_isProcessedFirst(void)
{
    definition.getNextTimeEvent = nextTimeEvent;
    instantiate();
    params()->level[0] = 0.5137;
    params()->timeEvent = 0.2;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    TEST_ASSERT_EQUAL_INT(2, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.2, eventTimes[0]);
    TEST_ASSERT_DOUBLE_WITHIN(locationTolerance(0.5137), 0.5137, eventTimes[1]);
}

/***************************************************
 * At the end of the step (EVENT_AT_STEP_END)
 ***************************************************/

/* Processes the state events of the definition at the end of the step */
static void processAtTheStepEnd(void)
{
    definition.eventLocation = EVENT_AT_STEP_END;
    instantiate();
}

void test_atTheStepEnd_theCrossingIsProcessedAtTheEndOfItsStep_withoutTrials(void)
{
    processAtTheStepEnd();
    params()->level[0] = 0.3337;  /* in the step [0.3, 0.4] */

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.4, eventTimes[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.4, xAtEvent[0]);  /* the update sees the state at the end of the step */
    TEST_ASSERT_EQUAL_UINT64(0, model->statistics.lastCall.locationTrials);

    /* the steps of the call without an event: 10 of 0.1 */
    TEST_ASSERT_EQUAL_INT(10, stepCount);
    TEST_ASSERT_EQUAL_UINT64(10, model->statistics.lastCall.steps);
    for (int k = 0; k < stepCount; k++) {
        TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.1, stepSizes[k]);
        TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.1 * k, stepStarts[k]);
    }
}

void test_atTheStepEnd_theEndOfTheCall_isProcessedByTheNextCall_withTheInputsSetInBetween(void)
{
    /* frames of one step, as in a real-time simulation */
    processAtTheStepEnd();
    params()->level[0] = 0.3337;
    action = ACTION_STOP;
    for (int n = 1; n <= 4; n++) {
        TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.1 * n));
    }

    /* the outputs at the end of the frame show the crossing, before the update */
    TEST_ASSERT_EQUAL_INT(0, eventCount);
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.4, ((const Outputs*)model->outputs)->y);
    TEST_ASSERT_FALSE(model->eventIndicatorReference[0]);

    inputs()->r = 7.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.1 * 4, eventTimes[0]);  /* at the start of the call */
    TEST_ASSERT_EQUAL_DOUBLE(7.0, rAtEvent[0]);
    TEST_ASSERT_EQUAL_DOUBLE(xAtEvent[0], model->states[0]);  /* stopped where the step ended */
    TEST_ASSERT_EQUAL_UINT64(1, model->statistics.lastCall.steps);
    TEST_ASSERT_EQUAL_UINT64(0, model->statistics.lastCall.locationTrials);
}

void test_atTheStepEnd_theEndOfTheCall_isProcessedOnce_also_afterARestoredSnapshot(void)
{
    processAtTheStepEnd();
    params()->level[0] = 0.3337;
    for (int n = 1; n <= 4; n++) {
        TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.1 * n));
    }
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.6));
    TEST_ASSERT_EQUAL_INT(1, eventCount);
    double first = model->states[0];

    restoreModelData(model, before);
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.6));
    TEST_ASSERT_EQUAL_INT(2, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(eventTimes[0], eventTimes[1]);
    TEST_ASSERT_EQUAL_MEMORY(&first, &model->states[0], sizeof(double));
}

void test_atTheStepEnd_onASampleHit_runsTheEventUpdateFirst(void)
{
    definition.discreteUpdate = discreteUpdate;
    definition.sampleTime = 0.2;
    processAtTheStepEnd();
    params()->level[0] = 0.35;  /* in the step [0.3, 0.4], which ends at the hit at 0.4 */

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.4, eventTimes[0]);  /* at the hit */
    TEST_ASSERT_EQUAL_INT(3, hitCount);           /* 0, 0.2, 0.4 */
    TEST_ASSERT_EQUAL_DOUBLE(0.4, hitTimes[2]);
    TEST_ASSERT_EQUAL_INT('E', order[2]);
    TEST_ASSERT_EQUAL_INT('S', order[3]);
    TEST_ASSERT_EQUAL_INT(outputCallsAtEvent[0], outputCallsAtHit[2]);
}

void test_atTheStepEnd_onATimeEvent_runsOneUpdate(void)
{
    definition.getNextTimeEvent = nextTimeEvent;
    processAtTheStepEnd();
    params()->level[0] = 0.35;  /* in the step [0.3, 0.4], which ends at the time event */
    params()->timeEvent = 0.4;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 1.0));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.4, eventTimes[0]);
    TEST_ASSERT_TRUE(((const Internals*)model->internals)->timeEventDone);
}

void test_atTheStepEnd_aChatteringIndicator_hasAnEventAtEveryStepEnd(void)
{
    /* the update turns the ramp towards 0.55, which it crosses in every step
       from 0.5 on: located, the events would come ever closer (the Zeno
       guard), at the end of the step they are a step apart */
    processAtTheStepEnd();
    params()->level[0] = 0.55;
    action = ACTION_CHATTER;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 3.0));

    /* at 0.6, 0.7, ..., 2.9, at x = 0.6, 0.5, 0.6, ...; the one at 3.0 is
       left to the next call */
    TEST_ASSERT_EQUAL_INT(24, eventCount);
    for (int k = 0; k < eventCount; k++) {
        TEST_ASSERT_DOUBLE_WITHIN(1e-12, 0.6 + 0.1 * k, eventTimes[k]);
        TEST_ASSERT_DOUBLE_WITHIN(1e-12, (k % 2 == 0) ? 0.6 : 0.5, xAtEvent[k]);
    }
    TEST_ASSERT_DOUBLE_WITHIN(1e-12, 0.6, model->states[0]);
}

void test_atTheStepEnd_withAnAdaptiveIntegrator_isRefused(void)
{
    definition.integrator = &DORMAND_PRINCE_5;
    processAtTheStepEnd();
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 1.0));
    TEST_ASSERT_TRUE(modelDataUnchanged());
    TEST_ASSERT_NOT_NULL(strstr(model->message, "fixed-step"));
}

void test_anEventLocationThatIsNoMode_isRefused(void)
{
    definition.eventLocation = (eventLocationMode)2;
    instantiate();
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 1.0));
    TEST_ASSERT_TRUE(modelDataUnchanged());
    TEST_ASSERT_NOT_NULL(strstr(model->message, "eventLocation"));
}

/***************************************************
 * Failures
 ***************************************************/

void test_nonFiniteIndicatorAtTheStart_isADiscard_beforeAnythingChanged(void)
{
    nanIndicatorFrom = 0.0;
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 1.0));

    TEST_ASSERT_TRUE(modelDataUnchanged());
    TEST_ASSERT_NOT_NULL(strstr(model->message, "not finite"));
}

void test_nonFiniteIndicatorAfterAStep_rollsBackToTheStartOfTheCall(void)
{
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.2));
    nanIndicatorFrom = 0.45;
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 1.0));

    TEST_ASSERT_TRUE(modelDataUnchanged());
    TEST_ASSERT_EQUAL_DOUBLE(0.2, model->time);
}

void test_nonFiniteIndicatorAtATrial_rollsBackToTheStartOfTheCall(void)
{
    params()->level[0] = 0.3337;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.2));  /* takes the reference, which a rollback keeps */
    nanOffTheGrid = true;  /* finite at the ends of the steps, NaN at the trial times */
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 1.0));

    TEST_ASSERT_TRUE(modelDataUnchanged());
    TEST_ASSERT_EQUAL_INT(0, eventCount);
}

void test_chatteringIndicator_isAnError_afterTheZenoLimit(void)
{
    /* the update always turns the ramp towards 0.5: it slides along it, with
       ever closer events */
    action = ACTION_CHATTER;

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 1.0));

    TEST_ASSERT_EQUAL_INT(1000, eventCount);  /* the 1001st is refused before its update */
    TEST_ASSERT_NOT_NULL(strstr(model->message, "Zeno"));
}

void test_eventsThatAreFarApart_areNotLimited(void)
{
    /* more than 1000 bounces in one call, 0.003 apart */
    definition.numberOfEventIndicators = 2;
    definition.maxStepSize = 0.01;
    instantiate();
    action = ACTION_BOUNCE;
    Params* p = params();
    p->level[0] = 0.0;
    p->scale[0] = -1.0;
    p->level[1] = 0.003;
    p->scale[1] = 1.0;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 3.5));

    TEST_ASSERT_TRUE(eventCount > 1000);
}

void test_eventIndicatorsWithoutEventUpdate_areRefused(void)
{
    definition.eventUpdate = NULL;
    instantiate();
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 1.0));
    TEST_ASSERT_TRUE(modelDataUnchanged());
}

void test_numberOfEventIndicatorsWithoutTheirFunction_isRefused(void)
{
    definition.getEventIndicators = NULL;
    instantiate();

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 1.0));
}

void test_instanceWithoutTheMemoryOfTheIndicators_isRefused(void)
{
    /* an instance created for a definition without indicators */
    definition.numberOfEventIndicators = 0;
    instantiate();
    definition.numberOfEventIndicators = 1;

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 1.0));
    TEST_ASSERT_NOT_NULL(strstr(model->message, "memory"));
}

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_crossing_isLocatedWithinTheTolerance_onItsNewSide);
    RUN_TEST(test_crossingFromAbove_isLocatedToo);
    RUN_TEST(test_afterTheUpdate_theNewDomainIsTheReference_andNothingChatters);
    RUN_TEST(test_bouncingBetweenTwoLevels_findsEveryCrossing_evenWithinOneStep);
    RUN_TEST(test_twoIndicatorsChangingAtOneInstant_runOneUpdate);
    RUN_TEST(test_ofTwoCrossingsInOneStep_theEarlierComesFirst);
    RUN_TEST(test_rungeKutta4_locatesTheCrossing_andRestartsThere);
    RUN_TEST(test_dormandPrince5_locatesTheCrossing);
    RUN_TEST(test_adaptiveTrials_reachTheirTime_whenTheMethodFallsShort);
    RUN_TEST(test_afterAnEvent_theRestOfTheIntervalIsCutIntoEqualSteps);
    RUN_TEST(test_indicatorsThatNeverChange_leaveTheTrajectoryAsWithout_bitForBit);

    RUN_TEST(test_firstCall_takesTheReference_withoutAnEvent);
    RUN_TEST(test_crossingWithinTheToleranceOfTheEnd_isProcessedByTheNextCall_withTheInputsSetInBetween);
    RUN_TEST(test_crossingAtTheEnd_isProcessedOnce_also_afterARestoredSnapshot);
    RUN_TEST(test_inputThatMovesAnIndicatorAcross_triggersAnEventAtTheStartOfTheNextCall);
    RUN_TEST(test_changeAtTheStartOfAnEmptyCall_isLeftToTheNextCall);
    RUN_TEST(test_resetModel_forgetsTheReference);

    RUN_TEST(test_stateEventAndSampleHitAtOneInstant_runTheEventUpdateFirst_afterOneEvaluationOfTheOutputs);
    RUN_TEST(test_stateEventAndTimeEventAtOneInstant_runOneUpdate);
    RUN_TEST(test_stateEventBeforeATimeEvent_isProcessedFirst);
    RUN_TEST(test_timeEventBeforeAStateEvent_isProcessedFirst);

    RUN_TEST(test_atTheStepEnd_theCrossingIsProcessedAtTheEndOfItsStep_withoutTrials);
    RUN_TEST(test_atTheStepEnd_theEndOfTheCall_isProcessedByTheNextCall_withTheInputsSetInBetween);
    RUN_TEST(test_atTheStepEnd_theEndOfTheCall_isProcessedOnce_also_afterARestoredSnapshot);
    RUN_TEST(test_atTheStepEnd_onASampleHit_runsTheEventUpdateFirst);
    RUN_TEST(test_atTheStepEnd_onATimeEvent_runsOneUpdate);
    RUN_TEST(test_atTheStepEnd_aChatteringIndicator_hasAnEventAtEveryStepEnd);
    RUN_TEST(test_atTheStepEnd_withAnAdaptiveIntegrator_isRefused);
    RUN_TEST(test_anEventLocationThatIsNoMode_isRefused);

    RUN_TEST(test_nonFiniteIndicatorAtTheStart_isADiscard_beforeAnythingChanged);
    RUN_TEST(test_nonFiniteIndicatorAfterAStep_rollsBackToTheStartOfTheCall);
    RUN_TEST(test_nonFiniteIndicatorAtATrial_rollsBackToTheStartOfTheCall);
    RUN_TEST(test_chatteringIndicator_isAnError_afterTheZenoLimit);
    RUN_TEST(test_eventsThatAreFarApart_areNotLimited);
    RUN_TEST(test_eventIndicatorsWithoutEventUpdate_areRefused);
    RUN_TEST(test_numberOfEventIndicatorsWithoutTheirFunction_isRefused);
    RUN_TEST(test_instanceWithoutTheMemoryOfTheIndicators_isRefused);

    return UNITY_END();
}
