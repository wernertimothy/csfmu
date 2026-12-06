/**
 * Tests of the time events of simulateTo() (src/simulation.c): the event
 * update at the times a model schedules with getNextTimeEvent, alone and
 * together with the sample hits of a discrete update.
 *
 * The test model is a ramp whose slope is a discrete state, so explicit
 * Euler integrates it exactly. Its schedule is a list of times in its
 * parameters; a discrete state points at the next one. Its updates record
 * when they run, in which order and what they see; the integrator records
 * where its steps start; faults can be switched on.
 */

#include <math.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "simulation.h"
#include "integrator.h"
#include "evaluate.h"

/***************************************************
 * Test model: dx/dt = slope, y = x, s = slope; at the k-th time event
 * slope = r + k + 1; at every sample hit n = n + 1
 ***************************************************/

#define MAX_SCHEDULE 8

typedef struct { double times[MAX_SCHEDULE]; int count; } Params;  /* the schedule (not published) */
typedef struct { double r; } Inputs;
typedef struct { double y; double s; } Outputs;
typedef struct { double x; } States;
typedef struct { double slope; int next; int n; } DiscreteStates;
typedef struct { double extraEvent; bool hasExtraEvent; } Internals;  /* an event a discrete update scheduled */

#define MAX_RECORDS 2048

/* What the test model records */
static int eventCount;
static double eventTimes[MAX_RECORDS];
static double outputSeenAtEvent[MAX_RECORDS];   /* Outputs.s when the event update ran */
static double slopeBeforeEvent[MAX_RECORDS];    /* slope when the event update ran */
static int outputCallsAtEvent[MAX_RECORDS];     /* evaluations of the outputs so far */
static int hitCount;
static double hitTimes[MAX_RECORDS];
static int outputCallsAtHit[MAX_RECORDS];
static char order[MAX_RECORDS];                 /* 'E' event update, 'S' discrete update */
static int orderCount;
static int outputCalls;
static int queryCount;
static int stepCount;
static double stepStarts[MAX_RECORDS];
static double stepSizes[MAX_RECORDS];
static int derivativeCount;
static double derivativeTimes[MAX_RECORDS];
static int eventsAtDerivative[MAX_RECORDS];     /* event updates before the evaluation */

/* Faults and behaviors the test can switch on (the event or hit index, -1: never) */
static int discardAtEvent;
static int errorAtEvent;
static int nanAtEvent;
static int resetAtEvent;
static double resetValue;
static int scheduleAtHit;
static bool useForcedTime;
static double forcedTime;          /* returned by getNextTimeEvent if useForcedTime */
static double nanDerivativeAfter;  /* the state equation returns NaN after this time */

static void recordOrder(char kind)
{
    if (orderCount < MAX_RECORDS) {
        order[orderCount] = kind;
    }
    orderCount++;
}

static void stateEquation(modelInstance* m)
{
    if (derivativeCount < MAX_RECORDS) {
        derivativeTimes[derivativeCount] = m->time;
        eventsAtDerivative[derivativeCount] = eventCount;
    }
    derivativeCount++;
    const DiscreteStates* xd = m->discreteStates;
    m->stateDerivatives[0] = (m->time > nanDerivativeAfter) ? NAN : xd->slope;
}

static void outputEquation(modelInstance* m)
{
    outputCalls++;
    Outputs* out = m->outputs;
    const DiscreteStates* xd = m->discreteStates;
    out->y = m->states[0];
    out->s = xd->slope;
}

static double nextTimeEvent(modelInstance* m)
{
    const Params* p = m->params;
    const DiscreteStates* xd = m->discreteStates;
    const Internals* internals = m->internals;
    queryCount++;

    if (useForcedTime) {
        return forcedTime;
    }
    double scheduled = (xd->next < p->count) ? p->times[xd->next] : INFINITY;
    return internals->hasExtraEvent ? fmin(internals->extraEvent, scheduled) : scheduled;
}

static simStatus eventUpdate(modelInstance* m)
{
    const Params* p = m->params;
    const Inputs* in = m->inputs;
    DiscreteStates* xd = m->discreteStates;
    Internals* internals = m->internals;
    int event = eventCount++;
    recordOrder('E');

    if (event < MAX_RECORDS) {
        eventTimes[event] = m->time;
        outputSeenAtEvent[event] = ((const Outputs*)m->outputs)->s;
        slopeBeforeEvent[event] = xd->slope;
        outputCallsAtEvent[event] = outputCalls;
    }
    if (event == discardAtEvent) {
        return SIM_DISCARD;
    }
    if (event == errorAtEvent) {
        return modelError(m, "no update at event %d", event);
    }

    /* an extra event that comes before the scheduled one uses it up */
    double scheduled = (xd->next < p->count) ? p->times[xd->next] : INFINITY;
    if (internals->hasExtraEvent && internals->extraEvent <= scheduled) {
        internals->hasExtraEvent = false;
    } else {
        xd->next++;
    }
    xd->slope = (event == nanAtEvent) ? NAN : in->r + (double)event + 1.0;
    if (event == resetAtEvent) {
        m->states[0] = resetValue;
    }
    return SIM_OK;
}

static simStatus discreteUpdate(modelInstance* m)
{
    DiscreteStates* xd = m->discreteStates;
    Internals* internals = m->internals;
    int hit = hitCount++;
    recordOrder('S');

    if (hit < MAX_RECORDS) {
        hitTimes[hit] = m->time;
        outputCallsAtHit[hit] = outputCalls;
    }
    if (hit == scheduleAtHit) {
        internals->extraEvent = m->time;
        internals->hasExtraEvent = true;
    }
    xd->n++;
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

/* Adaptive explicit Euler that takes every step it is offered and, as a
   first-same-as-last method, leaves f at the end of its step */
static simStatus fsalEuler(modelInstance* m, double hMax, double* hTaken)
{
    double t0 = m->time;
    m->states[0] += hMax * m->stateDerivatives[0];
    m->time = t0 + hMax;
    *hTaken = hMax;
    return evaluateDerivatives(m);
}

static const integratorDef FSAL_EULER = {
    .name            = "adaptive Euler, first same as last",
    .step            = fsalEuler,
    .order           = 1,
    .adaptive        = true,
    .firstSameAsLast = true,
};

static const modelVariable VARIABLES[] = {
    { INPUT(r),              .start = 1.0 },
    { OUTPUT(y),             .dependsOn = "" },
    { OUTPUT(s),             .dependsOn = "" },
    { STATE(x),              .start = 0.0 },
    { DISCRETE_STATE(slope), .start = 0.0 },
    { DISCRETE_STATE(next),  .start = 0 },
    { DISCRETE_STATE(n),     .start = 0 },
};

static const modelDefinition BASE = {
    .name                 = "timed",
    .guid                 = "{00000000-0000-0000-0000-000000000032}",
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

    .getNextTimeEvent = nextTimeEvent,
    .eventUpdate      = eventUpdate,
};

/* The definition of the instance under test: BASE, changed by the test */
static modelDefinition definition;
static modelInstance* model;
static void* before;
static void* after;

/* Creates the instance under test for the current definition */
static void instantiate(void)
{
    freeModel(model);
    free(before);
    free(after);
    model = newModel(&definition);
    before = malloc(modelDataSize(&definition));
    after = malloc(modelDataSize(&definition));
}

/* Sets the schedule of the instance under test: count times (doubles) */
static void schedule(int count, ...)
{
    Params* p = model->params;
    va_list times;
    va_start(times, count);
    p->count = count;
    for (int k = 0; k < count; k++) {
        p->times[k] = va_arg(times, double);
    }
    va_end(times);
}

/* Makes the instance under test a sampled-data model with hits every 0.1 */
static void sampleEvery100ms(void)
{
    definition.discreteUpdate = discreteUpdate;
    definition.sampleTime = 0.1;
    instantiate();
}

/* Whether the model data equal those saved in `before`, bit for bit */
static bool modelDataUnchanged(void)
{
    saveModelData(model, after);
    return memcmp(before, after, modelDataSize(model->def)) == 0;
}

static const DiscreteStates* discreteStates(void)
{
    return model->discreteStates;
}

void setUp(void)
{
    eventCount = hitCount = orderCount = outputCalls = queryCount = stepCount = derivativeCount = 0;
    discardAtEvent = errorAtEvent = nanAtEvent = resetAtEvent = scheduleAtHit = -1;
    resetValue = 0.0;
    useForcedTime = false;
    forcedTime = 0.0;
    nanDerivativeAfter = INFINITY;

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
 * When the events are processed
 ***************************************************/

void test_eventsInTheInterval_areProcessedAtTheirTimes(void)
{
    schedule(2, 0.25, 0.32);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.4));

    TEST_ASSERT_EQUAL_INT(2, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.25, eventTimes[0]);  /* exactly, not up to rounding */
    TEST_ASSERT_EQUAL_DOUBLE(0.32, eventTimes[1]);
    TEST_ASSERT_EQUAL_INT(2, discreteStates()->next);

    /* the ramp with slopes 0, r + 1 = 2 and r + 2 = 3: Euler is exact */
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 2.0 * 0.07 + 3.0 * 0.08, model->states[0]);
    TEST_ASSERT_EQUAL_DOUBLE(0.4, model->time);
}

void test_noStageOfTheIntegration_crossesAnEvent(void)
{
    definition.integrator = &RUNGE_KUTTA_4;
    instantiate();
    schedule(1, 0.25);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.4));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_TRUE(derivativeCount > 0 && derivativeCount <= MAX_RECORDS);
    for (int k = 0; k < derivativeCount; k++) {
        if (eventsAtDerivative[k] == 0) {
            /* the last stage at t + h may differ from the event by rounding */
            TEST_ASSERT_TRUE_MESSAGE(derivativeTimes[k] <= 0.25 + 1e-15, "a stage before the event lies after it");
        } else {
            TEST_ASSERT_TRUE_MESSAGE(derivativeTimes[k] >= 0.25, "a stage after the event lies before it");
        }
    }
}

void test_everyIntervalBetweenEvents_isCutIntoEqualSteps(void)
{
    schedule(1, 0.25);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.4));

    /* [0, 0.25] in 3 steps, [0.25, 0.4] in 2 */
    TEST_ASSERT_EQUAL_INT(5, stepCount);
    for (int k = 0; k < 3; k++) {
        TEST_ASSERT_DOUBLE_WITHIN(1e-15, (double)k * (0.25 / 3), stepStarts[k]);
        TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.25 / 3, stepSizes[k]);
    }
    TEST_ASSERT_EQUAL_DOUBLE(0.25, stepStarts[3]);  /* exactly at the event */
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.325, stepStarts[4]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.075, stepSizes[3]);
}

void test_eventAtTheEnd_isProcessedByTheNextCall_withTheInputsSetInBetween(void)
{
    Inputs* in = model->inputs;
    schedule(1, 0.2);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.2));
    TEST_ASSERT_EQUAL_INT(0, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, ((const Outputs*)model->outputs)->s);  /* the value before the event */

    in->r = 5.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.3));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.2, eventTimes[0]);
    TEST_ASSERT_EQUAL_DOUBLE(6.0, discreteStates()->slope);  /* r + 1 = 5 + 1 */
}

void test_eventWithinTheToleranceOfTheEnd_staysForTheNextCall(void)
{
    /* the tolerance at 0.2 is 1e-9 * max(1, |t|) = 1e-9 */
    schedule(1, 0.2);
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.2 - 1e-10));
    TEST_ASSERT_EQUAL_INT(0, eventCount);

    /* the next call processes it at its start, without a step of 1e-10 to the event */
    int stepsBefore = stepCount;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.3));
    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.2 - 1e-10, eventTimes[0]);
    TEST_ASSERT_EQUAL_DOUBLE(0.2 - 1e-10, stepStarts[stepsBefore]);
}

void test_eventWithinTheToleranceBeforeTheEnd_staysForTheNextCall_too(void)
{
    schedule(1, 0.2);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.2 + 1e-10));

    TEST_ASSERT_EQUAL_INT(0, eventCount);
    TEST_ASSERT_EQUAL_INT(0, discreteStates()->next);
}

void test_eventBeyondTheToleranceBeforeTheEnd_isProcessedInTheCall(void)
{
    schedule(1, 0.2);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.2 + 2e-9));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.2, eventTimes[0]);
}

void test_eventAtTheStart_isProcessedByTheFirstCall(void)
{
    model->time = 0.3;
    schedule(1, 0.3);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.35));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.3, eventTimes[0]);
    TEST_ASSERT_EQUAL_DOUBLE(0.3, stepStarts[0]);  /* no step before it */
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 2.0 * 0.05, model->states[0]);
}

void test_emptyInterval_processesNoEvent(void)
{
    schedule(1, 0.0);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.0));

    TEST_ASSERT_EQUAL_INT(0, eventCount);  /* the event at 0 is left to the next call */
}

void test_eventsBeforeTheStart_areCaughtUp_inOrder(void)
{
    model->time = 1.0;
    schedule(3, 0.2, 0.5, 1.5);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 2.0));

    TEST_ASSERT_EQUAL_INT(3, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(1.0, eventTimes[0]);  /* both caught up at the start */
    TEST_ASSERT_EQUAL_DOUBLE(1.0, eventTimes[1]);
    TEST_ASSERT_EQUAL_DOUBLE(1.5, eventTimes[2]);
    TEST_ASSERT_EQUAL_DOUBLE(1.0, stepStarts[0]);  /* without integrating before them */

    /* the outputs are evaluated once per instant, before its first update */
    TEST_ASSERT_EQUAL_INT(outputCallsAtEvent[0], outputCallsAtEvent[1]);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, outputSeenAtEvent[1]);
    TEST_ASSERT_EQUAL_DOUBLE(2.0, slopeBeforeEvent[1]);

    /* slope r + 2 = 3 from 1.0, r + 3 = 4 from 1.5 */
    TEST_ASSERT_DOUBLE_WITHIN(1e-14, 3.0 * 0.5 + 4.0 * 0.5, model->states[0]);
}

void test_eventThatStaysDue_isAnError_afterTheIterationLimit(void)
{
    useForcedTime = true;
    forcedTime = 0.1;

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 0.5));

    TEST_ASSERT_EQUAL_INT(1000, eventCount);
    TEST_ASSERT_NOT_NULL(strstr(model->message, "more than 1000 time events at t = 0.1"));
    TEST_ASSERT_EQUAL_DOUBLE(0.1, model->time);  /* an error keeps the values */
}

void test_eventTimeThatIsNaN_isRefused_beforeAnythingChanges(void)
{
    useForcedTime = true;
    forcedTime = NAN;
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 0.5));

    TEST_ASSERT_NOT_NULL(strstr(model->message, "is NaN"));
    TEST_ASSERT_EQUAL_INT(0, stepCount);
    TEST_ASSERT_TRUE(modelDataUnchanged());
}

void test_eventTimeThatBecomesNaN_isAnError(void)
{
    schedule(2, 0.1, NAN);

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 0.5));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_STRING("The time of the next time event, asked at t = 0.1, is NaN.", model->message);
}

void test_withoutFurtherEvents_theCallIntegratesToTheEnd(void)
{
    schedule(0);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.35));

    TEST_ASSERT_EQUAL_INT(0, eventCount);
    TEST_ASSERT_EQUAL_INT(4, stepCount);  /* 0.35 in 4 equal steps of at most 0.1 */
    TEST_ASSERT_EQUAL_INT(1, queryCount);
}

void test_theModelIsAskedAgainAtEveryCall(void)
{
    Params* p = model->params;
    schedule(1, 0.5);
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.2));

    p->times[0] = 0.25;  /* e.g. a tunable parameter the master changed */
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.3));

    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.25, eventTimes[0]);
}

/***************************************************
 * What an event does
 ***************************************************/

void test_outputsAreEvaluatedBeforeTheUpdate(void)
{
    schedule(2, 0.15, 0.3);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.4));

    for (int k = 0; k < eventCount; k++) {
        TEST_ASSERT_EQUAL_DOUBLE(slopeBeforeEvent[k], outputSeenAtEvent[k]);
    }
    TEST_ASSERT_EQUAL_DOUBLE(2.0, outputSeenAtEvent[1]);  /* the slope of the event at 0.15: r + 1 */
}

void test_eventUpdate_mayResetTheStates(void)
{
    resetAtEvent = 0;
    resetValue = 10.0;
    schedule(1, 0.25);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.4));

    /* x = 0 until the reset to 10 at 0.25, then the slope r + 1 = 2 */
    TEST_ASSERT_DOUBLE_WITHIN(1e-14, 10.0 + 2.0 * 0.15, model->states[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-14, 10.0 + 2.0 * 0.15, ((const Outputs*)model->outputs)->y);
}

void test_firstSameAsLast_evaluatesTheDerivativesAgainAfterAnEvent(void)
{
    definition.integrator = &FSAL_EULER;
    instantiate();
    schedule(1, 0.15);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.3));

    /* f at the start, at the end of every step (first same as last), and
       again after the event at 0.15, with the new slope */
    double expectedTimes[] = { 0.0, 0.1, 0.15, 0.15, 0.25, 0.3 };
    TEST_ASSERT_EQUAL_INT(ARRAY_LEN(expectedTimes), derivativeCount);
    for (int k = 0; k < derivativeCount; k++) {
        TEST_ASSERT_DOUBLE_WITHIN(1e-15, expectedTimes[k], derivativeTimes[k]);
    }
    TEST_ASSERT_EQUAL_DOUBLE(0.15, eventTimes[0]);  /* the adaptive steps end exactly there */
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 2.0 * 0.15, model->states[0]);
}

/***************************************************
 * Together with sample hits
 ***************************************************/

void test_eventAndHitAtOneInstant_runTheEventUpdateFirst(void)
{
    sampleEvery100ms();
    schedule(1, 0.2);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.25));

    TEST_ASSERT_EQUAL_INT(4, orderCount);
    TEST_ASSERT_EQUAL_MEMORY("SSES", order, 4);
    TEST_ASSERT_EQUAL_DOUBLE(0.2, eventTimes[0]);
    TEST_ASSERT_EQUAL_DOUBLE(0.2, hitTimes[2]);
    /* one evaluation of the outputs for both updates */
    TEST_ASSERT_EQUAL_INT(outputCallsAtEvent[0], outputCallsAtHit[2]);
}

void test_eventWithinTheToleranceOfAHit_isProcessedWithIt(void)
{
    /* 5e-10 after the hit at 0.2: within the tolerance of the event (1e-9),
       beyond the one of the hit (1e-9 * sampleTime = 1e-10) */
    sampleEvery100ms();
    schedule(1, 0.2 + 5e-10);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.25));

    TEST_ASSERT_EQUAL_MEMORY("SSES", order, 4);
    TEST_ASSERT_EQUAL_DOUBLE(0.2, eventTimes[0]);
    TEST_ASSERT_EQUAL_DOUBLE(0.2, hitTimes[2]);
}

void test_discreteUpdateMayScheduleAnEvent_atItsOwnInstant(void)
{
    sampleEvery100ms();
    scheduleAtHit = 1;
    schedule(0);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.25));

    TEST_ASSERT_EQUAL_INT(4, orderCount);
    TEST_ASSERT_EQUAL_MEMORY("SSES", order, 4);
    TEST_ASSERT_EQUAL_DOUBLE(0.1, eventTimes[0]);
    TEST_ASSERT_EQUAL_INT(outputCallsAtHit[1], outputCallsAtEvent[0]);
}

void test_sampleHitsAlone_areProcessedAsBefore(void)
{
    sampleEvery100ms();
    schedule(0);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.35));

    TEST_ASSERT_EQUAL_INT(4, hitCount);
    for (int k = 0; k < hitCount; k++) {
        TEST_ASSERT_EQUAL_DOUBLE((double)k * 0.1, hitTimes[k]);
    }
    TEST_ASSERT_EQUAL_INT(0, eventCount);
}

/***************************************************
 * Failures
 ***************************************************/

void test_updateThatDiscards_rollsBackAllModelData(void)
{
    discardAtEvent = 1;
    schedule(2, 0.25, 0.32);
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 0.4));

    TEST_ASSERT_EQUAL_STRING("The event update at t = 0.32 failed.", model->message);
    TEST_ASSERT_TRUE(modelDataUnchanged());
}

void test_updateThatFails_isAnError_withoutRollback(void)
{
    errorAtEvent = 1;
    schedule(2, 0.25, 0.32);

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 0.4));

    TEST_ASSERT_EQUAL_STRING("no update at event 1", model->message);
    TEST_ASSERT_EQUAL_INT(1, discreteStates()->next);
    TEST_ASSERT_EQUAL_DOUBLE(0.32, model->time);
}

void test_nonFiniteDiscreteStateAfterAnEvent_isDiscarded(void)
{
    nanAtEvent = 0;
    schedule(1, 0.25);
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 0.4));

    TEST_ASSERT_EQUAL_STRING("Discrete state 'slope' is not finite at t = 0.25.", model->message);
    TEST_ASSERT_TRUE(modelDataUnchanged());
}

void test_nonFiniteReset_isDiscarded(void)
{
    resetAtEvent = 0;
    resetValue = NAN;
    schedule(1, 0.25);
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 0.4));

    TEST_ASSERT_EQUAL_STRING("State 'x' is not finite after the event update at t = 0.25.", model->message);
    TEST_ASSERT_TRUE(modelDataUnchanged());
}

void test_failureAfterAnEvent_rollsTheEventBack(void)
{
    schedule(1, 0.25);
    nanDerivativeAfter = 0.3;  /* f is NaN in the interval after the event */
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 0.4));

    TEST_ASSERT_EQUAL_INT(1, eventCount);   /* the event at 0.25 ran ... */
    TEST_ASSERT_TRUE(modelDataUnchanged());  /* ... and was rolled back */
    TEST_ASSERT_EQUAL_INT(0, discreteStates()->next);
}

void test_timeEventsWithoutEventUpdate_isRefused_beforeAnythingChanges(void)
{
    definition.eventUpdate = NULL;
    instantiate();
    schedule(1, 0.25);
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 0.4));

    TEST_ASSERT_NOT_NULL(strstr(model->message, "no eventUpdate"));
    TEST_ASSERT_EQUAL_INT(0, stepCount);
    TEST_ASSERT_TRUE(modelDataUnchanged());
}

void test_modelWithoutTimeEvents_isNotAsked(void)
{
    definition.getNextTimeEvent = NULL;
    definition.eventUpdate = NULL;
    instantiate();
    schedule(1, 0.25);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.35));

    TEST_ASSERT_EQUAL_INT(0, queryCount);
    TEST_ASSERT_EQUAL_INT(0, eventCount);
    TEST_ASSERT_EQUAL_INT(4, stepCount);
}

int main(void)
{
    UNITY_BEGIN();
    RUN_TEST(test_eventsInTheInterval_areProcessedAtTheirTimes);
    RUN_TEST(test_noStageOfTheIntegration_crossesAnEvent);
    RUN_TEST(test_everyIntervalBetweenEvents_isCutIntoEqualSteps);
    RUN_TEST(test_eventAtTheEnd_isProcessedByTheNextCall_withTheInputsSetInBetween);
    RUN_TEST(test_eventWithinTheToleranceOfTheEnd_staysForTheNextCall);
    RUN_TEST(test_eventWithinTheToleranceBeforeTheEnd_staysForTheNextCall_too);
    RUN_TEST(test_eventBeyondTheToleranceBeforeTheEnd_isProcessedInTheCall);
    RUN_TEST(test_eventAtTheStart_isProcessedByTheFirstCall);
    RUN_TEST(test_emptyInterval_processesNoEvent);
    RUN_TEST(test_eventsBeforeTheStart_areCaughtUp_inOrder);
    RUN_TEST(test_eventThatStaysDue_isAnError_afterTheIterationLimit);
    RUN_TEST(test_eventTimeThatIsNaN_isRefused_beforeAnythingChanges);
    RUN_TEST(test_eventTimeThatBecomesNaN_isAnError);
    RUN_TEST(test_withoutFurtherEvents_theCallIntegratesToTheEnd);
    RUN_TEST(test_theModelIsAskedAgainAtEveryCall);
    RUN_TEST(test_outputsAreEvaluatedBeforeTheUpdate);
    RUN_TEST(test_eventUpdate_mayResetTheStates);
    RUN_TEST(test_firstSameAsLast_evaluatesTheDerivativesAgainAfterAnEvent);
    RUN_TEST(test_eventAndHitAtOneInstant_runTheEventUpdateFirst);
    RUN_TEST(test_eventWithinTheToleranceOfAHit_isProcessedWithIt);
    RUN_TEST(test_discreteUpdateMayScheduleAnEvent_atItsOwnInstant);
    RUN_TEST(test_sampleHitsAlone_areProcessedAsBefore);
    RUN_TEST(test_updateThatDiscards_rollsBackAllModelData);
    RUN_TEST(test_updateThatFails_isAnError_withoutRollback);
    RUN_TEST(test_nonFiniteDiscreteStateAfterAnEvent_isDiscarded);
    RUN_TEST(test_nonFiniteReset_isDiscarded);
    RUN_TEST(test_failureAfterAnEvent_rollsTheEventBack);
    RUN_TEST(test_timeEventsWithoutEventUpdate_isRefused_beforeAnythingChanges);
    RUN_TEST(test_modelWithoutTimeEvents_isNotAsked);
    return UNITY_END();
}
