/**
 * Tests of the cost of locating a state event in simulateTo()
 * (src/simulation.c): the number of trials, i.e. of integration steps taken
 * again from the start of the step to a trial time, until the time where an
 * event indicator changes its domain is known within the tolerance of the
 * location.
 *
 * The test model integrates dx/dt = 1 with explicit Euler in one step of
 * 1 ms, the frame [0.5, 0.501], and its event indicator reads the time only,
 * z = shape(t - t0). So the event time t0 is known, and the shape of the
 * indicator alone decides how many trials the location takes. A trial starts
 * at the start of the step, like the step itself, so the trials are the steps
 * that start there, less the step itself. A linear indicator takes two
 * trials, a smooth one a few more, and the hardest ones (kinks, an indicator
 * that is 0 on an interval) stay within the bound of the bisection.
 *
 * Processed at the end of the step instead (EVENT_AT_STEP_END), an event
 * takes no trials, whatever the shape of its indicator: the frame is one
 * step, as without an event, and the event is due at its end.
 */

#include <math.h>
#include <stdlib.h>
#include "unity.h"
#include "model.h"
#include "simulation.h"
#include "integrator.h"

/***************************************************
 * Test model
 ***************************************************/

#define FRAME_START 0.5
#define STEP        1e-3
#define FRAME_END   (FRAME_START + STEP)

/* Number of event times spread over the frame by eventTime() */
#define EVENT_TIMES 50

/* The shapes of the indicator, d = t - t0 */
typedef enum {
    LINEAR_UP,          /* d */
    LINEAR_DOWN,        /* -d */
    KINK_FLAT_AFTER,    /* slope 1, then 1e-6 */
    KINK_FLAT_BEFORE,   /* slope 1e-6, then 1 */
    QUADRATIC,          /* d + 500 * d * |d|: smooth and monotone, curved within the frame */
    ZERO_AT_EVENT_UP,   /* d, but exactly 0 within ZERO_BAND of t0, where the secant lands */
    ZERO_AT_EVENT_DOWN, /* -d, the same */
    ZERO_ON_INTERVAL    /* -d before t0, 0 on [t0, t0 + PLATEAU), then -(d - PLATEAU) */
} indicatorShape;

/* Half the width of the band around t0 where ZERO_AT_EVENT_* is 0, far
   below the tolerance of the location and far above the rounding of the
   secant */
#define ZERO_BAND 1e-13

/* Length of the interval on which ZERO_ON_INTERVAL is 0 */
#define PLATEAU (0.25 * STEP)

typedef struct { double t0; int shape; } Params;
typedef struct { double y; } Outputs;
typedef struct { double x; } States;
typedef struct { int events; } DiscreteStates;

static int eventCount;
static double eventTime;
static int stepsAtTheFrameStart;

static double indicator(int shape, double d)
{
    switch (shape) {
        case LINEAR_UP:          return d;
        case LINEAR_DOWN:        return -d;
        case KINK_FLAT_AFTER:    return (d < 0.0) ? d : 1e-6 * d;
        case KINK_FLAT_BEFORE:   return (d < 0.0) ? 1e-6 * d : d;
        case QUADRATIC:          return d + 500.0 * d * fabs(d);
        case ZERO_AT_EVENT_UP:   return (fabs(d) < ZERO_BAND) ? 0.0 : d;
        case ZERO_AT_EVENT_DOWN: return (fabs(d) < ZERO_BAND) ? 0.0 : -d;
        default:                 return (d < 0.0) ? -d : ((d < PLATEAU) ? 0.0 : -(d - PLATEAU));
    }
}

static void stateEquation(modelInstance* m)
{
    m->stateDerivatives[0] = 1.0;
}

static void outputEquation(modelInstance* m)
{
    ((Outputs*)m->outputs)->y = m->states[0];
}

static void eventIndicators(modelInstance* m)
{
    const Params* p = m->params;
    m->eventIndicators[0] = indicator(p->shape, m->time - p->t0);
}

static simStatus eventUpdate(modelInstance* m)
{
    ((DiscreteStates*)m->discreteStates)->events++;
    eventCount++;
    eventTime = m->time;
    return SIM_OK;
}

/* Explicit Euler that counts the steps that start at the start of the frame:
   the step itself and every trial of the location */
static simStatus countingEuler(modelInstance* m, double hMax, double* hTaken)
{
    if (m->time == FRAME_START) {
        stepsAtTheFrameStart++;
    }
    return FORWARD_EULER.step(m, hMax, hTaken);
}

static const integratorDef COUNTING_EULER = {
    .name  = "counting Euler",
    .step  = countingEuler,
    .order = 1,
};

static const modelVariable VARIABLES[] = {
    { PARAM(t0),              .start = FRAME_START },
    { PARAM(shape),           .start = LINEAR_UP },
    { OUTPUT(y),              .dependsOn = "" },
    { STATE(x),               .start = 0.0 },
    { DISCRETE_STATE(events), .start = 0 },
};

static const modelDefinition DEFINITION = {
    .name                 = "time crossing",
    .guid                 = "{00000000-0000-0000-0000-000000000034}",
    .variables            = VARIABLES,
    .numberOfVariables    = ARRAY_LEN(VARIABLES),
    .sizeOfParams         = sizeof(Params),
    .sizeOfOutputs        = sizeof(Outputs),
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    .numberOfStates       = NUMBER_OF_DOUBLES(States),

    .getStateDerivatives = stateEquation,
    .getOutputs          = outputEquation,
    .integrator          = &COUNTING_EULER,
    .maxStepSize         = STEP,

    .eventUpdate             = eventUpdate,
    .numberOfEventIndicators = 1,
    .getEventIndicators      = eventIndicators,
};

static modelInstance* model;

/* The tolerance of the location at time t (src/simulation.c) */
static double locationTolerance(double t)
{
    return fmax(1e-12, 1e-11 * fabs(t));
}

/* The most trials a location of the frame may take: the bracket halves at
   least every fourth trial, from the step down to the tolerance at the start
   of the frame, the smallest one in it */
static int trialBound(void)
{
    return 4 * (int)ceil(log2(STEP / locationTolerance(FRAME_START)));
}

/* Event time k of EVENT_TIMES, spread over the part [from, to] of the frame
   (fractions of the step) */
static double eventTimeInFrame(int k, double from, double to)
{
    return FRAME_START + (from + (to - from) * ((double)k + 0.5) / EVENT_TIMES) * STEP;
}

/* Steps through the frame with the event of the indicator at t0 and returns
   the number of trials of its location; the event's time is in eventTime */
static int locate(indicatorShape shape, double t0)
{
    freeModel(model);
    model = newModel(&DEFINITION);
    TEST_ASSERT_NOT_NULL(model);
    Params* p = model->params;
    p->t0 = t0;
    p->shape = shape;
    model->time = FRAME_START;
    model->states[0] = FRAME_START;
    eventCount = 0;
    stepsAtTheFrameStart = 0;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, FRAME_END));
    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(FRAME_END, model->time);

    /* The core counts the same trials */
    TEST_ASSERT_EQUAL_UINT64((uint64_t)(stepsAtTheFrameStart - 1), model->statistics.lastCall.locationTrials);
    return stepsAtTheFrameStart - 1;
}

/* Whether the event lies at the time where the indicator changes its
   domain or after it, at most the tolerance of the location: the first time
   found on the new side */
static bool locatedAt(double change)
{
    return eventTime >= change && eventTime - change <= locationTolerance(eventTime);
}

void setUp(void)
{
    model = NULL;
}

void tearDown(void)
{
    freeModel(model);
    model = NULL;
}

/* Steps through the frame with the event of the indicator at t0, processed
   at the end of the step, and then through the next frame, at whose start
   the event is due: each frame takes one step and no trials */
static void processAtTheStepEnd(indicatorShape shape, double t0)
{
    static modelDefinition definition;
    definition = DEFINITION;
    definition.eventLocation = EVENT_AT_STEP_END;
    freeModel(model);
    model = newModel(&definition);
    TEST_ASSERT_NOT_NULL(model);
    Params* p = model->params;
    p->t0 = t0;
    p->shape = shape;
    model->time = FRAME_START;
    model->states[0] = FRAME_START;
    eventCount = 0;
    stepsAtTheFrameStart = 0;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, FRAME_END));
    TEST_ASSERT_EQUAL_INT(0, eventCount);  /* due at the end of the frame: left to the next call */
    TEST_ASSERT_EQUAL_INT(1, stepsAtTheFrameStart);
    TEST_ASSERT_EQUAL_UINT64(1, model->statistics.lastCall.steps);
    TEST_ASSERT_EQUAL_UINT64(0, model->statistics.lastCall.locationTrials);

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, FRAME_END + STEP));
    TEST_ASSERT_EQUAL_INT(1, eventCount);
    TEST_ASSERT_EQUAL_DOUBLE(FRAME_END, eventTime);
    TEST_ASSERT_EQUAL_UINT64(1, model->statistics.lastCall.steps);
    TEST_ASSERT_EQUAL_UINT64(0, model->statistics.lastCall.locationTrials);
}

/***************************************************
 * Tests
 ***************************************************/

void test_linearIndicator_isLocatedInTwoTrials(void)
{
    /* the secant lands on the event, and a trial half a tolerance beside it
       confirms it */
    const indicatorShape shapes[] = { LINEAR_UP, LINEAR_DOWN };
    for (size_t s = 0; s < ARRAY_LEN(shapes); s++) {
        for (int k = 0; k < EVENT_TIMES; k++) {
            double t0 = eventTimeInFrame(k, 0.0, 1.0);
            TEST_ASSERT_EQUAL_INT(2, locate(shapes[s], t0));
            TEST_ASSERT_TRUE(locatedAt(t0));
        }
    }
}

void test_indicatorThatIsZeroWhereTheSecantLands_isLocatedInTwoTrials(void)
{
    /* z = 0 counts as z <= 0: on the old side if the indicator rises (the
       domain changes at t0 + ZERO_BAND), on the new side if it falls (at
       t0 - ZERO_BAND) */
    const indicatorShape shapes[] = { ZERO_AT_EVENT_UP, ZERO_AT_EVENT_DOWN };
    const double changes[] = { ZERO_BAND, -ZERO_BAND };
    for (size_t s = 0; s < ARRAY_LEN(shapes); s++) {
        for (int k = 0; k < EVENT_TIMES; k++) {
            double t0 = eventTimeInFrame(k, 0.0, 1.0);
            TEST_ASSERT_EQUAL_INT(2, locate(shapes[s], t0));
            TEST_ASSERT_TRUE(locatedAt(t0 + changes[s]));
        }
    }
}

void test_smoothIndicator_convergesSuperlinearly(void)
{
    /* approached from one side, the secant leaves one end in place: the
       weighting of that end lets the next trials cross over, so the location
       converges in a few trials, the same at every event time (measured: 7;
       11 to 20 where the bisection takes the place of the weighted trial).
       The bound leaves room for rounding */
    for (int k = 0; k < EVENT_TIMES; k++) {
        double t0 = eventTimeInFrame(k, 0.0, 1.0);
        TEST_ASSERT_LESS_OR_EQUAL_INT(9, locate(QUADRATIC, t0));
        TEST_ASSERT_TRUE(locatedAt(t0));
    }
}

void test_kinkedIndicator_isLocatedWithinTheBound(void)
{
    /* the hardest indicators for the secant: the bisection bounds them. It
       gives way to the weighted estimate only once, where the weighting
       starts: on average at most 66 trials per event (measured: 61.8; 88.9
       if it gave way at every weighted trial) */
    const indicatorShape shapes[] = { KINK_FLAT_AFTER, KINK_FLAT_BEFORE };
    for (size_t s = 0; s < ARRAY_LEN(shapes); s++) {
        int trials = 0;
        for (int k = 0; k < EVENT_TIMES; k++) {
            double t0 = eventTimeInFrame(k, 0.0, 1.0);
            int n = locate(shapes[s], t0);
            TEST_ASSERT_LESS_OR_EQUAL_INT(trialBound(), n);
            TEST_ASSERT_TRUE(locatedAt(t0));
            trials += n;
        }
        TEST_ASSERT_LESS_OR_EQUAL_INT(66 * EVENT_TIMES, trials);
    }
}

void test_indicatorThatIsZeroOnAnInterval_isLocatedAtItsStart_withinTheBound(void)
{
    /* the secant lands inside the interval, on the new side but not at the
       change: the trial half a tolerance beside it finds the indicator still
       0, and the location goes on to the start of the interval. The interval
       ends inside the frame, so the indicator at the end of the step is
       negative. Once the right end lies inside the interval, the indicator
       there is 0 and the secant estimate lies on that end, so where the
       bracket has not halved the bisection stays (measured: at most 45
       trials; 48 to 57 if the estimate, moved inside by a tenth of the
       bracket, took the place of the bisection) */
    for (int k = 0; k < EVENT_TIMES; k++) {
        double t0 = eventTimeInFrame(k, 0.0, 0.7);
        int trials = locate(ZERO_ON_INTERVAL, t0);
        TEST_ASSERT_LESS_OR_EQUAL_INT(trialBound(), trials);
        TEST_ASSERT_LESS_OR_EQUAL_INT(47, trials);
        TEST_ASSERT_TRUE(locatedAt(t0));
    }
}

void test_atTheStepEnd_everyIndicator_takesOneStepPerFrame_andNoTrials(void)
{
    const indicatorShape shapes[] = {
        LINEAR_UP, LINEAR_DOWN, KINK_FLAT_AFTER, KINK_FLAT_BEFORE, QUADRATIC, ZERO_AT_EVENT_UP, ZERO_AT_EVENT_DOWN
    };
    for (size_t s = 0; s < ARRAY_LEN(shapes); s++) {
        for (int k = 0; k < EVENT_TIMES; k++) {
            processAtTheStepEnd(shapes[s], eventTimeInFrame(k, 0.0, 1.0));
        }
    }
    for (int k = 0; k < EVENT_TIMES; k++) {
        processAtTheStepEnd(ZERO_ON_INTERVAL, eventTimeInFrame(k, 0.0, 0.7));
    }
}

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_linearIndicator_isLocatedInTwoTrials);
    RUN_TEST(test_indicatorThatIsZeroWhereTheSecantLands_isLocatedInTwoTrials);
    RUN_TEST(test_smoothIndicator_convergesSuperlinearly);
    RUN_TEST(test_kinkedIndicator_isLocatedWithinTheBound);
    RUN_TEST(test_indicatorThatIsZeroOnAnInterval_isLocatedAtItsStart_withinTheBound);
    RUN_TEST(test_atTheStepEnd_everyIndicator_takesOneStepPerFrame_andNoTrials);

    return UNITY_END();
}
