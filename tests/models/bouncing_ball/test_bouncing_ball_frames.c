/**
 * C tests of the bouncing ball (src/models/bouncing_ball/) in frames of
 * 1 ms, as a real-time simulation runs it, through simulateTo(), the path of
 * fmi2DoStep, on copies of its definition that differ from it only in where
 * the impacts are processed (eventLocation):
 *
 * - At the end of the step (EVENT_AT_STEP_END), every frame costs the same:
 *   one step, its evaluations of the state equation, no location trials,
 *   and the event update in a frame with an impact. The ball comes to rest
 *   after the 24 impacts of the exact solution, each processed at most one
 *   frame after the ball crossed the floor, and leaves the floor with the
 *   exact speed e^k * sqrt(2 * g * h0): the update takes the speed of
 *   impact from the speed at the floor, not from where the step ended.
 * - The outputs at the end of a frame in which the ball crossed the floor
 *   show it below the floor; the update runs at the start of the next frame.
 *   Each impact is processed once.
 * - Located (EVENT_LOCATE, the model's own setting), the impacts are at
 *   their exact times, and a frame with an impact costs more than one
 *   without.
 * - A snapshot taken at the end of a frame with an impact still due repeats
 *   the frames after it bit for bit.
 *
 * The FMU of the model locates its events, so the frames at the end of the
 * step are tested here, where the definition can be copied.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "simulation.h"
#include "bouncing_ball/variables.h"

#define FRAME   1e-3  /* the frame of a real-time simulation: one integration step per call */
#define FRAMES  3000  /* 0 to 3 s: the ball rests at about 2.57 s */
#define IMPACTS 24    /* of the exact solution: e^24 * sqrt(2 * g * h0) < v_min < e^23 * sqrt(2 * g * h0) */

static modelInstance* model;
static void* snapshot;
static long updates;

/* What one frame did */
typedef struct {
    uint64_t derivatives;
    uint64_t steps;
    uint64_t locationTrials;
    long updates;
    int bounces;      /* impacts so far, at the end of the frame */
    double tImpact;   /* time of the last impact, at the end of the frame */
    double v;         /* velocity at the end of the frame */
    double height;    /* the output at the end of the frame */
} frameRecord;

static frameRecord frames[FRAMES];

static simStatus countingUpdate(modelInstance* m)
{
    updates++;
    return bouncingBallEventUpdate(m);
}

void setUp(void)
{
    model = NULL;
    snapshot = NULL;
    updates = 0;
    memset(frames, 0, sizeof(frames));
}

void tearDown(void)
{
    freeModel(model);
    free(snapshot);
}

/* A copy of the definition with the given eventLocation and an event update
   that counts its calls */
static modelDefinition copyWith(eventLocationMode eventLocation)
{
    modelDefinition copy = MODEL_DEFINITION;
    copy.eventLocation = eventLocation;
    copy.eventUpdate = countingUpdate;
    return copy;
}

/* An instance of a copy of the definition (static: the instance keeps a
   pointer to it), initialized with the start values */
static modelInstance* instantiate(const modelDefinition* copy)
{
    modelInstance* m = newModel(copy);
    TEST_ASSERT_NOT_NULL(m);
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, initializeModel(m), m->message);
    return m;
}

/* Simulates the frames first to last - 1 on the grid n * FRAME, as
   fmi2DoStep does, and records each one */
static void runFrames(modelInstance* m, int first, int last)
{
    for (int n = first; n < last; n++) {
        long updatesBefore = updates;
        TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, simulateTo(m, (double)(n + 1) * FRAME), m->message);

        const States* x = (const States*)m->states;
        const DiscreteStates* xd = m->discreteStates;
        const Outputs* y = m->outputs;
        frameRecord* r = &frames[n];
        r->derivatives = m->statistics.lastCall.derivatives;
        r->steps = m->statistics.lastCall.steps;
        r->locationTrials = m->statistics.lastCall.locationTrials;
        r->updates = updates - updatesBefore;
        r->bounces = xd->bounces;
        r->tImpact = xd->t_impact;
        r->v = x->v;
        r->height = y->height;
    }
}

/* The speed with which the ball leaves the floor after impact k (1, 2, ...)
   of the exact solution */
static double reboundSpeed(const Params* p, int k)
{
    return pow(p->e, k) * sqrt(2.0 * p->g * 1.0);
}

/***************************************************
 * At the end of the step
 ***************************************************/

void test_atTheStepEnd_everyFrameCostsTheSame(void)
{
    static modelDefinition copy;
    copy = copyWith(EVENT_AT_STEP_END);
    model = instantiate(&copy);
    runFrames(model, 0, FRAMES);

    uint64_t derivatives = frames[0].derivatives;
    long framesWithAnUpdate = 0;
    for (int n = 0; n < FRAMES; n++) {
        char message[96];
        snprintf(message, sizeof(message), "frame %d, from t = %.3f s", n, (double)n * FRAME);
        TEST_ASSERT_EQUAL_UINT64_MESSAGE(1, frames[n].steps, message);
        TEST_ASSERT_EQUAL_UINT64_MESSAGE(derivatives, frames[n].derivatives, message);
        TEST_ASSERT_EQUAL_UINT64_MESSAGE(0, frames[n].locationTrials, message);
        TEST_ASSERT_TRUE_MESSAGE(frames[n].updates <= 1, message);
        framesWithAnUpdate += frames[n].updates;
    }
    TEST_ASSERT_EQUAL_UINT64(4, derivatives);  /* the four stages of RUNGE_KUTTA_4 */

    /* One update per impact, and the ball at rest after the last one */
    const DiscreteStates* xd = model->discreteStates;
    TEST_ASSERT_EQUAL_INT(IMPACTS, xd->bounces);
    TEST_ASSERT_EQUAL_INT(IMPACTS, updates);
    TEST_ASSERT_EQUAL_INT(IMPACTS, framesWithAnUpdate);
    TEST_ASSERT_TRUE(xd->resting);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, ((const States*)model->states)->h);

    char message[96];
    snprintf(message, sizeof(message), "%llu evaluations of the state equation per frame, at rest from %.3f s",
             (unsigned long long)derivatives, xd->t_impact);
    TEST_MESSAGE(message);
}

void test_atTheStepEnd_everyImpactIsAtMostOneFrameLate(void)
{
    static modelDefinition copy;
    copy = copyWith(EVENT_AT_STEP_END);
    model = instantiate(&copy);
    const Params* p = model->params;
    runFrames(model, 0, FRAMES);

    /* The ball falls from h0 = 1 m; after impact k it flies for 2 * v_k / g
       from where that impact was processed */
    double crossing = sqrt(2.0 * 1.0 / p->g);
    double largestDelay = 0.0;
    double largestSpeedError = 0.0;
    int impacts = 0;
    for (int n = 0; n < FRAMES; n++) {
        if (frames[n].bounces == impacts) {
            continue;
        }
        impacts++;
        TEST_ASSERT_EQUAL_INT_MESSAGE(impacts, frames[n].bounces, "one impact per frame at most");

        double delay = frames[n].tImpact - crossing;
        char message[128];
        snprintf(message, sizeof(message), "impact %d at t = %.6f s, %.3g s after the ball crossed the floor",
                 impacts, frames[n].tImpact, delay);
        TEST_ASSERT_TRUE_MESSAGE(delay >= -1e-12 && delay <= FRAME + 1e-12, message);
        largestDelay = fmax(largestDelay, delay);

        if (impacts < IMPACTS) {
            double v = reboundSpeed(p, impacts);
            double error = fabs(frames[n].v - v + p->g * ((double)(n + 1) * FRAME - frames[n].tImpact)) / v;
            TEST_ASSERT_TRUE_MESSAGE(error < 1e-9, message);
            largestSpeedError = fmax(largestSpeedError, error);
            crossing = frames[n].tImpact + 2.0 * v / p->g;
        }
    }
    TEST_ASSERT_EQUAL_INT(IMPACTS, impacts);

    char message[128];
    snprintf(message, sizeof(message), "largest delay %.3g s, largest relative error of a rebound speed %.2g",
             largestDelay, largestSpeedError);
    TEST_MESSAGE(message);
}

void test_atTheStepEnd_theOutputsShowTheCrossingAndTheNextFrameTheImpact(void)
{
    static modelDefinition copy;
    copy = copyWith(EVENT_AT_STEP_END);
    model = instantiate(&copy);
    runFrames(model, 0, FRAMES);

    int framesBelowTheFloor = 0;
    for (int n = 0; n < FRAMES; n++) {
        char message[96];
        snprintf(message, sizeof(message), "frame %d, to t = %.3f s", n, (double)(n + 1) * FRAME);
        if (frames[n].height < 0.0) {
            /* The event is due at the end of the frame: its update runs at the
               start of the next one, at that time */
            framesBelowTheFloor++;
            TEST_ASSERT_TRUE_MESSAGE(n + 1 < FRAMES, message);
            TEST_ASSERT_EQUAL_INT_MESSAGE(1, frames[n + 1].updates, message);
            TEST_ASSERT_EQUAL_DOUBLE_MESSAGE((double)(n + 1) * FRAME, frames[n + 1].tImpact, message);
            /* below the floor for less than a frame, falling at most at v */
            TEST_ASSERT_TRUE_MESSAGE(frames[n].height >= frames[n].v * FRAME - 1e-12, message);
        } else {
            TEST_ASSERT_TRUE_MESSAGE(n + 1 == FRAMES || frames[n + 1].updates == 0, message);
        }
    }
    TEST_ASSERT_EQUAL_INT(IMPACTS, framesBelowTheFloor);
}

/***************************************************
 * Located
 ***************************************************/

void test_located_theImpactsAreExactAndCostMore(void)
{
    static modelDefinition copy;
    copy = copyWith(EVENT_LOCATE);
    model = instantiate(&copy);
    const Params* p = model->params;
    runFrames(model, 0, FRAMES);

    /* The exact times of the impacts: the fall from h0 = 1 m, then the
       flights of 2 * v_k / g */
    double exact[IMPACTS];
    exact[0] = sqrt(2.0 * 1.0 / p->g);
    for (int k = 1; k < IMPACTS; k++) {
        exact[k] = exact[k - 1] + 2.0 * reboundSpeed(p, k) / p->g;
    }

    /* The last flights are shorter than a frame: a frame may have several
       impacts, and shows the time of its last one */
    int impacts = 0;
    uint64_t mostDerivatives = 0;
    uint64_t trials = 0;
    for (int n = 0; n < FRAMES; n++) {
        char message[96];
        snprintf(message, sizeof(message), "frame %d, from t = %.3f s", n, (double)n * FRAME);
        trials += frames[n].locationTrials;
        if (frames[n].locationTrials == 0) {
            TEST_ASSERT_EQUAL_UINT64_MESSAGE(4, frames[n].derivatives, message);
        } else {
            TEST_ASSERT_TRUE_MESSAGE(frames[n].derivatives > 4, message);
        }
        mostDerivatives = frames[n].derivatives > mostDerivatives ? frames[n].derivatives : mostDerivatives;
        if (frames[n].bounces > impacts) {
            impacts = frames[n].bounces;
            TEST_ASSERT_TRUE_MESSAGE(impacts <= IMPACTS, message);
            TEST_ASSERT_DOUBLE_WITHIN_MESSAGE(1e-9, exact[impacts - 1], frames[n].tImpact, message);
        }
    }
    TEST_ASSERT_EQUAL_INT(IMPACTS, impacts);
    TEST_ASSERT_EQUAL_INT(IMPACTS, updates);
    TEST_ASSERT_TRUE(((const DiscreteStates*)model->discreteStates)->resting);

    char message[128];
    snprintf(message, sizeof(message), "located: %llu trials for %d impacts, up to %llu evaluations in a frame",
             (unsigned long long)trials, impacts, (unsigned long long)mostDerivatives);
    TEST_MESSAGE(message);
}

/***************************************************
 * Snapshots
 ***************************************************/

void test_atTheStepEnd_aSnapshotWithAnImpactDueRepeatsTheFrames(void)
{
    static modelDefinition copy;
    copy = copyWith(EVENT_AT_STEP_END);
    model = instantiate(&copy);

    /* The first frame after 1.2 s whose end shows the ball below the floor */
    int saved = 1200;
    runFrames(model, 0, saved);
    while (frames[saved - 1].height >= 0.0) {
        runFrames(model, saved, saved + 1);
        saved++;
        TEST_ASSERT_TRUE(saved < FRAMES);
    }
    snapshot = malloc(modelDataSize(&copy));
    TEST_ASSERT_NOT_NULL(snapshot);
    saveModelData(model, snapshot);

    runFrames(model, saved, FRAMES);
    static frameRecord first[FRAMES];
    memcpy(first, frames, sizeof(frames));
    TEST_ASSERT_EQUAL_INT(1, frames[saved].updates);

    restoreModelData(model, snapshot);
    runFrames(model, saved, FRAMES);
    for (int n = saved; n < FRAMES; n++) {
        TEST_ASSERT_EQUAL_INT(first[n].bounces, frames[n].bounces);
        TEST_ASSERT_EQUAL_INT(first[n].updates, frames[n].updates);
        TEST_ASSERT_EQUAL_MEMORY(&first[n].tImpact, &frames[n].tImpact, sizeof(double));
        TEST_ASSERT_EQUAL_MEMORY(&first[n].v, &frames[n].v, sizeof(double));
        TEST_ASSERT_EQUAL_MEMORY(&first[n].height, &frames[n].height, sizeof(double));
    }
}

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_atTheStepEnd_everyFrameCostsTheSame);
    RUN_TEST(test_atTheStepEnd_everyImpactIsAtMostOneFrameLate);
    RUN_TEST(test_atTheStepEnd_theOutputsShowTheCrossingAndTheNextFrameTheImpact);
    RUN_TEST(test_located_theImpactsAreExactAndCostMore);
    RUN_TEST(test_atTheStepEnd_aSnapshotWithAnImpactDueRepeatsTheFrames);

    return UNITY_END();
}
