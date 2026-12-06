/**
 * Tests of the sample hits of simulateTo() (src/simulation.c): the discrete
 * update of a sampled-data model at t_k = sampleOffset + k * sampleTime.
 *
 * The test model is a ramp whose slope is a discrete state, so explicit
 * Euler integrates it exactly. Its update records when it runs, what it sees
 * and which inputs it takes; the integrator records where its steps start;
 * faults can be switched on.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "simulation.h"
#include "integrator.h"
#include "evaluate.h"

/***************************************************
 * Test model: dx/dt = u_c, y = x, u = u_c; at every hit u_c = r + n, n = n + 1
 ***************************************************/

typedef struct { double r; } Inputs;
typedef struct { double y; double u; } Outputs;
typedef struct { double x; } States;
typedef struct { double u_c; int n; } DiscreteStates;

#define MAX_RECORDS 64

/* What the test model records */
static int hitCount;
static double hitTimes[MAX_RECORDS];
static double outputSeenAtHit[MAX_RECORDS];   /* Outputs.u when the update ran */
static double slopeBeforeHit[MAX_RECORDS];    /* u_c when the update ran */
static int stepCount;
static double stepStarts[MAX_RECORDS];
static double stepSizes[MAX_RECORDS];
static int derivativeCount;
static double derivativeTimes[MAX_RECORDS];

/* Faults the test can switch on (the hit index, -1: never) */
static int discardAtHit;
static int errorAtHit;
static int nanAtHit;
static double nanDerivativeAfter;  /* the state equation returns NaN after this time */

static void stateEquation(modelInstance* m)
{
    if (derivativeCount < MAX_RECORDS) {
        derivativeTimes[derivativeCount] = m->time;
    }
    derivativeCount++;
    const DiscreteStates* xd = m->discreteStates;
    m->stateDerivatives[0] = (m->time > nanDerivativeAfter) ? NAN : xd->u_c;
}

static void outputEquation(modelInstance* m)
{
    Outputs* out = m->outputs;
    const DiscreteStates* xd = m->discreteStates;
    out->y = m->states[0];
    out->u = xd->u_c;
}

static simStatus update(modelInstance* m)
{
    const Inputs* in = m->inputs;
    DiscreteStates* xd = m->discreteStates;
    int hit = hitCount++;

    if (hit < MAX_RECORDS) {
        hitTimes[hit] = m->time;
        outputSeenAtHit[hit] = ((const Outputs*)m->outputs)->u;
        slopeBeforeHit[hit] = xd->u_c;
    }
    if (hit == discardAtHit) {
        return SIM_DISCARD;
    }
    if (hit == errorAtHit) {
        return modelError(m, "no update at hit %d", hit);
    }

    xd->u_c = (hit == nanAtHit) ? NAN : in->r + xd->n;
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
    { INPUT(r),             .start = 1.0 },
    { OUTPUT(y),            .dependsOn = "" },
    { OUTPUT(u),            .dependsOn = "" },
    { STATE(x),             .start = 0.0 },
    { DISCRETE_STATE(u_c),  .start = 0.0 },
    { DISCRETE_STATE(n),    .start = 0 },
};

static const modelDefinition BASE = {
    .name                 = "sampled",
    .guid                 = "{00000000-0000-0000-0000-000000000031}",
    .variables            = VARIABLES,
    .numberOfVariables    = ARRAY_LEN(VARIABLES),
    .sizeOfInputs         = sizeof(Inputs),
    .sizeOfOutputs        = sizeof(Outputs),
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    .numberOfStates       = NUMBER_OF_DOUBLES(States),

    .getStateDerivatives = stateEquation,
    .getOutputs          = outputEquation,
    .integrator          = &RECORDING_EULER,
    .maxStepSize         = 0.1,

    .discreteUpdate = update,
    .sampleTime     = 0.1,
    .sampleOffset   = 0.0,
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
    hitCount = stepCount = derivativeCount = 0;
    discardAtHit = errorAtHit = nanAtHit = -1;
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
 * When the hits are processed
 ***************************************************/

void test_hitsInTheInterval_areProcessedAtTheirTimes(void)
{
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.35));

    TEST_ASSERT_EQUAL_INT(4, hitCount);
    for (int k = 0; k < hitCount; k++) {
        TEST_ASSERT_EQUAL_DOUBLE((double)k * 0.1, hitTimes[k]);
    }
    TEST_ASSERT_EQUAL_INT(4, discreteStates()->n);
    TEST_ASSERT_EQUAL_INT64(4, model->nextSampleIndex);
    TEST_ASSERT_TRUE(model->hasSampleIndex);
}

void test_hitsLieOnTheGridOfTheOffset(void)
{
    definition.sampleOffset = 0.05;
    instantiate();

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.3));

    TEST_ASSERT_EQUAL_INT(3, hitCount);
    for (int k = 0; k < hitCount; k++) {
        TEST_ASSERT_EQUAL_DOUBLE(0.05 + (double)k * 0.1, hitTimes[k]);
    }
}

void test_hitAtTheEnd_isProcessedByTheNextCall_withTheInputsSetInBetween(void)
{
    Inputs* in = model->inputs;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.1));
    TEST_ASSERT_EQUAL_INT(1, hitCount);              /* the hit at 0, not the one at 0.1 */
    TEST_ASSERT_EQUAL_DOUBLE(1.0, ((const Outputs*)model->outputs)->u);  /* u_c of the hit at 0 */

    in->r = 5.0;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.2));

    TEST_ASSERT_EQUAL_INT(2, hitCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.1, hitTimes[1]);
    TEST_ASSERT_EQUAL_DOUBLE(6.0, discreteStates()->u_c);  /* r + n = 5 + 1 */
}

void test_hitAtTheStart_isProcessedByTheFirstCall(void)
{
    model->time = 0.3;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.35));

    TEST_ASSERT_EQUAL_INT(1, hitCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.3, hitTimes[0]);
    TEST_ASSERT_EQUAL_INT64(4, model->nextSampleIndex);
}

void test_startBetweenHits_beginsWithTheNextHit(void)
{
    model->time = 0.05;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.25));

    TEST_ASSERT_EQUAL_INT(2, hitCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.1, hitTimes[0]);
    TEST_ASSERT_EQUAL_DOUBLE(0.2, hitTimes[1]);
}

void test_emptyInterval_processesNoHit(void)
{
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.0));

    TEST_ASSERT_EQUAL_INT(0, hitCount);
    TEST_ASSERT_TRUE(model->hasSampleIndex);
    TEST_ASSERT_EQUAL_INT64(0, model->nextSampleIndex);  /* the hit at 0 is still to come */
}

void test_hitWithinTheToleranceOfTheEnd_staysForTheNextCall(void)
{
    /* the tolerance at 0.2 is 1e-9 * sampleTime = 1e-10 */
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.2 - 1e-13));
    TEST_ASSERT_EQUAL_INT(2, hitCount);

    /* the next call processes it at its start, without a step of 1e-13 to the hit */
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.25));
    TEST_ASSERT_EQUAL_INT(3, hitCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.2 - 1e-13, hitTimes[2]);
    TEST_ASSERT_EQUAL_DOUBLE(0.2 - 1e-13, stepStarts[stepCount - 1]);
}

void test_hitWithinTheToleranceBeforeTheEnd_staysForTheNextCall_too(void)
{
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.2 + 1e-13));

    TEST_ASSERT_EQUAL_INT(2, hitCount);
    TEST_ASSERT_EQUAL_INT64(2, model->nextSampleIndex);
}

void test_hitBeyondTheToleranceBeforeTheEnd_isProcessedInTheCall(void)
{
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.2 + 1e-9));

    TEST_ASSERT_EQUAL_INT(3, hitCount);
    TEST_ASSERT_EQUAL_DOUBLE(0.2, hitTimes[2]);
}

void test_clockPastAPendingHit_processesItOnce(void)
{
    /* an FMU continues from the master's clock, which may differ from its own
       by up to 1e-9 relative: here 5e-8 later than the hit at 100 that the
       call before left to this one */
    model->time = 99.95;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 100.0));
    TEST_ASSERT_EQUAL_INT(0, hitCount);

    model->time = 100.0 + 5e-8;
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 100.1));

    TEST_ASSERT_EQUAL_INT(1, hitCount);
    TEST_ASSERT_EQUAL_DOUBLE(100.0 + 5e-8, hitTimes[0]);
    TEST_ASSERT_EQUAL_INT64(1001, model->nextSampleIndex);  /* 100.1 is left to the next call */
}

/***************************************************
 * What a hit does
 ***************************************************/

void test_outputsAreEvaluatedBeforeTheUpdate(void)
{
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.35));

    for (int k = 0; k < hitCount; k++) {
        TEST_ASSERT_EQUAL_DOUBLE(slopeBeforeHit[k], outputSeenAtHit[k]);
    }
    TEST_ASSERT_EQUAL_DOUBLE(2.0, outputSeenAtHit[2]);  /* u_c of the hit at 0.1: r + 1 */
}

void test_everyIntervalBetweenHits_isCutIntoEqualSteps(void)
{
    definition.maxStepSize = 0.04;
    instantiate();

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.25));

    /* [0, 0.1] and [0.1, 0.2] in 3 steps each, [0.2, 0.25] in 2 */
    double expectedStarts[] = { 0.0, 0.1 / 3, 2 * (0.1 / 3), 0.1, 0.1 + 0.1 / 3, 0.1 + 2 * (0.1 / 3), 0.2, 0.225 };
    TEST_ASSERT_EQUAL_INT(ARRAY_LEN(expectedStarts), stepCount);
    for (int k = 0; k < stepCount; k++) {
        TEST_ASSERT_DOUBLE_WITHIN(1e-15, expectedStarts[k], stepStarts[k]);
        TEST_ASSERT_DOUBLE_WITHIN(1e-15, (k < 6) ? 0.1 / 3 : 0.025, stepSizes[k]);
    }
    TEST_ASSERT_EQUAL_DOUBLE(0.1, stepStarts[3]);  /* exactly at the hit */
    TEST_ASSERT_EQUAL_DOUBLE(0.2, stepStarts[6]);

    /* the ramp with slopes 1, 2, 3: Euler is exact */
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.1 + 0.2 + 0.15, model->states[0]);
    TEST_ASSERT_EQUAL_DOUBLE(0.25, model->time);
}

void test_firstSameAsLast_evaluatesTheDerivativesAgainAfterAHit(void)
{
    definition.integrator = &FSAL_EULER;
    instantiate();

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.3));

    /* f at the start, at the end of every step (first same as last), and
       again after each of the hits at 0.1 and 0.2, with the new slope */
    double expectedTimes[] = { 0.0, 0.1, 0.1, 0.2, 0.2, 0.3 };
    TEST_ASSERT_EQUAL_INT(ARRAY_LEN(expectedTimes), derivativeCount);
    for (int k = 0; k < derivativeCount; k++) {
        TEST_ASSERT_DOUBLE_WITHIN(1e-15, expectedTimes[k], derivativeTimes[k]);
    }
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.1 + 0.2 + 0.3, model->states[0]);
}

/***************************************************
 * Failures
 ***************************************************/

void test_updateThatDiscards_rollsBackAllModelData(void)
{
    discardAtHit = 2;
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 0.35));

    TEST_ASSERT_EQUAL_STRING("The discrete update at t = 0.2 failed.", model->message);
    /* rolled back to the start, but the index of the next hit is kept */
    TEST_ASSERT_EQUAL_INT64(0, model->nextSampleIndex);
    TEST_ASSERT_TRUE(model->hasSampleIndex);
    model->hasSampleIndex = false;
    TEST_ASSERT_TRUE(modelDataUnchanged());
}

void test_updateThatFails_isAnError_withoutRollback(void)
{
    errorAtHit = 2;

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 0.35));

    TEST_ASSERT_EQUAL_STRING("no update at hit 2", model->message);
    TEST_ASSERT_EQUAL_INT(2, discreteStates()->n);
    TEST_ASSERT_EQUAL_DOUBLE(0.2, model->time);
}

void test_nonFiniteDiscreteState_isDiscarded(void)
{
    nanAtHit = 1;
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 0.35));

    TEST_ASSERT_EQUAL_STRING("Discrete state 'u_c' is not finite at t = 0.1.", model->message);
    model->hasSampleIndex = false;
    TEST_ASSERT_TRUE(modelDataUnchanged());
}

void test_failureAfterAHit_rollsTheHitBack(void)
{
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.1));
    saveModelData(model, before);
    nanDerivativeAfter = 0.05;  /* f is NaN at the start of the step after the hit at 0.1 */

    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, simulateTo(model, 0.3));

    TEST_ASSERT_EQUAL_INT(2, hitCount);   /* the hit at 0.1 ran ... */
    TEST_ASSERT_TRUE(modelDataUnchanged());  /* ... and was rolled back */
    TEST_ASSERT_EQUAL_INT(1, discreteStates()->n);
    TEST_ASSERT_EQUAL_INT64(1, model->nextSampleIndex);
}

void test_invalidSampling_isRefused_beforeAnythingChanges(void)
{
    double sampleTimes[] = { 0.0, -0.1, NAN, INFINITY, 0.1, 0.1, 0.1 };
    double offsets[]     = { 0.0, 0.0, 0.0, 0.0, -0.01, 0.1, NAN };

    for (size_t k = 0; k < ARRAY_LEN(sampleTimes); k++) {
        definition = BASE;
        definition.sampleTime = sampleTimes[k];
        definition.sampleOffset = offsets[k];
        instantiate();
        saveModelData(model, before);

        TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_ERROR, simulateTo(model, 0.35), "refused");
        TEST_ASSERT_EQUAL_INT(0, hitCount);
        TEST_ASSERT_TRUE(modelDataUnchanged());
        TEST_ASSERT_FALSE(model->hasSampleIndex);
    }
}

void test_tooManyHits_isRefused(void)
{
    definition.sampleTime = 1e-10;
    instantiate();
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 1.0));

    TEST_ASSERT_NOT_NULL(strstr(model->message, "sample hits"));
    TEST_ASSERT_EQUAL_INT(0, hitCount);
    TEST_ASSERT_TRUE(modelDataUnchanged());
}

void test_timeThatNoLongerResolvesTheSampleTime_isRefused(void)
{
    /* at t = 1e12 the rounding tolerance 8*eps*t = 1.8e-3 exceeds half the sample time */
    definition.sampleTime = 1e-3;
    instantiate();
    model->time = 1e12;
    saveModelData(model, before);

    TEST_ASSERT_EQUAL_INT(SIM_ERROR, simulateTo(model, 1e12 + 1.0));

    TEST_ASSERT_NOT_NULL(strstr(model->message, "too large to resolve the sample time"));
    TEST_ASSERT_TRUE(modelDataUnchanged());
}

void test_modelWithoutDiscreteUpdate_hasNoSampleHits(void)
{
    definition.discreteUpdate = NULL;
    definition.sampleTime = 0.0;
    instantiate();

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.35));

    TEST_ASSERT_EQUAL_INT(0, hitCount);
    TEST_ASSERT_FALSE(model->hasSampleIndex);
    TEST_ASSERT_EQUAL_INT(4, stepCount);  /* 0.35 in 4 equal steps of at most 0.1 */
}

int main(void)
{
    UNITY_BEGIN();
    RUN_TEST(test_hitsInTheInterval_areProcessedAtTheirTimes);
    RUN_TEST(test_hitsLieOnTheGridOfTheOffset);
    RUN_TEST(test_hitAtTheEnd_isProcessedByTheNextCall_withTheInputsSetInBetween);
    RUN_TEST(test_hitAtTheStart_isProcessedByTheFirstCall);
    RUN_TEST(test_startBetweenHits_beginsWithTheNextHit);
    RUN_TEST(test_emptyInterval_processesNoHit);
    RUN_TEST(test_hitWithinTheToleranceOfTheEnd_staysForTheNextCall);
    RUN_TEST(test_hitWithinTheToleranceBeforeTheEnd_staysForTheNextCall_too);
    RUN_TEST(test_hitBeyondTheToleranceBeforeTheEnd_isProcessedInTheCall);
    RUN_TEST(test_clockPastAPendingHit_processesItOnce);
    RUN_TEST(test_outputsAreEvaluatedBeforeTheUpdate);
    RUN_TEST(test_everyIntervalBetweenHits_isCutIntoEqualSteps);
    RUN_TEST(test_firstSameAsLast_evaluatesTheDerivativesAgainAfterAHit);
    RUN_TEST(test_updateThatDiscards_rollsBackAllModelData);
    RUN_TEST(test_updateThatFails_isAnError_withoutRollback);
    RUN_TEST(test_nonFiniteDiscreteState_isDiscarded);
    RUN_TEST(test_failureAfterAHit_rollsTheHitBack);
    RUN_TEST(test_invalidSampling_isRefused_beforeAnythingChanges);
    RUN_TEST(test_tooManyHits_isRefused);
    RUN_TEST(test_timeThatNoLongerResolvesTheSampleTime_isRefused);
    RUN_TEST(test_modelWithoutDiscreteUpdate_hasNoSampleHits);
    return UNITY_END();
}
