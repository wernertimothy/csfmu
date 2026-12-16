/**
 * Test of the input provider (model->inputProvider): a caller's hook that
 * writes the inputs for the time of every evaluation, as the FMI wrapper does
 * when the integration tool sets the time derivatives of the inputs.
 *
 * - Every read of the inputs inside simulateTo() sees the provided inputs at
 *   its own time: the state equation, the outputs, the event indicators, the
 *   next time event, the discrete update and the event update. An event
 *   indicator that crosses its zero only because an input moves is located
 *   where the input crosses.
 * - The time derivative df/dt of the linearly implicit methods (ROS34PW2,
 *   ROS34PW2_FIXED, LINEARLY_IMPLICIT_EULER) includes the part of the moving
 *   inputs, df/du * du/dt, also where the model binds its own time
 *   derivative, which is the partial derivative at fixed inputs.
 *
 * The provider of this test is a ramp, u = u_k + du_k * (t - t_k), as the
 * FMI wrapper writes it. The test models are definitions of this test.
 */

#include <math.h>
#include <stdbool.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "evaluate.h"
#include "integrator.h"
#include "simulation.h"

/* The ramp the provider writes into the input u */
typedef struct {
    double start;  /* t_k */
    double value;  /* u_k */
    double slope;  /* du_k */
} Ramp;

static double rampAt(const Ramp* ramp, double time)
{
    return ramp->value + ramp->slope * (time - ramp->start);
}

/***************************************************
 * A model that reads its input everywhere:
 *
 *     dx/dt = u,  y = u,  z = u - level
 *     a sample hit every 0.1 s keeps u (sampled), a time event at 0.35,
 *     the event update counts the events
 *
 * Every function records whether it saw the input the test expects at the
 * time it runs.
 ***************************************************/

#define TIME_EVENT 0.35

typedef struct { double level; } Params;
typedef struct { double u; } Inputs;
typedef struct { double y; } Outputs;
typedef struct { double x; } States;
typedef struct { double sampled; int timeEvents; int stateEvents; } DiscreteStates;

enum { DERIVATIVES, OUTPUTS, INDICATORS, NEXT_TIME_EVENT, DISCRETE_UPDATE, EVENT_UPDATE, READERS };

static const char* const READER_NAMES[READERS] = {
    "state equation", "output equation", "event indicators", "next time event", "discrete update",
    "event update",
};

static Ramp expected;            /* the input the readers must see: the ramp, or (slope 0) the held value */
static int calls[READERS];       /* calls of every reader */
static int mismatches[READERS];  /* calls that saw another input than expected */
static double stateEventTime;    /* model->time of the last event update for a state event */

static void readInput(int reader, const modelInstance* m)
{
    const Inputs* in = m->inputs;
    calls[reader]++;
    if (!(in->u == rampAt(&expected, m->time))) {
        mismatches[reader]++;
    }
}

static void probeStateEquation(modelInstance* m)
{
    readInput(DERIVATIVES, m);
    const Inputs* in = m->inputs;
    m->stateDerivatives[0] = in->u;
}

static void probeOutputs(modelInstance* m)
{
    readInput(OUTPUTS, m);
    const Inputs* in = m->inputs;
    Outputs* out = m->outputs;
    out->y = in->u;
}

static void probeIndicators(modelInstance* m)
{
    readInput(INDICATORS, m);
    const Params* p = m->params;
    const Inputs* in = m->inputs;
    m->eventIndicators[0] = in->u - p->level;
}

static double probeNextTimeEvent(modelInstance* m)
{
    readInput(NEXT_TIME_EVENT, m);
    const DiscreteStates* xd = m->discreteStates;
    return xd->timeEvents == 0 ? TIME_EVENT : INFINITY;
}

static simStatus probeDiscreteUpdate(modelInstance* m)
{
    readInput(DISCRETE_UPDATE, m);
    const Inputs* in = m->inputs;
    DiscreteStates* xd = m->discreteStates;
    xd->sampled = in->u;
    return SIM_OK;
}

static simStatus probeEventUpdate(modelInstance* m)
{
    readInput(EVENT_UPDATE, m);
    DiscreteStates* xd = m->discreteStates;
    if (xd->timeEvents == 0 && fabs(m->time - TIME_EVENT) < 1e-9) {
        xd->timeEvents++;
    } else {
        xd->stateEvents++;
        stateEventTime = m->time;
    }
    return SIM_OK;
}

static const modelVariable PROBE_VARIABLES[] = {
    { PARAM(level),                .start = 0.5 },
    { INPUT(u),                    .start = 0.0 },
    { OUTPUT(y),                   .dependsOn = "u" },
    { STATE(x),                    .start = 0.0 },
    { DISCRETE_STATE(sampled),     .start = 0.0 },
    { DISCRETE_STATE(timeEvents),  .start = 0 },
    { DISCRETE_STATE(stateEvents), .start = 0 },
};

static const modelDefinition PROBE = {
    .name                 = "input_probe",
    .guid                 = "{00000000-0000-0000-0000-000000000043}",
    .variables            = PROBE_VARIABLES,
    .numberOfVariables    = ARRAY_LEN(PROBE_VARIABLES),
    .sizeOfParams         = sizeof(Params),
    .sizeOfInputs         = sizeof(Inputs),
    .sizeOfOutputs        = sizeof(Outputs),
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    .numberOfStates       = NUMBER_OF_DOUBLES(States),

    .getStateDerivatives = probeStateEquation,
    .getOutputs          = probeOutputs,
    .integrator          = &RUNGE_KUTTA_4,
    .maxStepSize         = 0.05,

    .discreteUpdate          = probeDiscreteUpdate,
    .sampleTime              = 0.1,
    .getNextTimeEvent        = probeNextTimeEvent,
    .eventUpdate             = probeEventUpdate,
    .numberOfEventIndicators = 1,
    .getEventIndicators      = probeIndicators,
};

/***************************************************
 * The provider
 ***************************************************/

/* Writes the ramp of the context into the first input, a double; the other
   inputs hold their values */
static void provideRamp(modelInstance* m, double time, void* context)
{
    double* u = m->inputs;
    *u = rampAt(context, time);
}

static modelInstance* model;
static Ramp ramp;

static void installRamp(double start, double value, double slope)
{
    ramp.start = start;
    ramp.value = value;
    ramp.slope = slope;
    model->inputProvider = provideRamp;
    model->inputProviderContext = &ramp;
}

void setUp(void)
{
    model = NULL;
    memset(calls, 0, sizeof(calls));
    memset(mismatches, 0, sizeof(mismatches));
    stateEventTime = NAN;
}

void tearDown(void)
{
    freeModel(model);
}

/***************************************************
 * Every read of the inputs
 ***************************************************/

static void assertEveryReaderSawTheExpectedInput(void)
{
    for (int reader = 0; reader < READERS; reader++) {
        TEST_ASSERT_TRUE_MESSAGE(calls[reader] > 0, READER_NAMES[reader]);
        TEST_ASSERT_EQUAL_INT_MESSAGE(0, mismatches[reader], READER_NAMES[reader]);
    }
}

void test_everyReadOfTheInputs_seesTheProvidedInputAtItsTime(void)
{
    /* u = 0.2 + 2*t from t = 0: the sample hits 0 ... 0.4, the time event at
       0.35 and the crossing of u = 0.5 at 0.15 all lie in one call */
    model = newModel(&PROBE);
    TEST_ASSERT_NOT_NULL(model);
    installRamp(0.0, 0.2, 2.0);
    expected = ramp;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));

    assertEveryReaderSawTheExpectedInput();
    const DiscreteStates* xd = model->discreteStates;
    TEST_ASSERT_EQUAL_INT(1, xd->timeEvents);
    TEST_ASSERT_EQUAL_INT(1, xd->stateEvents);
    TEST_ASSERT_TRUE(xd->sampled == rampAt(&ramp, 0.4));  /* the last hit, 0.4 = 4 * 0.1 */
}

void test_stateEventOfAMovingInput_isLocatedWhereTheInputCrosses(void)
{
    /* z = u - 0.5 with u = 0.2 + 2*t crosses at t = 0.15, inside an
       integration step (0.1 ... 0.15 ... 0.2 with the hits): located to the
       tolerance of the location, max(1e-12, 1e-11*|t|) */
    model = newModel(&PROBE);
    TEST_ASSERT_NOT_NULL(model);
    installRamp(0.0, 0.2, 2.0);
    expected = ramp;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));

    TEST_ASSERT_DOUBLE_WITHIN(fmax(1e-12, 1e-11 * 0.15), 0.15, stateEventTime);
}

void test_outputsAtTheEnd_seeTheInputThere(void)
{
    model = newModel(&PROBE);
    TEST_ASSERT_NOT_NULL(model);
    installRamp(0.0, 0.2, 2.0);
    expected = ramp;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));

    const Outputs* out = model->outputs;
    const Inputs* in = model->inputs;
    TEST_ASSERT_TRUE(out->y == rampAt(&ramp, 0.5));
    TEST_ASSERT_TRUE(in->u == rampAt(&ramp, 0.5));
    /* the state integrates the ramp: 0.2*t + t^2, exact for RUNGE_KUTTA_4 */
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 0.2 * 0.5 + 0.5 * 0.5, model->states[0]);
}

void test_providerThatContinuesInTheNextCall_movesOnFromItsStart(void)
{
    /* A provider that stays installed over two calls keeps its ramp: the
       second call continues it, as from one call over both */
    model = newModel(&PROBE);
    TEST_ASSERT_NOT_NULL(model);
    installRamp(0.0, 0.2, 2.0);
    expected = ramp;

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.25));
    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));

    assertEveryReaderSawTheExpectedInput();
    const Outputs* out = model->outputs;
    TEST_ASSERT_TRUE(out->y == rampAt(&ramp, 0.5));
}

void test_withoutAProvider_theInputsHold(void)
{
    model = newModel(&PROBE);
    TEST_ASSERT_NOT_NULL(model);
    Inputs* in = model->inputs;
    in->u = 0.2;
    expected = (Ramp){ .start = 0.0, .value = 0.2, .slope = 0.0 };

    TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, 0.5));

    for (int reader = 0; reader < READERS; reader++) {
        TEST_ASSERT_EQUAL_INT_MESSAGE(0, mismatches[reader], READER_NAMES[reader]);
    }
    const DiscreteStates* xd = model->discreteStates;
    TEST_ASSERT_EQUAL_INT(0, xd->stateEvents);  /* u stays below the level */
    TEST_ASSERT_TRUE(in->u == 0.2);
}

/***************************************************
 * The time derivative: a stiff servo that tracks a reference
 *
 *     dx/dt = -K*(d + c*d^3) + v,  d = x - u
 *
 * The position x follows the reference u through a stiff, nonlinear spring
 * (K = 1e4, c = 1), with the speed v of the reference as feedforward. For a
 * ramp u = r*t with v = r and x(0) = 0, the solution is x = r*t: d stays 0.
 * The model does not depend on the time, so its time derivative at fixed
 * inputs is 0 (zeroTimeDerivative). With the ramp provided, the linearly
 * implicit methods need df/dt = df/du * du/dt = K*(1 + 3*c*d^2)*r: on this
 * model, nonlinear in x, ROS34PW2 depends on it too, as it does not on a
 * model that is linear in x.
 ***************************************************/

typedef struct { double K; double c; } ServoParams;
typedef struct { double u; double v; } ServoInputs;  /* u first: the provider writes it */
typedef struct { double x; } ServoStates;

static void servoEquation(modelInstance* m)
{
    const ServoParams* p = m->params;
    const ServoInputs* in = m->inputs;
    double d = m->states[0] - in->u;
    m->stateDerivatives[0] = -p->K * (d + p->c * d * d * d) + in->v;
}

static void servoJacobian(modelInstance* m)
{
    const ServoParams* p = m->params;
    const ServoInputs* in = m->inputs;
    double d = m->states[0] - in->u;
    m->jacobian[0] = -p->K * (1.0 + 3.0 * p->c * d * d);
}

static void noOutputs(modelInstance* m)
{
    (void)m;
}

#define Params ServoParams
#define Inputs ServoInputs
#define States ServoStates

static const modelVariable SERVO_VARIABLES[] = {
    { PARAM(K), .start = 1e4 },
    { PARAM(c), .start = 1.0 },
    { INPUT(u), .start = 0.0 },
    { INPUT(v), .start = 0.0 },
    { STATE(x), .start = 0.0 },
};

#undef Params
#undef Inputs
#undef States

static modelDefinition servo;

static modelInstance* instantiateServo(const integratorDef* integrator, timeDerivativeFn timeDerivative)
{
    memset(&servo, 0, sizeof(servo));
    servo.name                = "servo";
    servo.guid                = "{00000000-0000-0000-0000-000000000044}";
    servo.variables           = SERVO_VARIABLES;
    servo.numberOfVariables   = ARRAY_LEN(SERVO_VARIABLES);
    servo.sizeOfParams        = sizeof(ServoParams);
    servo.sizeOfInputs        = sizeof(ServoInputs);
    servo.numberOfStates      = NUMBER_OF_DOUBLES(ServoStates);
    servo.getStateDerivatives = servoEquation;
    servo.getOutputs          = noOutputs;
    servo.getJacobian         = servoJacobian;
    servo.getTimeDerivative   = timeDerivative;
    servo.integrator          = integrator;
    servo.maxStepSize         = 0.1;
    freeModel(model);
    model = newModel(&servo);
    TEST_ASSERT_NOT_NULL(model);
    return model;
}

#define RATE 1.0              /* r of the ramp u = r*t */
#define COMMUNICATION_STEP 0.1

/* Largest |x - r*t| at the communication points 0.1, 0.2, ... 1 of a master
   that sets u = r*t_k and its slope r at every point, v = r held */
static double servoError(const integratorDef* integrator, timeDerivativeFn timeDerivative)
{
    instantiateServo(integrator, timeDerivative);
    model->relTol = 1e-6;
    ServoInputs* in = model->inputs;
    in->v = RATE;
    double worst = 0.0;
    for (int k = 0; k < 10; k++) {
        double start = k * COMMUNICATION_STEP;
        installRamp(start, RATE * start, RATE);
        TEST_ASSERT_EQUAL_INT(SIM_OK, simulateTo(model, start + COMMUNICATION_STEP));
        double end = (k + 1) * COMMUNICATION_STEP;
        worst = fmax(worst, fabs(model->states[0] - RATE * end));
    }
    return worst;
}

static const integratorDef* const LINEARLY_IMPLICIT[] = { &ROS34PW2, &ROS34PW2_FIXED, &LINEARLY_IMPLICIT_EULER };

/* With the inputs' part of df/dt, x follows r*t to rounding but for the
 * finite difference of that part. Measured: 1.1e-16 (ROS34PW2,
 * ROS34PW2_FIXED) and 1.2e-11 (LINEARLY_IMPLICIT_EULER, whose one stage
 * takes h^2 * df/dt as it is), the same with the model's time derivative and
 * with finite differences in time. Without the inputs' part (the model's 0
 * alone): 3.8e-7 (ROS34PW2, whose step-size control shortens the steps),
 * 9.5e-4 (ROS34PW2_FIXED) and 1.0e-1 (LINEARLY_IMPLICIT_EULER) */
#define SERVO_TOLERANCE 1e-10

void test_linearlyImplicitMethods_trackTheRamp_withTheModelsTimeDerivative(void)
{
    for (size_t k = 0; k < ARRAY_LEN(LINEARLY_IMPLICIT); k++) {
        double error = servoError(LINEARLY_IMPLICIT[k], zeroTimeDerivative);
        TEST_ASSERT_TRUE_MESSAGE(error < SERVO_TOLERANCE, LINEARLY_IMPLICIT[k]->name);
    }
}

void test_linearlyImplicitMethods_trackTheRamp_withFiniteDifferencesInTime(void)
{
    for (size_t k = 0; k < ARRAY_LEN(LINEARLY_IMPLICIT); k++) {
        double error = servoError(LINEARLY_IMPLICIT[k], NULL);
        TEST_ASSERT_TRUE_MESSAGE(error < SERVO_TOLERANCE, LINEARLY_IMPLICIT[k]->name);
    }
}

/* A point off the solution: d = x - u = 0.2 at t = 0.5, u = 0.1 + 2*(t - 0.5) */
static void servoAtAPointOffTheSolution(timeDerivativeFn timeDerivative)
{
    instantiateServo(&ROS34PW2, timeDerivative);
    model->time = 0.5;
    model->states[0] = 0.3;
    ServoInputs* in = model->inputs;
    in->v = 0.7;
    installRamp(0.5, 0.1, 2.0);
}

void test_timeDerivative_addsTheInputsPart_toTheModelsOwn(void)
{
    /* df/dt = 0 + df/du * du/dt = K*(1 + 3*c*d^2) * 2 = 22400 */
    servoAtAPointOffTheSolution(zeroTimeDerivative);

    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateTimeDerivative(model));

    TEST_ASSERT_DOUBLE_WITHIN(1e-6 * 22400.0, 22400.0, model->timeDerivative[0]);
}

void test_timeDerivative_leavesTimeInputsAndStateDerivatives(void)
{
    servoAtAPointOffTheSolution(zeroTimeDerivative);
    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateDerivatives(model));
    double f = model->stateDerivatives[0];
    ServoInputs before = *(const ServoInputs*)model->inputs;

    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateTimeDerivativeWithCurrentDerivatives(model));

    const ServoInputs* in = model->inputs;
    TEST_ASSERT_TRUE(model->time == 0.5);
    TEST_ASSERT_TRUE(model->states[0] == 0.3);
    TEST_ASSERT_TRUE(model->stateDerivatives[0] == f);
    TEST_ASSERT_TRUE(in->u == before.u);
    TEST_ASSERT_TRUE(in->v == before.v);
}

void test_timeDerivative_ofAModelWithoutTime_isTheSameWithAndWithoutItsOwn(void)
{
    /* The model does not read the time: its own (0) plus the inputs' part
       differs from the finite difference in time only in the time of the
       evaluation, which it does not read, so the two agree bit for bit */
    servoAtAPointOffTheSolution(zeroTimeDerivative);
    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateTimeDerivative(model));
    double withItsOwn = model->timeDerivative[0];

    servoAtAPointOffTheSolution(NULL);
    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateTimeDerivative(model));
    double withDifferences = model->timeDerivative[0];

    TEST_ASSERT_TRUE(withItsOwn == withDifferences);
}

void test_timeDerivative_withoutAProvider_isTheModelsOwn(void)
{
    servoAtAPointOffTheSolution(zeroTimeDerivative);
    model->inputProvider = NULL;

    TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateTimeDerivative(model));

    TEST_ASSERT_TRUE(model->timeDerivative[0] == 0.0);
}

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_everyReadOfTheInputs_seesTheProvidedInputAtItsTime);
    RUN_TEST(test_stateEventOfAMovingInput_isLocatedWhereTheInputCrosses);
    RUN_TEST(test_outputsAtTheEnd_seeTheInputThere);
    RUN_TEST(test_providerThatContinuesInTheNextCall_movesOnFromItsStart);
    RUN_TEST(test_withoutAProvider_theInputsHold);

    RUN_TEST(test_linearlyImplicitMethods_trackTheRamp_withTheModelsTimeDerivative);
    RUN_TEST(test_linearlyImplicitMethods_trackTheRamp_withFiniteDifferencesInTime);
    RUN_TEST(test_timeDerivative_addsTheInputsPart_toTheModelsOwn);
    RUN_TEST(test_timeDerivative_leavesTimeInputsAndStateDerivatives);
    RUN_TEST(test_timeDerivative_ofAModelWithoutTime_isTheSameWithAndWithoutItsOwn);
    RUN_TEST(test_timeDerivative_withoutAProvider_isTheModelsOwn);

    return UNITY_END();
}
