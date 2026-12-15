/**
 * Test of the time derivatives of the outputs (evaluateOutputDerivatives,
 * see include/evaluate.h): the two forward differences against analytic
 * derivatives, the increment along a stiff state, the outputs that get an
 * exact 0, a model without states, the number of evaluations, the indices
 * that are refused, state derivatives that are not finite, and the model
 * data, which every call leaves unchanged, also after a failure.
 *
 * The oscillator has an output of every kind:
 *
 *     dx/dt = v,  dv/dt = u - k*x - d*v
 *
 *     position    = x                        d/dt = v
 *     energy      = k*x^2/2 + v^2/2          d/dt = v*u - d*v^2
 *     excitation  = a*sin(omega*t)           d/dt = a*omega*cos(omega*t)
 *     feedthrough = u                        d/dt = 0 (the inputs are held)
 *     sampled     = held, a discrete state   d/dt = 0 (held between events)
 *
 * The van der Pol oscillator with mu = 1000 is stiff: on its fast branch
 * dx2/dt is a thousand times dx1/dt, so a difference along f must not move
 * x2 by more than its own increment.
 *
 *     dx1/dt = x2,  dx2/dt = mu*(1 - x1^2)*x2 - x1
 *     y = sin(x1)*x2/mu + x1^3
 *
 * A model with an algebraic variable and a mass matrix that the test can
 * make singular, or whose algebraic equation fails after a given time, gives
 * the failures. The derivatives through the resistor network of the
 * algebraic equations and through the mass matrix of the pendulum on a cart
 * are tested in test_algebraics.c and test_massMatrix.c.
 */

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"
#include "evaluate.h"
#include "linalg.h"

/* Agreement with the analytic derivative of an output that is linear or
 * quadratic in the states, relative to max(|dy/dt|, 1) (measured at most
 * 2.4e-8) */
#define STATE_TOLERANCE 1e-7

/* Agreement with the analytic derivative of van der Pol, relative (measured
 * at most 3.7e-8; one difference along (1, f) with the increment
 * sqrt(eps), which ignores how fast the states move, gives 2.4e-2) */
#define STIFF_TOLERANCE 1e-6

/* A value results never get from the function, to see that it left them */
#define UNTOUCHED 42.0

#define SPRING     3.0
#define DAMPING    0.5
#define AMPLITUDE  2.0
#define OMEGA      (2.0 * 3.14159265358979323846)
#define MU         1000.0

typedef struct { double k; double d; double a; double omega; } Params;
typedef struct { double u; } Inputs;
typedef struct { double position; double energy; double excitation; double feedthrough; double sampled; int count; }
    Outputs;
typedef struct { double ratio; } Locals;
typedef struct { double x; double v; } States;
typedef struct { double held; } DiscreteStates;

/***************************************************
 * The oscillator, with counters
 ***************************************************/

static int stateCalls;   /* calls of a state equation since the last reset */
static int outputCalls;  /* calls of an output equation since the last reset */

static void oscillatorSystem(modelInstance* m)
{
    const Params* p  = m->params;
    const Inputs* in = m->inputs;
    const States* x  = (const States*)m->states;
    States*       dx = (States*)m->stateDerivatives;

    stateCalls++;
    dx->x = x->v;
    dx->v = in->u - p->k * x->x - p->d * x->v;
}

static void oscillatorOutputs(modelInstance* m)
{
    const Params*         p  = m->params;
    const Inputs*         in = m->inputs;
    const States*         x  = (const States*)m->states;
    const DiscreteStates* z  = m->discreteStates;
    Outputs*              y  = m->outputs;

    outputCalls++;
    y->position    = x->x;
    y->energy      = 0.5 * p->k * x->x * x->x + 0.5 * x->v * x->v;
    y->excitation  = p->a * sin(p->omega * m->time);
    y->feedthrough = in->u;
    y->sampled     = z->held;
    y->count       = outputCalls;
    ((Locals*)m->locals)->ratio = x->v / p->k;
}

enum { K, D, A, OMEGA_INDEX, U, POSITION, ENERGY, EXCITATION, FEEDTHROUGH, SAMPLED, COUNT, RATIO, X, V, HELD,
       NUMBER_OF_VARIABLES };

static const modelVariable OSCILLATOR_VARIABLES[NUMBER_OF_VARIABLES] = {
    [K]           = { PARAM(k), .start = SPRING },
    [D]           = { PARAM(d), .start = DAMPING },
    [A]           = { PARAM(a), .start = AMPLITUDE },
    [OMEGA_INDEX] = { PARAM(omega), .start = OMEGA },
    [U]           = { INPUT(u), .start = 0.0 },
    [POSITION]    = { OUTPUT(position), .dependsOn = "" },
    [ENERGY]      = { OUTPUT(energy), .dependsOn = "" },
    [EXCITATION]  = { OUTPUT(excitation), .dependsOn = "" },
    [FEEDTHROUGH] = { OUTPUT(feedthrough), .dependsOn = "u" },
    [SAMPLED]     = { OUTPUT(sampled), .dependsOn = "" },
    [COUNT]       = { OUTPUT(count), .dependsOn = "" },
    [RATIO]       = { LOCAL(ratio) },
    [X]           = { STATE(x), .start = 0.0 },
    [V]           = { STATE(v), .start = 0.0 },
    [HELD]        = { DISCRETE_STATE(held), .start = 0.0 },
};

static const modelDefinition OSCILLATOR = {
    .name                 = "oscillator",
    .variables            = OSCILLATOR_VARIABLES,
    .numberOfVariables    = NUMBER_OF_VARIABLES,
    .sizeOfParams         = sizeof(Params),
    .sizeOfInputs         = sizeof(Inputs),
    .sizeOfOutputs        = sizeof(Outputs),
    .sizeOfLocals         = sizeof(Locals),
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    .numberOfStates       = NUMBER_OF_DOUBLES(States),
    .getStateDerivatives  = oscillatorSystem,
    .getOutputs           = oscillatorOutputs,
    .integrator           = &FORWARD_EULER,
    .maxStepSize          = 0.1,
};

/* The same outputs without states: the state equation is bound, but the
   model has none to compute */
static const modelVariable TIME_ONLY_VARIABLES[] = {
    { PARAM(k), .start = SPRING },
    { PARAM(d), .start = DAMPING },
    { PARAM(a), .start = AMPLITUDE },
    { PARAM(omega), .start = OMEGA },
    { INPUT(u), .start = 0.0 },
    { OUTPUT(excitation), .dependsOn = "" },
};

static void timeOnlyOutputs(modelInstance* m)
{
    const Params* p = m->params;

    outputCalls++;
    ((Outputs*)m->outputs)->excitation = p->a * sin(p->omega * m->time);
}

static const modelDefinition TIME_ONLY = {
    .name                = "time_only",
    .variables           = TIME_ONLY_VARIABLES,
    .numberOfVariables   = ARRAY_LEN(TIME_ONLY_VARIABLES),
    .sizeOfParams        = sizeof(Params),
    .sizeOfInputs        = sizeof(Inputs),
    .sizeOfOutputs       = sizeof(Outputs),
    .getStateDerivatives = oscillatorSystem,
    .getOutputs          = timeOnlyOutputs,
    .integrator          = &FORWARD_EULER,
    .maxStepSize         = 0.1,
};

/***************************************************
 * Van der Pol with mu = 1000
 ***************************************************/

typedef struct { double mu; } VanDerPolParams;
typedef struct { double y; } VanDerPolOutputs;
typedef struct { double x1; double x2; } VanDerPolStates;

static void vanDerPolSystem(modelInstance* m)
{
    double mu = ((const VanDerPolParams*)m->params)->mu;
    const VanDerPolStates* x = (const VanDerPolStates*)m->states;
    VanDerPolStates* dx = (VanDerPolStates*)m->stateDerivatives;

    dx->x1 = x->x2;
    dx->x2 = mu * (1.0 - x->x1 * x->x1) * x->x2 - x->x1;
}

static void vanDerPolOutputs(modelInstance* m)
{
    double mu = ((const VanDerPolParams*)m->params)->mu;
    const VanDerPolStates* x = (const VanDerPolStates*)m->states;

    ((VanDerPolOutputs*)m->outputs)->y = sin(x->x1) * x->x2 / mu + x->x1 * x->x1 * x->x1;
}

static const modelVariable VAN_DER_POL_VARIABLES[] = {
    { .name = "mu", .type = VAR_REAL, .role = VAR_PARAMETER, .offset = 0, .size = sizeof(double), .start = MU },
    { .name = "y", .type = VAR_REAL, .role = VAR_OUTPUT, .offset = 0, .size = sizeof(double), .dependsOn = "" },
    { .name = "x1", .type = VAR_REAL, .role = VAR_STATE, .offset = 0, .size = sizeof(double), .start = 2.0 },
    { .name = "x2", .type = VAR_REAL, .role = VAR_STATE, .offset = sizeof(double), .size = sizeof(double) },
};

static const modelDefinition VAN_DER_POL = {
    .name                = "van_der_pol",
    .variables           = VAN_DER_POL_VARIABLES,
    .numberOfVariables   = ARRAY_LEN(VAN_DER_POL_VARIABLES),
    .sizeOfParams        = sizeof(VanDerPolParams),
    .sizeOfOutputs       = sizeof(VanDerPolOutputs),
    .numberOfStates      = NUMBER_OF_DOUBLES(VanDerPolStates),
    .getStateDerivatives = vanDerPolSystem,
    .getOutputs          = vanDerPolOutputs,
    .integrator          = &FORWARD_EULER,
    .maxStepSize         = 1e-3,
};

/***************************************************
 * A model that can fail:
 *     scale*dx/dt = -x,  0 = w - x,  y = w
 * The mass matrix [scale] is singular at scale = 0, and the residual is NaN
 * after the time failAfter
 ***************************************************/

typedef struct { double scale; double failAfter; } FailingParams;
typedef struct { double y; } FailingOutputs;
typedef struct { double w; } FailingAlgebraics;

static void failingSystem(modelInstance* m)
{
    m->stateDerivatives[0] = -m->states[0];
}

static void failingMassMatrix(modelInstance* m)
{
    m->massMatrix[0] = ((const FailingParams*)m->params)->scale;
}

static void failingResidual(modelInstance* m)
{
    double w = ((const FailingAlgebraics*)m->algebraics)->w;
    bool failed = m->time > ((const FailingParams*)m->params)->failAfter;

    m->algebraicResiduals[0] = failed ? NAN : w - m->states[0];
}

static void failingOutputs(modelInstance* m)
{
    ((FailingOutputs*)m->outputs)->y = ((const FailingAlgebraics*)m->algebraics)->w;
}

static const modelVariable FAILING_VARIABLES[] = {
    { .name = "scale", .type = VAR_REAL, .role = VAR_PARAMETER, .offset = 0, .size = sizeof(double), .start = 2.0 },
    { .name = "failAfter", .type = VAR_REAL, .role = VAR_PARAMETER, .offset = sizeof(double),
      .size = sizeof(double), .start = 1e300 },
    { .name = "y", .type = VAR_REAL, .role = VAR_OUTPUT, .offset = 0, .size = sizeof(double), .dependsOn = "" },
    { .name = "x", .type = VAR_REAL, .role = VAR_STATE, .offset = 0, .size = sizeof(double), .start = 0.8 },
    { .name = "w", .type = VAR_REAL, .role = VAR_ALGEBRAIC, .offset = 0, .size = sizeof(double), .start = 0.0 },
};

static const modelDefinition FAILING = {
    .name                 = "failing",
    .variables            = FAILING_VARIABLES,
    .numberOfVariables    = ARRAY_LEN(FAILING_VARIABLES),
    .sizeOfParams         = sizeof(FailingParams),
    .sizeOfOutputs        = sizeof(FailingOutputs),
    .numberOfStates       = 1,
    .numberOfAlgebraics   = NUMBER_OF_DOUBLES(FailingAlgebraics),
    .getStateDerivatives  = failingSystem,
    .getOutputs           = failingOutputs,
    .getAlgebraicResidual = failingResidual,
    .getMassMatrix        = failingMassMatrix,
    .integrator           = &FORWARD_EULER,
    .maxStepSize          = 0.1,
};

/***************************************************
 * Fixtures
 ***************************************************/

static modelInstance* model;  /* an oscillator */
static void* before;          /* model data before a call */
static void* after;           /* model data after it */
static size_t dataSize;       /* bytes of both, enough for every model of the test */

static size_t larger(size_t a, size_t b)
{
    return a > b ? a : b;
}

void setUp(void)
{
    model = newModel(&OSCILLATOR);
    TEST_ASSERT_NOT_NULL(model);

    dataSize = larger(larger(modelDataSize(&OSCILLATOR), modelDataSize(&TIME_ONLY)),
                      larger(modelDataSize(&VAN_DER_POL), modelDataSize(&FAILING)));
    before = malloc(dataSize);
    after = malloc(dataSize);
    TEST_ASSERT_NOT_NULL(before);
    TEST_ASSERT_NOT_NULL(after);
    stateCalls = 0;
    outputCalls = 0;
}

void tearDown(void)
{
    free(before);
    free(after);
    freeModel(model);
}

/* The oscillator at time t with the states x, v and the input u; the
   discrete state is 3.5 */
static void setOscillator(double t, double x, double v, double u)
{
    model->time = t;
    ((States*)model->states)->x = x;
    ((States*)model->states)->v = v;
    ((Inputs*)model->inputs)->u = u;
    ((DiscreteStates*)model->discreteStates)->held = 3.5;
}

/* Bound of the error of a derivative dy/dt of an output of the states */
static double stateTolerance(double expected)
{
    return STATE_TOLERANCE * fmax(fabs(expected), 1.0);
}

/* Bound of the error of the derivative of the excitation a*sin(omega*t) at
   t: the truncation error of the forward difference,
   a*omega^2*|sin(omega*t)|*dt/2, and the rounding error of two sines, whose
   argument omega*t rounds by eps*omega*|t|, over dt; twice their sum (the
   errors measured are at most 40 % of it) */
static double excitationTolerance(double t)
{
    double dt = outputTimeDifferenceIncrement(t);
    double truncation = 0.5 * AMPLITUDE * OMEGA * OMEGA * fabs(sin(OMEGA * t)) * dt;
    double rounding = 2.0 * DBL_EPSILON * AMPLITUDE * (OMEGA * fabs(t) + 1.0) / dt;
    return 2.0 * (truncation + rounding);
}

/* The derivative of one output of the oscillator */
static double derivativeOf(unsigned int output)
{
    double result = UNTOUCHED;

    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputDerivatives(model, &output, 1, &result));
    return result;
}

static void keepModelData(modelInstance* m)
{
    memset(before, 0, dataSize);
    saveModelData(m, before);
}

static void assertModelDataUnchanged(modelInstance* m)
{
    memset(after, 0, dataSize);
    saveModelData(m, after);
    TEST_ASSERT_EQUAL_MEMORY(before, after, modelDataSize(m->def));
}

/* The bits of a double, to compare two values bit for bit */
static uint64_t bitsOf(double value)
{
    uint64_t bits;
    memcpy(&bits, &value, sizeof(bits));
    return bits;
}

/***************************************************
 * The differences against analytic derivatives
 ***************************************************/

void test_outputOfAState_hasTheStateDerivative(void)
{
    setOscillator(0.3, 0.7, -0.4, 0.25);
    TEST_ASSERT_DOUBLE_WITHIN(stateTolerance(-0.4), -0.4, derivativeOf(POSITION));

    setOscillator(0.0, 0.0, 1e-3, 0.0);  /* near zero the nominal 1 sets the scale */
    TEST_ASSERT_DOUBLE_WITHIN(stateTolerance(1e-3), 1e-3, derivativeOf(POSITION));
}

void test_nonlinearOutput_hasTheTotalDerivative(void)
{
    /* dE/dt = k*x*v + v*(u - k*x - d*v) = v*u - d*v^2 */
    double points[][3] = { { 0.7, -0.4, 0.25 }, { -1.5, 2.0, 4.0 }, { 0.0, 0.0, 1.0 } };

    for (size_t k = 0; k < ARRAY_LEN(points); k++) {
        double x = points[k][0], v = points[k][1], u = points[k][2];
        setOscillator(0.3, x, v, u);

        double expected = v * u - DAMPING * v * v;
        TEST_ASSERT_DOUBLE_WITHIN(stateTolerance(expected), expected, derivativeOf(ENERGY));
    }
}

void test_outputOfTheTime_hasTheDerivativeInTime(void)
{
    /* The increment in time grows with sqrt(|t|) above t = 1, and so does
       the error: 5.6e-7 at t = 0.3, 5.6e-4 at t = 1e6 + 0.3 (measured) */
    double times[] = { 0.0, 0.3, 1.1, 1e3 + 0.3, 1e6 + 0.3 };

    for (size_t k = 0; k < ARRAY_LEN(times); k++) {
        double t = times[k];
        setOscillator(t, 0.7, -0.4, 0.25);

        TEST_ASSERT_DOUBLE_WITHIN(excitationTolerance(t), AMPLITUDE * OMEGA * cos(OMEGA * t),
                                  derivativeOf(EXCITATION));
    }
}

void test_inputsAndDiscreteStates_areHeld_exactly(void)
{
    setOscillator(0.3, 0.7, -0.4, 0.25);

    TEST_ASSERT_EQUAL_UINT64(bitsOf(0.0), bitsOf(derivativeOf(FEEDTHROUGH)));
    TEST_ASSERT_EQUAL_UINT64(bitsOf(0.0), bitsOf(derivativeOf(SAMPLED)));
}

void test_severalOutputs_inOneCall_asOneByOne(void)
{
    unsigned int outputs[] = { EXCITATION, POSITION, ENERGY, POSITION };
    double results[ARRAY_LEN(outputs)];
    setOscillator(0.3, 0.7, -0.4, 0.25);

    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputDerivatives(model, outputs, ARRAY_LEN(outputs), results));

    for (size_t k = 0; k < ARRAY_LEN(outputs); k++) {
        TEST_ASSERT_EQUAL_UINT64(bitsOf(derivativeOf(outputs[k])), bitsOf(results[k]));
    }
}

void test_aStiffState_movesByItsOwnIncrementOnly(void)
{
    /* dy/dt = (cos(x1)*x2/mu + 3*x1^2)*dx1/dt + sin(x1)/mu*dx2/dt, on the slow
       and the fast branch */
    double points[][2] = { { 2.0, -6.7e-4 }, { 1.5, -1.2e-3 }, { 1.0, -1300.0 }, { 0.0, -1500.0 }, { -1.0, 1300.0 } };
    modelInstance* m = newModel(&VAN_DER_POL);
    TEST_ASSERT_NOT_NULL(m);
    unsigned int output = 1;

    for (size_t k = 0; k < ARRAY_LEN(points); k++) {
        double x1 = points[k][0], x2 = points[k][1];
        double f1 = x2;
        double f2 = MU * (1.0 - x1 * x1) * x2 - x1;
        double expected = (cos(x1) * x2 / MU + 3.0 * x1 * x1) * f1 + sin(x1) / MU * f2;
        m->states[0] = x1;
        m->states[1] = x2;
        double result = UNTOUCHED;

        TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputDerivatives(m, &output, 1, &result));
        TEST_ASSERT_DOUBLE_WITHIN(STIFF_TOLERANCE * fabs(expected), expected, result);
    }
    freeModel(m);
}

/***************************************************
 * The evaluations
 ***************************************************/

void test_counts_oneStateEquation_andThreeOutputEquations(void)
{
    unsigned int outputs[] = { POSITION, ENERGY, EXCITATION };
    double results[ARRAY_LEN(outputs)];
    setOscillator(0.3, 0.7, -0.4, 0.25);

    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputDerivatives(model, outputs, ARRAY_LEN(outputs), results));

    TEST_ASSERT_EQUAL_INT(1, stateCalls);
    TEST_ASSERT_EQUAL_INT(3, outputCalls);
}

void test_atRest_leavesTheDifferenceAlongTheStatesOut(void)
{
    /* k*x = u exactly, v = 0: f = 0, nothing moves */
    unsigned int outputs[] = { POSITION, EXCITATION };
    double results[ARRAY_LEN(outputs)];
    setOscillator(0.3, 0.25, 0.0, 0.25 * SPRING);

    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputDerivatives(model, outputs, ARRAY_LEN(outputs), results));

    TEST_ASSERT_EQUAL_INT(1, stateCalls);
    TEST_ASSERT_EQUAL_INT(2, outputCalls);
    TEST_ASSERT_EQUAL_UINT64(bitsOf(0.0), bitsOf(results[0]));
    TEST_ASSERT_DOUBLE_WITHIN(excitationTolerance(0.3), AMPLITUDE * OMEGA * cos(OMEGA * 0.3), results[1]);
}

void test_withoutStates_differencesTheTimeOnly(void)
{
    modelInstance* m = newModel(&TIME_ONLY);
    TEST_ASSERT_NOT_NULL(m);
    m->time = 0.3;
    unsigned int output = 5;
    double result = UNTOUCHED;

    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputDerivatives(m, &output, 1, &result));

    TEST_ASSERT_EQUAL_INT(0, stateCalls);
    TEST_ASSERT_EQUAL_INT(2, outputCalls);
    TEST_ASSERT_DOUBLE_WITHIN(excitationTolerance(0.3), AMPLITUDE * OMEGA * cos(OMEGA * 0.3), result);
    freeModel(m);
}

void test_noOutputs_evaluatesNothing(void)
{
    setOscillator(0.3, 0.7, -0.4, 0.25);
    keepModelData(model);

    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputDerivatives(model, NULL, 0, NULL));

    TEST_ASSERT_EQUAL_INT(0, stateCalls);
    TEST_ASSERT_EQUAL_INT(0, outputCalls);
    assertModelDataUnchanged(model);
}

void test_stateDerivativesThatAreNotFinite_giveNaN_withoutAStepAlongThem(void)
{
    /* u = NaN makes dv/dt NaN: every result is NaN, also the one of the
       time, and the outputs are not evaluated along f */
    unsigned int outputs[] = { POSITION, EXCITATION };
    double results[ARRAY_LEN(outputs)];
    setOscillator(0.3, 0.7, -0.4, NAN);

    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputDerivatives(model, outputs, ARRAY_LEN(outputs), results));

    TEST_ASSERT_TRUE(isnan(results[0]));
    TEST_ASSERT_TRUE(isnan(results[1]));
    TEST_ASSERT_EQUAL_INT(1, stateCalls);
    TEST_ASSERT_EQUAL_INT(2, outputCalls);
}

/***************************************************
 * The model data
 ***************************************************/

void test_leavesTheModelData_andRepeatsBitForBit(void)
{
    /* stateDerivatives holds what an integrator left there, not f */
    unsigned int outputs[] = { POSITION, ENERGY, EXCITATION };
    double first[ARRAY_LEN(outputs)];
    double second[ARRAY_LEN(outputs)];
    setOscillator(0.3, 0.7, -0.4, 0.25);
    model->stateDerivatives[0] = 17.0;
    model->stateDerivatives[1] = -17.0;
    keepModelData(model);

    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputDerivatives(model, outputs, ARRAY_LEN(outputs), first));
    assertModelDataUnchanged(model);
    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputDerivatives(model, outputs, ARRAY_LEN(outputs), second));

    TEST_ASSERT_EQUAL_MEMORY(first, second, sizeof(first));
}

void test_throughAnAlgebraicVariable_andAMassMatrix_isTheSolvedDerivative(void)
{
    /* y = w = x, 2*dx/dt = -x: dy/dt = -x/2. The algebraic variable is set
       back to the guess the call found */
    modelInstance* m = newModel(&FAILING);
    TEST_ASSERT_NOT_NULL(m);
    m->time = 0.5;
    m->states[0] = 0.8;
    m->algebraics[0] = 0.75;
    unsigned int output = 2;
    double result = UNTOUCHED;
    keepModelData(m);

    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputDerivatives(m, &output, 1, &result));

    TEST_ASSERT_DOUBLE_WITHIN(stateTolerance(-0.4), -0.4, result);
    assertModelDataUnchanged(m);
    freeModel(m);
}

void test_aFailureOfTheStateDerivatives_leavesTheModelData(void)
{
    modelInstance* m = newModel(&FAILING);
    TEST_ASSERT_NOT_NULL(m);
    ((FailingParams*)m->params)->scale = 0.0;
    m->time = 0.5;
    m->algebraics[0] = 0.75;
    unsigned int output = 2;
    double result = UNTOUCHED;
    keepModelData(m);

    TEST_ASSERT_EQUAL(SIM_DISCARD, evaluateOutputDerivatives(m, &output, 1, &result));

    TEST_ASSERT_NOT_EQUAL('\0', m->message[0]);
    assertModelDataUnchanged(m);
    freeModel(m);
}

void test_aFailureOfTheDifferenceInTime_leavesTheModelData(void)
{
    /* The residual fails between t and t + dt: the evaluations at t pass,
       the one at the perturbed time fails */
    modelInstance* m = newModel(&FAILING);
    TEST_ASSERT_NOT_NULL(m);
    m->time = 0.5;
    ((FailingParams*)m->params)->failAfter = 0.5 + 0.5 * outputTimeDifferenceIncrement(0.5);
    m->algebraics[0] = 0.75;
    unsigned int output = 2;
    double result = UNTOUCHED;
    keepModelData(m);

    TEST_ASSERT_EQUAL(SIM_DISCARD, evaluateOutputDerivatives(m, &output, 1, &result));

    TEST_ASSERT_NOT_EQUAL('\0', m->message[0]);
    assertModelDataUnchanged(m);
    freeModel(m);
}

/***************************************************
 * Refusals
 ***************************************************/

void test_refusesWhatIsNoRealOutput_beforeEvaluatingAnything(void)
{
    /* every refused index, also behind one that is allowed */
    unsigned int refused[] = { NUMBER_OF_VARIABLES, U, X, RATIO, COUNT, K, HELD };

    for (size_t k = 0; k < ARRAY_LEN(refused); k++) {
        unsigned int outputs[] = { POSITION, refused[k] };
        double results[] = { UNTOUCHED, UNTOUCHED };
        setOscillator(0.3, 0.7, -0.4, 0.25);
        model->message[0] = '\0';
        keepModelData(model);

        TEST_ASSERT_EQUAL(SIM_ERROR, evaluateOutputDerivatives(model, outputs, 2, results));

        TEST_ASSERT_NOT_EQUAL('\0', model->message[0]);
        TEST_ASSERT_EQUAL_DOUBLE(UNTOUCHED, results[0]);
        TEST_ASSERT_EQUAL_DOUBLE(UNTOUCHED, results[1]);
        TEST_ASSERT_EQUAL_INT(0, stateCalls);
        TEST_ASSERT_EQUAL_INT(0, outputCalls);
        assertModelDataUnchanged(model);
    }
}

void test_refusal_namesTheVariable(void)
{
    unsigned int output = RATIO;
    double result = UNTOUCHED;

    TEST_ASSERT_EQUAL(SIM_ERROR, evaluateOutputDerivatives(model, &output, 1, &result));
    TEST_ASSERT_NOT_NULL(strstr(model->message, "'ratio'"));

    output = NUMBER_OF_VARIABLES;
    TEST_ASSERT_EQUAL(SIM_ERROR, evaluateOutputDerivatives(model, &output, 1, &result));
    TEST_ASSERT_NOT_NULL(strstr(model->message, "does not exist"));
}

// ============ Test Runner ============

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_outputOfAState_hasTheStateDerivative);
    RUN_TEST(test_nonlinearOutput_hasTheTotalDerivative);
    RUN_TEST(test_outputOfTheTime_hasTheDerivativeInTime);
    RUN_TEST(test_inputsAndDiscreteStates_areHeld_exactly);
    RUN_TEST(test_severalOutputs_inOneCall_asOneByOne);
    RUN_TEST(test_aStiffState_movesByItsOwnIncrementOnly);

    RUN_TEST(test_counts_oneStateEquation_andThreeOutputEquations);
    RUN_TEST(test_atRest_leavesTheDifferenceAlongTheStatesOut);
    RUN_TEST(test_withoutStates_differencesTheTimeOnly);
    RUN_TEST(test_noOutputs_evaluatesNothing);
    RUN_TEST(test_stateDerivativesThatAreNotFinite_giveNaN_withoutAStepAlongThem);

    RUN_TEST(test_leavesTheModelData_andRepeatsBitForBit);
    RUN_TEST(test_throughAnAlgebraicVariable_andAMassMatrix_isTheSolvedDerivative);
    RUN_TEST(test_aFailureOfTheStateDerivatives_leavesTheModelData);
    RUN_TEST(test_aFailureOfTheDifferenceInTime_leavesTheModelData);

    RUN_TEST(test_refusesWhatIsNoRealOutput_beforeEvaluatingAnything);
    RUN_TEST(test_refusal_namesTheVariable);

    return UNITY_END();
}
