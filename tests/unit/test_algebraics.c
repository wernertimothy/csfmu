/**
 * Test of the algebraic equations 0 = g(t, x, w, u) (evaluateAlgebraics(),
 * see include/evaluate.h): Newton's method, its damping and its failures, the
 * reuse of the LU of dg/dw within simulateTo(), the entry
 * points that solve them first (evaluateDerivatives, evaluateOutputs,
 * evaluateEventIndicators), the derivatives at fixed algebraic variables
 * with their linear response (the Jacobian, the time derivative, the
 * directional derivative of the outputs and their time derivative, by finite
 * differences and from the model's own partial derivatives), the
 * initialization and simulateTo().
 *
 * The models are copies of the resistor network of src/models/rc_network_dae
 * (unit tests use definitions of their own): the source u feeds the node v_n
 * through R1, R3 connects the node to ground, R2 and the capacitor C (v_C)
 * in series too.
 *
 *     C*dv_C/dt = (v_n - v_C)/R2
 *             0 = (u - v_n)/R1 - (v_n - v_C)/R2 - i3(v_n)
 *
 * with i3 = v_n/R3 (linear) or I_s*(exp(v_n/V_T) - 1) (a diode). The linear
 * network has v_n = (u/R1 + v_C/R2)/(1/R1 + 1/R2 + 1/R3); for the diode,
 * dv_n/dv_C = (1/R2)/(1/R1 + 1/R2 + g_d), g_d = I_s/V_T*exp(v_n/V_T).
 * A ladder of eight such diode nodes compares the cost of the solutions
 * with eight algebraic variables to that with one.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"
#include "evaluate.h"
#include "simulation.h"

#define R 1000.0  /* R1 = R2 = R3 */
#define CAPACITANCE 1e-3
#define SATURATION_CURRENT 1e-12
#define THERMAL_VOLTAGE 0.025

/* Agreement of finite differences and the analytic Jacobian, relative to
 * the largest entry, as in test_jacobian.c: at fixed v_n with its linear
 * response along the diode equation measured 1.7e-9 ... 3.2e-9, by finite
 * differences and with the model's own partial */
#define JACOBIAN_TOLERANCE 1e-6

/* Agreement of the directional derivative d(v_n)/du with its analytic value,
 * absolute for the linear network (measured at most 2.5e-9) and relative
 * through the diode equation (measured 8.9e-9 ... 6.7e-8 at 1 V and
 * 1.3e-8 ... 1.2e-7 at 5 V). The diode holds the node near its forward
 * voltage, so the slope is small (0.0055 at 5 V), and the rounding of v_n
 * divided by the increment of u, about sqrt(eps)*|v_n|/|u|, is a larger part
 * of it */
#define DIVIDER_TOLERANCE 1e-7
#define DIODE_DERIVATIVE_TOLERANCE 2.5e-6

/* Agreement of d(v_n)/du with its analytic value, relative, where the diode
 * begins to conduct (u + v_C = 1 and 1.2 V): the slope is still large there
 * (0.18 and 0.087), so the rounding of v_n is a small part of it (measured
 * 8.9e-9 and 1.0e-8, central differences of dg/dw). A forward difference of
 * dg/dw would put its truncation error, delta*g_d/(2*V_T*(2/R + g_d)) relative
 * with delta = sqrt(eps)*max(|v_n|, 1), into the derivative in full: measured
 * 1.9e-7 and 2.5e-7 */
#define CONDUCTION_ONSET_TOLERANCE 4e-8

/* Agreement of the time derivative d(v_n)/dt with its analytic value,
 * relative to max(|d(v_n)/dt|, 0.1 V/s): v_n rounds by about eps*|v_n| at
 * every point of the differences, which the increments of about 1.5e-8
 * turn into an error that does not shrink with a small derivative (measured
 * at most 1.6e-8) */
#define NODE_TIME_DERIVATIVE_TOLERANCE 2e-7

/* Agreement of the time derivative of the cubic lag with its analytic
 * value, relative to max(|df/dt|, 1) (measured at most 4.8e-8, by a
 * difference in time and with the model's own partial) */
#define CUBIC_TIME_DERIVATIVE_TOLERANCE 1e-6

typedef struct { double R1; double R2; double R3; double C; bool diode; } Params;
typedef struct { double u; } Inputs;
typedef struct { double node; } Outputs;
typedef struct { double v_C; } States;
typedef struct { double v_n; } Algebraics;

/***************************************************
 * The network, with counters
 ***************************************************/

static int residualCalls;   /* calls of the residual since the last reset of the counter */
static double seenByDerivatives, seenByOutputs, seenByIndicators, seenByInitialize, seenByOwnDerivative;

static void networkResidual(modelInstance* m)
{
    const Params*     p  = m->params;
    const Inputs*     in = m->inputs;
    const States*     x  = (const States*)m->states;
    const Algebraics* w  = (const Algebraics*)m->algebraics;

    residualCalls++;
    double i3 = p->diode ? SATURATION_CURRENT * (exp(w->v_n / THERMAL_VOLTAGE) - 1.0) : w->v_n / p->R3;
    m->algebraicResiduals[0] = (in->u - w->v_n) / p->R1 - (w->v_n - x->v_C) / p->R2 - i3;
}

static void networkSystem(modelInstance* m)
{
    const Params*     p  = m->params;
    const States*     x  = (const States*)m->states;
    const Algebraics* w  = (const Algebraics*)m->algebraics;

    seenByDerivatives = w->v_n;
    ((States*)m->stateDerivatives)->v_C = (w->v_n - x->v_C) / (p->R2 * p->C);
}

static void networkOutputs(modelInstance* m)
{
    seenByOutputs = ((const Algebraics*)m->algebraics)->v_n;
    ((Outputs*)m->outputs)->node = seenByOutputs;
}

static void networkIndicators(modelInstance* m)
{
    seenByIndicators = ((const Algebraics*)m->algebraics)->v_n;
    m->eventIndicators[0] = seenByIndicators - 10.0;  /* never crosses */
}

/* The network's own d(node)/du at fixed v_n: node = v_n does not read u, so
   the partial is 0, and the derivative through v_n is added by the core */
static void networkOwnDerivative(modelInstance* m)
{
    seenByOwnDerivative = ((const Algebraics*)m->algebraics)->v_n;
    ((Outputs*)m->outputDirectionalDerivative)->node = 0.0;
}

/* The network's own df/dv_C at fixed v_n: -1/(R2*C) */
static void networkPartialJacobian(modelInstance* m)
{
    const Params* p = m->params;
    m->jacobian[0] = -1.0 / (p->R2 * p->C);
}

static simStatus nothingToUpdate(modelInstance* m)
{
    (void)m;
    return SIM_OK;
}

static simStatus recordingInitialize(modelInstance* m)
{
    seenByInitialize = ((const Algebraics*)m->algebraics)->v_n;
    return SIM_OK;
}

static simStatus failingInitialize(modelInstance* m)
{
    return modelError(m, "initialize refuses.");
}

/* An integrator that asks for the work memory of the Jacobian
   (.needsJacobian), for the tests that never take a step */
static simStatus noStep(modelInstance* m, double hMax, double* hTaken)
{
    (void)m;
    *hTaken = hMax;
    return SIM_ERROR;
}

static const integratorDef WITH_JACOBIAN = {
    .name          = "with Jacobian",
    .step          = noStep,
    .needsJacobian = true,
};

static const modelVariable NETWORK_VARIABLES[] = {
    { PARAM(R1),       .start = R },
    { PARAM(R2),       .start = R },
    { PARAM(R3),       .start = R },
    { PARAM(C),        .start = CAPACITANCE },
    { PARAM(diode),    .start = 0 },
    { INPUT(u),        .start = 1.0 },
    { OUTPUT(node) },
    { STATE(v_C),      .start = 0.0 },
    { ALGEBRAIC(v_n),  .start = 0.0 },
};

#define NETWORK_FIELDS                                          \
    .variables            = NETWORK_VARIABLES,                  \
    .numberOfVariables    = ARRAY_LEN(NETWORK_VARIABLES),       \
    .sizeOfParams         = sizeof(Params),                     \
    .sizeOfInputs         = sizeof(Inputs),                     \
    .sizeOfOutputs        = sizeof(Outputs),                    \
    .numberOfStates       = NUMBER_OF_DOUBLES(States),          \
    .numberOfAlgebraics   = NUMBER_OF_DOUBLES(Algebraics),      \
    .getStateDerivatives  = networkSystem,                      \
    .getOutputs           = networkOutputs,                     \
    .getAlgebraicResidual = networkResidual

/* For the evaluations: never stepped, with the Jacobian memory */
static const modelDefinition NETWORK = {
    .name        = "network",
    NETWORK_FIELDS,
    .integrator  = &WITH_JACOBIAN,
    .maxStepSize = 0.1,
};

/* With an event indicator that reads the algebraic variable */
static const modelDefinition NETWORK_WITH_INDICATOR = {
    .name                    = "network_with_indicator",
    NETWORK_FIELDS,
    .integrator              = &WITH_JACOBIAN,
    .maxStepSize             = 0.1,
    .eventUpdate             = nothingToUpdate,
    .numberOfEventIndicators = 1,
    .getEventIndicators      = networkIndicators,
};

/* With an initialization that records what it sees, and one that fails */
static const modelDefinition NETWORK_WITH_INITIALIZE = {
    .name        = "network_with_initialize",
    NETWORK_FIELDS,
    .integrator  = &WITH_JACOBIAN,
    .maxStepSize = 0.1,
    .initialize  = recordingInitialize,
};

static const modelDefinition NETWORK_WITH_FAILING_INITIALIZE = {
    .name        = "network_with_failing_initialize",
    NETWORK_FIELDS,
    .integrator  = &WITH_JACOBIAN,
    .maxStepSize = 0.1,
    .initialize  = failingInitialize,
};

/* Stepped by ROS34PW2 without a Jacobian of its own: finite differences of f
   at fixed v_n, with its linear response along the algebraic equation */
static const modelDefinition NETWORK_ROS34PW2 = {
    .name        = "network_ros34pw2",
    NETWORK_FIELDS,
    .integrator  = &ROS34PW2,
    .maxStepSize = 1.0,
};

/* Stepped by RUNGE_KUTTA_4: every stage solves the algebraic equation,
   reusing the LU of dg/dw that the solution before it kept */
static const modelDefinition NETWORK_RK4 = {
    .name        = "network_rk4",
    NETWORK_FIELDS,
    .integrator  = &RUNGE_KUTTA_4,
    .maxStepSize = 0.1,
};

/* With its own directional derivative of the output */
static const modelDefinition NETWORK_WITH_OWN_DERIVATIVE = {
    .name                           = "network_with_own_derivative",
    NETWORK_FIELDS,
    .integrator                     = &WITH_JACOBIAN,
    .maxStepSize                    = 0.1,
    .getOutputDirectionalDerivative = networkOwnDerivative,
};

/* With its own Jacobian, the partial at fixed v_n, and its own time
   derivative, the partial 0 (f does not read t) */
static const modelDefinition NETWORK_WITH_OWN_JACOBIAN = {
    .name              = "network_with_own_jacobian",
    NETWORK_FIELDS,
    .integrator        = &WITH_JACOBIAN,
    .maxStepSize       = 0.1,
    .getJacobian       = networkPartialJacobian,
    .getTimeDerivative = zeroTimeDerivative,
};

/* The network with two outputs: the node voltage, declared to depend on no
   input (although it moves with u through v_n, so that the declaration can
   be seen to hold), and the current through R1, (u - v_n)/R1, which reads u
   and v_n. Its own derivative is the partial at fixed v_n: du/R1 and 0 */
typedef struct { double node; double current; } CurrentOutputs;

static void currentOutputs(modelInstance* m)
{
    const Params*   p  = m->params;
    double          vN = ((const Algebraics*)m->algebraics)->v_n;
    CurrentOutputs* y  = m->outputs;

    y->node = vN;
    y->current = (((const Inputs*)m->inputs)->u - vN) / p->R1;
}

static void currentOwnDerivative(modelInstance* m)
{
    const Params*   p  = m->params;
    CurrentOutputs* dy = m->outputDirectionalDerivative;

    dy->node = 0.0;
    dy->current = ((const Inputs*)m->inputDirection)->u / p->R1;
}

static const modelVariable CURRENT_VARIABLES[] = {
    { PARAM(R1),       .start = R },
    { PARAM(R2),       .start = R },
    { PARAM(R3),       .start = R },
    { PARAM(C),        .start = CAPACITANCE },
    { PARAM(diode),    .start = 0 },
    { INPUT(u),        .start = 1.0 },
    { .name = "node", .type = VAR_REAL, .role = VAR_OUTPUT, .offset = offsetof(CurrentOutputs, node),
      .size = sizeof(double), .dependsOn = "" },
    { .name = "current", .type = VAR_REAL, .role = VAR_OUTPUT, .offset = offsetof(CurrentOutputs, current),
      .size = sizeof(double), .dependsOn = "u" },
    { STATE(v_C),      .start = 0.0 },
    { ALGEBRAIC(v_n),  .start = 0.0 },
};

#define CURRENT_FIELDS                                          \
    .variables            = CURRENT_VARIABLES,                  \
    .numberOfVariables    = ARRAY_LEN(CURRENT_VARIABLES),       \
    .sizeOfParams         = sizeof(Params),                     \
    .sizeOfInputs         = sizeof(Inputs),                     \
    .sizeOfOutputs        = sizeof(CurrentOutputs),             \
    .numberOfStates       = NUMBER_OF_DOUBLES(States),          \
    .numberOfAlgebraics   = NUMBER_OF_DOUBLES(Algebraics),      \
    .getStateDerivatives  = networkSystem,                      \
    .getOutputs           = currentOutputs,                     \
    .getAlgebraicResidual = networkResidual,                    \
    .integrator           = &WITH_JACOBIAN,                     \
    .maxStepSize          = 0.1

static const modelDefinition CURRENT = { .name = "current", CURRENT_FIELDS };
static const modelDefinition CURRENT_WITH_OWN_DERIVATIVE = { .name = "current_with_own_derivative", CURRENT_FIELDS,
                                                             .getOutputDirectionalDerivative = currentOwnDerivative };

/* Algebraic variables, but no residual (the build refuses it) */
static const modelDefinition WITHOUT_RESIDUAL = {
    .name                = "without_residual",
    .variables           = NETWORK_VARIABLES,
    .numberOfVariables   = ARRAY_LEN(NETWORK_VARIABLES),
    .sizeOfParams        = sizeof(Params),
    .sizeOfInputs        = sizeof(Inputs),
    .sizeOfOutputs       = sizeof(Outputs),
    .numberOfStates      = NUMBER_OF_DOUBLES(States),
    .numberOfAlgebraics  = NUMBER_OF_DOUBLES(Algebraics),
    .getStateDerivatives = networkSystem,
    .getOutputs          = networkOutputs,
    .integrator          = &WITH_JACOBIAN,
    .maxStepSize         = 0.1,
};

/***************************************************
 * Residuals that cannot be solved
 ***************************************************/

/* g does not depend on w: dg/dw = 0 */
static void residualWithoutAlgebraic(modelInstance* m)
{
    residualCalls++;
    m->algebraicResiduals[0] = ((const Inputs*)m->inputs)->u - 2.0;
}

/* g = w^2 + 1 has no real root */
static void residualWithoutRoot(modelInstance* m)
{
    double w = m->algebraics[0];
    residualCalls++;
    m->algebraicResiduals[0] = w * w + 1.0;
}

/* g = w^9: Newton's method shortens w by 1/9 per iteration (the root 0 is
   not simple), so every full step is accepted (the simplified correction
   is (8/9)^9 = 0.35 times the increment), but it converges too slowly: after
   50 iterations w is still (8/9)^50 = 2.8e-3 */
static void residualConvergingSlowly(modelInstance* m)
{
    double w = m->algebraics[0];
    double square = w * w;
    residualCalls++;
    m->algebraicResiduals[0] = w * (square * square) * (square * square);
}

#define BROKEN_FIELDS                                           \
    .variables            = NETWORK_VARIABLES,                  \
    .numberOfVariables    = ARRAY_LEN(NETWORK_VARIABLES),       \
    .sizeOfParams         = sizeof(Params),                     \
    .sizeOfInputs         = sizeof(Inputs),                     \
    .sizeOfOutputs        = sizeof(Outputs),                    \
    .numberOfStates       = NUMBER_OF_DOUBLES(States),          \
    .numberOfAlgebraics   = NUMBER_OF_DOUBLES(Algebraics),      \
    .getStateDerivatives  = networkSystem,                      \
    .getOutputs           = networkOutputs,                     \
    .integrator           = &WITH_JACOBIAN,                     \
    .maxStepSize          = 0.1

static const modelDefinition SINGULAR = { .name = "singular", BROKEN_FIELDS,
                                          .getAlgebraicResidual = residualWithoutAlgebraic };
static const modelDefinition WITHOUT_ROOT = { .name = "without_root", BROKEN_FIELDS,
                                              .getAlgebraicResidual = residualWithoutRoot };
static const modelDefinition SLOW = { .name = "slow", BROKEN_FIELDS,
                                      .getAlgebraicResidual = residualConvergingSlowly };

/* A model without algebraic variables (dv_C/dt = -v_C) */
static int plainCalls;
static void plainSystem(modelInstance* m)
{
    plainCalls++;
    m->stateDerivatives[0] = -m->states[0];
}
static void nothing(modelInstance* m) { (void)m; }
static const modelVariable PLAIN_VARIABLES[] = { { STATE(v_C), .start = 1.0 } };
static const modelDefinition PLAIN = {
    .name                = "plain",
    .variables           = PLAIN_VARIABLES,
    .numberOfVariables   = ARRAY_LEN(PLAIN_VARIABLES),
    .numberOfStates      = 1,
    .getStateDerivatives = plainSystem,
    .getOutputs          = nothing,
    .integrator          = &RUNGE_KUTTA_4,
    .maxStepSize         = 0.1,
};

/* A decay whose algebraic equation has no solution beyond 0:
   dx/dt = -k*w^2 with 0 = w^2 - x, on the branch w = sqrt(x) the decay
   dx/dt = -k*x, x(t) = exp(-k*t). A trial stage that overshoots to x < 0
   cannot be solved (SIM_DISCARD), where the same equation as an ODE,
   -k*sqrt(x)^2, would be NaN. With steps of up to 1 s the adaptive methods
   try such stages once x has decayed */
#define DECAY_RATE 10.0

static void decayResidual(modelInstance* m)
{
    double w = m->algebraics[0];
    m->algebraicResiduals[0] = w * w - m->states[0];
}

static void decaySystem(modelInstance* m)
{
    double w = m->algebraics[0];
    m->stateDerivatives[0] = -DECAY_RATE * w * w;
}

static const modelVariable DECAY_VARIABLES[] = {
    { .name = "x", .type = VAR_REAL, .role = VAR_STATE, .offset = 0, .size = sizeof(double), .start = 1.0 },
    { .name = "w", .type = VAR_REAL, .role = VAR_ALGEBRAIC, .offset = 0, .size = sizeof(double), .start = 1.0 },
};

#define DECAY_FIELDS                                            \
    .variables            = DECAY_VARIABLES,                    \
    .numberOfVariables    = ARRAY_LEN(DECAY_VARIABLES),         \
    .numberOfStates       = 1,                                  \
    .numberOfAlgebraics   = 1,                                  \
    .getStateDerivatives  = decaySystem,                        \
    .getOutputs           = nothing,                            \
    .getAlgebraicResidual = decayResidual,                      \
    .maxStepSize          = 1.0

static const modelDefinition DECAY_DORMAND_PRINCE_5 = { .name = "decay_dopri5", DECAY_FIELDS,
                                                        .integrator = &DORMAND_PRINCE_5 };
static const modelDefinition DECAY_ROS34PW2 = { .name = "decay_ros34pw2", DECAY_FIELDS, .integrator = &ROS34PW2 };

/* A lag driven by the solution of a cubic: dx/dt = -x + w with
   0 = w + w^3 - sin(10t), x(0) = 0. At tight tolerances the bound of the
   Newton increment, 1e-3 * rtol * |w|, falls below the rounding of w */
static void cubicResidual(modelInstance* m)
{
    double w = m->algebraics[0];
    m->algebraicResiduals[0] = w + w * w * w - sin(10.0 * m->time);
}

static void cubicLagSystem(modelInstance* m)
{
    m->stateDerivatives[0] = -m->states[0] + m->algebraics[0];
}

static const modelVariable CUBIC_LAG_VARIABLES[] = {
    { .name = "x", .type = VAR_REAL, .role = VAR_STATE, .offset = 0, .size = sizeof(double), .start = 0.0 },
    { .name = "w", .type = VAR_REAL, .role = VAR_ALGEBRAIC, .offset = 0, .size = sizeof(double), .start = 0.0 },
};

#define CUBIC_LAG_FIELDS                                        \
    .variables            = CUBIC_LAG_VARIABLES,                \
    .numberOfVariables    = ARRAY_LEN(CUBIC_LAG_VARIABLES),     \
    .numberOfStates       = 1,                                  \
    .numberOfAlgebraics   = 1,                                  \
    .getStateDerivatives  = cubicLagSystem,                     \
    .getOutputs           = nothing,                            \
    .getAlgebraicResidual = cubicResidual,                      \
    .maxStepSize          = 1.0

static const modelDefinition CUBIC_LAG = { .name = "cubic_lag", CUBIC_LAG_FIELDS, .integrator = &DORMAND_PRINCE_5 };

/* For its time derivative, never stepped: by a difference in time, and with
   its own, the partial 0 (f does not read t) */
static const modelDefinition CUBIC_LAG_WITH_JACOBIAN = { .name = "cubic_lag_with_jacobian", CUBIC_LAG_FIELDS,
                                                         .integrator = &WITH_JACOBIAN };
static const modelDefinition CUBIC_LAG_WITH_OWN_TIME_DERIVATIVE = {
    .name              = "cubic_lag_with_own_time_derivative",
    CUBIC_LAG_FIELDS,
    .integrator        = &WITH_JACOBIAN,
    .getTimeDerivative = zeroTimeDerivative,
};

/* A ladder of eight diode nodes: the source u feeds v_1 through R, every
   node the next one through R, the last one the capacitor through R (v_C),
   and a diode connects every node to ground. dg/dw is tridiagonal; a new
   dg/dw by finite differences costs nw = 8 residuals */
#define LADDER_NODES 8

static void ladderResidual(modelInstance* m)
{
    double u = ((const Inputs*)m->inputs)->u;
    const double* v = m->algebraics;
    for (int i = 0; i < LADDER_NODES; i++) {
        double left = i == 0 ? u : v[i - 1];
        double right = i == LADDER_NODES - 1 ? m->states[0] : v[i + 1];
        m->algebraicResiduals[i] = (left - v[i]) / R - (v[i] - right) / R
                                   - SATURATION_CURRENT * (exp(v[i] / THERMAL_VOLTAGE) - 1.0);
    }
}

static void ladderSystem(modelInstance* m)
{
    m->stateDerivatives[0] = (m->algebraics[LADDER_NODES - 1] - m->states[0]) / (R * CAPACITANCE);
}

#define LADDER_NODE(k, label) \
    { .name = (label), .type = VAR_REAL, .role = VAR_ALGEBRAIC, .offset = (k) * sizeof(double), .size = sizeof(double) }

static const modelVariable LADDER_VARIABLES[] = {
    { INPUT(u), .start = 1.0 },
    { .name = "v_C", .type = VAR_REAL, .role = VAR_STATE, .offset = 0, .size = sizeof(double), .start = 0.0 },
    LADDER_NODE(0, "v_1"),
    LADDER_NODE(1, "v_2"),
    LADDER_NODE(2, "v_3"),
    LADDER_NODE(3, "v_4"),
    LADDER_NODE(4, "v_5"),
    LADDER_NODE(5, "v_6"),
    LADDER_NODE(6, "v_7"),
    LADDER_NODE(7, "v_8"),
};

static const modelDefinition LADDER = {
    .name                 = "ladder",
    .variables            = LADDER_VARIABLES,
    .numberOfVariables    = ARRAY_LEN(LADDER_VARIABLES),
    .sizeOfInputs         = sizeof(Inputs),
    .numberOfStates       = 1,
    .numberOfAlgebraics   = LADDER_NODES,
    .getStateDerivatives  = ladderSystem,
    .getOutputs           = nothing,
    .getAlgebraicResidual = ladderResidual,
    .integrator           = &RUNGE_KUTTA_4,
    .maxStepSize          = 0.1,
};

/***************************************************
 * Oracles
 ***************************************************/

static double linearNodeVoltage(double u, double vC)
{
    return (u / R + vC / R) / (3.0 / R);
}

/* The node voltage of the diode network, by bisection (g decreases in v_n) */
static double diodeNodeVoltage(double u, double vC)
{
    double low = -1.0, high = 1.0;
    for (int k = 0; k < 200; k++) {
        double middle = 0.5 * (low + high);
        double g = (u - middle) / R - (middle - vC) / R - SATURATION_CURRENT * (exp(middle / THERMAL_VOLTAGE) - 1.0);
        if (g > 0.0) {
            low = middle;
        } else {
            high = middle;
        }
    }
    return 0.5 * (low + high);
}

/* Iterations of Newton's method without damping (exact derivative, the
   stopping rule of evaluateAlgebraics() at rtol 1e-6) on the diode equation
   from vN, or 0 if it does not converge in 1000 */
static int undampedIterations(double u, double vC, double vN)
{
    for (int iteration = 1; iteration <= 1000; iteration++) {
        double e = exp(vN / THERMAL_VOLTAGE);
        double g = (u - vN) / R - (vN - vC) / R - SATURATION_CURRENT * (e - 1.0);
        double dg = -2.0 / R - SATURATION_CURRENT / THERMAL_VOLTAGE * e;
        double increment = -g / dg;
        vN += increment;
        if (!isfinite(vN)) {
            return 0;
        }
        if (fabs(increment) / (0.01 * 1e-6 + 1e-6 * fabs(vN)) <= 1e-3) {
            return iteration;
        }
    }
    return 0;
}

/* df/dv_C of the diode network along the algebraic equation */
static double diodeReducedJacobian(double vN)
{
    double gd = SATURATION_CURRENT / THERMAL_VOLTAGE * exp(vN / THERMAL_VOLTAGE);
    double dvNdvC = (1.0 / R) / (2.0 / R + gd);
    return (dvNdvC - 1.0) / (R * CAPACITANCE);
}

/***************************************************
 * Fixtures
 ***************************************************/

static modelInstance* model;

/* The bits of a double, to compare two values bit for bit */
static uint64_t bitsOf(double value)
{
    uint64_t bits;
    memcpy(&bits, &value, sizeof(bits));
    return bits;
}

static void setValues(modelInstance* m, double u, double vC, double vN)
{
    ((Inputs*)m->inputs)->u = u;
    m->states[0] = vC;
    m->algebraics[0] = vN;
}

void setUp(void)
{
    model = newModel(&NETWORK);
    residualCalls = 0;
    seenByDerivatives = seenByOutputs = seenByIndicators = seenByInitialize = seenByOwnDerivative = NAN;
}

void tearDown(void)
{
    freeModel(model);
}

/***************************************************
 * Newton's method
 ***************************************************/

void test_solve_findsTheNodeVoltage_fromAnyGuess(void)
{
    /* The finite-difference dg/dw is exact to about 1e-9 relative, the
       stopping bound is 1e-3 * (atol + rtol * |w|) = 3.4e-10 V: three
       iterations (measured), each with g and one finite difference */
    double guesses[] = { 0.0, 100.0, -5.0 };
    for (size_t k = 0; k < ARRAY_LEN(guesses); k++) {
        setValues(model, 1.0, 0.0, guesses[k]);
        residualCalls = 0;
        modelCounts before = model->statistics.total;

        TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(model));

        TEST_ASSERT_DOUBLE_WITHIN(1e-15, linearNodeVoltage(1.0, 0.0), model->algebraics[0]);
        TEST_ASSERT_EQUAL_INT(3 * 2, residualCalls);

        /* The core counts the same residuals, the three iterations, each with
           a new dg/dw (outside simulateTo() no LU is reused), and no damped
           trial: on a linear equation every full step reduces */
        TEST_ASSERT_EQUAL_UINT64((uint64_t)residualCalls, model->statistics.total.residuals - before.residuals);
        TEST_ASSERT_EQUAL_UINT64(3, model->statistics.total.algebraicIterations - before.algebraicIterations);
        TEST_ASSERT_EQUAL_UINT64(3, model->statistics.total.algebraicJacobians - before.algebraicJacobians);
        TEST_ASSERT_EQUAL_UINT64(0, model->statistics.total.dampedTrials - before.dampedTrials);
    }
}

void test_solve_takesOneStep_fromTheSolution(void)
{
    /* At least one Newton step, also from values that solve the equation
       (see evaluateAlgebraics()): one iteration, with g and one finite
       difference */
    double solution = linearNodeVoltage(1.0, 0.6);
    setValues(model, 1.0, 0.6, solution);

    TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(model));

    TEST_ASSERT_EQUAL_INT(2, residualCalls);
    TEST_ASSERT_DOUBLE_WITHIN(4.0 * 2.2e-16, solution, model->algebraics[0]);
}

void test_solve_movesWithAPerturbedState(void)
{
    /* Started at the solution for v_C, at v_C + 1e-8 the one step moves v_n
       by dv_n/dv_C * 1e-8 = 1e-8/3: a test of the residual before the step
       would have accepted the start (|g| ~ 3e-12 A) */
    setValues(model, 1.0, 0.6, linearNodeVoltage(1.0, 0.6));
    model->states[0] = 0.6 + 1e-8;

    TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(model));

    TEST_ASSERT_DOUBLE_WITHIN(1e-15, linearNodeVoltage(1.0, 0.6 + 1e-8), model->algebraics[0]);
}

void test_modelWithoutAlgebraicVariables_hasNothingToSolve(void)
{
    modelInstance* plain = newModel(&PLAIN);
    TEST_ASSERT_NULL(plain->algebraics);
    TEST_ASSERT_NULL(plain->algebraicScratch);

    plainCalls = 0;
    TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(plain));
    TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(plain));
    TEST_ASSERT_EQUAL_INT(1, plainCalls);
    TEST_ASSERT_EQUAL_DOUBLE(-1.0, plain->stateDerivatives[0]);

    freeModel(plain);
}

/***************************************************
 * Failures
 ***************************************************/

void test_solve_discardsASingularJacobian_andKeepsTheAlgebraicVariables(void)
{
    modelInstance* m = newModel(&SINGULAR);
    m->algebraics[0] = 0.75;

    TEST_ASSERT_EQUAL(SIM_DISCARD, evaluateAlgebraics(m));

    TEST_ASSERT_NOT_NULL(strstr(m->message, "singular"));
    TEST_ASSERT_NOT_NULL(strstr(m->message, "index 1"));
    TEST_ASSERT_EQUAL_DOUBLE(0.75, m->algebraics[0]);
    freeModel(m);
}

void test_solve_discardsAResidualThatIsNotFinite(void)
{
    setValues(model, NAN, 0.0, 0.2);

    TEST_ASSERT_EQUAL(SIM_DISCARD, evaluateAlgebraics(model));

    TEST_ASSERT_NOT_NULL(strstr(model->message, "Residual 0"));
    TEST_ASSERT_NOT_NULL(strstr(model->message, "not finite"));
    TEST_ASSERT_EQUAL_DOUBLE(0.2, model->algebraics[0]);
}

void test_solve_discardsAnIterationThatDoesNotConverge(void)
{
    /* Every full step is accepted: g at the start, then per iteration one
       finite difference and (but in the last) the trial of the next iterate */
    modelInstance* m = newModel(&SLOW);
    m->algebraics[0] = 1.0;
    residualCalls = 0;

    TEST_ASSERT_EQUAL(SIM_DISCARD, evaluateAlgebraics(m));

    TEST_ASSERT_NOT_NULL(strstr(m->message, "did not converge in 50 iterations"));
    TEST_ASSERT_EQUAL_INT(1 + 50 + 49, residualCalls);
    TEST_ASSERT_EQUAL_DOUBLE(1.0, m->algebraics[0]);
    freeModel(m);
}

void test_solve_discardsAnEquationWithoutSolution_whenNoStepReducesTheCorrection(void)
{
    modelInstance* m = newModel(&WITHOUT_ROOT);
    m->algebraics[0] = 0.5;

    TEST_ASSERT_EQUAL(SIM_DISCARD, evaluateAlgebraics(m));

    TEST_ASSERT_NOT_NULL(strstr(m->message, "found no step that reduces its correction"));
    TEST_ASSERT_EQUAL_DOUBLE(0.5, m->algebraics[0]);
    freeModel(m);
}

/***************************************************
 * Damping
 ***************************************************/

void test_dampedSolve_convergesWhereTheFullStepOvershoots(void)
{
    /* The diode network from a cold start and after input jumps: the full
       Newton step overshoots the forward voltage of the diode, where its
       current grows like exp(v_n/V_T). Without damping the iteration needs
       far more than 10 steps (measured in Python: 183 from 0 at 10 V, 32 for
       the jump 1 -> 5 V, 183 for 0.5 -> 10 V) */
    ((Params*)model->params)->diode = true;
    struct { double u; double start; int undampedAtLeast; bool overshoots; } cases[] = {
        { 10.0, 0.0, 11, true },
        { 5.0, diodeNodeVoltage(1.0, 0.0), 11, true },
        { 10.0, diodeNodeVoltage(0.5, 0.0), 11, true },
        { 0.5, diodeNodeVoltage(10.0, 0.0), 1, false },  /* downwards: the full steps converge */
    };

    for (size_t k = 0; k < ARRAY_LEN(cases); k++) {
        int undamped = undampedIterations(cases[k].u, 0.0, cases[k].start);
        TEST_ASSERT_TRUE(undamped == 0 || undamped >= cases[k].undampedAtLeast);

        setValues(model, cases[k].u, 0.0, cases[k].start);
        model->message[0] = '\0';
        residualCalls = 0;
        modelCounts before = model->statistics.total;
        TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(model));

        TEST_ASSERT_DOUBLE_WITHIN(1e-12, diodeNodeVoltage(cases[k].u, 0.0), model->algebraics[0]);
        TEST_ASSERT_EQUAL_STRING("", model->message);  /* rejected trials leave no message */

        /* The core counts the same residuals: the one at the start, per
           iteration one for the finite difference (one algebraic variable)
           and, but in the last, one for the full step, and every damped
           trial. Damped trials where the full step overshoots (measured: 14,
           3 and 5; and 1 downwards). Every iteration takes a new dg/dw */
        uint64_t residuals = model->statistics.total.residuals - before.residuals;
        uint64_t iterations = model->statistics.total.algebraicIterations - before.algebraicIterations;
        uint64_t dampedTrials = model->statistics.total.dampedTrials - before.dampedTrials;
        TEST_ASSERT_EQUAL_UINT64((uint64_t)residualCalls, residuals);
        TEST_ASSERT_EQUAL_UINT64(2 * iterations + dampedTrials, residuals);
        TEST_ASSERT_EQUAL_UINT64(iterations, model->statistics.total.algebraicJacobians - before.algebraicJacobians);
        if (cases[k].overshoots) {
            TEST_ASSERT_TRUE(dampedTrials > 0);
        }
    }
}

void test_solve_refusesAModelWithoutResidual(void)
{
    modelInstance* m = newModel(&WITHOUT_RESIDUAL);

    TEST_ASSERT_EQUAL(SIM_ERROR, evaluateAlgebraics(m));

    TEST_ASSERT_NOT_NULL(strstr(m->message, "no getAlgebraicResidual"));
    freeModel(m);
}

void test_solve_refusesAnInstanceWithoutItsMemory(void)
{
    modelInstance* m = newModel(&PLAIN);
    m->def = &NETWORK;  /* an instance of another definition */

    TEST_ASSERT_EQUAL(SIM_ERROR, evaluateAlgebraics(m));

    TEST_ASSERT_NOT_NULL(strstr(m->message, "no memory for the algebraic variables"));
    m->def = &PLAIN;
    freeModel(m);
}

void test_evaluateDerivatives_passesAFailedSolutionOn_withoutCallingF(void)
{
    setValues(model, NAN, 0.0, 0.2);

    TEST_ASSERT_EQUAL(SIM_DISCARD, evaluateDerivatives(model));
    TEST_ASSERT_TRUE(isnan(seenByDerivatives));
    TEST_ASSERT_EQUAL(SIM_DISCARD, evaluateOutputs(model));
    TEST_ASSERT_TRUE(isnan(seenByOutputs));
}

/***************************************************
 * Reuse of the LU of dg/dw
 ***************************************************/

/* The linear network at u = v_C = 0, solved at v_n = 0 with the reuse
   allowed (as within simulateTo()), keeps the LU of dg/dw = -3/R. With
   R3 = R/(3*ratio - 2) the slope becomes ratio * (-3/R): a step with the
   kept LU then leaves 1 - ratio times the error before it, a contraction
   theta = |1 - ratio| in every step (to rounding). The bound of the
   iteration near v_n = 0 is 1e-3 * 0.01 * rtol * nominal = 1e-11 V */
static void keepTheLUOfTheLinearNetwork_thenScaleItsSlope(modelInstance* m, double ratio)
{
    ((Params*)m->params)->R3 = R;
    setAlgebraicJacobianReuse(m, true);
    setValues(m, 0.0, 0.0, 0.0);
    TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(m));
    ((Params*)m->params)->R3 = R / (3.0 * ratio - 2.0);
}

void test_simplifiedIteration_stopsWhenTheEstimatedErrorIsBelowTheBound(void)
{
    /* theta = 0.4: from the error e0 the steps are 0.6 * 0.4^(k-1) * e0, and
       the estimate theta/(1 - theta) * |dw_k| = 0.4^k * e0 is the error
       left. From e0 = 8e-10 V it is 2.0e-11 V after step 4 and 8.2e-12 V
       after step 5, where the step itself (1.2e-11 V) is still above the
       bound. From e0 = 1e-12 V the first step already leaves less than the
       bound, but nothing has measured the contraction then: two steps. One
       residual at the start and one per step that does not converge; no
       new dg/dw */
    struct { double start; uint64_t steps; } cases[] = { { 8e-10, 5 }, { 1e-12, 2 } };

    for (size_t k = 0; k < ARRAY_LEN(cases); k++) {
        keepTheLUOfTheLinearNetwork_thenScaleItsSlope(model, 0.6);
        setValues(model, 0.0, 0.0, cases[k].start);
        modelCounts before = model->statistics.total;

        TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(model));

        const modelCounts* after = &model->statistics.total;
        TEST_ASSERT_EQUAL_UINT64(cases[k].steps, after->algebraicIterations - before.algebraicIterations);
        TEST_ASSERT_EQUAL_UINT64(cases[k].steps, after->residuals - before.residuals);
        TEST_ASSERT_EQUAL_UINT64(0, after->algebraicJacobians - before.algebraicJacobians);
        double left = pow(0.4, (double)cases[k].steps) * cases[k].start;
        TEST_ASSERT_DOUBLE_WITHIN(1e-9 * left, left, model->algebraics[0]);
    }
}

void test_simplifiedIteration_keepsTheLU_onlyAfterAFastContraction(void)
{
    /* theta = 0.05 converges in two steps (estimate 0.05^2 * 8e-10 V =
       2e-12 V) and keeps the LU: the next solution reuses it again.
       theta = 0.4 converges too, in five steps (see above), but keeps
       none: the next solution takes a new dg/dw */
    struct { double ratio; uint64_t steps; uint64_t nextJacobians; } cases[] = { { 0.95, 2, 0 }, { 0.6, 5, 1 } };

    for (size_t k = 0; k < ARRAY_LEN(cases); k++) {
        keepTheLUOfTheLinearNetwork_thenScaleItsSlope(model, cases[k].ratio);
        setValues(model, 0.0, 0.0, 8e-10);
        modelCounts before = model->statistics.total;
        TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(model));
        const modelCounts* after = &model->statistics.total;
        TEST_ASSERT_EQUAL_UINT64(cases[k].steps, after->algebraicIterations - before.algebraicIterations);
        TEST_ASSERT_EQUAL_UINT64(0, after->algebraicJacobians - before.algebraicJacobians);

        before = model->statistics.total;
        TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(model));
        TEST_ASSERT_EQUAL_UINT64(cases[k].nextJacobians, after->algebraicJacobians - before.algebraicJacobians);
    }
}

void test_simplifiedIteration_thatDoesNotConverge_solvesAnewFromItsStart(void)
{
    /* theta = 0.6 exceeds 1/2: given up after the second step. theta = 0.4
       from e0 = 1e-6 V would need 13 steps (0.4^13 * 1e-6 V = 6.7e-12 V):
       given up after 10. Either way the call starts again from its start
       with a new dg/dw in every iteration: two iterations, the second
       exact on the linear network, after one residual at the start and
       one per step that was given up without converging (but the last of
       theta = 0.6) */
    struct { double ratio; double start; uint64_t simplifiedSteps; uint64_t residuals; } cases[] = {
        { 0.4, 8e-10, 2, 1 + 1 + 3 },
        { 0.6, 1e-6, 10, 1 + 10 + 3 },
    };

    for (size_t k = 0; k < ARRAY_LEN(cases); k++) {
        keepTheLUOfTheLinearNetwork_thenScaleItsSlope(model, cases[k].ratio);
        setValues(model, 0.0, 0.0, cases[k].start);
        model->message[0] = '\0';
        modelCounts before = model->statistics.total;

        TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(model));

        const modelCounts* after = &model->statistics.total;
        TEST_ASSERT_EQUAL_UINT64(cases[k].simplifiedSteps + 2, after->algebraicIterations - before.algebraicIterations);
        TEST_ASSERT_EQUAL_UINT64(2, after->algebraicJacobians - before.algebraicJacobians);
        TEST_ASSERT_EQUAL_UINT64(cases[k].residuals, after->residuals - before.residuals);
        TEST_ASSERT_DOUBLE_WITHIN(1e-20, 0.0, model->algebraics[0]);
        TEST_ASSERT_EQUAL_STRING("", model->message);  /* a step given up leaves no message */
    }
}

void test_fallback_solvesAsWithoutReuse_bitForBit(void)
{
    /* The LU kept at v_n = 0.2 V (u = 0.4 V), where the diode does not
       conduct; then the source steps to 5 V. The first step with that LU
       throws v_n to 2.5 V, far beyond the forward voltage, and the second
       is larger still (theta > 1/2). The call starts again from 0.2 V with
       a new dg/dw: the node voltage of the same call without the reuse,
       bit for bit, at the two steps and the one residual given up more */
    double nodeVoltage[2];
    modelCounts cost[2];

    for (int reuse = 0; reuse < 2; reuse++) {
        modelInstance* m = newModel(&NETWORK);
        TEST_ASSERT_NOT_NULL(m);
        ((Params*)m->params)->diode = true;
        setAlgebraicJacobianReuse(m, true);
        setValues(m, 0.4, 0.0, 0.0);
        TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(m));
        if (!reuse) {
            setAlgebraicJacobianReuse(m, false);
        }

        ((Inputs*)m->inputs)->u = 5.0;
        modelCounts before = m->statistics.total;
        TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(m));
        TEST_ASSERT_EQUAL_STRING("", m->message);

        nodeVoltage[reuse] = m->algebraics[0];
        cost[reuse].residuals = m->statistics.total.residuals - before.residuals;
        cost[reuse].algebraicIterations = m->statistics.total.algebraicIterations - before.algebraicIterations;
        cost[reuse].algebraicJacobians = m->statistics.total.algebraicJacobians - before.algebraicJacobians;
        cost[reuse].dampedTrials = m->statistics.total.dampedTrials - before.dampedTrials;
        freeModel(m);
    }

    TEST_ASSERT_DOUBLE_WITHIN(1e-12, diodeNodeVoltage(5.0, 0.0), nodeVoltage[1]);
    TEST_ASSERT_EQUAL_UINT64(bitsOf(nodeVoltage[0]), bitsOf(nodeVoltage[1]));
    TEST_ASSERT_EQUAL_UINT64(cost[0].algebraicIterations + 2, cost[1].algebraicIterations);
    TEST_ASSERT_EQUAL_UINT64(cost[0].residuals + 1, cost[1].residuals);
    TEST_ASSERT_EQUAL_UINT64(cost[0].algebraicJacobians, cost[1].algebraicJacobians);
    TEST_ASSERT_EQUAL_UINT64(cost[0].dampedTrials, cost[1].dampedTrials);
}

void test_failedSolution_keepsNoLU(void)
{
    /* A failure may leave dg/dw half computed (a difference or a
       decomposition that failed), and the LU of its last iterate belongs to
       no solution: whatever failed, the next solution takes a new dg/dw.
       Here the residual at the start is not finite, before the matrix is
       touched. The solution after it, from 8e-10 V, takes two iterations
       with a new dg/dw each; with the LU kept it would take none */
    keepTheLUOfTheLinearNetwork_thenScaleItsSlope(model, 1.0);
    setValues(model, NAN, 0.0, 0.2);
    TEST_ASSERT_EQUAL(SIM_DISCARD, evaluateAlgebraics(model));

    setValues(model, 0.0, 0.0, 8e-10);
    modelCounts before = model->statistics.total;
    TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(model));

    const modelCounts* after = &model->statistics.total;
    TEST_ASSERT_EQUAL_UINT64(2, after->algebraicIterations - before.algebraicIterations);
    TEST_ASSERT_EQUAL_UINT64(2, after->algebraicJacobians - before.algebraicJacobians);
}

void test_derivative_leavesItsLUOfDgDw_toTheNextSolution(void)
{
    /* Within simulateTo() the Jacobian and the time derivative keep the LU
       of their dg/dw at the solution, which the solutions of the stages
       after them (as in ROS34PW2) start from. The diode network solved at
       u = 1 V, v_C = 0.3 V without the reuse; the reuse allowed (nothing
       kept), the derivative, then v_C moved by 1 mV: the solution takes
       no new dg/dw and solves the equation to within the bound of the
       iteration, 1e-3 * (atol + rtol * |v_n|). Measured: two iterations
       and two residuals, 0.37 of the bound; with a new dg/dw in every
       iteration three iterations and six residuals */
    simStatus (*const derivatives[])(modelInstance*) = { evaluateJacobianWithCurrentDerivatives,
                                                        evaluateTimeDerivativeWithCurrentDerivatives };

    for (size_t k = 0; k < ARRAY_LEN(derivatives); k++) {
        modelInstance* m = newModel(&NETWORK);
        TEST_ASSERT_NOT_NULL(m);
        ((Params*)m->params)->diode = true;
        setValues(m, 1.0, 0.3, 0.0);
        TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(m));
        setAlgebraicJacobianReuse(m, true);
        TEST_ASSERT_EQUAL(SIM_OK, derivatives[k](m));

        m->states[0] = 0.301;
        modelCounts before = m->statistics.total;
        TEST_ASSERT_EQUAL(SIM_OK, evaluateAlgebraics(m));

        TEST_ASSERT_EQUAL_UINT64(0, m->statistics.total.algebraicJacobians - before.algebraicJacobians);
        double nodeVoltage = m->algebraics[0];
        double bound = 1e-3 * (0.01 * m->relTol + m->relTol * fabs(nodeVoltage));  /* nominal 1 V */
        TEST_ASSERT_DOUBLE_WITHIN(bound, diodeNodeVoltage(1.0, 0.301), nodeVoltage);
        freeModel(m);
    }
}

/***************************************************
 * The entry points solve first
 ***************************************************/

void test_evaluateDerivatives_seesTheSolvedAlgebraicVariables(void)
{
    double expected = linearNodeVoltage(1.0, 0.6);
    setValues(model, 1.0, 0.6, 0.0);

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(model));

    TEST_ASSERT_DOUBLE_WITHIN(1e-15, expected, seenByDerivatives);
    TEST_ASSERT_DOUBLE_WITHIN(1e-12, (expected - 0.6) / (R * CAPACITANCE), model->stateDerivatives[0]);
}

void test_evaluateOutputs_seesTheSolvedAlgebraicVariables(void)
{
    setValues(model, 3.0, 0.6, 0.0);

    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputs(model));

    TEST_ASSERT_DOUBLE_WITHIN(1e-15, linearNodeVoltage(3.0, 0.6), seenByOutputs);
    TEST_ASSERT_EQUAL_DOUBLE(seenByOutputs, ((Outputs*)model->outputs)->node);
}

void test_evaluateEventIndicators_seesTheSolvedAlgebraicVariables(void)
{
    modelInstance* m = newModel(&NETWORK_WITH_INDICATOR);
    setValues(m, -2.0, 0.6, 0.0);

    TEST_ASSERT_EQUAL(SIM_OK, evaluateEventIndicators(m));

    TEST_ASSERT_DOUBLE_WITHIN(1e-15, linearNodeVoltage(-2.0, 0.6), seenByIndicators);
    freeModel(m);
}

/***************************************************
 * Derivatives at fixed algebraic variables
 ***************************************************/

void test_finiteDifferences_throughTheDiodeEquation_matchTheReducedJacobian(void)
{
    ((Params*)model->params)->diode = true;
    double inputs[] = { 1.0, 5.0 };
    double capacitorVoltages[] = { 0.0, 0.3, 0.5 };

    for (size_t i = 0; i < ARRAY_LEN(inputs); i++) {
        for (size_t j = 0; j < ARRAY_LEN(capacitorVoltages); j++) {
            double u = inputs[i];
            double vC = capacitorVoltages[j];
            double vN = diodeNodeVoltage(u, vC);
            setValues(model, u, vC, vN);  /* a warm start, as in a simulation */

            TEST_ASSERT_EQUAL(SIM_OK, evaluateJacobian(model));

            double expected = diodeReducedJacobian(vN);
            TEST_ASSERT_DOUBLE_WITHIN(JACOBIAN_TOLERANCE * fabs(expected), expected, model->jacobian[0]);
        }
    }
}

void test_ownPartialJacobian_getsThePartThroughTheDiodeEquationAdded(void)
{
    /* The model's df/dv_C at fixed v_n, -1/(R2*C), plus the part through
       v_n that the core adds: the reduced Jacobian of the finite
       differences */
    modelInstance* m = newModel(&NETWORK_WITH_OWN_JACOBIAN);
    TEST_ASSERT_NOT_NULL(m);
    ((Params*)m->params)->diode = true;
    double inputs[] = { 1.0, 5.0 };
    double capacitorVoltages[] = { 0.0, 0.3, 0.5 };

    for (size_t i = 0; i < ARRAY_LEN(inputs); i++) {
        for (size_t j = 0; j < ARRAY_LEN(capacitorVoltages); j++) {
            double u = inputs[i];
            double vC = capacitorVoltages[j];
            double vN = diodeNodeVoltage(u, vC);
            setValues(m, u, vC, vN);

            TEST_ASSERT_EQUAL(SIM_OK, evaluateJacobian(m));

            double expected = diodeReducedJacobian(vN);
            TEST_ASSERT_DOUBLE_WITHIN(JACOBIAN_TOLERANCE * fabs(expected), expected, m->jacobian[0]);
        }
    }
    freeModel(m);
}

void test_jacobian_solvesNothing_andMovesTheAlgebraicVariablesLinearly(void)
{
    /* With f at the solution: g and dg/dw at the unperturbed point (g at
       both sides of the central difference), then per state one g for the
       linear response of v_n and one f, with the model's own partial or
       without it. No Newton iteration */
    const modelDefinition* definitions[] = { &NETWORK, &NETWORK_WITH_OWN_JACOBIAN };

    for (size_t k = 0; k < ARRAY_LEN(definitions); k++) {
        modelInstance* m = newModel(definitions[k]);
        TEST_ASSERT_NOT_NULL(m);
        ((Params*)m->params)->diode = true;
        setValues(m, 5.0, 0.3, diodeNodeVoltage(5.0, 0.3));
        TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(m));
        modelCounts before = m->statistics.total;

        TEST_ASSERT_EQUAL(SIM_OK, evaluateJacobianWithCurrentDerivatives(m));

        const modelCounts* after = &m->statistics.total;
        TEST_ASSERT_EQUAL_UINT64_MESSAGE(1 + 2 + 1, after->residuals - before.residuals, definitions[k]->name);
        TEST_ASSERT_EQUAL_UINT64_MESSAGE(1, after->derivatives - before.derivatives, definitions[k]->name);
        TEST_ASSERT_EQUAL_UINT64_MESSAGE(0, after->algebraicIterations - before.algebraicIterations,
                                         definitions[k]->name);
        TEST_ASSERT_EQUAL_UINT64_MESSAGE(1, after->algebraicJacobians - before.algebraicJacobians,
                                         definitions[k]->name);
        freeModel(m);
    }
}

void test_timeDerivative_solvesNothing_andMovesTheAlgebraicVariablesLinearly(void)
{
    /* g and dg/dw at the unperturbed point (g at both sides of the central
       difference), then one g and one f at t + delta, or at t with the
       model's own partial. No Newton iteration */
    const modelDefinition* definitions[] = { &NETWORK, &NETWORK_WITH_OWN_JACOBIAN };

    for (size_t k = 0; k < ARRAY_LEN(definitions); k++) {
        modelInstance* m = newModel(definitions[k]);
        TEST_ASSERT_NOT_NULL(m);
        ((Params*)m->params)->diode = true;
        setValues(m, 5.0, 0.3, diodeNodeVoltage(5.0, 0.3));
        TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(m));
        modelCounts before = m->statistics.total;

        TEST_ASSERT_EQUAL(SIM_OK, evaluateTimeDerivativeWithCurrentDerivatives(m));

        const modelCounts* after = &m->statistics.total;
        TEST_ASSERT_EQUAL_UINT64_MESSAGE(1 + 2 + 1, after->residuals - before.residuals, definitions[k]->name);
        TEST_ASSERT_EQUAL_UINT64_MESSAGE(1, after->derivatives - before.derivatives, definitions[k]->name);
        TEST_ASSERT_EQUAL_UINT64_MESSAGE(0, after->algebraicIterations - before.algebraicIterations,
                                         definitions[k]->name);
        TEST_ASSERT_EQUAL_UINT64_MESSAGE(1, after->algebraicJacobians - before.algebraicJacobians,
                                         definitions[k]->name);
        freeModel(m);
    }
}

void test_derivatives_leaveTheModelData(void)
{
    /* The Jacobian and the time derivative, by finite differences and from
       the model's own partials, leave every byte of the model data where f
       at the solution left it */
    const modelDefinition* definitions[] = { &NETWORK, &NETWORK_WITH_OWN_JACOBIAN };

    for (size_t k = 0; k < ARRAY_LEN(definitions); k++) {
        modelInstance* m = newModel(definitions[k]);
        TEST_ASSERT_NOT_NULL(m);
        size_t size = modelDataSize(definitions[k]);
        void* before = malloc(size);
        void* after = malloc(size);
        TEST_ASSERT_NOT_NULL(before);
        TEST_ASSERT_NOT_NULL(after);
        ((Params*)m->params)->diode = true;
        setValues(m, 5.0, 0.3, diodeNodeVoltage(5.0, 0.3) + 1e-6);
        m->time = 1.0;
        TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(m));
        saveModelData(m, before);

        TEST_ASSERT_EQUAL(SIM_OK, evaluateJacobianWithCurrentDerivatives(m));
        saveModelData(m, after);
        TEST_ASSERT_EQUAL_MEMORY_MESSAGE(before, after, size, definitions[k]->name);

        TEST_ASSERT_EQUAL(SIM_OK, evaluateTimeDerivativeWithCurrentDerivatives(m));
        saveModelData(m, after);
        TEST_ASSERT_EQUAL_MEMORY_MESSAGE(before, after, size, definitions[k]->name);

        free(before);
        free(after);
        freeModel(m);
    }
}

void test_jacobian_dependsOnlyOnTheModelData_notOnWhatWasSolvedBefore(void)
{
    /* Every derivative takes dg/dw at its own unperturbed point. The LU of
       the last solution is work memory, which a snapshot does not restore:
       after another point was solved and the snapshot restored, the
       Jacobian at the current derivatives has the same bits, by finite
       differences and with the model's own partial */
    const modelDefinition* definitions[] = { &NETWORK, &NETWORK_WITH_OWN_JACOBIAN };

    for (size_t k = 0; k < ARRAY_LEN(definitions); k++) {
        modelInstance* m = newModel(definitions[k]);
        TEST_ASSERT_NOT_NULL(m);
        void* snapshot = malloc(modelDataSize(definitions[k]));
        TEST_ASSERT_NOT_NULL(snapshot);
        ((Params*)m->params)->diode = true;
        setValues(m, 5.0, 0.3, diodeNodeVoltage(5.0, 0.3));
        TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(m));
        saveModelData(m, snapshot);
        TEST_ASSERT_EQUAL(SIM_OK, evaluateJacobianWithCurrentDerivatives(m));
        double first = m->jacobian[0];

        setValues(m, 1.0, 0.0, diodeNodeVoltage(1.0, 0.0));
        TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(m));
        restoreModelData(m, snapshot);
        TEST_ASSERT_EQUAL(SIM_OK, evaluateJacobianWithCurrentDerivatives(m));

        TEST_ASSERT_EQUAL_UINT64_MESSAGE(bitsOf(first), bitsOf(m->jacobian[0]), definitions[k]->name);
        free(snapshot);
        freeModel(m);
    }
}

void test_finiteDifferences_leaveTheAlgebraicVariablesOfTheUnperturbedPoint(void)
{
    /* evaluateJacobian() and evaluateTimeDerivative() leave the algebraic
       variables bit for bit where a plain evaluation from the same start
       leaves them */
    ((Params*)model->params)->diode = true;
    double start = diodeNodeVoltage(5.0, 0.3) + 1e-6;

    setValues(model, 5.0, 0.3, start);
    TEST_ASSERT_EQUAL(SIM_OK, evaluateDerivatives(model));
    double plain = model->algebraics[0];

    setValues(model, 5.0, 0.3, start);
    TEST_ASSERT_EQUAL(SIM_OK, evaluateJacobian(model));
    TEST_ASSERT_EQUAL_UINT64(bitsOf(plain), bitsOf(model->algebraics[0]));

    setValues(model, 5.0, 0.3, start);
    model->time = 1.0;
    TEST_ASSERT_EQUAL(SIM_OK, evaluateTimeDerivative(model));
    TEST_ASSERT_EQUAL_UINT64(bitsOf(plain), bitsOf(model->algebraics[0]));
    TEST_ASSERT_EQUAL_DOUBLE(1.0, model->time);
}

/* Index of a variable of the network in its variable table */
static unsigned int networkIndex(const char* name)
{
    /* No code after the failure: Unity's fail does not return, so MSVC would
       report a return behind it as unreachable (C4702) */
    unsigned int k = 0;
    while (k < ARRAY_LEN(NETWORK_VARIABLES) && strcmp(NETWORK_VARIABLES[k].name, name) != 0) {
        k++;
    }
    if (k == ARRAY_LEN(NETWORK_VARIABLES)) {
        TEST_FAIL_MESSAGE(name);
    }
    return k;
}

/* d(node)/du after the initialization, seed 1 */
static double nodeDerivative(void)
{
    unsigned int unknown = networkIndex("node");
    unsigned int known = networkIndex("u");
    double seed = 1.0;
    double result = NAN;

    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(model, false, &unknown, 1, &known, 1, &seed, &result));
    return result;
}

void test_directionalDerivative_ofTheLinearNetwork_isTheVoltageDivider(void)
{
    /* d(v_n)/du = (1/R1)/(1/R1 + 1/R2 + 1/R3) = 1/3, at any v_C */
    double capacitorVoltages[] = { 0.0, 0.5 };

    for (size_t j = 0; j < ARRAY_LEN(capacitorVoltages); j++) {
        double vC = capacitorVoltages[j];
        setValues(model, 1.0, vC, linearNodeVoltage(1.0, vC));

        TEST_ASSERT_DOUBLE_WITHIN(DIVIDER_TOLERANCE, 1.0 / 3.0, nodeDerivative());
    }
}

void test_directionalDerivative_throughTheDiodeEquation_matchesTheReducedDerivative(void)
{
    /* d(v_n)/du = (1/R1)/(1/R1 + 1/R2 + g_d), g_d = I_s/V_T*exp(v_n/V_T) */
    ((Params*)model->params)->diode = true;
    double inputs[] = { 1.0, 5.0 };
    double capacitorVoltages[] = { 0.0, 0.3, 0.5 };

    for (size_t i = 0; i < ARRAY_LEN(inputs); i++) {
        for (size_t j = 0; j < ARRAY_LEN(capacitorVoltages); j++) {
            double u = inputs[i];
            double vC = capacitorVoltages[j];
            double vN = diodeNodeVoltage(u, vC);
            setValues(model, u, vC, vN);

            double gd = SATURATION_CURRENT / THERMAL_VOLTAGE * exp(vN / THERMAL_VOLTAGE);
            double expected = (1.0 / R) / (2.0 / R + gd);
            TEST_ASSERT_DOUBLE_WITHIN(DIODE_DERIVATIVE_TOLERANCE * expected, expected, nodeDerivative());
        }
    }
}

void test_directionalDerivative_whereTheDiodeBeginsToConduct_hasNoTruncationErrorOfDgDw(void)
{
    /* The linear response of v_n divides by dg/dw, whose error no Newton
       iteration absorbs: d(v_n)/du is accurate to the rounding of v_n only
       with dg/dw by central differences */
    ((Params*)model->params)->diode = true;
    double capacitorVoltages[] = { 0.0, 0.2 };

    for (size_t j = 0; j < ARRAY_LEN(capacitorVoltages); j++) {
        double vC = capacitorVoltages[j];
        double vN = diodeNodeVoltage(1.0, vC);
        setValues(model, 1.0, vC, vN);

        double gd = SATURATION_CURRENT / THERMAL_VOLTAGE * exp(vN / THERMAL_VOLTAGE);
        double expected = (1.0 / R) / (2.0 / R + gd);
        TEST_ASSERT_DOUBLE_WITHIN(CONDUCTION_ONSET_TOLERANCE * expected, expected, nodeDerivative());
    }
}

void test_directionalDerivative_solvesOnlyTheUnperturbedPoint(void)
{
    /* The solution at the unperturbed point costs what evaluateOutputs()
       costs from the same values. Then g and dg/dw there (g at both sides of
       the central difference) and one g for the column of u: no further
       Newton iteration, and one dg/dw more than the solution */
    ((Params*)model->params)->diode = true;
    setValues(model, 5.0, 0.3, diodeNodeVoltage(5.0, 0.3) + 1e-6);
    modelCounts start = model->statistics.total;
    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputs(model));
    uint64_t solutionResiduals = model->statistics.total.residuals - start.residuals;
    uint64_t solutionIterations = model->statistics.total.algebraicIterations - start.algebraicIterations;
    uint64_t solutionJacobians = model->statistics.total.algebraicJacobians - start.algebraicJacobians;

    setValues(model, 5.0, 0.3, diodeNodeVoltage(5.0, 0.3) + 1e-6);
    start = model->statistics.total;
    nodeDerivative();

    TEST_ASSERT_EQUAL_UINT64(solutionResiduals + 1 + 2 + 1, model->statistics.total.residuals - start.residuals);
    TEST_ASSERT_EQUAL_UINT64(solutionIterations,
                             model->statistics.total.algebraicIterations - start.algebraicIterations);
    TEST_ASSERT_EQUAL_UINT64(solutionJacobians + 1,
                             model->statistics.total.algebraicJacobians - start.algebraicJacobians);
}

void test_directionalDerivative_leavesTheModelData_andRepeatsBitForBit(void)
{
    /* the unperturbed point starts its solution from the algebraic
       variables the call found, the column moves them linearly from that
       solution, and the call leaves them as they were: a second call gives
       the same bits */
    ((Params*)model->params)->diode = true;
    setValues(model, 5.0, 0.3, diodeNodeVoltage(5.0, 0.3) + 1e-6);  /* not quite solved */
    size_t size = modelDataSize(&NETWORK);
    void* before = malloc(size);
    void* after = malloc(size);
    TEST_ASSERT_NOT_NULL(before);
    TEST_ASSERT_NOT_NULL(after);
    saveModelData(model, before);

    double first = nodeDerivative();
    saveModelData(model, after);
    double second = nodeDerivative();

    TEST_ASSERT_EQUAL_MEMORY(before, after, size);
    TEST_ASSERT_EQUAL_UINT64(bitsOf(first), bitsOf(second));
    free(before);
    free(after);
}

/* d(node)/du of an instance, with the seed 2 */
static simStatus nodeDerivativeOf(modelInstance* m, double* result)
{
    unsigned int unknown = networkIndex("node");
    unsigned int known = networkIndex("u");
    double seed = 2.0;

    return evaluateDirectionalDerivative(m, false, &unknown, 1, &known, 1, &seed, result);
}

void test_ownDirectionalDerivative_readsTheSolutionAtTheCurrentValues_andSetsItBack(void)
{
    /* v_n was solved for another input: the call solves it for the current
       one before the model's own derivative reads it. The model's partial
       is 0, the part through v_n is the voltage divider, 1/3 times the seed
       2 */
    modelInstance* m = newModel(&NETWORK_WITH_OWN_DERIVATIVE);
    TEST_ASSERT_NOT_NULL(m);
    double stale = linearNodeVoltage(1.0, 0.6);
    setValues(m, 3.0, 0.6, stale);
    double result = NAN;

    TEST_ASSERT_EQUAL(SIM_OK, nodeDerivativeOf(m, &result));

    TEST_ASSERT_DOUBLE_WITHIN(1e-15, linearNodeVoltage(3.0, 0.6), seenByOwnDerivative);
    TEST_ASSERT_DOUBLE_WITHIN(2.0 * DIVIDER_TOLERANCE, 2.0 / 3.0, result);
    TEST_ASSERT_EQUAL_UINT64(bitsOf(stale), bitsOf(m->algebraics[0]));
    freeModel(m);
}

/* d(node)/du and d(current)/du of the network with two outputs, seed 1 */
static void currentDerivatives(modelInstance* m, double results[2])
{
    unsigned int unknowns[] = { 6, 7 };  /* node, current in CURRENT_VARIABLES */
    unsigned int known = 5;              /* u */
    double seed = 1.0;

    TEST_ASSERT_EQUAL_STRING("u", CURRENT_VARIABLES[known].name);
    TEST_ASSERT_EQUAL(SIM_OK, evaluateDirectionalDerivative(m, false, unknowns, 2, &known, 1, &seed, results));
}

void test_ownDirectionalDerivative_getsThePartThroughTheAlgebraicVariablesAdded(void)
{
    /* d(current)/du = (1 - d(v_n)/du)/R1 = (1 - 1/3)/R1: the model's
       partial 1/R1 and the part through v_n, -(1/3)/R1, which the core adds.
       The node declares no dependency on u, so it gets exactly 0, from the
       model and from the part through v_n, which would be 1/3. The finite
       differences agree on both */
    const modelDefinition* definitions[] = { &CURRENT, &CURRENT_WITH_OWN_DERIVATIVE };

    for (size_t k = 0; k < ARRAY_LEN(definitions); k++) {
        modelInstance* m = newModel(definitions[k]);
        TEST_ASSERT_NOT_NULL(m);
        setValues(m, 3.0, 0.6, 0.0);
        double results[2] = { NAN, NAN };

        currentDerivatives(m, results);

        TEST_ASSERT_EQUAL_UINT64_MESSAGE(bitsOf(0.0), bitsOf(results[0]), definitions[k]->name);
        TEST_ASSERT_DOUBLE_WITHIN_MESSAGE(DIVIDER_TOLERANCE / R, (2.0 / 3.0) / R, results[1], definitions[k]->name);
        freeModel(m);
    }
}

void test_ownDirectionalDerivative_passesAFailedSolutionOn_withoutBeingCalled(void)
{
    modelInstance* m = newModel(&NETWORK_WITH_OWN_DERIVATIVE);
    TEST_ASSERT_NOT_NULL(m);
    setValues(m, NAN, 0.0, 0.2);
    double result = NAN;

    TEST_ASSERT_EQUAL(SIM_DISCARD, nodeDerivativeOf(m, &result));

    TEST_ASSERT_TRUE(isnan(seenByOwnDerivative));
    TEST_ASSERT_EQUAL_UINT64(bitsOf(0.2), bitsOf(m->algebraics[0]));
    freeModel(m);
}

/* d(node)/dt at the current values */
static double nodeTimeDerivative(void)
{
    unsigned int output = networkIndex("node");
    double result = NAN;

    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputDerivatives(model, &output, 1, &result));
    return result;
}

void test_outputDerivative_followsTheCapacitor_alongTheAlgebraicEquation(void)
{
    /* d(v_n)/dt = d(v_n)/d(v_C) * dv_C/dt, with dv_C/dt = (v_n - v_C)/(R2*C)
       and d(v_n)/d(v_C) = (1/R2)/(1/R1 + 1/R2 + g3): 1/3 for the linear
       network, g3 = g_d for the diode. v_n starts not quite solved, and the
       call sets it back */
    double inputs[] = { 1.0, 5.0 };
    double capacitorVoltages[] = { 0.0, 0.3, 0.6 };

    for (int diode = 0; diode <= 1; diode++) {
        ((Params*)model->params)->diode = (diode == 1);
        for (size_t i = 0; i < ARRAY_LEN(inputs); i++) {
            for (size_t j = 0; j < ARRAY_LEN(capacitorVoltages); j++) {
                double u = inputs[i];
                double vC = capacitorVoltages[j];
                double vN = diode ? diodeNodeVoltage(u, vC) : linearNodeVoltage(u, vC);
                double g3 = diode ? SATURATION_CURRENT / THERMAL_VOLTAGE * exp(vN / THERMAL_VOLTAGE) : 1.0 / R;
                double expected = (1.0 / R) / (2.0 / R + g3) * (vN - vC) / (R * CAPACITANCE);
                double guess = vN + 1e-6;
                setValues(model, u, vC, guess);

                TEST_ASSERT_DOUBLE_WITHIN(NODE_TIME_DERIVATIVE_TOLERANCE * fmax(fabs(expected), 0.1), expected,
                                          nodeTimeDerivative());
                TEST_ASSERT_EQUAL_UINT64(bitsOf(guess), bitsOf(model->algebraics[0]));
            }
        }
    }
}

void test_finiteDifferenceInTime_ofATimeIndependentNetwork_isExactlyZero(void)
{
    /* g does not read t, so the residuals at t + delta are those at t bit
       for bit, v_n does not move, and f is the one at t: exactly 0, also at
       t = 0 */
    double times[] = { 0.0, 1.0 };

    for (size_t k = 0; k < ARRAY_LEN(times); k++) {
        setValues(model, 1.0, 0.0, 0.0);
        model->time = times[k];

        TEST_ASSERT_EQUAL(SIM_OK, evaluateTimeDerivative(model));
        TEST_ASSERT_TRUE(model->timeDerivative[0] == 0.0);
    }
}

/* d(cubic lag)/dt = 1 * dw/dt = 10*cos(10t)/(1 + 3w^2), from
   w + w^3 = sin(10t) */
void test_timeDerivative_throughTheCubic_byDifferenceAndFromTheOwnPartial(void)
{
    const modelDefinition* definitions[] = { &CUBIC_LAG_WITH_JACOBIAN, &CUBIC_LAG_WITH_OWN_TIME_DERIVATIVE };
    double times[] = { 0.05, 0.3, 1.0 };

    for (size_t k = 0; k < ARRAY_LEN(definitions); k++) {
        modelInstance* m = newModel(definitions[k]);
        TEST_ASSERT_NOT_NULL(m);
        for (size_t i = 0; i < ARRAY_LEN(times); i++) {
            m->time = times[i];
            m->states[0] = 0.2;
            m->algebraics[0] = 0.0;

            TEST_ASSERT_EQUAL(SIM_OK, evaluateTimeDerivative(m));

            double w = m->algebraics[0];
            double expected = 10.0 * cos(10.0 * times[i]) / (1.0 + 3.0 * w * w);
            TEST_ASSERT_DOUBLE_WITHIN_MESSAGE(CUBIC_TIME_DERIVATIVE_TOLERANCE * fmax(fabs(expected), 1.0), expected,
                                              m->timeDerivative[0], definitions[k]->name);
        }
        freeModel(m);
    }
}

/***************************************************
 * Initialization
 ***************************************************/

void test_initializeModel_solvesAfterInitialize(void)
{
    /* initialize sees the guess, the solution comes after it */
    modelInstance* m = newModel(&NETWORK_WITH_INITIALIZE);
    setValues(m, 1.0, 0.6, 0.7);

    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));

    TEST_ASSERT_EQUAL_DOUBLE(0.7, seenByInitialize);
    TEST_ASSERT_EQUAL_DOUBLE(0.7, m->algebraicInitialGuess[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, linearNodeVoltage(1.0, 0.6), m->algebraics[0]);
    freeModel(m);
}

void test_initializeModel_startsEveryRunFromTheSameGuess(void)
{
    modelInstance* m = newModel(&NETWORK_WITH_INITIALIZE);
    setValues(m, 1.0, 0.6, 0.7);

    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));
    double first = m->algebraics[0];

    m->algebraics[0] = 42.0;  /* disturbed between the runs */
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));

    TEST_ASSERT_EQUAL_DOUBLE(0.7, seenByInitialize);
    TEST_ASSERT_EQUAL_UINT64(bitsOf(first), bitsOf(m->algebraics[0]));
    freeModel(m);
}

void test_initializeModel_takesNewGuessesAfterBeginInitialization(void)
{
    modelInstance* m = newModel(&NETWORK_WITH_INITIALIZE);
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));

    beginInitialization(m);
    m->algebraics[0] = 0.9;
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));

    TEST_ASSERT_EQUAL_DOUBLE(0.9, seenByInitialize);
    TEST_ASSERT_EQUAL_DOUBLE(0.9, m->algebraicInitialGuess[0]);
    freeModel(m);
}

void test_initializeModel_doesNotSolveAfterAFailedInitialize(void)
{
    modelInstance* m = newModel(&NETWORK_WITH_FAILING_INITIALIZE);
    setValues(m, 1.0, 0.6, 0.7);

    TEST_ASSERT_EQUAL(SIM_ERROR, initializeModel(m));

    TEST_ASSERT_EQUAL_STRING("initialize refuses.", m->message);
    TEST_ASSERT_EQUAL_INT(0, residualCalls);
    TEST_ASSERT_EQUAL_DOUBLE(0.7, m->algebraics[0]);
    freeModel(m);
}

void test_initializeModel_convergesFromAGuessOnTheSteepSideOfTheDiode(void)
{
    /* Above the forward voltage the exponential makes Newton's method walk
       down by about V_T per iteration. Measured: 21 to 23 iterations from a
       guess of 1 V and 41 to 43 from 1.5 V (failed with a limit of 10),
       4 to 10 from the guesses up to 0.6 V */
    static const double SOURCES[] = { 5.0, 12.0, 24.0 };
    static const double GUESSES[] = { -1.0, 0.0, 0.3, 0.6, 1.0, 1.5 };
    ((Params*)model->params)->diode = true;

    for (size_t i = 0; i < ARRAY_LEN(SOURCES); i++) {
        for (size_t j = 0; j < ARRAY_LEN(GUESSES); j++) {
            beginInitialization(model);
            setValues(model, SOURCES[i], 0.0, GUESSES[j]);

            char context[MODEL_MESSAGE_SIZE + 64];
            simStatus status = initializeModel(model);
            snprintf(context, sizeof(context), "u = %g V from %g V: %s", SOURCES[i], GUESSES[j], model->message);
            TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, status, context);
            TEST_ASSERT_DOUBLE_WITHIN_MESSAGE(1e-12, diodeNodeVoltage(SOURCES[i], 0.0), model->algebraics[0], context);
        }
    }
}

void test_initializeModel_reportsAFailedSolution_andKeepsTheGuess(void)
{
    setValues(model, NAN, 0.6, 0.7);

    TEST_ASSERT_EQUAL(SIM_DISCARD, initializeModel(model));

    TEST_ASSERT_NOT_NULL(strstr(model->message, "not finite"));
    TEST_ASSERT_EQUAL_DOUBLE(0.7, model->algebraics[0]);
}

/***************************************************
 * simulateTo
 ***************************************************/

void test_simulateTo_withFiniteDifferences_followsTheAnalyticSolution(void)
{
    /* ROS34PW2 without a Jacobian of its own differentiates f at fixed v_n,
       with its linear response, in every step. The input steps from 1 to
       3 V at t = 3 (between two calls). Measured errors at the model's
       tolerance 1e-6: 1.4e-7 (t = 3) and 4.7e-7 (t = 6) */
    modelInstance* m = newModel(&NETWORK_ROS34PW2);
    double tau = 1.5 * R * CAPACITANCE;  /* (R2 + R1*R3/(R1 + R3))*C */
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));

    TEST_ASSERT_EQUAL(SIM_OK, simulateTo(m, 3.0));
    double atSwitch = 0.5 * (1.0 - exp(-3.0 / tau));
    TEST_ASSERT_DOUBLE_WITHIN(1e-6, atSwitch, m->states[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, linearNodeVoltage(1.0, m->states[0]), m->algebraics[0]);

    ((Inputs*)m->inputs)->u = 3.0;
    TEST_ASSERT_EQUAL(SIM_OK, simulateTo(m, 6.0));
    double atEnd = 1.5 + (atSwitch - 1.5) * exp(-3.0 / tau);
    TEST_ASSERT_DOUBLE_WITHIN(2e-6, atEnd, m->states[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, linearNodeVoltage(3.0, m->states[0]), ((Outputs*)m->outputs)->node);
    freeModel(m);
}

void test_simulateTo_discardsAFailedSolution_andRollsBack(void)
{
    modelInstance* m = newModel(&NETWORK_ROS34PW2);
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));
    TEST_ASSERT_EQUAL(SIM_OK, simulateTo(m, 1.0));
    double vC = m->states[0];
    double vN = m->algebraics[0];

    ((Params*)m->params)->R1 = 0.0;  /* (u - v_n)/0: the residual is not finite */
    TEST_ASSERT_EQUAL(SIM_DISCARD, simulateTo(m, 2.0));

    TEST_ASSERT_NOT_NULL(strstr(m->message, "not finite"));
    TEST_ASSERT_EQUAL_DOUBLE(1.0, m->time);
    TEST_ASSERT_EQUAL_DOUBLE(vC, m->states[0]);
    TEST_ASSERT_EQUAL_DOUBLE(vN, m->algebraics[0]);
    freeModel(m);
}

/* The diode network initialized at a source of 50 V with the capacitor at
   0.55 V, then the source set to 0.5 V: the next solution starts far above
   the diode's forward voltage, and no step can be shortened for it */
static modelInstance* diodeNetworkAfterAJumpFrom50To0_5V(void)
{
    modelInstance* m = newModel(&NETWORK_ROS34PW2);
    ((Params*)m->params)->diode = true;
    setValues(m, 50.0, 0.55, 0.0);
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));
    ((Inputs*)m->inputs)->u = 0.5;
    return m;
}

void test_jumpOfTheInput_farAboveTheForwardVoltage_isSolvedForTheOutputs_andAtTheStartOfAStep(void)
{
    /* Measured: the solution takes 11 iterations; with a limit of 10 both
       calls failed, and so would the FMU: fmi2Error when the outputs are
       read after the set, fmi2Discard for every step after it */
    modelInstance* m = diodeNetworkAfterAJumpFrom50To0_5V();
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, evaluateOutputs(m), m->message);
    TEST_ASSERT_DOUBLE_WITHIN(1e-12, diodeNodeVoltage(0.5, 0.55), ((Outputs*)m->outputs)->node);
    freeModel(m);

    m = diodeNetworkAfterAJumpFrom50To0_5V();
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, simulateTo(m, 0.1), m->message);
    TEST_ASSERT_EQUAL_STRING("", m->message);
    freeModel(m);
}

/* One call over [0, 3] of the decay at the tolerance rtol: the stages that
   overshoot to x < 0 are rejected attempts, as for the ODE, and the
   solution decays to x(3) = exp(-30), within the absolute tolerance
   0.01 * rtol * nominal (1) */
static void assertDecayCompletes(const modelDefinition* definition, double rtol)
{
    modelInstance* m = newModel(definition);
    m->relTol = rtol;
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));

    simStatus status = simulateTo(m, 3.0);
    char context[MODEL_MESSAGE_SIZE + 64];
    snprintf(context, sizeof(context), "%s at rtol %g: %s", definition->name, rtol, m->message);
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, status, context);

    TEST_ASSERT_EQUAL_STRING_MESSAGE("", m->message, context);  /* rescued stages leave no message */
    TEST_ASSERT_TRUE_MESSAGE(m->time == 3.0, context);
    TEST_ASSERT_TRUE_MESSAGE(m->states[0] >= 0.0, context);
    TEST_ASSERT_DOUBLE_WITHIN_MESSAGE(0.01 * rtol, exp(-3.0 * DECAY_RATE), m->states[0], context);
    freeModel(m);
}

void test_simulateTo_dormandPrince5_shortensAStepWhoseStageHasNoSolution(void)
{
    assertDecayCompletes(&DECAY_DORMAND_PRINCE_5, 1e-3);
    assertDecayCompletes(&DECAY_DORMAND_PRINCE_5, 1e-4);
}

void test_simulateTo_ros34pw2_shortensAStepWhoseStageHasNoSolution(void)
{
    assertDecayCompletes(&DECAY_ROS34PW2, 1e-3);
    assertDecayCompletes(&DECAY_ROS34PW2, 1e-4);
}

/* x(2) of the cubic lag, one call at the tolerance rtol */
static double cubicLagAt2(double rtol)
{
    modelInstance* m = newModel(&CUBIC_LAG);
    m->relTol = rtol;
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));

    simStatus status = simulateTo(m, 2.0);
    char context[MODEL_MESSAGE_SIZE + 32];
    snprintf(context, sizeof(context), "rtol %g: %s", rtol, m->message);
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, status, context);
    TEST_ASSERT_EQUAL_STRING_MESSAGE("", m->message, context);

    double x = m->states[0];
    freeModel(m);
    return x;
}

void test_simulateTo_atTolerancesBelowTheRoundingOfTheNewtonBound_solvesTheAlgebraicEquations(void)
{
    /* Without the floor of the Newton bound the solution failed at 1e-13 at
       t = 0.022 ("no step that reduces its correction") and passed at 2e-13
       (measured). 1e-16 is used as 100 * DBL_EPSILON. Measured with the
       floor: x(2) at 1e-13 and 1e-16 within 1.5e-15 of x(2) at 1e-12 */
    double reference = cubicLagAt2(1e-12);
    TEST_ASSERT_DOUBLE_WITHIN(1e-10, reference, cubicLagAt2(1e-13));
    TEST_ASSERT_DOUBLE_WITHIN(1e-10, reference, cubicLagAt2(1e-16));
}

void test_simulateTo_reusesTheLUOfDgDw_withinACall(void)
{
    /* Within a call a solution first reuses the LU that the one before it
       kept; a new dg/dw only where that iteration contracted slower than
       0.1, or not at all. Measured over [0, 2] at u = 1 V in four calls
       (the capacitor charges, the node voltage moves along the diode
       curve): 26 new dg/dw in 368 iterations, 4.9 residuals per evaluation
       of f (6.2 with a new dg/dw in every iteration). At every
       communication point the node voltage solves the equation to within
       the bound of the iteration, 1e-3 * (atol + rtol * |v_n|) (measured:
       at most 0.53 of it) */
    modelInstance* m = newModel(&NETWORK_RK4);
    TEST_ASSERT_NOT_NULL(m);
    ((Params*)m->params)->diode = true;
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));
    modelCounts before = m->statistics.total;

    for (int k = 1; k <= 4; k++) {
        TEST_ASSERT_EQUAL(SIM_OK, simulateTo(m, 0.5 * k));
        double nodeVoltage = m->algebraics[0];
        double bound = 1e-3 * (0.01 * m->relTol + m->relTol * fabs(nodeVoltage));  /* nominal 1 V */
        TEST_ASSERT_DOUBLE_WITHIN(bound, diodeNodeVoltage(1.0, m->states[0]), nodeVoltage);
    }

    uint64_t iterations = m->statistics.total.algebraicIterations - before.algebraicIterations;
    uint64_t jacobians = m->statistics.total.algebraicJacobians - before.algebraicJacobians;
    TEST_ASSERT_TRUE(8 * jacobians < iterations);
    freeModel(m);
}

/* Residuals per evaluation of f in one call over [0, 2] at u = 1 V */
static double residualsPerDerivative(modelInstance* m)
{
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));
    modelCounts before = m->statistics.total;
    TEST_ASSERT_EQUAL(SIM_OK, simulateTo(m, 2.0));
    double residuals = (double)(m->statistics.total.residuals - before.residuals);
    return residuals / (double)(m->statistics.total.derivatives - before.derivatives);
}

void test_reuse_costsTheSameWhateverTheNumberOfAlgebraicVariables(void)
{
    /* A new dg/dw costs nw residuals more, a step that reuses the LU one.
       Measured over the same interval: the ladder of eight nodes 3.8
       residuals per evaluation of f (3 new dg/dw in 283 iterations), the
       network of one 4.9; with a new dg/dw in every iteration 22.6 and
       6.1 */
    modelInstance* ladder = newModel(&LADDER);
    modelInstance* network = newModel(&NETWORK_RK4);
    TEST_ASSERT_NOT_NULL(ladder);
    TEST_ASSERT_NOT_NULL(network);
    ((Params*)network->params)->diode = true;

    double ofTheLadder = residualsPerDerivative(ladder);
    double ofTheNetwork = residualsPerDerivative(network);

    TEST_ASSERT_TRUE(ofTheLadder <= 1.25 * ofTheNetwork);
    freeModel(ladder);
    freeModel(network);
}

void test_solveOutsideASimulation_takesAFreshJacobianInEveryIteration(void)
{
    /* simulateTo() allows the reuse for its duration only: a solution after
       it, such as the outputs read after a set input, takes a new dg/dw in
       every iteration */
    modelInstance* m = newModel(&NETWORK_RK4);
    TEST_ASSERT_NOT_NULL(m);
    ((Params*)m->params)->diode = true;
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));
    TEST_ASSERT_EQUAL(SIM_OK, simulateTo(m, 0.5));

    ((Inputs*)m->inputs)->u = 1.2;
    modelCounts before = m->statistics.total;
    TEST_ASSERT_EQUAL(SIM_OK, evaluateOutputs(m));

    uint64_t iterations = m->statistics.total.algebraicIterations - before.algebraicIterations;
    TEST_ASSERT_TRUE(iterations > 1);
    TEST_ASSERT_EQUAL_UINT64(iterations, m->statistics.total.algebraicJacobians - before.algebraicJacobians);
    freeModel(m);
}

void test_simulateTo_repeatsItsBits_afterAnotherCallInBetween(void)
{
    /* A call starts without a kept LU, whatever ran before it: from the
       same model data it computes the same bits, also after a call from
       other values in between */
    modelInstance* m = newModel(&NETWORK_RK4);
    TEST_ASSERT_NOT_NULL(m);
    void* snapshot = malloc(modelDataSize(&NETWORK_RK4));
    TEST_ASSERT_NOT_NULL(snapshot);
    ((Params*)m->params)->diode = true;
    TEST_ASSERT_EQUAL(SIM_OK, initializeModel(m));
    TEST_ASSERT_EQUAL(SIM_OK, simulateTo(m, 0.5));
    saveModelData(m, snapshot);

    TEST_ASSERT_EQUAL(SIM_OK, simulateTo(m, 1.0));
    double capacitorVoltage = m->states[0];
    double nodeVoltage = m->algebraics[0];

    restoreModelData(m, snapshot);
    ((Inputs*)m->inputs)->u = 5.0;
    TEST_ASSERT_EQUAL(SIM_OK, simulateTo(m, 1.0));
    restoreModelData(m, snapshot);
    TEST_ASSERT_EQUAL(SIM_OK, simulateTo(m, 1.0));

    TEST_ASSERT_EQUAL_UINT64(bitsOf(capacitorVoltage), bitsOf(m->states[0]));
    TEST_ASSERT_EQUAL_UINT64(bitsOf(nodeVoltage), bitsOf(m->algebraics[0]));
    free(snapshot);
    freeModel(m);
}

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_solve_findsTheNodeVoltage_fromAnyGuess);
    RUN_TEST(test_solve_takesOneStep_fromTheSolution);
    RUN_TEST(test_solve_movesWithAPerturbedState);
    RUN_TEST(test_modelWithoutAlgebraicVariables_hasNothingToSolve);

    RUN_TEST(test_solve_discardsASingularJacobian_andKeepsTheAlgebraicVariables);
    RUN_TEST(test_solve_discardsAResidualThatIsNotFinite);
    RUN_TEST(test_solve_discardsAnIterationThatDoesNotConverge);
    RUN_TEST(test_solve_discardsAnEquationWithoutSolution_whenNoStepReducesTheCorrection);
    RUN_TEST(test_solve_refusesAModelWithoutResidual);
    RUN_TEST(test_solve_refusesAnInstanceWithoutItsMemory);
    RUN_TEST(test_evaluateDerivatives_passesAFailedSolutionOn_withoutCallingF);

    RUN_TEST(test_simplifiedIteration_stopsWhenTheEstimatedErrorIsBelowTheBound);
    RUN_TEST(test_simplifiedIteration_keepsTheLU_onlyAfterAFastContraction);
    RUN_TEST(test_simplifiedIteration_thatDoesNotConverge_solvesAnewFromItsStart);
    RUN_TEST(test_fallback_solvesAsWithoutReuse_bitForBit);
    RUN_TEST(test_failedSolution_keepsNoLU);
    RUN_TEST(test_derivative_leavesItsLUOfDgDw_toTheNextSolution);

    RUN_TEST(test_evaluateDerivatives_seesTheSolvedAlgebraicVariables);
    RUN_TEST(test_evaluateOutputs_seesTheSolvedAlgebraicVariables);
    RUN_TEST(test_evaluateEventIndicators_seesTheSolvedAlgebraicVariables);

    RUN_TEST(test_dampedSolve_convergesWhereTheFullStepOvershoots);

    RUN_TEST(test_finiteDifferences_throughTheDiodeEquation_matchTheReducedJacobian);
    RUN_TEST(test_ownPartialJacobian_getsThePartThroughTheDiodeEquationAdded);
    RUN_TEST(test_jacobian_solvesNothing_andMovesTheAlgebraicVariablesLinearly);
    RUN_TEST(test_timeDerivative_solvesNothing_andMovesTheAlgebraicVariablesLinearly);
    RUN_TEST(test_derivatives_leaveTheModelData);
    RUN_TEST(test_jacobian_dependsOnlyOnTheModelData_notOnWhatWasSolvedBefore);
    RUN_TEST(test_finiteDifferences_leaveTheAlgebraicVariablesOfTheUnperturbedPoint);
    RUN_TEST(test_directionalDerivative_ofTheLinearNetwork_isTheVoltageDivider);
    RUN_TEST(test_directionalDerivative_throughTheDiodeEquation_matchesTheReducedDerivative);
    RUN_TEST(test_directionalDerivative_whereTheDiodeBeginsToConduct_hasNoTruncationErrorOfDgDw);
    RUN_TEST(test_directionalDerivative_solvesOnlyTheUnperturbedPoint);
    RUN_TEST(test_directionalDerivative_leavesTheModelData_andRepeatsBitForBit);
    RUN_TEST(test_ownDirectionalDerivative_readsTheSolutionAtTheCurrentValues_andSetsItBack);
    RUN_TEST(test_ownDirectionalDerivative_getsThePartThroughTheAlgebraicVariablesAdded);
    RUN_TEST(test_ownDirectionalDerivative_passesAFailedSolutionOn_withoutBeingCalled);
    RUN_TEST(test_outputDerivative_followsTheCapacitor_alongTheAlgebraicEquation);
    RUN_TEST(test_finiteDifferenceInTime_ofATimeIndependentNetwork_isExactlyZero);
    RUN_TEST(test_timeDerivative_throughTheCubic_byDifferenceAndFromTheOwnPartial);

    RUN_TEST(test_initializeModel_solvesAfterInitialize);
    RUN_TEST(test_initializeModel_startsEveryRunFromTheSameGuess);
    RUN_TEST(test_initializeModel_takesNewGuessesAfterBeginInitialization);
    RUN_TEST(test_initializeModel_doesNotSolveAfterAFailedInitialize);
    RUN_TEST(test_initializeModel_convergesFromAGuessOnTheSteepSideOfTheDiode);
    RUN_TEST(test_initializeModel_reportsAFailedSolution_andKeepsTheGuess);

    RUN_TEST(test_simulateTo_withFiniteDifferences_followsTheAnalyticSolution);
    RUN_TEST(test_simulateTo_discardsAFailedSolution_andRollsBack);
    RUN_TEST(test_jumpOfTheInput_farAboveTheForwardVoltage_isSolvedForTheOutputs_andAtTheStartOfAStep);
    RUN_TEST(test_simulateTo_dormandPrince5_shortensAStepWhoseStageHasNoSolution);
    RUN_TEST(test_simulateTo_ros34pw2_shortensAStepWhoseStageHasNoSolution);
    RUN_TEST(test_simulateTo_atTolerancesBelowTheRoundingOfTheNewtonBound_solvesTheAlgebraicEquations);
    RUN_TEST(test_simulateTo_reusesTheLUOfDgDw_withinACall);
    RUN_TEST(test_reuse_costsTheSameWhateverTheNumberOfAlgebraicVariables);
    RUN_TEST(test_solveOutsideASimulation_takesAFreshJacobianInEveryIteration);
    RUN_TEST(test_simulateTo_repeatsItsBits_afterAnotherCallInBetween);

    return UNITY_END();
}
