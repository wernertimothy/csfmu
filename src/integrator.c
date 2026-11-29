#include <float.h>
#include <math.h>
#include <string.h>
#include "integrator.h"
#include "evaluate.h"

/* Step-size control of embeddedRungeKuttaStep() (Hairer, Norsett, Wanner,
   Solving ODEs I, section II.4) */
#define STEP_SAFETY        0.9    /* aim at 0.9^(q+1) of the tolerance, not at the limit */
#define STEP_MIN_FACTOR    0.2    /* a step shrinks to at least 0.2 of the attempt ... */
#define STEP_MAX_FACTOR    5.0    /* ... and grows to at most 5 times the attempt */
#define STEP_STRETCH       1.01   /* a guess within 1 % of hMax takes hMax (as in Hairer's DOPRI5) */
#define STEP_MIN_FRACTION  1e-14  /* smallest step: 1e-14 * max(1, |t|), the resolution of the time */

/* Absolute tolerance atol_i = 0.01 * rtol * nominal_i: FMI 2.0.4, nominal,
   "absoluteTolerance = nominal*tolerance*0.01" */
#define ABSOLUTE_TOLERANCE_FRACTION 0.01

/* Smallest relative tolerance: the accuracy a step can reach (as in SciPy) */
#define MIN_RELATIVE_TOLERANCE (100.0 * DBL_EPSILON)

/* Coefficient a_ij of a tableau, i and j counted from 0 */
static double coefficient(const butcherTableau* tableau, size_t i, size_t j)
{
    return tableau->a[i * tableau->stages + j];
}

/**
 * Stage k_j (counted from 0) of a step with the given number of stages: the
 * stages before the last are in the work memory behind the states at the
 * start, the last one is in model->stateDerivatives
 */
static const double* stage(const modelInstance* model, size_t stages, size_t j)
{
    size_t nx = model->def->numberOfStates;
    return (j + 1 < stages) ? model->scratch + (j + 1) * nx : model->stateDerivatives;
}

/**
 * Implementation notes for combine():
 * - states = start + h * sum_j weights[j] * k_j over the first count stages;
 *   a row of the tableau gives a stage, the weights b the solution
 * - Stages and solution use this one function, so a method whose last row
 *   equals its weights (first same as last) gets a solution that is bit for
 *   bit the state of its last stage
 * - Terms with a weight of exactly 0 are left out: they add nothing, and a
 *   non-finite stage must not turn 0 * k into NaN where it is not used
 * - Works per component, so start may be model->states itself
 */
static void combine(modelInstance* model, const double* start, size_t stages, const double* weights, size_t count,
                    double h)
{
    size_t nx = model->def->numberOfStates;
    for (size_t i = 0; i < nx; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < count; j++) {
            if (weights[j] != 0.0) {
                sum += weights[j] * stage(model, stages, j)[i];
            }
        }
        model->states[i] = start[i] + h * sum;
    }
}

/**
 * Whether the last stage of a tableau is f at the solution (first same as
 * last): its last row of a equals b, and it is evaluated at t + h. The
 * solution then equals the state of the last stage bit for bit (see
 * combine())
 */
static bool isFirstSameAsLast(const butcherTableau* tableau)
{
    size_t last = tableau->stages - 1;
    if (tableau->c[last] != 1.0) {
        return false;
    }
    for (size_t j = 0; j < tableau->stages; j++) {
        if (coefficient(tableau, last, j) != tableau->b[j]) {
            return false;
        }
    }
    return true;
}

/**
 * Checks that a tableau describes an explicit method and that the instance
 * has the work memory for it. The work memory is the one newModel()
 * allocated for the definition's integrator. A model's integrator marked
 * first same as last must have such a tableau: simulateTo() reads the mark
 * from model->integrator and would otherwise start the next step with a
 * wrong f
 */
static simStatus checkTableau(modelInstance* model, const butcherTableau* tableau)
{
    if (!tableau || tableau->stages == 0 || !tableau->a || !tableau->b || !tableau->c) {
        return modelError(model, "The Butcher tableau is missing or incomplete: it needs at least one stage and "
                                 "the coefficients a, b and c.");
    }

    size_t stages = tableau->stages;
    if (tableau->c[0] != 0.0) {
        return modelError(model, "The Butcher tableau is not explicit: c_1 is %.16g, but the first stage of an "
                                 "explicit method is f(t, x), so c_1 must be 0.", tableau->c[0]);
    }
    for (size_t i = 0; i < stages; i++) {
        for (size_t j = i; j < stages; j++) {
            if (coefficient(tableau, i, j) != 0.0) {
                return modelError(model, "The Butcher tableau is not explicit: a_ij in row %zu, column %zu "
                                         "(counted from 1) is %.16g, but must be 0 on and above the diagonal.",
                                  i + 1, j + 1, coefficient(tableau, i, j));
            }
        }
    }

    const integratorDef* integrator = model->def->integrator;
    size_t available = integrator ? integrator->scratchVectors : 0;
    size_t needed = EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(stages);
    if (model->def->numberOfStates > 0 && needed > available) {
        return modelError(model, "A Butcher tableau of %zu stages needs %zu vectors of work memory, but the "
                                 "instance has %zu: set .scratchVectors = EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(%zu) "
                                 "in the descriptor of the model's integrator.", stages, needed, available, stages);
    }

    if (model->integrator && model->integrator->firstSameAsLast && !isFirstSameAsLast(tableau)) {
        return modelError(model, "The integrator is marked firstSameAsLast, but its Butcher tableau is not: its "
                                 "last row of a must equal b, and its last node c_s must be 1.");
    }
    return SIM_OK;
}

/**
 * Implementation notes for explicitRungeKuttaStep():
 * - All checks come first, so a refused step changes nothing
 * - k_1 = f(t, x) is the derivative simulateTo() evaluated at the start; the
 *   further stages are evaluated with evaluateDerivatives() at their own
 *   times t + c_i * h, so that time-varying models keep the order
 * - Work memory: the states at the start and k_1 ... k_(s-1) in
 *   model->scratch; the last stage stays in model->stateDerivatives, so it is
 *   never copied. A single stage combines in place and needs none
 * - A model without states has no stages to evaluate and only advances the
 *   time
 * - A failed stage evaluation returns its status at once; the states then
 *   hold an intermediate value, and simulateTo() restores or keeps them
 */
simStatus explicitRungeKuttaStep(modelInstance* model, const butcherTableau* tableau, double h)
{
    simStatus status = checkTableau(model, tableau);
    if (status != SIM_OK) {
        return status;
    }

    double t0 = model->time;
    size_t nx = model->def->numberOfStates;
    size_t stages = tableau->stages;

    if (nx > 0 && stages == 1) {
        /* x(t + h) = x(t) + h * b_1 * k_1, with k_1 = f(t, x) */
        combine(model, model->states, stages, tableau->b, stages, h);
    } else if (nx > 0) {
        double* start = model->scratch;
        memcpy(start, model->states, nx * sizeof(double));
        memcpy(model->scratch + nx, model->stateDerivatives, nx * sizeof(double));

        /* k_i = f(t + c_i * h, x + h * sum_j a_ij * k_j), with the stages before it */
        for (size_t i = 1; i < stages; i++) {
            combine(model, start, stages, &tableau->a[i * stages], i, h);
            model->time = t0 + tableau->c[i] * h;
            if ((status = evaluateDerivatives(model)) != SIM_OK) {
                return status;
            }
            if (i + 1 < stages) {
                memcpy(model->scratch + (i + 1) * nx, model->stateDerivatives, nx * sizeof(double));
            }
        }

        /* x(t + h) = x(t) + h * sum_j b_j * k_j */
        combine(model, start, stages, tableau->b, stages, h);
    }

    model->time = t0 + h;
    return SIM_OK;
}

/***************************************************
 * Embedded methods: step-size control
 ***************************************************/

/* The relative tolerance of the step: model->relTol, but not below what a
   step can reach (fmax() also replaces a NaN) */
static double relativeTolerance(const modelInstance* model)
{
    return fmax(model->relTol, MIN_RELATIVE_TOLERANCE);
}

/* Scale of state i for the error norm: atol_i + rtol * magnitude */
static double errorScale(const modelInstance* model, size_t i, double rtol, double magnitude)
{
    double absoluteTolerance = ABSOLUTE_TOLERANCE_FRACTION * rtol * modelStateNominal(model->def, i);
    return absoluteTolerance + rtol * magnitude;
}

/**
 * Implementation notes for errorNorm():
 * - Called after an attempt of explicitRungeKuttaStep(): the states at the
 *   start and k_1 ... k_(s-1) are in the work memory, k_s in
 *   model->stateDerivatives, the solution in model->states
 * - err_i = h * sum_j (b_j - b^_j) * k_j[i] from the differences of the
 *   weights, so the estimate does not cancel two nearly equal solutions;
 *   a difference of exactly 0 is left out, as in combine()
 * - A non-finite stage or solution gives a non-finite norm, which the
 *   caller rejects
 */
static double errorNorm(const modelInstance* model, const butcherTableau* tableau, double h, double rtol)
{
    size_t nx = model->def->numberOfStates;
    size_t stages = tableau->stages;
    const double* start = model->scratch;

    double sum = 0.0;
    for (size_t i = 0; i < nx; i++) {
        double estimate = 0.0;
        for (size_t j = 0; j < stages; j++) {
            double weight = tableau->b[j] - tableau->bHat[j];
            if (weight != 0.0) {
                estimate += weight * stage(model, stages, j)[i];
            }
        }
        double scaled = h * estimate / errorScale(model, i, rtol, fmax(fabs(start[i]), fabs(model->states[i])));
        sum += scaled * scaled;
    }
    return sqrt(sum / (double)nx);
}

/**
 * Implementation notes for startingStepSize() (Hairer's hinit, from
 * Hairer, Norsett, Wanner, Solving ODEs I, section II.4):
 * - d0 = |x0|, d1 = |f0| in the scaled norm; a first guess h0 = 0.01 * d0 / d1
 *   (1e-6 if either is about 0) makes the Euler increment 1 % of the state
 * - One explicit Euler step x0 + h0 * f0 and f there estimate the second
 *   derivative d2; h1 = (0.01 / max(d1, d2))^(1/(q+1)) makes the error
 *   estimate about 0.01; the result is min(100 * h0, h1, hMax)
 * - Uses the work memory of the step: the states at the start are in
 *   scratch[0], f0 in scratch[1]; the states and model->stateDerivatives are
 *   restored, and the time set back, before it returns
 */
static simStatus startingStepSize(modelInstance* model, const butcherTableau* tableau, double hMax, double rtol,
                                  double* h)
{
    size_t nx = model->def->numberOfStates;
    double t0 = model->time;
    const double* start = model->scratch;
    const double* f0 = model->scratch + nx;

    double normOfStates = 0.0, normOfDerivatives = 0.0;
    for (size_t i = 0; i < nx; i++) {
        double scale = errorScale(model, i, rtol, fabs(start[i]));
        normOfStates += (start[i] / scale) * (start[i] / scale);
        normOfDerivatives += (f0[i] / scale) * (f0[i] / scale);
    }
    double h0 = (normOfStates <= 1e-10 || normOfDerivatives <= 1e-10) ? 1e-6
                                                                      : 0.01 * sqrt(normOfStates / normOfDerivatives);
    h0 = fmin(h0, hMax);

    for (size_t i = 0; i < nx; i++) {
        model->states[i] = start[i] + h0 * f0[i];
    }
    model->time = t0 + h0;
    simStatus status = evaluateDerivatives(model);
    if (status == SIM_OK) {
        double secondDerivative = 0.0;
        for (size_t i = 0; i < nx; i++) {
            double scaled = (model->stateDerivatives[i] - f0[i]) / errorScale(model, i, rtol, fabs(start[i]));
            secondDerivative += scaled * scaled;
        }
        secondDerivative = sqrt(secondDerivative) / h0;

        double largest = fmax(secondDerivative, sqrt(normOfDerivatives));
        double h1 = (largest <= 1e-15) ? fmax(1e-6, h0 * 1e-3)
                                       : pow(0.01 / largest, 1.0 / (double)(tableau->embeddedOrder + 1));
        *h = fmin(100.0 * h0, fmin(h1, hMax));
    }

    memcpy(model->states, start, nx * sizeof(double));
    memcpy(model->stateDerivatives, f0, nx * sizeof(double));
    model->time = t0;
    return status;
}

/* The checks of an embedded step that come before anything is changed */
static simStatus checkEmbeddedTableau(modelInstance* model, const butcherTableau* tableau)
{
    simStatus status = checkTableau(model, tableau);
    if (status != SIM_OK) {
        return status;
    }
    if (!tableau->bHat || tableau->embeddedOrder < 1) {
        return modelError(model, "The Butcher tableau has no embedded method: set .bHat and .embeddedOrder for "
                                 "the error estimate of an adaptive step.");
    }
    const integratorDef* integrator = model->def->integrator;
    size_t available = integrator ? integrator->sizeOfState : 0;
    if (model->def->numberOfStates > 0 && available < sizeof(embeddedRungeKuttaState)) {
        return modelError(model, "An embedded Runge-Kutta step keeps its step size in the integrator state, but the "
                                 "instance has %zu bytes of it: set .sizeOfState = sizeof(embeddedRungeKuttaState) in "
                                 "the descriptor of the model's integrator.", available);
    }
    return SIM_OK;
}

/**
 * Implementation notes for embeddedRungeKuttaStep():
 * - All checks come first, so a refused step changes nothing
 * - k_1 = f(t, x) comes from simulateTo(); if it is not finite, no step size
 *   can help, so the step is discarded at once
 * - Every attempt is explicitRungeKuttaStep(), which saves the states at the
 *   start and k_1 in scratch[0] and scratch[1]; a rejected attempt restores
 *   both (and the time), so the next attempt starts from the same point and
 *   the contract holds on entry of every attempt
 * - "err <= 1" is false for NaN, so a non-finite error is a rejection, with
 *   the smallest factor
 * - Only a step the error estimate shortened is checked against the
 *   smallest step: a short hMax comes from the caller (e.g. a short
 *   communication step) and is taken as it is
 * - On success model->stateDerivatives holds k_s; for a first-same-as-last
 *   tableau that is f at t + h and the new states
 */
simStatus embeddedRungeKuttaStep(modelInstance* model, const butcherTableau* tableau, double hMax, double* hTaken)
{
    simStatus status = checkEmbeddedTableau(model, tableau);
    if (status != SIM_OK) {
        return status;
    }

    const modelDefinition* def = model->def;
    size_t nx = def->numberOfStates;
    double t0 = model->time;

    if (nx == 0) {
        model->time = t0 + hMax;
        *hTaken = hMax;
        return SIM_OK;
    }

    for (size_t i = 0; i < nx; i++) {
        if (!isfinite(model->stateDerivatives[i])) {
            return modelDiscard(model, "The derivative of state '%s' is not finite at t = %.16g, where the step "
                                       "starts.", modelStateName(def, i), t0);
        }
    }

    embeddedRungeKuttaState* memory = model->integratorState;
    double rtol = relativeTolerance(model);
    double exponent = 1.0 / (double)(tableau->embeddedOrder + 1);
    double* start = model->scratch;
    double* firstStage = model->scratch + nx;
    memcpy(start, model->states, nx * sizeof(double));
    memcpy(firstStage, model->stateDerivatives, nx * sizeof(double));

    double h = memory->stepSizeGuess;
    if (!(h > 0.0)) {
        if ((status = startingStepSize(model, tableau, hMax, rtol, &h)) != SIM_OK) {
            return status;
        }
    }
    h = (h > 0.0) ? fmin(h, hMax) : hMax;
    if (h >= hMax / STEP_STRETCH) {
        h = hMax;
    }

    bool rejected = false;
    for (;;) {
        if ((status = explicitRungeKuttaStep(model, tableau, h)) != SIM_OK) {
            return status;
        }

        double error = errorNorm(model, tableau, h, rtol);
        if (error <= 1.0) {
            double factor = (error > 0.0) ? STEP_SAFETY * pow(error, -exponent) : STEP_MAX_FACTOR;
            factor = fmin(STEP_MAX_FACTOR, fmax(STEP_MIN_FACTOR, factor));
            if (rejected) {
                factor = fmin(factor, 1.0);
            }
            memory->stepSizeGuess = h * factor;
            *hTaken = h;
            return SIM_OK;
        }

        /* Rejected: back to the start, try again with a smaller step */
        memcpy(model->states, start, nx * sizeof(double));
        memcpy(model->stateDerivatives, firstStage, nx * sizeof(double));
        model->time = t0;
        rejected = true;

        double factor = isfinite(error) ? fmax(STEP_MIN_FACTOR, STEP_SAFETY * pow(error, -exponent))
                                        : STEP_MIN_FACTOR;
        h *= factor;
        double smallest = STEP_MIN_FRACTION * fmax(1.0, fabs(t0));
        if (h < smallest) {
            return modelDiscard(model, "The step size fell below %.3g at t = %.16g: the error estimate of the step "
                                       "is %s even for the smallest step the time can resolve.",
                                smallest, t0, isfinite(error) ? "too large" : "not finite");
        }
    }
}

/***************************************************
 * Forward Euler
 ***************************************************/

static const double FORWARD_EULER_A[] = { 0.0 };
static const double FORWARD_EULER_B[] = { 1.0 };
static const double FORWARD_EULER_C[] = { 0.0 };

const butcherTableau FORWARD_EULER_TABLEAU = {
    .stages = ARRAY_LEN(FORWARD_EULER_B),
    .a      = FORWARD_EULER_A,
    .b      = FORWARD_EULER_B,
    .c      = FORWARD_EULER_C,
};

static simStatus forwardEulerStep(modelInstance* model, double hMax, double* hTaken)
{
    *hTaken = hMax;
    return explicitRungeKuttaStep(model, &FORWARD_EULER_TABLEAU, hMax);
}

const integratorDef FORWARD_EULER = {
    .name           = "Forward Euler",
    .step           = forwardEulerStep,
    .scratchVectors = EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(ARRAY_LEN(FORWARD_EULER_B)),
    .order          = 1,
};

/***************************************************
 * Classic Runge-Kutta method of order 4
 ***************************************************/

static const double RUNGE_KUTTA_4_A[] = {
    0.0, 0.0, 0.0, 0.0,
    0.5, 0.0, 0.0, 0.0,
    0.0, 0.5, 0.0, 0.0,
    0.0, 0.0, 1.0, 0.0,
};
static const double RUNGE_KUTTA_4_B[] = { 1.0 / 6.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 6.0 };
static const double RUNGE_KUTTA_4_C[] = { 0.0, 0.5, 0.5, 1.0 };

const butcherTableau RUNGE_KUTTA_4_TABLEAU = {
    .stages = ARRAY_LEN(RUNGE_KUTTA_4_B),
    .a      = RUNGE_KUTTA_4_A,
    .b      = RUNGE_KUTTA_4_B,
    .c      = RUNGE_KUTTA_4_C,
};

static simStatus rungeKutta4Step(modelInstance* model, double hMax, double* hTaken)
{
    *hTaken = hMax;
    return explicitRungeKuttaStep(model, &RUNGE_KUTTA_4_TABLEAU, hMax);
}

const integratorDef RUNGE_KUTTA_4 = {
    .name           = "Runge-Kutta 4",
    .step           = rungeKutta4Step,
    .scratchVectors = EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(ARRAY_LEN(RUNGE_KUTTA_4_B)),
    .order          = 4,
};

/***************************************************
 * Dormand-Prince 5(4)
 ***************************************************/

/* The last row equals the weights b, written with the same expressions, so
   the last stage is f at the solution bit for bit (first same as last) */
static const double DORMAND_PRINCE_5_A[] = {
    0.0,              0.0,               0.0,              0.0,            0.0,               0.0,         0.0,
    1.0 / 5.0,        0.0,               0.0,              0.0,            0.0,               0.0,         0.0,
    3.0 / 40.0,       9.0 / 40.0,        0.0,              0.0,            0.0,               0.0,         0.0,
    44.0 / 45.0,      -56.0 / 15.0,      32.0 / 9.0,       0.0,            0.0,               0.0,         0.0,
    19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0, 0.0,               0.0,         0.0,
    9017.0 / 3168.0,  -355.0 / 33.0,     46732.0 / 5247.0, 49.0 / 176.0,   -5103.0 / 18656.0, 0.0,         0.0,
    35.0 / 384.0,     0.0,               500.0 / 1113.0,   125.0 / 192.0,  -2187.0 / 6784.0,  11.0 / 84.0, 0.0,
};
static const double DORMAND_PRINCE_5_B[] = {
    35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0, 0.0,
};
static const double DORMAND_PRINCE_5_B_HAT[] = {
    5179.0 / 57600.0, 0.0, 7571.0 / 16695.0, 393.0 / 640.0, -92097.0 / 339200.0, 187.0 / 2100.0, 1.0 / 40.0,
};
static const double DORMAND_PRINCE_5_C[] = { 0.0, 1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0, 1.0 };

const butcherTableau DORMAND_PRINCE_5_TABLEAU = {
    .stages        = ARRAY_LEN(DORMAND_PRINCE_5_B),
    .a             = DORMAND_PRINCE_5_A,
    .b             = DORMAND_PRINCE_5_B,
    .c             = DORMAND_PRINCE_5_C,
    .bHat          = DORMAND_PRINCE_5_B_HAT,
    .embeddedOrder = 4,
};

static simStatus dormandPrince5Step(modelInstance* model, double hMax, double* hTaken)
{
    return embeddedRungeKuttaStep(model, &DORMAND_PRINCE_5_TABLEAU, hMax, hTaken);
}

const integratorDef DORMAND_PRINCE_5 = {
    .name            = "Dormand-Prince 5(4)",
    .step            = dormandPrince5Step,
    .scratchVectors  = EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(ARRAY_LEN(DORMAND_PRINCE_5_B)),
    .order           = 5,
    .adaptive        = true,
    .firstSameAsLast = true,
    .sizeOfState     = sizeof(embeddedRungeKuttaState),
};
