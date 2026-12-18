#include <float.h>
#include <math.h>
#include <string.h>
#include "integrator.h"
#include "evaluate.h"
#include "linalg.h"

/* Step-size control of embeddedRungeKuttaStep() (Hairer, Norsett, Wanner,
   Solving ODEs I, section II.4) */
#define STEP_SAFETY        0.9    /* aim at 0.9^(q+1) of the tolerance, not at the limit */
#define STEP_MIN_FACTOR    0.2    /* a step shrinks to at least 0.2 of the attempt ... */
#define STEP_MAX_FACTOR    5.0    /* ... and grows to at most 5 times the attempt */
#define STEP_STRETCH       1.01   /* a guess within 1 % of hMax takes hMax (as in Hairer's DOPRI5) */
#define STEP_MIN_FRACTION  1e-14  /* smallest step: 1e-14 * max(1, |t|), the resolution of the time */

/* Absolute tolerance atol_i = 0.01 * rtol * nominal_i: FMI 2.0.5, nominal,
   "absoluteTolerance = nominal*tolerance*0.01" */
#define ABSOLUTE_TOLERANCE_FRACTION 0.01

/* Smallest relative tolerance: the accuracy a step can reach (as in SciPy) */
#define MIN_RELATIVE_TOLERANCE (100.0 * DBL_EPSILON)

/* Newton iteration of diagonallyImplicitRungeKuttaStep(): at most this many
   iterations per stage (a stage that does not converge discards the step,
   and a shorter one may succeed; the algebraic equations, which often have
   no step to shorten, allow 50, see evaluate.c), converged when the
   increment is at most NEWTON_TOLERANCE in the scaled norm of the error
   estimate, i.e. 1e-3 of the tolerance */
#define NEWTON_MAX_ITERATIONS 10
#define NEWTON_TOLERANCE      1e-3

/* ... but at least NEWTON_ROUNDING_FLOOR * DBL_EPSILON / rtol (as RADAU5):
   1e-3 * rtol * |x| is less than one ulp of x for rtol below about 2e-13,
   where the increment, which carries the rounding of the residual, passes
   only by chance. The floor takes over below rtol = 2.2e-12 */
#define NEWTON_ROUNDING_FLOOR 10.0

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
 *   hold an intermediate value, and the caller restores or keeps them:
 *   simulateTo(), or embeddedRungeKuttaStep(), which repeats a discarded
 *   attempt from the start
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

/* The bound of the Newton increment at the relative tolerance rtol, in the
   scaled norm: NEWTON_TOLERANCE, or the floor above rounding if larger */
static double newtonTolerance(double rtol)
{
    return fmax(NEWTON_TOLERANCE, NEWTON_ROUNDING_FLOOR * DBL_EPSILON / rtol);
}

/* Scale of state i for the error norm: atol_i + rtol * magnitude, with the
   nominal newModel() took from the definition (modelStateNominal()) */
static double errorScale(const modelInstance* model, size_t i, double rtol, double magnitude)
{
    double absoluteTolerance = ABSOLUTE_TOLERANCE_FRACTION * rtol * model->stateNominals[i];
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
 * - An evaluation at x0 + h0 * f0 that is discarded (algebraic equations
 *   without a solution there, a singular mass matrix) gives no estimate: the
 *   result is h0, and the attempts shorten it from there if they have to. It
 *   is a trial off the solution, like the stage of an attempt, so it leaves
 *   no message; SIM_ERROR is passed on
 * - Uses the work memory of the step: the states at the start are in
 *   scratch[0], f0 in scratch[1] (the layout of every adaptive engine); the
 *   states and model->stateDerivatives are restored, and the time set back,
 *   before it returns
 */
static simStatus startingStepSize(modelInstance* model, int embeddedOrder, double hMax, double rtol, double* h)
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
                                       : pow(0.01 / largest, 1.0 / (double)(embeddedOrder + 1));
        *h = fmin(100.0 * h0, fmin(h1, hMax));
    } else if (status == SIM_DISCARD) {
        *h = h0;
        model->message[0] = '\0';
        status = SIM_OK;
    }

    memcpy(model->states, start, nx * sizeof(double));
    memcpy(model->stateDerivatives, f0, nx * sizeof(double));
    model->time = t0;
    return status;
}

/**
 * The length of the first attempt of an adaptive step: the guess the last
 * step left (or Hairer's starting step size if there is none yet), at most
 * hMax, and hMax itself if the guess is within 1 % of it, so that no tiny
 * step is left before the end. Needs the work memory of startingStepSize()
 */
static simStatus firstAttemptStepSize(modelInstance* model, int embeddedOrder, double hMax, double rtol, double* h)
{
    const embeddedRungeKuttaState* memory = model->integratorState;
    double size = memory->stepSizeGuess;
    if (!(size > 0.0)) {
        simStatus status = startingStepSize(model, embeddedOrder, hMax, rtol, &size);
        if (status != SIM_OK) {
            return status;
        }
    }
    size = (size > 0.0) ? fmin(size, hMax) : hMax;
    if (size >= hMax / STEP_STRETCH) {
        size = hMax;
    }
    *h = size;
    return SIM_OK;
}

/* The factor for the step after a taken attempt with this error (at most 1
   right after a rejection) */
static double takenStepFactor(double error, double exponent, bool rejected)
{
    double factor = (error > 0.0) ? STEP_SAFETY * pow(error, -exponent) : STEP_MAX_FACTOR;
    factor = fmin(STEP_MAX_FACTOR, fmax(STEP_MIN_FACTOR, factor));
    if (rejected) {
        factor = fmin(factor, 1.0);
    }
    return factor;
}

/* The factor for the repetition of a rejected attempt; the smallest one for
   an error that is not finite */
static double rejectedStepFactor(double error, double exponent)
{
    return isfinite(error) ? fmax(STEP_MIN_FACTOR, STEP_SAFETY * pow(error, -exponent)) : STEP_MIN_FACTOR;
}

/**
 * The guess for the step after a taken attempt of length h, offered hMax:
 * h * takenStepFactor(). An attempt that took all of hMax and whose error
 * would let it grow by the full STEP_MAX_FACTOR gives only a lower bound for
 * the step the error allows: hMax may have been short (the end of an
 * interval, a time event, a sample hit, a trial of the event location), so
 * it keeps a larger guess of the steps before. Below the full factor the
 * error tells the step it allows, also for a short attempt, so that is the
 * guess. h == hMax holds exactly when the first attempt took hMax
 * (firstAttemptStepSize()); a repeated attempt is shorter
 */
static double nextStepSizeGuess(const embeddedRungeKuttaState* memory, double h, double hMax, double error,
                                double exponent, bool rejected)
{
    double factor = takenStepFactor(error, exponent, rejected);
    double guess = h * factor;
    if (h == hMax && factor >= STEP_MAX_FACTOR) {
        guess = fmax(guess, memory->stepSizeGuess);
    }
    return guess;
}

/* The smallest step the time can resolve at t */
static double smallestStepSize(double t)
{
    return STEP_MIN_FRACTION * fmax(1.0, fabs(t));
}

/**
 * The end of an adaptive step whose step size fell below the smallest one
 * at t0, after an attempt with this error. If a stage of that attempt could
 * not be evaluated (stageFailed), its reason is in model->message; it is
 * copied first, so the new message can quote it (the formatting writes into
 * model->message)
 */
static simStatus stepSizeUnderflow(modelInstance* model, double smallest, double t0, double error, bool stageFailed)
{
    if (stageFailed) {
        char reason[MODEL_MESSAGE_SIZE];
        memcpy(reason, model->message, sizeof(reason));
        return modelDiscard(model, "The step size fell below %.3g at t = %.16g: a stage of the step cannot be "
                                   "evaluated even for the smallest step the time can resolve. %s",
                            smallest, t0, reason);
    }
    return modelDiscard(model, "The step size fell below %.3g at t = %.16g: the error estimate of the step is %s "
                               "even for the smallest step the time can resolve.",
                        smallest, t0, isfinite(error) ? "too large" : "not finite");
}

/* The checks of an embedded step that come before anything is changed. With
   at least 2 stages, checkTableau() has also made sure of the 2 work vectors
   of the step (the states at the start and the first stage) */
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
    if (tableau->stages < 2) {
        return modelError(model, "An embedded Runge-Kutta method needs at least 2 stages: with one stage, the "
                                 "embedded weights of a consistent method equal its weights, so the error estimate "
                                 "is always 0.");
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
 * - A stage that cannot be evaluated (SIM_DISCARD: algebraic equations
 *   without a solution there, a singular mass matrix) rejects the attempt
 *   in the same way, with an error of infinity: it is the counterpart of a
 *   NaN stage of an ODE, and a shorter step may avoid the point. Only
 *   SIM_ERROR (the model or the instance is invalid) is returned at once
 * - An attempt taken after such a rejection clears model->message, so a
 *   stage failure that was overcome leaves no reason behind for a later
 *   failure that gives none. A step that cannot get past the stage names
 *   its reason (stepSizeUnderflow())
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

    double h = 0.0;
    if ((status = firstAttemptStepSize(model, tableau->embeddedOrder, hMax, rtol, &h)) != SIM_OK) {
        return status;
    }

    bool rejected = false;
    bool discarded = false;  /* an attempt of this step had a stage that could not be evaluated */
    for (;;) {
        status = explicitRungeKuttaStep(model, tableau, h);
        if (status == SIM_ERROR) {
            return status;
        }
        bool stageFailed = (status != SIM_OK);
        discarded = discarded || stageFailed;

        double error = stageFailed ? INFINITY : errorNorm(model, tableau, h, rtol);
        if (error <= 1.0) {
            if (discarded) {
                model->message[0] = '\0';
            }
            memory->stepSizeGuess = nextStepSizeGuess(memory, h, hMax, error, exponent, rejected);
            *hTaken = h;
            return SIM_OK;
        }

        /* Rejected: back to the start, try again with a smaller step */
        model->statistics.total.rejectedSteps++;
        memcpy(model->states, start, nx * sizeof(double));
        memcpy(model->stateDerivatives, firstStage, nx * sizeof(double));
        model->time = t0;
        rejected = true;

        h *= rejectedStepFactor(error, exponent);
        double smallest = smallestStepSize(t0);
        if (h < smallest) {
            return stepSizeUnderflow(model, smallest, t0, error, stageFailed);
        }
    }
}

/***************************************************
 * Diagonally implicit methods: Newton iteration
 ***************************************************/

/* Vector of the work memory of diagonallyImplicitRungeKuttaStep(), counted
   from 0: the states at the start, the stages k_1 ... k_s, the explicit part
   of the stage being solved, the Newton increment */
static double* implicitVector(modelInstance* model, size_t index)
{
    return model->scratch + index * model->def->numberOfStates;
}

/**
 * target = start + h * sum_j weights[j] * k_j over the first count stages,
 * which are in the work memory of diagonallyImplicitRungeKuttaStep(). Terms
 * with a weight of exactly 0 are left out, as in combine(); works per
 * component, so target may be model->states
 */
static void combineImplicitStages(modelInstance* model, double* target, const double* start, const double* weights,
                                  size_t count, double h)
{
    size_t nx = model->def->numberOfStates;
    for (size_t i = 0; i < nx; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < count; j++) {
            if (weights[j] != 0.0) {
                sum += weights[j] * implicitVector(model, 1 + j)[i];
            }
        }
        target[i] = start[i] + h * sum;
    }
}

/**
 * Checks that a tableau describes a diagonally implicit method (no
 * coefficient above the diagonal), and that the instance has the work memory
 * for it and for the Jacobian
 */
static simStatus checkDiagonallyImplicitTableau(modelInstance* model, const butcherTableau* tableau)
{
    if (!tableau || tableau->stages == 0 || !tableau->a || !tableau->b || !tableau->c) {
        return modelError(model, "The Butcher tableau is missing or incomplete: it needs at least one stage and "
                                 "the coefficients a, b and c.");
    }

    size_t stages = tableau->stages;
    for (size_t i = 0; i < stages; i++) {
        for (size_t j = i + 1; j < stages; j++) {
            if (coefficient(tableau, i, j) != 0.0) {
                return modelError(model, "The Butcher tableau is not diagonally implicit: a_ij in row %zu, column "
                                         "%zu (counted from 1) is %.16g, but must be 0 above the diagonal.",
                                  i + 1, j + 1, coefficient(tableau, i, j));
            }
        }
    }

    if (model->def->numberOfStates == 0) {
        return SIM_OK;
    }

    const integratorDef* integrator = model->def->integrator;
    size_t available = integrator ? integrator->scratchVectors : 0;
    size_t needed = DIAGONALLY_IMPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(stages);
    if (needed > available) {
        return modelError(model, "A diagonally implicit Butcher tableau of %zu stages needs %zu vectors of work "
                                 "memory, but the instance has %zu: set .scratchVectors = "
                                 "DIAGONALLY_IMPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(%zu) in the descriptor of the "
                                 "model's integrator.", stages, needed, available, stages);
    }
    if (!model->jacobian || !model->iterationMatrix || !model->pivots) {
        return modelError(model, "A diagonally implicit Runge-Kutta step needs the work memory of the Jacobian: "
                                 "set .needsJacobian = true in the descriptor of the model's integrator.");
    }
    return SIM_OK;
}

/**
 * Implementation notes for solveImplicitStage():
 * - Solves the stage equation X = z + h*a_ii*f(t_i, X) for the stage value
 *   X, with z = x(t) + h * sum_(j<i) a_ij*k_j (the explicit part) and t_i in
 *   model->time, by Newton's method from X = z
 * - The full Newton method: the Jacobian is evaluated at every iterate, so
 *   that a stiff and strongly nonlinear stage converges. With the Jacobian of
 *   the start of the step (simplified Newton) the iteration converges only
 *   linearly there, e.g. about 0.9 per iteration for dA/dt = -1e4*A^2 from
 *   A = 1 with h = 0.01
 * - evaluateJacobian() at (t_i, X) leaves f(t_i, X) in
 *   model->stateDerivatives, so one call gives the residual and the matrix
 * - The increment solves (I - h*a_ii*J) * dX = z + h*a_ii*f(t_i, X) - X in
 *   model->iterationMatrix; it is measured in the scaled RMS norm of the
 *   error estimate of the adaptive methods (errorScale(), with the tolerance
 *   model->relTol), and the stage is converged when it is at most
 *   NEWTON_TOLERANCE, or 10 * DBL_EPSILON / rtol where that is larger
 *   (newtonTolerance()). Without that floor the bound falls below the
 *   rounding of X for rtol below about 2e-13: backward Euler on
 *   dx/dt = -x^3 + sin(t) in steps of 0.01 converged at rtol 2e-13 and did
 *   not at 1e-13 (measured)
 * - The stage k_i = (X - z) / (h*a_ii) is reconstructed from X rather than
 *   evaluated as f(t_i, X), which would amplify the remaining Newton error
 *   by the stiffness
 * - A singular or non-finite matrix, a non-finite increment and an
 *   iteration that does not converge are numerical failures (SIM_DISCARD):
 *   a shorter step may succeed
 */
static simStatus solveImplicitStage(modelInstance* model, size_t stage, size_t stages, double diagonal, double h,
                                    double rtol)
{
    size_t nx = model->def->numberOfStates;
    const double* explicitPart = implicitVector(model, stages + 1);
    double* increment = implicitVector(model, stages + 2);
    double* matrix = model->iterationMatrix;
    double factor = h * diagonal;
    double tolerance = newtonTolerance(rtol);

    memcpy(model->states, explicitPart, nx * sizeof(double));

    for (int iteration = 1; iteration <= NEWTON_MAX_ITERATIONS; iteration++) {
        model->statistics.total.newtonIterations++;
        simStatus status = evaluateJacobian(model);
        if (status != SIM_OK) {
            return status;
        }

        for (size_t i = 0; i < nx; i++) {
            for (size_t j = 0; j < nx; j++) {
                matrix[i * nx + j] = ((i == j) ? 1.0 : 0.0) - factor * model->jacobian[i * nx + j];
            }
            increment[i] = explicitPart[i] + factor * model->stateDerivatives[i] - model->states[i];
        }
        model->statistics.total.decompositions++;
        if (luDecompose(nx, matrix, model->pivots) < nx) {
            return modelDiscard(model, "The Newton matrix of stage %zu is singular or not finite at t = %.16g.",
                                stage + 1, model->time);
        }
        luSolve(nx, matrix, model->pivots, increment);

        double sum = 0.0;
        for (size_t i = 0; i < nx; i++) {
            model->states[i] += increment[i];
            double scaled = increment[i] / errorScale(model, i, rtol, fabs(model->states[i]));
            sum += scaled * scaled;
        }
        double norm = sqrt(sum / (double)nx);
        if (!isfinite(norm)) {
            return modelDiscard(model, "The Newton iteration of stage %zu is not finite at t = %.16g.", stage + 1,
                                model->time);
        }
        if (norm <= tolerance) {
            double* k = implicitVector(model, 1 + stage);
            for (size_t i = 0; i < nx; i++) {
                k[i] = (model->states[i] - explicitPart[i]) / factor;
            }
            return SIM_OK;
        }
    }
    return modelDiscard(model, "The Newton iteration of stage %zu did not converge in %d iterations at t = %.16g.",
                        stage + 1, NEWTON_MAX_ITERATIONS, model->time);
}

/**
 * Implementation notes for diagonallyImplicitRungeKuttaStep():
 * - All checks come first, so a refused step changes nothing
 * - Stage i at t + c_i*h: a stage with a_ii != 0 is solved by Newton's
 *   method (solveImplicitStage()), a stage with a_ii = 0 is explicit; an
 *   explicit first stage at c_1 = 0 is f(t, x), which simulateTo() has
 *   evaluated
 * - Work memory: the states at the start, all stages k_1 ... k_s, the
 *   explicit part of the stage being solved and the Newton increment
 * - A model without states has no stages to solve and only advances the
 *   time
 * - A failed stage returns its status at once; the states then hold an
 *   intermediate value, and simulateTo() restores or keeps them
 */
simStatus diagonallyImplicitRungeKuttaStep(modelInstance* model, const butcherTableau* tableau, double h)
{
    simStatus status = checkDiagonallyImplicitTableau(model, tableau);
    if (status != SIM_OK) {
        return status;
    }

    double t0 = model->time;
    size_t nx = model->def->numberOfStates;
    size_t stages = tableau->stages;

    if (nx > 0) {
        double rtol = relativeTolerance(model);
        double* start = implicitVector(model, 0);
        double* explicitPart = implicitVector(model, stages + 1);
        memcpy(start, model->states, nx * sizeof(double));

        for (size_t i = 0; i < stages; i++) {
            combineImplicitStages(model, explicitPart, start, &tableau->a[i * stages], i, h);
            model->time = t0 + tableau->c[i] * h;

            double diagonal = coefficient(tableau, i, i);
            if (diagonal != 0.0) {
                status = solveImplicitStage(model, i, stages, diagonal, h, rtol);
            } else if (i == 0 && tableau->c[0] == 0.0) {
                /* k_1 = f(t, x), from simulateTo() */
                memcpy(implicitVector(model, 1), model->stateDerivatives, nx * sizeof(double));
            } else {
                memcpy(model->states, explicitPart, nx * sizeof(double));
                status = evaluateDerivatives(model);
                if (status == SIM_OK) {
                    memcpy(implicitVector(model, 1 + i), model->stateDerivatives, nx * sizeof(double));
                }
            }
            if (status != SIM_OK) {
                return status;
            }
        }

        /* x(t + h) = x(t) + h * sum_j b_j * k_j */
        combineImplicitStages(model, model->states, start, tableau->b, stages, h);
    }

    model->time = t0 + h;
    return SIM_OK;
}

/***************************************************
 * Rosenbrock methods
 ***************************************************/

/* Coefficient alpha_ij or gamma_ij of a Rosenbrock method, i and j counted from 0 */
static double rosenbrockCoefficient(const double* table, size_t stages, size_t i, size_t j)
{
    return table[i * stages + j];
}

/**
 * The coefficients of a Rosenbrock method in the form a step computes with
 * (Hairer, Wanner, Solving ODEs II, section IV.7): with the stage
 * increments u_i = sum_(j<=i) gamma_ij*k_j (u = Gamma*k), the stages need no
 * product of the Jacobian with a vector:
 *
 *     (I/(h*gamma) - J) * u_i = f(t + alpha_i*h, x + sum_(j<i) a_ij*u_j)
 *                               + sum_(j<i) (c_ij/h)*u_j + gamma_i*h*df/dt
 *     x(t + h) = x(t) + sum_j m_j*u_j
 *
 * with A = alpha*Gamma^-1, C = diag(1/gamma) - Gamma^-1, m = b*Gamma^-1 (and
 * mHat = bHat*Gamma^-1 for the error estimate)
 */
typedef struct {
    double a[ROSENBROCK_MAX_STAGES * ROSENBROCK_MAX_STAGES];  /* strictly lower, row-major */
    double c[ROSENBROCK_MAX_STAGES * ROSENBROCK_MAX_STAGES];  /* strictly lower, row-major */
    double m[ROSENBROCK_MAX_STAGES];
    double mHat[ROSENBROCK_MAX_STAGES];
    double alphaSum[ROSENBROCK_MAX_STAGES];  /* alpha_i = sum_j alpha_ij: the stage times */
    double gammaSum[ROSENBROCK_MAX_STAGES];  /* gamma_i = sum_(j<=i) gamma_ij: the weights of df/dt */
} rosenbrockForm;

/**
 * Implementation notes for transformRosenbrockMethod():
 * - Gamma is lower triangular with gamma on the diagonal, so its inverse is
 *   too, found column by column by forward substitution
 * - Fixed-size arrays of ROSENBROCK_MAX_STAGES (the checks refuse more
 *   stages): no variable-length array and no allocation
 * - mHat stays 0 for a method without embedded weights (a fixed step)
 */
static void transformRosenbrockMethod(const rosenbrockMethod* method, rosenbrockForm* form)
{
    size_t s = method->stages;
    double inverse[ROSENBROCK_MAX_STAGES * ROSENBROCK_MAX_STAGES] = { 0.0 };

    for (size_t j = 0; j < s; j++) {
        inverse[j * s + j] = 1.0 / rosenbrockCoefficient(method->gamma, s, j, j);
        for (size_t i = j + 1; i < s; i++) {
            double sum = 0.0;
            for (size_t k = j; k < i; k++) {
                sum += rosenbrockCoefficient(method->gamma, s, i, k) * inverse[k * s + j];
            }
            inverse[i * s + j] = -sum / rosenbrockCoefficient(method->gamma, s, i, i);
        }
    }

    memset(form, 0, sizeof(*form));
    for (size_t i = 0; i < s; i++) {
        for (size_t j = 0; j < i; j++) {
            double sum = 0.0;
            for (size_t k = j; k < i; k++) {
                sum += rosenbrockCoefficient(method->alpha, s, i, k) * inverse[k * s + j];
            }
            form->a[i * s + j] = sum;
            form->c[i * s + j] = -inverse[i * s + j];
        }
        for (size_t j = 0; j < s; j++) {
            form->alphaSum[i] += rosenbrockCoefficient(method->alpha, s, i, j);
            form->gammaSum[i] += rosenbrockCoefficient(method->gamma, s, i, j);
        }
    }
    for (size_t j = 0; j < s; j++) {
        for (size_t i = j; i < s; i++) {
            form->m[j] += method->b[i] * inverse[i * s + j];
            if (method->bHat) {
                form->mHat[j] += method->bHat[i] * inverse[i * s + j];
            }
        }
    }
}

/**
 * The checks of a Rosenbrock step that come before anything is changed: the
 * coefficients describe a Rosenbrock method with one gamma, and the instance
 * has the work memory for it and the work memory of the Jacobian. A step
 * with step-size control (adaptive) also needs an embedded method and the
 * integrator state for the step-size guess
 */
static simStatus checkRosenbrockMethod(modelInstance* model, const rosenbrockMethod* method, bool adaptive)
{
    if (!method || method->stages == 0 || !method->alpha || !method->gamma || !method->b) {
        return modelError(model, "The Rosenbrock method is missing or incomplete: it needs at least one stage and "
                                 "the coefficients alpha, gamma and b.");
    }

    size_t s = method->stages;
    if (s > ROSENBROCK_MAX_STAGES) {
        return modelError(model, "The Rosenbrock method has %zu stages, more than the %d a step can take.", s,
                          ROSENBROCK_MAX_STAGES);
    }

    double gamma = rosenbrockCoefficient(method->gamma, s, 0, 0);
    if (!(isfinite(gamma) && gamma > 0.0)) {
        return modelError(model, "The Rosenbrock method has gamma = %.16g, but gamma must be greater than 0.", gamma);
    }
    for (size_t i = 0; i < s; i++) {
        if (rosenbrockCoefficient(method->gamma, s, i, i) != gamma) {
            return modelError(model, "The Rosenbrock method has gamma_ii = %.16g in row %zu (counted from 1), but "
                                     "every stage must have the same gamma_ii = %.16g.",
                              rosenbrockCoefficient(method->gamma, s, i, i), i + 1, gamma);
        }
        for (size_t j = i; j < s; j++) {
            if (rosenbrockCoefficient(method->alpha, s, i, j) != 0.0) {
                return modelError(model, "The Rosenbrock method is not linearly implicit: alpha_ij in row %zu, "
                                         "column %zu (counted from 1) is %.16g, but must be 0 on and above the "
                                         "diagonal.", i + 1, j + 1, rosenbrockCoefficient(method->alpha, s, i, j));
            }
            if (j > i && rosenbrockCoefficient(method->gamma, s, i, j) != 0.0) {
                return modelError(model, "The Rosenbrock method is not linearly implicit: gamma_ij in row %zu, "
                                         "column %zu (counted from 1) is %.16g, but must be 0 above the diagonal.",
                                  i + 1, j + 1, rosenbrockCoefficient(method->gamma, s, i, j));
            }
        }
    }

    if (adaptive && (!method->bHat || method->embeddedOrder < 1)) {
        return modelError(model, "The Rosenbrock method has no embedded method: set .bHat and .embeddedOrder for "
                                 "the error estimate of an adaptive step.");
    }

    const integratorDef* integrator = model->def->integrator;
    if (model->integrator && model->integrator->firstSameAsLast) {
        return modelError(model, "The integrator is marked firstSameAsLast, but a Rosenbrock step does not leave "
                                 "the derivatives at its end.");
    }
    if (model->def->numberOfStates == 0) {
        return SIM_OK;
    }

    size_t available = integrator ? integrator->scratchVectors : 0;
    size_t needed = ROSENBROCK_SCRATCH_VECTORS(s);
    if (needed > available) {
        return modelError(model, "A Rosenbrock method of %zu stages needs %zu vectors of work memory, but the "
                                 "instance has %zu: set .scratchVectors = ROSENBROCK_SCRATCH_VECTORS(%zu) in the "
                                 "descriptor of the model's integrator.", s, needed, available, s);
    }
    size_t state = integrator ? integrator->sizeOfState : 0;
    if (adaptive && state < sizeof(embeddedRungeKuttaState)) {
        return modelError(model, "A Rosenbrock step keeps its step size in the integrator state, but the instance "
                                 "has %zu bytes of it: set .sizeOfState = sizeof(embeddedRungeKuttaState) in the "
                                 "descriptor of the model's integrator.", state);
    }
    if (!model->jacobian || !model->iterationMatrix || !model->pivots || !model->timeDerivative) {
        return modelError(model, "A Rosenbrock step needs the work memory of the Jacobian: set .needsJacobian = "
                                 "true in the descriptor of the model's integrator.");
    }
    return SIM_OK;
}

/**
 * Implementation notes for rosenbrockAttempt():
 * - One attempt of length h from the start in the work memory (the states
 *   in scratch[0], f in scratch[1]) with the Jacobian and df/dt of the start
 * - The matrix I/(h*gamma) - J is decomposed once in model->iterationMatrix,
 *   so model->jacobian stays for a repeated attempt
 * - A singular matrix sets *singular, and the stages are not evaluated: the
 *   adaptive step rejects the attempt (a shorter step changes the matrix),
 *   the fixed step is discarded
 * - The first stage is at the start (alpha_1 = 0, no earlier stages), so its
 *   f is the one simulateTo() evaluated; the others are evaluated with
 *   evaluateDerivatives() at t + alpha_i*h
 * - The stage increments u_i are in scratch[2 ...]; on return the states
 *   hold the solution, and *error its estimated error in the scaled RMS norm
 *   of the embedded methods. A NULL error skips the estimate (a fixed step);
 *   the solution is computed the same way, bit for bit
 */
static simStatus rosenbrockAttempt(modelInstance* model, const rosenbrockMethod* method, const rosenbrockForm* form,
                                   double t0, double h, double rtol, bool* singular, double* error)
{
    size_t nx = model->def->numberOfStates;
    size_t s = method->stages;
    double gamma = rosenbrockCoefficient(method->gamma, s, 0, 0);
    const double* start = model->scratch;
    const double* firstStage = model->scratch + nx;
    double* matrix = model->iterationMatrix;

    for (size_t i = 0; i < nx; i++) {
        for (size_t j = 0; j < nx; j++) {
            matrix[i * nx + j] = ((i == j) ? 1.0 / (h * gamma) : 0.0) - model->jacobian[i * nx + j];
        }
    }
    model->statistics.total.decompositions++;
    *singular = luDecompose(nx, matrix, model->pivots) < nx;
    if (*singular) {
        return SIM_OK;
    }

    for (size_t i = 0; i < s; i++) {
        double* u = model->scratch + (2 + i) * nx;
        const double* f = firstStage;
        if (i > 0) {
            for (size_t k = 0; k < nx; k++) {
                double sum = 0.0;
                for (size_t j = 0; j < i; j++) {
                    if (form->a[i * s + j] != 0.0) {
                        sum += form->a[i * s + j] * model->scratch[(2 + j) * nx + k];
                    }
                }
                model->states[k] = start[k] + sum;
            }
            model->time = t0 + form->alphaSum[i] * h;
            simStatus status = evaluateDerivatives(model);
            if (status != SIM_OK) {
                return status;
            }
            f = model->stateDerivatives;
        }

        for (size_t k = 0; k < nx; k++) {
            double sum = f[k] + h * form->gammaSum[i] * model->timeDerivative[k];
            for (size_t j = 0; j < i; j++) {
                if (form->c[i * s + j] != 0.0) {
                    sum += (form->c[i * s + j] / h) * model->scratch[(2 + j) * nx + k];
                }
            }
            u[k] = sum;
        }
        luSolve(nx, matrix, model->pivots, u);
    }

    double sum = 0.0;
    for (size_t k = 0; k < nx; k++) {
        double solution = 0.0;
        double estimate = 0.0;
        for (size_t j = 0; j < s; j++) {
            double increment = model->scratch[(2 + j) * nx + k];
            solution += form->m[j] * increment;
            estimate += (form->m[j] - form->mHat[j]) * increment;
        }
        model->states[k] = start[k] + solution;
        if (error) {
            double scaled = estimate / errorScale(model, k, rtol, fmax(fabs(start[k]), fabs(model->states[k])));
            sum += scaled * scaled;
        }
    }
    if (error) {
        *error = sqrt(sum / (double)nx);
    }
    return SIM_OK;
}

/* The first index of a vector that is not finite, or n */
static size_t firstNonFinite(const double* values, size_t n)
{
    size_t k = 0;
    while (k < n && isfinite(values[k])) {
        k++;
    }
    return k;
}

/**
 * Implementation notes for rosenbrockPrologue():
 * - What a Rosenbrock step does before its attempts, with a step-size
 *   control (rosenbrockStep()) or without (rosenbrockFixedStep()); the
 *   checks have passed and the model has states
 * - f at the start comes from simulateTo(); if it is not finite, no step
 *   size can help, so the step is discarded at once. The same holds for the
 *   Jacobian and df/dt, which are evaluated once per step at the start and
 *   serve every attempt. They take that f as f at the unperturbed point
 *   (evaluate...WithCurrentDerivatives()) instead of evaluating it twice
 *   more, and leave the states, the time and f as they were
 * - The states at the start and f there are saved in scratch[0] and
 *   scratch[1], where rosenbrockAttempt() reads them
 */
static simStatus rosenbrockPrologue(modelInstance* model, const rosenbrockMethod* method, rosenbrockForm* form)
{
    const modelDefinition* def = model->def;
    size_t nx = def->numberOfStates;
    double t0 = model->time;

    size_t failed = firstNonFinite(model->stateDerivatives, nx);
    if (failed < nx) {
        return modelDiscard(model, "The derivative of state '%s' is not finite at t = %.16g, where the step "
                                   "starts.", modelStateName(def, failed), t0);
    }

    memcpy(model->scratch, model->states, nx * sizeof(double));
    memcpy(model->scratch + nx, model->stateDerivatives, nx * sizeof(double));

    simStatus status = SIM_OK;
    if ((status = evaluateJacobianWithCurrentDerivatives(model)) != SIM_OK ||
        (status = evaluateTimeDerivativeWithCurrentDerivatives(model)) != SIM_OK) {
        return status;
    }
    if (firstNonFinite(model->jacobian, nx * nx) < nx * nx) {
        return modelDiscard(model, "The Jacobian of the state equation is not finite at t = %.16g, where the step "
                                   "starts.", t0);
    }
    if ((failed = firstNonFinite(model->timeDerivative, nx)) < nx) {
        return modelDiscard(model, "The time derivative of the derivative of state '%s' is not finite at t = %.16g, "
                                   "where the step starts.", modelStateName(def, failed), t0);
    }

    transformRosenbrockMethod(method, form);
    return SIM_OK;
}

/**
 * Implementation notes for rosenbrockStep():
 * - All checks come first, so a refused step changes nothing
 * - Then rosenbrockPrologue(): f, the Jacobian and df/dt at the start
 * - The step-size control is the one of embeddedRungeKuttaStep() (shared
 *   helpers): Hairer's starting step size, the guess in
 *   model->integratorState, the factors and the smallest step
 * - A rejected attempt restores the states, f at the start (the starting
 *   step size and the next attempt use it) and the time; a singular matrix
 *   counts as an error of infinity, and so does a stage that cannot be
 *   evaluated (SIM_DISCARD), with the message rules of
 *   embeddedRungeKuttaStep(). Only SIM_ERROR of a stage is returned at once
 * - A failure of the prologue is returned at once: it is at the start, or
 *   at a point of the finite differences, which a shorter step does not move
 */
simStatus rosenbrockStep(modelInstance* model, const rosenbrockMethod* method, double hMax, double* hTaken)
{
    simStatus status = checkRosenbrockMethod(model, method, true);
    if (status != SIM_OK) {
        return status;
    }

    size_t nx = model->def->numberOfStates;
    double t0 = model->time;

    if (nx == 0) {
        model->time = t0 + hMax;
        *hTaken = hMax;
        return SIM_OK;
    }

    rosenbrockForm form;
    if ((status = rosenbrockPrologue(model, method, &form)) != SIM_OK) {
        return status;
    }
    const double* start = model->scratch;
    const double* firstStage = model->scratch + nx;

    embeddedRungeKuttaState* memory = model->integratorState;
    double rtol = relativeTolerance(model);
    double exponent = 1.0 / (double)(method->embeddedOrder + 1);
    double h = 0.0;
    if ((status = firstAttemptStepSize(model, method->embeddedOrder, hMax, rtol, &h)) != SIM_OK) {
        return status;
    }

    bool rejected = false;
    bool discarded = false;  /* an attempt of this step had a stage that could not be evaluated */
    for (;;) {
        double error = 0.0;
        bool singular = false;
        status = rosenbrockAttempt(model, method, &form, t0, h, rtol, &singular, &error);
        if (status == SIM_ERROR) {
            return status;
        }
        bool stageFailed = (status != SIM_OK);
        discarded = discarded || stageFailed;
        if (singular || stageFailed) {
            error = INFINITY;
        }

        if (error <= 1.0) {
            if (discarded) {
                model->message[0] = '\0';
            }
            memory->stepSizeGuess = nextStepSizeGuess(memory, h, hMax, error, exponent, rejected);
            model->time = t0 + h;
            *hTaken = h;
            return SIM_OK;
        }

        /* Rejected: back to the start, try again with a smaller step */
        model->statistics.total.rejectedSteps++;
        memcpy(model->states, start, nx * sizeof(double));
        memcpy(model->stateDerivatives, firstStage, nx * sizeof(double));
        model->time = t0;
        rejected = true;

        h *= rejectedStepFactor(error, exponent);
        double smallest = smallestStepSize(t0);
        if (h < smallest) {
            return stepSizeUnderflow(model, smallest, t0, error, stageFailed);
        }
    }
}

/**
 * Implementation notes for rosenbrockFixedStep():
 * - The checks of rosenbrockStep() without those of the step-size control
 *   (embedded weights, integrator state), then rosenbrockPrologue()
 * - One attempt of length h, without an error estimate: a fixed number of
 *   evaluations of f, no iteration and no rejection
 * - A singular matrix is a failure of the step, which has no shorter step to
 *   try: discarded (a shorter communication step changes the matrix)
 */
simStatus rosenbrockFixedStep(modelInstance* model, const rosenbrockMethod* method, double h)
{
    simStatus status = checkRosenbrockMethod(model, method, false);
    if (status != SIM_OK) {
        return status;
    }

    double t0 = model->time;
    if (model->def->numberOfStates == 0) {
        model->time = t0 + h;
        return SIM_OK;
    }

    rosenbrockForm form;
    if ((status = rosenbrockPrologue(model, method, &form)) != SIM_OK) {
        return status;
    }

    bool singular = false;
    if ((status = rosenbrockAttempt(model, method, &form, t0, h, 0.0, &singular, NULL)) != SIM_OK) {
        return status;
    }
    if (singular) {
        return modelDiscard(model, "The matrix I/(h*gamma) - J of the step of %.16g is singular at t = %.16g, where "
                                   "the step starts.", h, t0);
    }
    model->time = t0 + h;
    return SIM_OK;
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

/***************************************************
 * Backward Euler
 ***************************************************/

static const double BACKWARD_EULER_ONE[] = { 1.0 };

const butcherTableau BACKWARD_EULER_TABLEAU = {
    .stages = ARRAY_LEN(BACKWARD_EULER_ONE),
    .a      = BACKWARD_EULER_ONE,
    .b      = BACKWARD_EULER_ONE,
    .c      = BACKWARD_EULER_ONE,
};

static simStatus backwardEulerStep(modelInstance* model, double hMax, double* hTaken)
{
    *hTaken = hMax;
    return diagonallyImplicitRungeKuttaStep(model, &BACKWARD_EULER_TABLEAU, hMax);
}

const integratorDef BACKWARD_EULER = {
    .name           = "Backward Euler",
    .step           = backwardEulerStep,
    .scratchVectors = DIAGONALLY_IMPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(ARRAY_LEN(BACKWARD_EULER_ONE)),
    .order          = 1,
    .needsJacobian  = true,
};

/***************************************************
 * ROS34PW2
 ***************************************************/

/* J. Rang, L. Angermann, "New Rosenbrock W-methods of order 3 for partial
   differential algebraic equations of index 1", BIT Numer. Math. 45 (2005)
   761-787. The coefficients as PETSc registers them (TSROSWRA34PW2,
   src/ts/impls/rosw/rosw.c): alpha strictly lower triangular, gamma lower
   triangular with gamma = 0.43586652150845900 on the diagonal */
static const double ROS34PW2_ALPHA[] = {
    0.0,                    0.0,                     0.0, 0.0,
    8.7173304301691801e-01, 0.0,                     0.0, 0.0,
    8.4457060015369423e-01, -1.1299064236484185e-01, 0.0, 0.0,
    0.0,                    0.0,                     1.0, 0.0,
};
static const double ROS34PW2_GAMMA[] = {
    4.3586652150845900e-01,  0.0,                     0.0,                    0.0,
    -8.7173304301691801e-01, 4.3586652150845900e-01,  0.0,                    0.0,
    -9.0338057013044082e-01, 5.4180672388095326e-02,  4.3586652150845900e-01, 0.0,
    2.4212380706095346e-01,  -1.2232505839045147e+00, 5.4526025533510214e-01, 4.3586652150845900e-01,
};
static const double ROS34PW2_B[] = {
    2.4212380706095346e-01, -1.2232505839045147e+00, 1.5452602553351020e+00, 4.3586652150845900e-01,
};
static const double ROS34PW2_B_HAT[] = {
    3.7810903145819369e-01, -9.6042292212423178e-02, 5.0000000000000000e-01, 2.1793326075422950e-01,
};

const rosenbrockMethod ROS34PW2_METHOD = {
    .stages        = ARRAY_LEN(ROS34PW2_B),
    .alpha         = ROS34PW2_ALPHA,
    .gamma         = ROS34PW2_GAMMA,
    .b             = ROS34PW2_B,
    .bHat          = ROS34PW2_B_HAT,
    .embeddedOrder = 2,
};

static simStatus ros34pw2Step(modelInstance* model, double hMax, double* hTaken)
{
    return rosenbrockStep(model, &ROS34PW2_METHOD, hMax, hTaken);
}

const integratorDef ROS34PW2 = {
    .name           = "ROS34PW2",
    .step           = ros34pw2Step,
    .scratchVectors = ROSENBROCK_SCRATCH_VECTORS(ARRAY_LEN(ROS34PW2_B)),
    .order          = 3,
    .adaptive       = true,
    .sizeOfState    = sizeof(embeddedRungeKuttaState),
    .needsJacobian  = true,
};

static simStatus ros34pw2FixedStep(modelInstance* model, double hMax, double* hTaken)
{
    *hTaken = hMax;
    return rosenbrockFixedStep(model, &ROS34PW2_METHOD, hMax);
}

const integratorDef ROS34PW2_FIXED = {
    .name           = "ROS34PW2, fixed step",
    .step           = ros34pw2FixedStep,
    .scratchVectors = ROSENBROCK_SCRATCH_VECTORS(ARRAY_LEN(ROS34PW2_B)),
    .order          = 3,
    .needsJacobian  = true,
};

/***************************************************
 * Linearly implicit Euler
 ***************************************************/

/* The Rosenbrock method of one stage with gamma = 1: (I - h*J) * k =
   h * f + h^2 * df/dt, x(t + h) = x(t) + k */
static const double LINEARLY_IMPLICIT_EULER_ALPHA[] = { 0.0 };
static const double LINEARLY_IMPLICIT_EULER_GAMMA[] = { 1.0 };
static const double LINEARLY_IMPLICIT_EULER_B[] = { 1.0 };

const rosenbrockMethod LINEARLY_IMPLICIT_EULER_METHOD = {
    .stages = ARRAY_LEN(LINEARLY_IMPLICIT_EULER_B),
    .alpha  = LINEARLY_IMPLICIT_EULER_ALPHA,
    .gamma  = LINEARLY_IMPLICIT_EULER_GAMMA,
    .b      = LINEARLY_IMPLICIT_EULER_B,
};

static simStatus linearlyImplicitEulerStep(modelInstance* model, double hMax, double* hTaken)
{
    *hTaken = hMax;
    return rosenbrockFixedStep(model, &LINEARLY_IMPLICIT_EULER_METHOD, hMax);
}

const integratorDef LINEARLY_IMPLICIT_EULER = {
    .name           = "Linearly implicit Euler",
    .step           = linearlyImplicitEulerStep,
    .scratchVectors = ROSENBROCK_SCRATCH_VECTORS(ARRAY_LEN(LINEARLY_IMPLICIT_EULER_B)),
    .order          = 1,
    .needsJacobian  = true,
};
