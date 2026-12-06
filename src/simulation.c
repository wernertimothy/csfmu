#include <float.h>
#include <math.h>
#include "simulation.h"
#include "evaluate.h"

/* Tolerance on the number of integration steps: absorbs rounding in
   (tEnd - t) / maxStepSize, so that 0.3 / 0.1 gives 3 steps and not 4 */
#define SUBSTEP_TOLERANCE 1e-9

/* Largest number of integration steps of one call */
#define MAX_NUMBER_OF_SUBSTEPS 1e9

/* Allowed deviation of model->time from t + h after an integration step,
   as a fraction of the step size h (beyond rounding, see timeRoundingTolerance()) */
#define INTEGRATOR_TIME_FRACTION 1e-6

/* A sample hit within this fraction of the sample time (or within rounding,
   if that is more) of a point in time counts as being at that point: at the
   start of a call it is processed there, at the end it is left to the next
   call. It absorbs the rounding of masters that add up their step sizes */
#define SAMPLE_HIT_FRACTION 1e-9

double timeRoundingTolerance(double time)
{
    return 8.0 * DBL_EPSILON * fmax(1.0, fabs(time));
}

/**
 * Ends a simulation that failed with the given status: a numerical failure
 * (SIM_DISCARD) restores the model data of the start, an error keeps the
 * values for diagnosis
 */
static simStatus endFailed(modelInstance* model, simStatus status)
{
    if (status == SIM_DISCARD) {
        restoreModelData(model, model->stepStart);
    }
    return status;
}

/**
 * Name of an integrator for messages
 */
static const char* integratorName(const integratorDef* integrator)
{
    return (integrator->name && integrator->name[0] != '\0') ? integrator->name : "(unnamed)";
}

/**
 * Gives a failed integration step a reason if the integrator gave none, so
 * that the caller can report something, and ends the simulation with its
 * status
 */
static simStatus stepFailed(modelInstance* model, const integratorDef* integrator, simStatus status,
                            double stepStart)
{
    if (model->message[0] == '\0') {
        const char* format = "The integrator '%s' could not take the step from t = %.16g.";
        if (status == SIM_DISCARD) {
            modelDiscard(model, format, integratorName(integrator), stepStart);
        } else {
            modelError(model, format, integratorName(integrator), stepStart);
        }
    }
    return endFailed(model, status);
}

/**
 * Checks the end of an integration step that took stepTaken from stepStart:
 * the integrator contract (model->time at the end, up to rounding) and the
 * states. Returns SIM_OK, SIM_ERROR for a broken contract (no rollback) or
 * SIM_DISCARD for a state that is not finite (rolled back to the start)
 */
static simStatus checkStepEnd(modelInstance* model, const integratorDef* integrator, double stepStart,
                              double stepTaken)
{
    const modelDefinition* def = model->def;

    double expectedTime = stepStart + stepTaken;
    if (!(fabs(model->time - expectedTime) <=
          fmax(INTEGRATOR_TIME_FRACTION * stepTaken, timeRoundingTolerance(expectedTime)))) {
        return modelError(model, "The integrator '%s' left model->time at %.16g instead of %.16g (t + h). "
                                 "See the integrator contract in include/integrator.h.",
                          integratorName(integrator), model->time, expectedTime);
    }

    size_t failed = modelFirstNonFiniteState(model);
    if (failed < def->numberOfStates) {
        double failureTime = model->time;
        restoreModelData(model, model->stepStart);
        return modelDiscard(model, "State '%s' is not finite at t = %.16g.", modelStateName(def, failed),
                            failureTime);
    }
    return SIM_OK;
}

/**
 * Implementation notes for integrateFixed():
 * - The step size is (tEnd - t) / N, so the integrated length equals the
 *   advance of the clock exactly; the start of step k is t + k * h from the
 *   integer k, so rounding does not add up
 * - The derivatives are evaluated at the start of every step (they are valid
 *   for this call only: the caller may change inputs or parameters between
 *   calls, and the model cannot see writes through the block pointers)
 */
static simStatus integrateFixed(modelInstance* model, double start, double numberOfSteps, double stepSize)
{
    const integratorDef* integrator = model->integrator;

    for (size_t k = 0; k < (size_t)numberOfSteps; k++) {
        double subStepStart = start + (double)k * stepSize;
        model->time = subStepStart;

        simStatus status = evaluateDerivatives(model);
        if (status != SIM_OK) {
            return endFailed(model, status);
        }
        double stepTaken = 0.0;
        status = integrator->step(model, stepSize, &stepTaken);
        if (status != SIM_OK) {
            return stepFailed(model, integrator, status, subStepStart);
        }

        /* The integrator contract: a fixed-step method takes the whole step */
        if (!(stepTaken == stepSize)) {
            return modelError(model, "The integrator '%s' took a step of %.16g instead of %.16g. See the "
                                     "integrator contract in include/integrator.h.", integratorName(integrator),
                              stepTaken, stepSize);
        }
        if ((status = checkStepEnd(model, integrator, subStepStart, stepTaken)) != SIM_OK) {
            return status;
        }
    }
    return SIM_OK;
}

/**
 * Implementation notes for integrateAdaptive():
 * - Every step is offered hMax = min(maxStepSize, tEnd - t), so no step goes
 *   beyond maxStepSize or tEnd, and the integrator chooses how much of it to
 *   take. A step that takes all that remains ends exactly at tEnd
 * - The clock is the sum of the steps taken (an adaptive method has no grid);
 *   it is never moved past tEnd
 * - The derivatives are evaluated at the start of the first step of the
 *   call, and of every step if the method is not first same as last. Within
 *   one call the last stage of a first-same-as-last method is f at the start
 *   of the next step: the next step starts at t + hTaken, which is how the
 *   method computes the time of its last stage (t + 1 * h)
 * - A method that never reaches tEnd (more than MAX_NUMBER_OF_SUBSTEPS
 *   steps) is a numerical failure: rolled back, the caller may retry
 */
static simStatus integrateAdaptive(modelInstance* model, double start, double tEnd)
{
    const modelDefinition* def = model->def;
    const integratorDef* integrator = model->integrator;
    double t = start;
    double numberOfSteps = 0.0;

    while (t < tEnd) {
        if (numberOfSteps >= MAX_NUMBER_OF_SUBSTEPS) {
            restoreModelData(model, model->stepStart);
            return modelDiscard(model, "The integrator '%s' took %.0f steps from t = %.16g and did not reach "
                                       "t = %.16g.", integratorName(integrator), MAX_NUMBER_OF_SUBSTEPS, start,
                                tEnd);
        }

        double remaining = tEnd - t;
        double maxStep = fmin(def->maxStepSize, remaining);
        model->time = t;

        simStatus status = SIM_OK;
        if (numberOfSteps == 0.0 || !integrator->firstSameAsLast) {
            if ((status = evaluateDerivatives(model)) != SIM_OK) {
                return endFailed(model, status);
            }
        }
        double stepTaken = 0.0;
        status = integrator->step(model, maxStep, &stepTaken);
        if (status != SIM_OK) {
            return stepFailed(model, integrator, status, t);
        }

        /* The integrator contract: an adaptive method takes a part of the step */
        if (!(stepTaken > 0.0 && stepTaken <= maxStep)) {
            return modelError(model, "The integrator '%s' took a step of %.16g, but an adaptive step must be "
                                     "greater than 0 and at most %.16g. See the integrator contract in "
                                     "include/integrator.h.", integratorName(integrator), stepTaken, maxStep);
        }
        if ((status = checkStepEnd(model, integrator, t, stepTaken)) != SIM_OK) {
            return status;
        }

        t = (stepTaken == remaining) ? tEnd : fmin(t + stepTaken, tEnd);
        numberOfSteps += 1.0;
    }
    return SIM_OK;
}

/**
 * Cuts the interval [start, end] into integration steps as the model's
 * integrator needs them (see simulateTo() in simulation.h): fixed-step
 * methods into N equal steps of at most maxStepSize, adaptive methods as
 * their error estimate allows. Every part between two sample hits is such an
 * interval of its own; without sample hits the whole interval is one
 */
static simStatus integrateInterval(modelInstance* model, double start, double end)
{
    if (model->integrator->adaptive) {
        return integrateAdaptive(model, start, end);
    }

    double length = end - start;
    double numberOfSteps = 0.0;
    if (length > 0.0) {
        numberOfSteps = fmax(1.0, ceil(length / model->def->maxStepSize - SUBSTEP_TOLERANCE));
    }
    double stepSize = (numberOfSteps > 0.0) ? length / numberOfSteps : 0.0;
    return integrateFixed(model, start, numberOfSteps, stepSize);
}

/**
 * Time of the sample hit with index k, computed from the integer k so that
 * rounding does not add up
 */
static double sampleHitTime(const modelDefinition* def, int64_t k)
{
    return def->sampleOffset + (double)k * def->sampleTime;
}

/**
 * Distance within which a sample hit counts as being at the given time
 */
static double sampleHitTolerance(const modelDefinition* def, double time)
{
    return fmax(SAMPLE_HIT_FRACTION * def->sampleTime, timeRoundingTolerance(time));
}

/**
 * Index of the first sample hit that is not before the given time (up to the
 * tolerance). The division gives it up to rounding; the loops correct that.
 * The caller has checked that the time resolves the sample time, so the
 * quotient fits into int64_t (it is below 1 / (16 * DBL_EPSILON) + 1)
 */
static int64_t firstSampleIndex(const modelDefinition* def, double time)
{
    double earliest = time - sampleHitTolerance(def, time);
    int64_t k = (int64_t)ceil((time - def->sampleOffset) / def->sampleTime);
    while (sampleHitTime(def, k - 1) >= earliest) {
        k--;
    }
    while (sampleHitTime(def, k) < earliest) {
        k++;
    }
    return k;
}

/**
 * Processes the sample hit model->nextSampleIndex at model->time: the outputs
 * and locals with the values before the update (which the update may read),
 * then the model's discrete update. A failed update ends the simulation like
 * a failed integration step (SIM_DISCARD rolls back to the start of the call)
 */
static simStatus processSampleHit(modelInstance* model)
{
    const modelDefinition* def = model->def;
    double hitTime = model->time;

    model->getOutputs(model);

    simStatus status = def->discreteUpdate(model);
    if (status != SIM_OK) {
        if (model->message[0] == '\0') {
            const char* format = "The discrete update at t = %.16g failed.";
            if (status == SIM_DISCARD) {
                modelDiscard(model, format, hitTime);
            } else {
                modelError(model, format, hitTime);
            }
        }
        return endFailed(model, status);
    }

    size_t failed = modelFirstNonFiniteDiscreteState(model);
    if (failed < def->numberOfVariables) {
        restoreModelData(model, model->stepStart);
        return modelDiscard(model, "Discrete state '%s' is not finite at t = %.16g.", def->variables[failed].name,
                            hitTime);
    }

    model->nextSampleIndex++;
    return SIM_OK;
}

/**
 * Checks the sample time of a model with a discrete update for a simulation
 * from start to tEnd. Returns SIM_OK or the result of modelError()
 */
static simStatus checkSampling(modelInstance* model, double start, double tEnd)
{
    const modelDefinition* def = model->def;

    if (!(isfinite(def->sampleTime) && def->sampleTime > 0.0)) {
        return modelError(model, "The model has a discreteUpdate, but its sampleTime %.16g is not greater than 0 "
                                 "and finite.", def->sampleTime);
    }
    if (!(isfinite(def->sampleOffset) && def->sampleOffset >= 0.0 && def->sampleOffset < def->sampleTime)) {
        return modelError(model, "The sampleOffset %.16g of the model is not in [0, sampleTime = %.16g).",
                          def->sampleOffset, def->sampleTime);
    }

    /* Two hits must not be equal within the tolerance */
    double latest = fmax(fabs(start), fabs(tEnd));
    if (!(2.0 * sampleHitTolerance(def, latest) < def->sampleTime)) {
        return modelError(model, "The time %.16g is too large to resolve the sample time %.16g.", latest,
                          def->sampleTime);
    }
    return SIM_OK;
}

/**
 * Implementation notes for simulateTo():
 * - All checks that can refuse the call come before saveModelData(), so a
 *   refused call changes nothing. The number of steps of at most maxStepSize
 *   is checked for every method: an adaptive one needs at least as many
 * - A step that fails passes its status on: SIM_DISCARD rolls back to the
 *   start (not to the last good step), SIM_ERROR keeps the values
 * - The integrator contract is a programming error when broken (SIM_ERROR,
 *   no rollback), a non-finite state or result a numerical one (SIM_DISCARD,
 *   rollback to the start)
 * - Sample hits: the index of the next hit is set before saveModelData(), so
 *   a rollback keeps it. A hit within the tolerance of the start (or one the
 *   clock has already passed, e.g. after a master's clock that differs from
 *   the model's within the wrapper's tolerance) is processed without
 *   integrating; a hit within the tolerance of tEnd is left to the next call.
 *   The integration then ends exactly at every hit, which is also where the
 *   next part starts (the clock is set to the hit, not to the integrator's
 *   time). Without a discrete update there is one part from the start to
 *   tEnd, cut into steps with the same arithmetic as before sample hits
 *   existed, so such models give the same results bit for bit
 */
simStatus simulateTo(modelInstance* model, double tEnd)
{
    const modelDefinition* def = model->def;
    const integratorDef* integrator = model->integrator;
    double start = model->time;
    model->message[0] = '\0';

    if (!integrator || !integrator->step) {
        return modelError(model, "The model has no integrator: set .integrator in its definition, "
                                 "e.g. .integrator = &RUNGE_KUTTA_4.");
    }

    if (!(isfinite(tEnd) && tEnd >= start)) {
        return modelError(model, "Cannot simulate from t = %.16g to t = %.16g: the end must be finite and not "
                                 "before the start.", start, tEnd);
    }
    if (!(def->maxStepSize > 0.0)) {
        return modelError(model, "maxStepSize must be greater than 0, not %.16g.", def->maxStepSize);
    }

    double length = tEnd - start;
    if (length > 0.0) {
        double numberOfSteps = fmax(1.0, ceil(length / def->maxStepSize - SUBSTEP_TOLERANCE));
        if (numberOfSteps > MAX_NUMBER_OF_SUBSTEPS) {
            return modelError(model, "The step from t = %.16g to t = %.16g needs more than %.0f integration steps "
                                     "of at most maxStepSize = %.16g.", start, tEnd, MAX_NUMBER_OF_SUBSTEPS,
                              def->maxStepSize);
        }
    }

    bool sampled = def->discreteUpdate != NULL;
    int64_t nextSample = 0;
    if (sampled) {
        simStatus status = checkSampling(model, start, tEnd);
        if (status != SIM_OK) {
            return status;
        }

        /* The hits before the end are processed in this call, and each one ends
           an integration interval: their number is bounded like the steps */
        nextSample = model->hasSampleIndex ? model->nextSampleIndex : firstSampleIndex(def, start);
        double firstHit = sampleHitTime(def, nextSample);
        double lastHit = tEnd - sampleHitTolerance(def, tEnd);
        if (firstHit < lastHit && floor((lastHit - firstHit) / def->sampleTime) + 1.0 > MAX_NUMBER_OF_SUBSTEPS) {
            return modelError(model, "The step from t = %.16g to t = %.16g passes more than %.0f sample hits of "
                                     "sampleTime = %.16g.", start, tEnd, MAX_NUMBER_OF_SUBSTEPS, def->sampleTime);
        }
    }

    /* The first call finds the next sample hit from its start time */
    if (sampled && !model->hasSampleIndex) {
        model->nextSampleIndex = nextSample;
        model->hasSampleIndex = true;
    }

    /* Remember the start to roll back a failed step */
    saveModelData(model, model->stepStart);

    /* The sample hits before tEnd, each at the end of an integration interval */
    double intervalStart = start;
    simStatus status = SIM_OK;
    if (sampled) {
        double lastHit = tEnd - sampleHitTolerance(def, tEnd);
        for (double hit = sampleHitTime(def, model->nextSampleIndex); hit < lastHit;
             hit = sampleHitTime(def, model->nextSampleIndex)) {
            if (hit > intervalStart + sampleHitTolerance(def, intervalStart)) {
                if ((status = integrateInterval(model, intervalStart, hit)) != SIM_OK) {
                    return status;
                }
                intervalStart = hit;
            }
            model->time = intervalStart;
            if ((status = processSampleHit(model)) != SIM_OK) {
                return status;
            }
        }
    }

    if ((status = integrateInterval(model, intervalStart, tEnd)) != SIM_OK) {
        return status;
    }

    /* The end, exactly; the outputs and locals are evaluated there */
    model->time = tEnd;
    model->getOutputs(model);

    size_t failedResult = modelFirstNonFiniteResult(model);
    if (failedResult < def->numberOfVariables) {
        const modelVariable* failed = &def->variables[failedResult];
        restoreModelData(model, model->stepStart);
        return modelDiscard(model, "%s '%s' is not finite at t = %.16g.", modelResultKind(failed), failed->name,
                            tEnd);
    }

    return SIM_OK;
}
