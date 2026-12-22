#include <float.h>
#include <math.h>
#include <string.h>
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

/* A time event within this fraction of max(1, |t|) of a point in time counts
   as being at that point: at the start of a call or at another event it is
   processed there, at the end it is left to the next call. It is the
   tolerance of the clock check of the FMI 2.0 wrapper, and like the one of
   the sample hits it absorbs the rounding of masters that add up their step
   sizes */
#define TIME_EVENT_FRACTION 1e-9

/* Largest number of event updates at one point in time: a model that keeps
   returning a time event that is not after the current time never gets on.
   Also the largest number of state events in a row that each lie within the
   tolerance of the time events of the one before (a Zeno guard) */
#define MAX_EVENT_ITERATIONS 1000

/* A state event is located to within max(STATE_EVENT_ABSOLUTE_TOLERANCE,
   STATE_EVENT_RELATIVE_TOLERANCE * |t|) of the time where an event indicator
   changes its domain */
#define STATE_EVENT_ABSOLUTE_TOLERANCE 1e-12
#define STATE_EVENT_RELATIVE_TOLERANCE 1e-11

/* Largest number of trial times of the location of one state event. The
   bracket halves at least every fourth trial, so this is not reached: it
   guards against a broken invariant */
#define MAX_LOCATION_ITERATIONS 1000

double timeRoundingTolerance(double time)
{
    return 8.0 * DBL_EPSILON * fmax(1.0, fabs(time));
}

/* saveModelData() and restoreModelData() within a call: the LU of dg/dw kept
   for the next solution of the algebraic equations is forgotten at every
   point the call can return to, so that a computation from such a point (a
   trial of the event location, the retry of a rejected attempt, a rollback)
   starts as the first pass from it started, and never depends on what was
   computed after it (see setAlgebraicJacobianReuse()). Whether the reuse is
   allowed stays as simulateTo() set it */
static void saveCallData(modelInstance* model, void* buffer)
{
    saveModelData(model, buffer);
    setAlgebraicJacobianReuse(model, model->reuseAlgebraicJacobian);
}

static void restoreCallData(modelInstance* model, const void* buffer)
{
    restoreModelData(model, buffer);
    setAlgebraicJacobianReuse(model, model->reuseAlgebraicJacobian);
}

/**
 * Ends a simulation that failed with the given status: a numerical failure
 * (SIM_DISCARD) restores the model data of the start, an error keeps the
 * values for diagnosis
 */
static simStatus endFailed(modelInstance* model, simStatus status)
{
    if (status == SIM_DISCARD) {
        restoreCallData(model, model->stepStart);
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
        restoreCallData(model, model->stepStart);
        return modelDiscard(model, "State '%s' is not finite at t = %.16g.", modelStateName(def, failed),
                            failureTime);
    }
    return SIM_OK;
}

/**
 * Distance within which a time event counts as being at the given time; a
 * state event uses it too for "at the same instant" and "at the end"
 */
static double timeEventTolerance(double time)
{
    return TIME_EVENT_FRACTION * fmax(1.0, fabs(time));
}

/***************************************************
 * State events
 ***************************************************/

/* What the check after an integration step found */
typedef enum {
    STATE_EVENT_NONE,     /* no event indicator changed its domain in the step */
    STATE_EVENT_LOCATED,  /* inside the interval, located or at the end of the step (EVENT_AT_STEP_END):
                             the model is at the event */
    STATE_EVENT_AT_END    /* a domain changed within the tolerance of the end of the interval:
                             the step is kept, and the event is due at the end */
} stateEventResult;

/* The integration loops and the trials of the location call each other */
static simStatus integrateFixed(modelInstance* model, double start, double end, double numberOfSteps,
                                double stepSize, bool checkEvents, double* reached, bool* stateEventDue);
static simStatus integrateAdaptive(modelInstance* model, double start, double end, bool checkEvents,
                                   double* reached, bool* stateEventDue);

/**
 * Width to which a state event at the given time is located
 */
static double stateEventTolerance(double time)
{
    return fmax(STATE_EVENT_ABSOLUTE_TOLERANCE, STATE_EVENT_RELATIVE_TOLERANCE * fabs(time));
}

/**
 * Tells whether the state events of the model are located (EVENT_LOCATE),
 * or processed at the end of the step in which a domain changed
 * (EVENT_AT_STEP_END, see eventLocationMode in model.h)
 */
static bool locatesStateEvents(const modelInstance* model)
{
    return model->def->eventLocation != EVENT_AT_STEP_END;
}

/**
 * Tells whether at least one of the event indicators z lies in another
 * domain (z_j > 0 or z_j <= 0) than its reference
 */
static bool domainsDiffer(const modelInstance* model, const double* z)
{
    for (size_t j = 0; j < model->def->numberOfEventIndicators; j++) {
        if ((z[j] > 0.0) != model->eventIndicatorReference[j]) {
            return true;
        }
    }
    return false;
}

/**
 * Takes the domains of the event indicators at model->time as the reference
 * and their values as the left end of the next bracket. Does nothing for a
 * model without event indicators. A non-finite indicator ends the simulation
 * (SIM_DISCARD, rolled back to the start of the call)
 */
static simStatus takeEventIndicatorReference(modelInstance* model)
{
    const modelDefinition* def = model->def;
    if (def->numberOfEventIndicators == 0) {
        return SIM_OK;
    }

    simStatus status = evaluateEventIndicators(model);
    if (status != SIM_OK) {
        return endFailed(model, status);
    }
    for (size_t j = 0; j < def->numberOfEventIndicators; j++) {
        model->eventIndicatorReference[j] = model->eventIndicators[j] > 0.0;
        model->eventIndicatorsLeft[j] = model->eventIndicators[j];
    }
    model->hasEventIndicatorReference = true;
    return SIM_OK;
}

/**
 * Integrates from the start of the current integration step (the model data
 * in model->eventStepStart, at time stepStart) exactly to trialTime, without
 * looking for state events: one step of a fixed-step method, and as many
 * steps of an adaptive one as its error estimate needs (usually one). The
 * clock ends exactly at trialTime
 */
static simStatus integrateTrial(modelInstance* model, double stepStart, double trialTime)
{
    restoreCallData(model, model->eventStepStart);

    double reached = trialTime;
    bool due = false;
    simStatus status = model->integrator->adaptive
                           ? integrateAdaptive(model, stepStart, trialTime, false, &reached, &due)
                           : integrateFixed(model, stepStart, trialTime, 1.0, trialTime - stepStart, false, &reached,
                                            &due);
    if (status == SIM_OK) {
        model->time = trialTime;
    }
    return status;
}

/**
 * Implementation notes for locateStateEvent():
 * - On entry the integration step from stepStart to stepEnd has changed the
 *   domain of at least one event indicator: model->eventStepStart holds the
 *   model data at stepStart and model->eventIndicatorsLeft the indicators
 *   there (in the reference domains), model->eventStepEnd the model data at
 *   stepEnd and model->eventIndicatorsRight the indicators there
 * - The bracket [left, right] has the reference domains at left and a
 *   changed domain at right. Every trial integrates from stepStart to its
 *   time (integrateTrial()), the integrator's own way, and moves one end
 * - The trial time is the Illinois variant of regula falsi for every
 *   indicator whose domain differs between the ends, the earliest of them
 *   (as CVODE does for several indicators):
 *       t = right - (right - left) * z_r / (z_r - alpha * z_l)
 *   alpha weighs an end down that stayed for two trials in a row (halves its
 *   value), so that neither end gets stuck
 * - A trial within half the tolerance of an end is moved inside by a tenth
 *   of the bracket (or by half the tolerance if the bracket is shorter than
 *   five tolerances), so that an indicator that is exactly 0 at an end still
 *   moves the bracket
 * - Except where the secant has converged: if that end is the last trial,
 *   and the last trial was the secant estimate itself (not moved inside, not
 *   a bisection), the trial is moved inside by half the tolerance only. If
 *   the event lies within half the tolerance of that end, this trial ends
 *   the location, so an indicator linear in time takes two trials. Every
 *   trial integrates the step again, so the location does not spend trials
 *   to confirm what the secant already found
 * - If the bracket has not halved over the last two trials, the next trial
 *   is its middle. Except once, where the weighting starts (the first two
 *   trials, or two in a row after a trial that kept the other end, have kept
 *   the same end) and its estimate lies at least half the tolerance inside
 *   both ends: then that estimate is the trial. Two trials that keep the same
 *   end usually leave the bracket longer than half, so without the exception
 *   the bisection would take the place of the weighted estimate every time,
 *   and a smooth indicator approached from one side would be located in
 *   rounds of two secant trials and a bisection, converging only linearly.
 *   An estimate within half the tolerance of an end would be moved inside by
 *   a tenth of the bracket instead, which does not halve it either: there the
 *   bisection stays
 * - The exception applies at most every second trial, as the weighting
 *   cannot start in two trials in a row, so the bracket halves at least
 *   every fourth trial, whatever the trials before were: a bracket of width h
 *   is located in at most about 4 * log2(h / tolerance) trials
 * - Ends when the bracket is not longer than the tolerance at its right end.
 *   The event is at the right end, where the indicator is already on its new
 *   side: the model is left there (its model data restored), and *eventTime
 *   is its time
 */
static simStatus locateStateEvent(modelInstance* model, double stepStart, double stepEnd, double* eventTime)
{
    size_t nz = model->def->numberOfEventIndicators;
    double* zLeft = model->eventIndicatorsLeft;
    double* zRight = model->eventIndicatorsRight;
    const void* rightData = model->eventStepEnd;
    double left = stepStart;
    double right = stepEnd;
    double alpha = 1.0;
    int side = 0;                 /* the last trial moved 1: the right end, 2: the left end */
    int previousSide = 0;         /* ... and the trial before it */
    double previousWidth = 0.0;   /* the width of the bracket before the last trial ... */
    double earlierWidth = 0.0;    /* ... and before the trial before it */
    double secantTrial = NAN;     /* the last trial, if it was the secant estimate itself */

    for (int iteration = 0; right - left > stateEventTolerance(right); iteration++) {
        if (iteration >= MAX_LOCATION_ITERATIONS) {
            return modelError(model, "The state event between t = %.16g and t = %.16g was not located within %d "
                                     "trials.", left, right, MAX_LOCATION_ITERATIONS);
        }
        double width = right - left;
        double tolerance = stateEventTolerance(right);

        /* Illinois: an end that stayed for two trials in a row counts half;
           the weighting starts where alpha is still 1 */
        bool weightingStarts = false;
        if (iteration > 0 && side == previousSide) {
            weightingStarts = (alpha == 1.0);
            alpha = (side == 2) ? 2.0 * alpha : 0.5 * alpha;
        } else {
            alpha = 1.0;
        }

        double trial = 0.0;
        bool found = false;
        for (size_t j = 0; j < nz; j++) {
            if ((zLeft[j] > 0.0) != (zRight[j] > 0.0)) {
                /* z_r and z_l lie on different sides of 0, so the denominator is not 0 */
                double candidate = right - width * zRight[j] / (zRight[j] - alpha * zLeft[j]);
                if (!found || candidate < trial) {
                    trial = candidate;
                }
                found = true;
            }
        }

        /* Bisect if the bracket has not halved over the last two trials,
           except once where the weighting starts and its estimate lies inside
           the bracket */
        bool notHalved = iteration >= 2 && width > 0.5 * earlierWidth;
        bool estimateInside = found && trial - left >= 0.5 * tolerance && right - trial >= 0.5 * tolerance;
        bool bisect = !found || (notHalved && !(weightingStarts && estimateInside));
        if (bisect) {
            trial = left + 0.5 * width;
        }

        /* Not closer to an end than half the tolerance: half a tolerance
           inside an end on which the secant has converged, otherwise a tenth
           of the bracket inside */
        double inside = (width > 5.0 * tolerance) ? 0.1 * width : 0.5 * tolerance;
        bool movedInside = false;
        if (!(trial - left >= 0.5 * tolerance)) {
            trial = left + ((left == secantTrial) ? 0.5 * tolerance : inside);
            movedInside = true;
        }
        if (!(right - trial >= 0.5 * tolerance)) {
            trial = right - ((right == secantTrial) ? 0.5 * tolerance : inside);
            movedInside = true;
        }
        secantTrial = (bisect || movedInside) ? NAN : trial;

        model->statistics.total.locationTrials++;
        simStatus status = integrateTrial(model, stepStart, trial);
        if (status != SIM_OK) {
            return status;
        }
        if ((status = evaluateEventIndicators(model)) != SIM_OK) {
            return endFailed(model, status);
        }

        previousSide = side;
        earlierWidth = previousWidth;
        previousWidth = width;
        if (domainsDiffer(model, model->eventIndicators)) {
            right = trial;
            memcpy(zRight, model->eventIndicators, nz * sizeof(double));
            saveCallData(model, model->eventBracketEnd);
            rightData = model->eventBracketEnd;
            side = 1;
        } else {
            left = trial;
            memcpy(zLeft, model->eventIndicators, nz * sizeof(double));
            side = 2;
        }
    }

    restoreCallData(model, rightData);
    model->time = right;
    *eventTime = right;
    return SIM_OK;
}

/**
 * Implementation notes for checkStateEvent():
 * - Called after every accepted integration step of a model with event
 *   indicators, from stepStart to stepEnd, the end of the interval being end.
 *   The clock is set to stepEnd exactly, as the next step starts there
 * - No domain changed: the indicators become the left end of the bracket of
 *   the next step
 * - A domain changed: the event is located in the step, or with
 *   EVENT_AT_STEP_END taken at the end of the step, where the model already
 *   is (no trials, nothing saved or restored). If it lies within the
 *   tolerance of the time events of the end of the interval (a breakpoint or
 *   tEnd), the step is kept as it was (STATE_EVENT_AT_END): the event is
 *   then due at that breakpoint, together with what is due there, or at the
 *   start of the next call, like a time event at tEnd. Otherwise the model is
 *   left at the event (STATE_EVENT_LOCATED, its time in *eventTime)
 * - With EVENT_AT_STEP_END and steps of the whole interval (one step per
 *   call, as in a fixed frame), every event is due at tEnd and is processed
 *   at the start of the next call, with the inputs set there
 */
static simStatus checkStateEvent(modelInstance* model, double stepStart, double stepEnd, double end,
                                 stateEventResult* result, double* eventTime)
{
    size_t nz = model->def->numberOfEventIndicators;
    bool locate = locatesStateEvents(model);
    *result = STATE_EVENT_NONE;

    model->time = stepEnd;
    simStatus status = evaluateEventIndicators(model);
    if (status != SIM_OK) {
        return endFailed(model, status);
    }
    if (!domainsDiffer(model, model->eventIndicators)) {
        memcpy(model->eventIndicatorsLeft, model->eventIndicators, nz * sizeof(double));
        return SIM_OK;
    }

    double located = stepEnd;
    if (locate) {
        saveCallData(model, model->eventStepEnd);
        memcpy(model->eventIndicatorsRight, model->eventIndicators, nz * sizeof(double));
        if ((status = locateStateEvent(model, stepStart, stepEnd, &located)) != SIM_OK) {
            return status;
        }
    }
    if (located >= end - timeEventTolerance(end)) {
        if (locate) {
            restoreCallData(model, model->eventStepEnd);
            model->time = stepEnd;
        }
        *result = STATE_EVENT_AT_END;
        return SIM_OK;
    }
    *result = STATE_EVENT_LOCATED;
    *eventTime = located;
    return SIM_OK;
}

/***************************************************
 * Integration of an interval
 ***************************************************/

/**
 * Implementation notes for integrateFixed():
 * - The step size is (tEnd - t) / N, so the integrated length equals the
 *   advance of the clock exactly; the start of step k is t + k * h from the
 *   integer k, so rounding does not add up
 * - The derivatives are evaluated at the start of every step (they are valid
 *   for this call only: the caller may change inputs or parameters between
 *   calls, and the model cannot see writes through the block pointers)
 * - With checkEvents, the model data are saved at the start of every step
 *   (only if the events are located: the location steps again from there)
 *   and the event indicators are checked at its end (checkStateEvent()). A
 *   located event (or one at the end of the step, with EVENT_AT_STEP_END)
 *   ends the interval there (*reached, *stateEventDue); an event within the
 *   tolerance of the end is due there, and the rest of the interval (shorter
 *   than that tolerance) is integrated without checking. After an event at
 *   the end of a step the caller integrates the rest of the interval in
 *   steps of the same length (ceil(m * h / maxStepSize - SUBSTEP_TOLERANCE)
 *   = m for the m steps left), so a frame takes as many steps with an event
 *   as without one
 *   Without checkEvents the loop does what it did before state events
 *   existed, so models without event indicators give the same results bit for
 *   bit
 */
static simStatus integrateFixed(modelInstance* model, double start, double end, double numberOfSteps,
                                double stepSize, bool checkEvents, double* reached, bool* stateEventDue)
{
    const integratorDef* integrator = model->integrator;
    *reached = end;
    *stateEventDue = false;

    for (size_t k = 0; k < (size_t)numberOfSteps; k++) {
        double subStepStart = start + (double)k * stepSize;
        model->time = subStepStart;
        if (checkEvents && locatesStateEvents(model)) {
            saveCallData(model, model->eventStepStart);
        }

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
        model->statistics.total.steps++;

        if (checkEvents) {
            double stepEnd = (k + 1 == (size_t)numberOfSteps) ? end : start + (double)(k + 1) * stepSize;
            stateEventResult result = STATE_EVENT_NONE;
            double eventTime = stepEnd;
            if ((status = checkStateEvent(model, subStepStart, stepEnd, end, &result, &eventTime)) != SIM_OK) {
                return status;
            }
            if (result == STATE_EVENT_LOCATED) {
                *reached = eventTime;
                *stateEventDue = true;
                return SIM_OK;
            }
            if (result == STATE_EVENT_AT_END) {
                *stateEventDue = true;
                checkEvents = false;
            }
        }
    }
    return SIM_OK;
}

/**
 * Implementation notes for integrateAdaptive():
 * - Every step is offered hMax = min(maxStepSize, tEnd - t), so no step goes
 *   beyond maxStepSize or tEnd, and the integrator chooses how much of it to
 *   take. A step that takes all that remains ends exactly at tEnd. A remainder
 *   up to SUBSTEP_TOLERANCE (relative) above maxStepSize is offered whole, as
 *   the fixed-step methods take it in one step: tEnd - t is often one rounding
 *   step longer than a communication step of maxStepSize, and a full step
 *   would leave a step of about 1e-15 behind
 * - The clock is the sum of the steps taken (an adaptive method has no grid);
 *   it is never moved past tEnd
 * - The derivatives are evaluated at the start of the first step of the
 *   call, and of every step if the method is not first same as last. Within
 *   one call the last stage of a first-same-as-last method is f at the start
 *   of the next step: the next step starts at t + hTaken, which is how the
 *   method computes the time of its last stage (t + 1 * h)
 * - A method that never reaches tEnd (more than MAX_NUMBER_OF_SUBSTEPS
 *   steps) is a numerical failure: rolled back, the caller may retry
 * - checkEvents as in integrateFixed(); the event indicators are checked at
 *   the clock time of the end of every step
 */
static simStatus integrateAdaptive(modelInstance* model, double start, double tEnd, bool checkEvents,
                                   double* reached, bool* stateEventDue)
{
    const modelDefinition* def = model->def;
    const integratorDef* integrator = model->integrator;
    double t = start;
    double numberOfSteps = 0.0;
    *reached = tEnd;
    *stateEventDue = false;

    while (t < tEnd) {
        if (numberOfSteps >= MAX_NUMBER_OF_SUBSTEPS) {
            restoreCallData(model, model->stepStart);
            return modelDiscard(model, "The integrator '%s' took %.0f steps from t = %.16g and did not reach "
                                       "t = %.16g.", integratorName(integrator), MAX_NUMBER_OF_SUBSTEPS, start,
                                tEnd);
        }

        /* A remainder within SUBSTEP_TOLERANCE of maxStepSize is one step, as for
           the fixed-step methods: otherwise rounding of tEnd - t leaves a step of
           about 1e-15 */
        double remaining = tEnd - t;
        double maxStep = (remaining <= def->maxStepSize * (1.0 + SUBSTEP_TOLERANCE)) ? remaining : def->maxStepSize;
        model->time = t;
        if (checkEvents && locatesStateEvents(model)) {
            saveCallData(model, model->eventStepStart);
        }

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
        model->statistics.total.steps++;

        double stepStart = t;
        t = (stepTaken == remaining) ? tEnd : fmin(t + stepTaken, tEnd);
        numberOfSteps += 1.0;

        if (checkEvents) {
            stateEventResult result = STATE_EVENT_NONE;
            double eventTime = t;
            if ((status = checkStateEvent(model, stepStart, t, tEnd, &result, &eventTime)) != SIM_OK) {
                return status;
            }
            if (result == STATE_EVENT_LOCATED) {
                *reached = eventTime;
                *stateEventDue = true;
                return SIM_OK;
            }
            if (result == STATE_EVENT_AT_END) {
                *stateEventDue = true;
                checkEvents = false;
            }
        }
    }
    return SIM_OK;
}

/**
 * Cuts the interval [start, end] into integration steps as the model's
 * integrator needs them (see simulateTo() in simulation.h): fixed-step
 * methods into N equal steps of at most maxStepSize, adaptive methods as
 * their error estimate allows. Every part between two sample hits, time
 * events or state events is such an interval of its own; without them the
 * whole interval is one.
 *
 * A model with event indicators is checked after every step: a state event
 * ends the interval early, at *reached (otherwise end), and *stateEventDue
 * tells whether a state event is due where the interval ended
 */
static simStatus integrateInterval(modelInstance* model, double start, double end, double* reached,
                                   bool* stateEventDue)
{
    bool checkEvents = model->def->numberOfEventIndicators > 0;
    if (model->integrator->adaptive) {
        return integrateAdaptive(model, start, end, checkEvents, reached, stateEventDue);
    }

    double length = end - start;
    double numberOfSteps = 0.0;
    if (length > 0.0) {
        numberOfSteps = fmax(1.0, ceil(length / model->def->maxStepSize - SUBSTEP_TOLERANCE));
    }
    double stepSize = (numberOfSteps > 0.0) ? length / numberOfSteps : 0.0;
    return integrateFixed(model, start, end, numberOfSteps, stepSize, checkEvents, reached, stateEventDue);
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
 * Asks the model for the time of its next time event at model->time and
 * writes it to *eventTime (INFINITY for a model without time events).
 * The model may read its inputs there, so the input provider writes them
 * for model->time first. Returns SIM_OK, or the result of modelError() if
 * the time is NaN
 */
static simStatus queryNextTimeEvent(modelInstance* model, double* eventTime)
{
    const modelDefinition* def = model->def;

    *eventTime = INFINITY;
    if (!def->getNextTimeEvent) {
        return SIM_OK;
    }

    applyInputProvider(model);
    double time = def->getNextTimeEvent(model);
    if (isnan(time)) {
        return modelError(model, "The time of the next time event, asked at t = %.16g, is NaN.", model->time);
    }
    *eventTime = time;
    return SIM_OK;
}

/**
 * Runs an update of the model (named kind, for messages) at model->time and
 * checks its result. The update reads the inputs at model->time, which the
 * input provider writes first. A failed update ends the simulation like a
 * failed integration step (SIM_DISCARD rolls back to the start of the
 * call), and so does a Real discrete state that is not finite afterwards,
 * or a state, if the update may change the states (the event update may
 * reset them)
 */
static simStatus runUpdate(modelInstance* model, updateFn update, const char* kind, bool mayChangeStates)
{
    const modelDefinition* def = model->def;
    double updateTime = model->time;

    applyInputProvider(model);
    simStatus status = update(model);
    if (status != SIM_OK) {
        if (model->message[0] == '\0') {
            const char* format = "The %s at t = %.16g failed.";
            if (status == SIM_DISCARD) {
                modelDiscard(model, format, kind, updateTime);
            } else {
                modelError(model, format, kind, updateTime);
            }
        }
        return endFailed(model, status);
    }

    if (mayChangeStates) {
        size_t failedState = modelFirstNonFiniteState(model);
        if (failedState < def->numberOfStates) {
            restoreCallData(model, model->stepStart);
            return modelDiscard(model, "State '%s' is not finite after the %s at t = %.16g.",
                                modelStateName(def, failedState), kind, updateTime);
        }
    }

    size_t failed = modelFirstNonFiniteDiscreteState(model);
    if (failed < def->numberOfVariables) {
        restoreCallData(model, model->stepStart);
        return modelDiscard(model, "Discrete state '%s' is not finite at t = %.16g.", def->variables[failed].name,
                            updateTime);
    }
    return SIM_OK;
}

/**
 * Implementation notes for processEventInstant():
 * - Processes what is due at model->time, an instant of the simulation from
 *   start to tEnd: first the outputs and locals with the values before the
 *   updates (which the updates may read; evaluateOutputs(), which solves the
 *   algebraic equations first), then the state event, if one is
 *   due (stateEventDue), and every time event due at this time (the event
 *   update, once for both, and again as long as the model returns a time
 *   that is not after it, at most MAX_EVENT_ITERATIONS times), then the
 *   sample hit model->nextSampleIndex if it is due at this time (the discrete
 *   update), then the time events the discrete update may have scheduled for
 *   this time
 * - A time event or a hit is due within its tolerance of the instant, but
 *   only if it is not within its tolerance of tEnd, which leaves it to the
 *   next call (as simulateTo() does with the ones it does not reach)
 * - At most one sample hit per instant: a clock that has passed several hits
 *   processes each at an instant of its own (two hits of one instant would
 *   be closer than the tolerance, which checkSampling() refuses)
 * - The model is asked for its next time event after every update; the
 *   answer is left in *eventTime for the caller
 * - After all updates, the domains of the event indicators are the new
 *   reference: an indicator that an update moved across its zero triggers
 *   nothing
 */
static simStatus processEventInstant(modelInstance* model, double tEnd, double* eventTime, bool stateEventDue)
{
    const modelDefinition* def = model->def;
    double instant = model->time;
    bool sampled = def->discreteUpdate != NULL;

    double latestEvent = fmin(instant + timeEventTolerance(instant), tEnd - timeEventTolerance(tEnd));
    simStatus outputStatus = evaluateOutputs(model);
    if (outputStatus != SIM_OK) {
        return endFailed(model, outputStatus);
    }

    int eventUpdates = 0;
    bool hitProcessed = false;
    for (;;) {
        simStatus status = SIM_OK;
        if (stateEventDue || *eventTime <= latestEvent) {
            if (eventUpdates >= MAX_EVENT_ITERATIONS) {
                return modelError(model, "The model has more than %d time events at t = %.16g: its next time event "
                                         "(%.16g) is still not after it.", MAX_EVENT_ITERATIONS, instant, *eventTime);
            }
            eventUpdates++;
            stateEventDue = false;
            if ((status = runUpdate(model, def->eventUpdate, "event update", true)) != SIM_OK) {
                return status;
            }
        } else if (sampled && !hitProcessed) {
            double hit = sampleHitTime(def, model->nextSampleIndex);
            if (!(hit <= instant + sampleHitTolerance(def, instant) && hit < tEnd - sampleHitTolerance(def, tEnd))) {
                break;
            }
            if ((status = runUpdate(model, def->discreteUpdate, "discrete update", false)) != SIM_OK) {
                return status;
            }
            model->nextSampleIndex++;
            hitProcessed = true;
        } else {
            break;
        }

        if ((status = queryNextTimeEvent(model, eventTime)) != SIM_OK) {
            return status;
        }
    }

    return takeEventIndicatorReference(model);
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
 * Implementation notes for advance(), the work of simulateTo():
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
 * - Time events: the model is asked for its next time event before
 *   saveModelData() (a NaN refuses the call) and after every update. The
 *   time events and the sample hits are the breakpoints of the call: the
 *   earliest one before tEnd (each within its own tolerance) ends the
 *   current integration interval, unless it is within its tolerance of the
 *   interval's start, and processEventInstant() processes everything due
 *   there. A time event the clock has passed is processed at the start of
 *   the call. Without time events the loop does what it did with sample hits
 *   only, in the same order, so sampled-data models give the same results
 *   bit for bit too
 * - The number of instants of one call is bounded like the integration
 *   steps: the sample hits are counted in advance, the time events, whose
 *   times only the model knows, while they are processed
 * - State events: the event indicators are evaluated at the start, before
 *   saveModelData() (a non-finite one refuses the call, nothing changed; a
 *   model with algebraic variables has them solved for the start, the only
 *   model data this changes, and a failed solution refuses the call too).
 *   The first call after newModel() or resetModel() takes their domains as
 *   the reference (set before saveModelData(), so a rollback keeps it, like
 *   the sample index); a later call whose domains at the start differ from
 *   the reference processes a state event there, before integrating, unless
 *   the start is within the tolerance of tEnd (then it is left to the next
 *   call). integrateInterval() checks the indicators after every step and
 *   ends the interval at a located event, which becomes an instant of its
 *   own; a change within the tolerance of a breakpoint is processed there,
 *   one within the tolerance of tEnd is left to the next call (the reference
 *   keeps the old domains, so that call sees the change at its start).
 *   With EVENT_AT_STEP_END an event is taken at the end of the step in which
 *   the domain changed, without locating it, by the same rules: in a call of
 *   one step (a fixed frame) every event is at tEnd and is processed at the
 *   start of the next call. The mode is refused with an adaptive method,
 *   whose steps across an event may be long. Without event indicators the
 *   loop does what it did before, so models without them give the same
 *   results bit for bit
 * - Zeno guard: more than MAX_EVENT_ITERATIONS state events in a row, each
 *   within the tolerance of the time events of the one before, is an error
 * - Algebraic equations: every evaluation of the state equation, the event
 *   indicators and the outputs solves them first (evaluate.h); a solution
 *   that fails is a numerical failure like a state that is not finite
 *   (SIM_DISCARD, rolled back to the start). Without algebraic variables
 *   nothing changes
 * - simulateTo() allows the solutions to reuse the LU of dg/dw for the
 *   duration of the call (setAlgebraicJacobianReuse()), and every save and
 *   restore of the model data within it forgets the LU kept
 *   (saveCallData(), restoreCallData()): a trial of the event location from
 *   the start of a step starts as the first pass started, and a call
 *   computes the same whatever ran before it
 */
static simStatus advance(modelInstance* model, double tEnd)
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

    if (def->getNextTimeEvent && !def->eventUpdate) {
        return modelError(model, "The model has a getNextTimeEvent, but no eventUpdate to run at its time "
                                 "events.");
    }

    size_t numberOfIndicators = def->numberOfEventIndicators;
    if ((numberOfIndicators > 0) != (def->getEventIndicators != NULL)) {
        return modelError(model, "The model has %zu event indicators and %s getEventIndicators: set both or "
                                 "neither.", numberOfIndicators, def->getEventIndicators ? "a" : "no");
    }
    if (numberOfIndicators > 0 && !def->eventUpdate) {
        return modelError(model, "The model has event indicators, but no eventUpdate to run at its state events.");
    }
    if (def->eventLocation != EVENT_LOCATE && def->eventLocation != EVENT_AT_STEP_END) {
        return modelError(model, "The model's eventLocation is %d, neither EVENT_LOCATE nor EVENT_AT_STEP_END.",
                          (int)def->eventLocation);
    }
    if (def->eventLocation == EVENT_AT_STEP_END && integrator->adaptive) {
        return modelError(model, "The model's state events are processed at the end of the step "
                                 "(EVENT_AT_STEP_END), which needs a fixed-step integrator, not '%s'.",
                          integratorName(integrator));
    }
    if (numberOfIndicators > 0 && !(model->eventIndicators && model->eventIndicatorsLeft &&
                                    model->eventIndicatorsRight && model->eventStepStart && model->eventStepEnd &&
                                    model->eventBracketEnd && model->eventIndicatorReference)) {
        return modelError(model, "The instance has no memory for the event indicators: create it with newModel() "
                                 "from the definition it simulates.");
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

    /* The first time event; asking changes nothing in the model */
    double eventTime = INFINITY;
    simStatus status = queryNextTimeEvent(model, &eventTime);
    if (status != SIM_OK) {
        return status;
    }

    /* The event indicators at the start; evaluating them changes nothing in
       the model data but the algebraic variables, which it solves for the
       values at the start (and leaves as they were if that fails) */
    if (numberOfIndicators > 0 && (status = evaluateEventIndicators(model)) != SIM_OK) {
        return status;
    }

    /* The first call finds the next sample hit from its start time */
    if (sampled && !model->hasSampleIndex) {
        model->nextSampleIndex = nextSample;
        model->hasSampleIndex = true;
    }

    /* The first call takes the domains of the event indicators as the
       reference; a later one processes a change of domain at its start */
    bool stateEventDue = false;
    if (numberOfIndicators > 0) {
        memcpy(model->eventIndicatorsLeft, model->eventIndicators, numberOfIndicators * sizeof(double));
        if (!model->hasEventIndicatorReference) {
            for (size_t j = 0; j < numberOfIndicators; j++) {
                model->eventIndicatorReference[j] = model->eventIndicators[j] > 0.0;
            }
            model->hasEventIndicatorReference = true;
        } else {
            stateEventDue = domainsDiffer(model, model->eventIndicators) && start < tEnd - timeEventTolerance(tEnd);
        }
    }

    /* Remember the start to roll back a failed step */
    saveCallData(model, model->stepStart);

    /* The sample hits, time events and state events before tEnd, each at the
       end of an integration interval (or at the start of the call) */
    double intervalStart = start;
    double lastHit = sampled ? tEnd - sampleHitTolerance(def, tEnd) : 0.0;
    double lastEvent = tEnd - timeEventTolerance(tEnd);
    double numberOfInstants = 0.0;
    double lastStateEvent = 0.0;
    int stateEventsInARow = 0;
    for (;;) {
        double hit = sampled ? sampleHitTime(def, model->nextSampleIndex) : INFINITY;
        bool hitBeforeEnd = sampled && hit < lastHit;
        bool eventBeforeEnd = eventTime < lastEvent;
        bool breakpoint = hitBeforeEnd || eventBeforeEnd;

        /* The earliest breakpoint ends the interval, unless it is at its
           start; without one the interval ends at tEnd */
        double next = tEnd;
        bool afterStart = true;
        if (hitBeforeEnd && (!eventBeforeEnd || hit <= eventTime)) {
            next = hit;
            afterStart = hit > intervalStart + sampleHitTolerance(def, intervalStart);
        } else if (eventBeforeEnd) {
            next = eventTime;
            afterStart = eventTime > intervalStart + timeEventTolerance(intervalStart);
        }

        /* Integrate unless something is due at the start of the interval; a
           state event may end the interval early */
        if (!stateEventDue && afterStart) {
            double reached = next;
            if ((status = integrateInterval(model, intervalStart, next, &reached, &stateEventDue)) != SIM_OK) {
                return status;
            }
            intervalStart = reached;
            if (!breakpoint && reached == next) {
                break;  /* at tEnd; a state event due there is left to the next call */
            }
        }

        if (numberOfInstants >= MAX_NUMBER_OF_SUBSTEPS) {
            return modelError(model, "The step from t = %.16g to t = %.16g has more than %.0f time events, state "
                                     "events and sample hits.", start, tEnd, MAX_NUMBER_OF_SUBSTEPS);
        }

        if (stateEventDue) {
            bool inARow = stateEventsInARow > 0 && intervalStart - lastStateEvent <= timeEventTolerance(intervalStart);
            stateEventsInARow = inARow ? stateEventsInARow + 1 : 1;
            lastStateEvent = intervalStart;
            if (stateEventsInARow > MAX_EVENT_ITERATIONS) {
                return modelError(model, "The model has more than %d state events in a row at t = %.16g, each within "
                                         "%.3g of the one before: its event indicators chatter, or its events "
                                         "accumulate (Zeno behavior).", MAX_EVENT_ITERATIONS, intervalStart,
                                  timeEventTolerance(intervalStart));
            }
        }

        model->time = intervalStart;
        if ((status = processEventInstant(model, tEnd, &eventTime, stateEventDue)) != SIM_OK) {
            return status;
        }
        stateEventDue = false;
        numberOfInstants += 1.0;
    }

    /* The end, exactly; the outputs and locals are evaluated there (after
       the algebraic equations are solved there) */
    model->time = tEnd;
    if ((status = evaluateOutputs(model)) != SIM_OK) {
        return endFailed(model, status);
    }

    size_t failedResult = modelFirstNonFiniteResult(model);
    if (failedResult < def->numberOfVariables) {
        const modelVariable* failed = &def->variables[failedResult];
        restoreCallData(model, model->stepStart);
        return modelDiscard(model, "%s '%s' is not finite at t = %.16g.", modelResultKind(failed), failed->name,
                            tEnd);
    }

    return SIM_OK;
}

/* The counts of one call, counter by counter: the difference of the total
   over the call, and the largest such difference so far */
#define COUNT_CALL(counter)                                                         \
    do {                                                                            \
        statistics->lastCall.counter = statistics->total.counter - before->counter; \
        if (statistics->lastCall.counter > statistics->maximum.counter) {           \
            statistics->maximum.counter = statistics->lastCall.counter;             \
        }                                                                           \
    } while (0)

static void countCall(modelStatistics* statistics, const modelCounts* before)
{
    COUNT_CALL(derivatives);
    COUNT_CALL(jacobians);
    COUNT_CALL(decompositions);
    COUNT_CALL(steps);
    COUNT_CALL(rejectedSteps);
    COUNT_CALL(newtonIterations);
    COUNT_CALL(locationTrials);
    COUNT_CALL(residuals);
    COUNT_CALL(algebraicIterations);
    COUNT_CALL(algebraicJacobians);
    COUNT_CALL(dampedTrials);
}

#undef COUNT_CALL

/**
 * Implementation notes for simulateTo():
 * - The counters raise model->statistics.total only, where the work
 *   happens; the counts of the call are its difference over advance(), so
 *   the work done between two calls (the outputs, the derivatives of the
 *   outputs) is not counted in either of them
 * - countCall() runs after every return of advance(): a refused call has
 *   zero counts, a failed one the work it did before it failed
 */
simStatus simulateTo(modelInstance* model, double tEnd)
{
    modelCounts before = model->statistics.total;
    setAlgebraicJacobianReuse(model, true);
    simStatus status = advance(model, tEnd);
    setAlgebraicJacobianReuse(model, false);
    countCall(&model->statistics, &before);
    return status;
}
