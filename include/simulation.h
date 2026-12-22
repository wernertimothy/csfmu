/**
 * @file simulation.h
 * @brief Advances a model instance in time: the FMI-agnostic orchestrator.
 *
 * simulateTo() is what a co-simulation step does inside the FMU: it cuts the
 * interval into integration steps, evaluates the state derivatives, calls
 * the integrator, updates the discrete states at the sample hits, the time
 * events and the state events, checks the result and evaluates the outputs
 * at the end.
 * The FMI wrapper only validates the arguments of the master and maps the
 * result to an FMI status; a standalone simulation calls simulateTo()
 * directly (see examples/first_order/example_model.c).
 *
 * The model layer does not include an FMI header.
 */

#ifndef SIMULATION_H
#define SIMULATION_H

#include "model.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Simulates a model instance from its current time to tEnd.
 *
 * Starts at model->time with the current states, inputs and parameters and
 * integrates to tEnd. The inputs hold their values, or, if the caller has
 * installed an input provider (see inputProviderFn in model.h), it writes
 * them for the time of every evaluation, event and update. After the call
 * the inputs are those of tEnd (the outputs are evaluated there), or of the
 * start of the call after a rollback; a caller that wants its own values
 * back writes them.
 *
 * A sampled-data model (see modelIsSampled()) updates its discrete states at
 * the sample hits t_k = sampleOffset + k * sampleTime of the definition:
 *
 * - The hits in [t, tEnd) are processed in this call, each exactly once. A
 *   hit at tEnd is not: it is processed at the start of the next call, so
 *   the outputs at tEnd show the values before its update, and the update
 *   sees the inputs the caller sets at tEnd. For this a hit counts as being
 *   at t or at tEnd within max(1e-9 * sampleTime, timeRoundingTolerance()),
 *   so a time that differs from the hit by rounding does not split it off.
 * - The integration ends exactly at every hit inside the interval and starts
 *   again from there: every part between two hits is integrated as an
 *   interval of its own (below), so no integration step spans a hit.
 * - At a hit the outputs and local variables are evaluated first (with the
 *   values before the update, which the update may read), then the model's
 *   discreteUpdate runs.
 * - The index of the next hit is part of the model data. The first call
 *   after newModel() or resetModel() sets it from model->time: a hit at the
 *   start time is processed by that call.
 *
 * A model with time events (modelDefinition.getNextTimeEvent, see
 * nextTimeEventFn in model.h) runs its eventUpdate at the times it
 * schedules:
 *
 * - The model is asked for its next time event at the start of the call and
 *   after every update. The events in [t, tEnd) are processed in this call;
 *   an event at tEnd is processed at the start of the next call, like a
 *   sample hit. For this an event counts as being at a point in time (t,
 *   tEnd, or another event or hit) within 1e-9 * max(1, |t|).
 * - The integration ends exactly at every event inside the interval and
 *   starts again from there, so no integration step spans an event.
 * - An event the model scheduled before t is processed at t, without
 *   integrating (caught up). The model is asked again after every event
 *   update, and an event that is still not after the current time is
 *   processed there too, at most 1000 times at one point in time.
 * - At an event the outputs and local variables are evaluated first (with
 *   the values before the update), then the event update runs. It may also
 *   change the states (a reset). A time event and a sample hit at the same
 *   point in time evaluate the outputs once, then run the event update, then
 *   the discrete update.
 * - Nothing about the time events is kept in the model data: the model
 *   computes the next one from its data (e.g. a discrete state that tells
 *   where it is in its schedule), so a restored snapshot continues with the
 *   same events.
 *
 * A model with event indicators (modelDefinition.getEventIndicators, see
 * eventIndicatorsFn in model.h) runs its eventUpdate where an indicator
 * changes its domain (z_j > 0 or z_j <= 0), a state event:
 *
 * - The domains are compared after every integration step with those of
 *   the last event (the reference). If one has changed, the step is taken
 *   again from its start to trial times, with the model's own integrator,
 *   until the time of the change is known to within
 *   max(1e-12, 1e-11 * |t|) (regula falsi, Illinois variant, with bisection
 *   as a safeguard; several indicators: the earliest change). The integration
 *   ends at the first trial time found on the new side, where the event
 *   update runs, and starts again from there.
 * - With modelDefinition.eventLocation = EVENT_AT_STEP_END (see
 *   eventLocationMode in model.h) the event is not located: the event update
 *   runs at the end of the step in which the domain changed, up to one step
 *   late, and the step costs what it costs without an event. A call of one
 *   step (a fixed frame) then has every event at tEnd, which the next rule
 *   leaves to the next call. The mode needs a fixed-step integrator.
 * - At the event the outputs and local variables are evaluated first (with
 *   the values before the update), then the event update runs, once for
 *   everything due at that instant: a time event and a state event at the
 *   same time run one event update, a sample hit runs its discrete update
 *   after it. After the updates the domains of the indicators are the new
 *   reference, so an indicator that an update moves across its zero
 *   triggers nothing.
 * - A state event within 1e-9 * max(1, |t|) of tEnd is processed at the
 *   start of the next call, like a time event at tEnd. For this the
 *   reference is part of the model data: a call whose indicators at the
 *   start lie in other domains than the reference processes a state event
 *   there, before integrating. This also happens when the caller set an
 *   input or a parameter that moved an indicator across its zero. The first
 *   call after newModel() or resetModel() only takes the domains at its
 *   start as the reference.
 * - Zeno guard: more than 1000 state events in a row, each within
 *   1e-9 * max(1, |t|) of the one before (an indicator that chatters, or
 *   events that accumulate), is an error. The model is expected to end its
 *   own physical accumulation (e.g. a ball that comes to rest).
 * - An indicator that changes its domain twice within one integration step
 *   is not seen; maxStepSize bounds the steps.
 *
 * How an interval is cut into integration steps depends on the model's
 * integrator:
 *
 * - A fixed-step method: the interval [t, tEnd] is cut into the smallest
 *   number N of equal integration steps that are not larger than the model's
 *   maxStepSize, so h = (tEnd - t) / N. Step k starts at t + k*h, computed
 *   from the integer k, so rounding does not add up. The method must take
 *   every step whole.
 * - An adaptive method (integratorDef.adaptive): every step is offered
 *   min(maxStepSize, tEnd - t), and the method takes as much of it as its
 *   error estimate allows (at least something). The next step starts where
 *   this one ended; a step that takes all that remains ends exactly at tEnd.
 *   What remains is offered whole up to 1e-9 * maxStepSize above maxStepSize,
 *   as a fixed-step method takes it in one step, so that the rounding of
 *   tEnd - t does not leave a step of about 1e-15 behind.
 * - If tEnd equals t (a step so short that t + h rounds to t), no
 *   integration step is taken.
 * - Before every integration step the state derivatives are evaluated at
 *   its start (evaluateDerivatives()), then the step() of the model's
 *   integrator advances the states and leaves model->time at the end of the
 *   step, up to rounding (the contract in integrator.h). A first-same-as-last
 *   method (integratorDef.firstSameAsLast) leaves f at the end of its step in
 *   model->stateDerivatives, so only the first step of the call (and the
 *   first step after a sample hit or an event) evaluates it.
 * - At the end model->time is exactly tEnd, and the outputs and local
 *   variables are evaluated there (evaluateOutputs()).
 * - A model with algebraic equations (see algebraicResidualFn in model.h)
 *   has them solved before every evaluation of the state equation, the
 *   event indicators and the outputs (evaluate.h), so every stage of the
 *   integrator sees algebraic variables that solve them. Within the call a
 *   solution reuses the LU of dg/dw that the one before it kept, where that
 *   iteration converges fast (see evaluateAlgebraics()); the call starts and ends
 *   without a kept LU, so its result does not depend on what was computed
 *   before it.
 *
 * The model data at the start are saved to model->stepStart, which was
 * allocated with the instance, so nothing is allocated here.
 *
 * Every call sets model->statistics.lastCall to the work it did and raises
 * model->statistics.maximum where that is larger (see modelStatistics in
 * model.h): also a call that fails, whose work was done, and with zero
 * counts a call that is refused.
 *
 * The model keeps the time (model->time), so the caller needs no clock of
 * its own. There are two ways to call simulateTo():
 *
 *     simulateTo(model, model->time + h);    // simulate for h from now
 *     simulateTo(model, t0 + (n + 1) * h);   // step n of a fixed grid
 *
 * The first form adds up the step sizes, so over many calls the clock drifts
 * away from the grid by rounding: after 10^7 steps of 1e-4 it is at
 * 999.9999998206155 instead of 1000 (1.8e-10 relative). The second form
 * computes every end from the integer n and lands exactly on the grid. Use
 * it for long loops and whenever the time must hit given points (output
 * times, events, a stop time). An FMU step is of this kind: fmi2DoStep
 * passes currentCommunicationPoint + communicationStepSize, because the
 * master defines the communication points.
 *
 * @param model Pointer to the model instance
 * @param tEnd  End time; finite and not before model->time
 *
 * @return
 * - SIM_OK: the model is at tEnd, its outputs and local variables included.
 * - SIM_DISCARD: a state, a Real output, a Real local variable, a Real
 *   discrete state or an event indicator became NaN or infinite (also by a
 *   discrete update or an event update), an integration step, a discrete
 *   update or an event update
 *   reported a numerical failure (e.g. an adaptive method whose step
 *   size fell below what it can resolve), the algebraic equations could not
 *   be solved (see evaluateAlgebraics()), or an adaptive method did not
 *   reach tEnd within 10^9 steps. The model is restored to its start (time,
 *   states, discrete states, outputs, internals, the state of the integrator,
 *   the index of the next sample hit, the reference domains of the event
 *   indicators, the algebraic variables, ...: all model data, bit for bit), and
 *   model->message says what failed and when. The caller may retry, e.g.
 *   with a shorter step.
 * - SIM_ERROR: the call or the model is invalid (tEnd before the start or
 *   not finite, no integrator, maxStepSize not greater than 0, more than
 *   10^9 integration steps of at most maxStepSize, sample hits or events,
 *   a discreteUpdate without a sample time greater than 0 and an
 *   offset in [0, sampleTime), a time so large that it no longer resolves
 *   the sample time, a getNextTimeEvent without an eventUpdate, a time event
 *   that is NaN, more than 1000 time events at one point in time, event
 *   indicators without an eventUpdate or without getEventIndicators (or the
 *   other way round), an instance created for a definition without them, an
 *   eventLocation that is neither EVENT_LOCATE nor EVENT_AT_STEP_END,
 *   EVENT_AT_STEP_END with an adaptive integrator,
 *   more than 1000 state events in a row each within 1e-9 * max(1, |t|) of
 *   the one before, an integrator that breaks its contract or reports an
 *   error, a discrete update or an event update that reports an error,
 *   algebraic variables without getAlgebraicResidual or an instance created
 *   for a definition without them);
 *   model->message has the reason.
 *   The model keeps the values it has at that point, for diagnosis: it is
 *   not restored.
 */
simStatus simulateTo(modelInstance* model, double tEnd);

/**
 * @brief Rounding allowance for two values of a time t.
 *
 * A few units in the last place of t: two computations of the same point in
 * time that differ by less are equal up to rounding.
 *
 * @param time The time t
 *
 * @return 8 * DBL_EPSILON * max(1, |t|)
 */
double timeRoundingTolerance(double time);

#ifdef __cplusplus
}
#endif

#endif
