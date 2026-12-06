#include <math.h>
#include "variables.h"

/**
 * The scheduled signal of the current phase
 */
static double scheduledSignal(const modelInstance* model)
{
    const Params*         p  = model->params;
    const DiscreteStates* xd = model->discreteStates;

    return (xd->phase == STEP_SCHEDULE_ON) ? p->u_hi : p->u_lo;
}

/**
 * State equation: dx/dt = f(t, x, u)
 *
 * Implements the differential equation:
 *     tau*dx/dt = -x + u_s
 *
 * Implementation notes:
 * - u_s comes from the phase, a discrete state, not from comparing the time
 *   with t_on and t_off: the last stage of the integration step that ends
 *   at t_on is evaluated at t_on too, and must still see u_lo. The phase
 *   changes between the two steps, in the event update
 */
void stepScheduleSystem(modelInstance* model)
{
    const Params* p  = model->params;
    const States* x  = (const States*)model->states;
    States*       dx = (States*)model->stateDerivatives;

    dx->x = (-x->x + scheduledSignal(model)) / p->tau;
}

/**
 * Output equation: y = h(t, x, u)
 *
 * The outputs are:
 *     y   = x
 *     u_s = u_hi for t_on <= t < t_off, else u_lo
 *
 * Implementation notes:
 * - At a communication point that is a switching time, the switch is
 *   processed at the start of the next step, so u_s shows the value before
 *   the switch there
 */
void stepScheduleOutputs(modelInstance* model)
{
    const States* x   = (const States*)model->states;
    Outputs*      out = model->outputs;

    out->y = x->x;
    out->u_s = scheduledSignal(model);
}

/**
 * Initialization: the phase of the start time t0
 *
 * Implementation notes:
 * - A switch at t0 itself is still to come: it is processed by the first
 *   step, so the outputs at t0 show the value before it, as at any other
 *   communication point that is a switching time
 * - phase is declared with .initial = VAR_APPROX, so that this function may
 *   set it
 */
simStatus stepScheduleInitialize(modelInstance* model)
{
    const Params*   p  = model->params;
    DiscreteStates* xd = model->discreteStates;
    double          t0 = model->time;

    if (!(p->t_on < p->t_off)) {
        return modelError(model, "t_on must be before t_off (t_on = %g s, t_off = %g s).", p->t_on, p->t_off);
    }

    if (t0 <= p->t_on) {
        xd->phase = STEP_SCHEDULE_BEFORE;
    } else if (t0 <= p->t_off) {
        xd->phase = STEP_SCHEDULE_ON;
    } else {
        xd->phase = STEP_SCHEDULE_AFTER;
    }
    return SIM_OK;
}

/**
 * Time of the next switch: t_on before the pulse, t_off during it, none
 * after it
 */
double stepScheduleNextTimeEvent(modelInstance* model)
{
    const Params*         p  = model->params;
    const DiscreteStates* xd = model->discreteStates;

    switch (xd->phase) {
        case STEP_SCHEDULE_BEFORE: return p->t_on;
        case STEP_SCHEDULE_ON:     return p->t_off;
        default:                   return INFINITY;
    }
}

/**
 * Event update at a switch: the schedule moves on to its next phase
 *
 * Implementation notes:
 * - The time is not compared with t_on or t_off: at a communication point
 *   model->time is that point, which may differ from the switching time by
 *   the rounding of the integration tool's clock
 */
simStatus stepScheduleEventUpdate(modelInstance* model)
{
    DiscreteStates* xd = model->discreteStates;

    if (xd->phase < STEP_SCHEDULE_AFTER) {
        xd->phase += 1;
    }
    return SIM_OK;
}
