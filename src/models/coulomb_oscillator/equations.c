#include <math.h>
#include "variables.h"

/**
 * The direction in which the spring pulls the mass from rest at x: the slip
 * mode the mass starts in when friction cannot hold it
 */
static int slipDirection(double x)
{
    return (x > 0.0) ? COULOMB_SLIP_NEGATIVE : COULOMB_SLIP_POSITIVE;
}

/**
 * State equation: dx/dt = f(t, x, u)
 *
 * Implements the oscillator with Coulomb friction
 *     dx/dt = v
 *     m*dv/dt = -k*x - F_c*sign(v)
 * where sign(v) is the slip mode (+1 or -1), and dx/dt = dv/dt = 0 while
 * the mass sticks.
 *
 * Implementation notes:
 * - The sign of the friction force comes from the mode, a discrete state,
 *   not from the sign of v: it switches between two integration steps, in
 *   the event update, so no step integrates across the discontinuity
 */
void coulombOscillatorSystem(modelInstance* model)
{
    const Params*         p  = model->params;
    const States*         x  = (const States*)model->states;
    const DiscreteStates* xd = model->discreteStates;
    States*               dx = (States*)model->stateDerivatives;

    if (xd->mode == COULOMB_STICK) {
        dx->x = 0.0;
        dx->v = 0.0;
    } else {
        dx->x = x->v;
        dx->v = (-p->k * x->x - p->F_c * (double)xd->mode) / p->m;
    }
}

/**
 * Output equation: y = h(t, x, u)
 *
 * The outputs are the position and the velocity of the mass.
 */
void coulombOscillatorOutputs(modelInstance* model)
{
    const States* x   = (const States*)model->states;
    Outputs*      out = model->outputs;

    out->position = x->x;
    out->velocity = x->v;
}

/**
 * Initialization: the mode of the start values
 *
 * Implementation notes:
 * - A mass that moves slips in its direction. A mass at rest sticks if the
 *   friction can hold the spring force (|k*x| <= F_c), otherwise it slips
 *   in the direction of the spring force
 * - mode is declared with .initial = VAR_APPROX, so that this function may
 *   set it
 */
simStatus coulombOscillatorInitialize(modelInstance* model)
{
    const Params*   p  = model->params;
    const States*   x  = (const States*)model->states;
    DiscreteStates* xd = model->discreteStates;

    if (!(p->m > 0.0) || !(p->k > 0.0)) {
        return modelError(model, "m and k must be greater than 0 (m = %g kg, k = %g N/m).", p->m, p->k);
    }
    if (!(p->F_c >= 0.0)) {
        return modelError(model, "F_c must not be negative (F_c = %g N).", p->F_c);
    }

    if (x->v > 0.0) {
        xd->mode = COULOMB_SLIP_POSITIVE;
    } else if (x->v < 0.0) {
        xd->mode = COULOMB_SLIP_NEGATIVE;
    } else if (fabs(p->k * x->x) <= p->F_c) {
        xd->mode = COULOMB_STICK;
    } else {
        xd->mode = slipDirection(x->x);
    }
    return SIM_OK;
}

/**
 * Event indicators
 *
 *     z_0: the end of a slip phase: -v while slipping with v > 0, v while
 *          slipping with v < 0 (-1 while sticking)
 *     z_1: the end of sticking: |k*x| - F_c while sticking (-1 while slipping)
 *
 * Implementation notes:
 * - In every mode the indicator that ends it starts in the domain z <= 0 and
 *   changes to z > 0 when the mode ends: the velocity turns, or the spring
 *   force exceeds the friction force. A mass that has just turned (v close
 *   to 0, already on its new side) or just stuck (v = 0, |k*x| <= F_c) lies
 *   in z <= 0 of its new mode
 * - The other indicator is the constant -1, which never changes its domain
 */
void coulombOscillatorEventIndicators(modelInstance* model)
{
    const Params*         p  = model->params;
    const States*         x  = (const States*)model->states;
    const DiscreteStates* xd = model->discreteStates;
    double*               z  = model->eventIndicators;

    switch (xd->mode) {
        case COULOMB_SLIP_POSITIVE:
            z[0] = -x->v;
            z[1] = -1.0;
            break;
        case COULOMB_SLIP_NEGATIVE:
            z[0] = x->v;
            z[1] = -1.0;
            break;
        default:
            z[0] = -1.0;
            z[1] = fabs(p->k * x->x) - p->F_c;
            break;
    }
}

/**
 * Event update at a mode switch
 *
 * A slipping mass whose velocity has turned sticks if the friction can hold
 * the spring force (|k*x| <= F_c), with v = 0; otherwise it slips back. A
 * sticking mass slips when the spring force exceeds the friction force
 * (e.g. after F_c was lowered).
 *
 * Implementation notes:
 * - The event is located at the first point found on the new side, so the
 *   velocity of a turning mass has already changed its sign (by a tiny
 *   amount), which matches the mode it slips back in
 * - It changes nothing when no switch is due (the event update must allow
 *   that, see updateFn in model.h)
 */
simStatus coulombOscillatorEventUpdate(modelInstance* model)
{
    const Params*   p  = model->params;
    States*         x  = (States*)model->states;
    DiscreteStates* xd = model->discreteStates;

    bool turned = (xd->mode == COULOMB_SLIP_POSITIVE && x->v <= 0.0) ||
                  (xd->mode == COULOMB_SLIP_NEGATIVE && x->v >= 0.0);
    bool released = xd->mode == COULOMB_STICK && fabs(p->k * x->x) > p->F_c;
    if (!turned && !released) {
        return SIM_OK;
    }

    if (turned && fabs(p->k * x->x) <= p->F_c) {
        xd->mode = COULOMB_STICK;
        x->v = 0.0;
    } else {
        xd->mode = slipDirection(x->x);
    }
    xd->switches += 1;
    xd->t_switch = model->time;
    xd->x_switch = x->x;
    return SIM_OK;
}
