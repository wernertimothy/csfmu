#include "variables.h"

/**
 * State equation: dx/dt = f(t, x, u)
 *
 * Implements the free fall
 *     dh/dt = v
 *     dv/dt = -g
 * and nothing once the ball rests on the floor.
 */
void bouncingBallSystem(modelInstance* model)
{
    const Params*         p  = model->params;
    const States*         x  = (const States*)model->states;
    const DiscreteStates* xd = model->discreteStates;
    States*               dx = (States*)model->stateDerivatives;

    if (xd->resting) {
        dx->h = 0.0;
        dx->v = 0.0;
    } else {
        dx->h = x->v;
        dx->v = -p->g;
    }
}

/**
 * Output equation: y = h(t, x, u)
 *
 * The outputs are the height and the velocity of the ball.
 */
void bouncingBallOutputs(modelInstance* model)
{
    const States* x   = (const States*)model->states;
    Outputs*      out = model->outputs;

    out->height = x->h;
    out->velocity = x->v;
}

/**
 * Event indicator: z = -h
 *
 * Implementation notes:
 * - The ball above the floor or on it (h >= 0) is in the domain z <= 0, the
 *   ball below the floor (h < 0) in z > 0. An impact moves z from z <= 0 to
 *   z > 0: a state event
 * - The event update puts the ball back on the floor (h = 0, z = 0), which
 *   is still the domain z <= 0, so the next impact is a change of domain
 *   again, even if the flight is shorter than an integration step. The
 *   indicator z = h would leave the ball after a bounce in the domain of the
 *   ball below the floor
 */
void bouncingBallEventIndicators(modelInstance* model)
{
    const States* x = (const States*)model->states;

    model->eventIndicators[0] = -x->h;
}

/**
 * Event update at an impact
 *
 * The ball bounces back with e times its speed of impact:
 *     v+ = -e*v-
 * It comes to rest on the floor if it would leave it slower than v_min.
 *
 * Implementation notes:
 * - The event is located at the first point found below the floor, so the
 *   update sees h <= 0 (and v < 0 while the ball falls); it puts the ball
 *   back on the floor, h = 0
 * - It changes nothing when no impact is due (the event update must allow
 *   that, see updateFn in model.h)
 * - v_min is the physical end of the bounces: without it the impacts would
 *   accumulate at a finite time (Zeno behavior)
 */
simStatus bouncingBallEventUpdate(modelInstance* model)
{
    const Params*   p  = model->params;
    States*         x  = (States*)model->states;
    DiscreteStates* xd = model->discreteStates;

    if (xd->resting || !(x->h <= 0.0 && x->v < 0.0)) {
        return SIM_OK;
    }

    double rebound = -p->e * x->v;
    x->h = 0.0;
    xd->bounces += 1;
    xd->t_impact = model->time;
    if (rebound < p->v_min) {
        x->v = 0.0;
        xd->resting = true;
    } else {
        x->v = rebound;
    }
    return SIM_OK;
}
