#include <math.h>
#include "variables.h"

/**
 * Arenstorf orbit state equation: dx/dt = f(x)
 *
 * A satellite of negligible mass in the plane of earth and moon (the
 * restricted three-body problem), in coordinates that rotate with them. The
 * earth is at (-mu, 0), the moon at (1 - mu, 0):
 *
 *     D1 = ((x + mu)^2 + y^2)^(3/2)       distance to the earth, cubed
 *     D2 = ((x - mu')^2 + y^2)^(3/2)      distance to the moon, cubed
 *     x'' = x + 2*y' - mu'*(x + mu)/D1 - mu*(x - mu')/D2
 *     y'' = y - 2*x' - mu'*y/D1 - mu*y/D2
 *
 * where:
 *     mu  = mass of the moon, relative to earth and moon (parameter)
 *     mu' = 1 - mu
 *     x, y   = position (states)
 *     vx, vy = velocity x', y' (states)
 *
 * From the start values the satellite circles the earth and the moon and is
 * back at its start after ARENSTORF_PERIOD. It starts, and returns every
 * period, close to the moon (0.0063 from its center), where the solution
 * changes fast, and is slow far out: a classic test of step-size control
 * (E. Hairer, S. P. Norsett, G. Wanner, Solving Ordinary Differential
 * Equations I).
 *
 * Implementation notes:
 * - The equations do not depend on time, and the model has no inputs
 */
void arenstorfOrbitSystem(modelInstance* model)
{
    const Params* p  = model->params;
    const States* x  = (const States*)model->states;
    States*       dx = (States*)model->stateDerivatives;

    double mu = p->mu;
    double muPrime = 1.0 - mu;
    double toEarth = (x->x + mu) * (x->x + mu) + x->y * x->y;
    double toMoon = (x->x - muPrime) * (x->x - muPrime) + x->y * x->y;
    double d1 = toEarth * sqrt(toEarth);
    double d2 = toMoon * sqrt(toMoon);

    dx->x = x->vx;
    dx->y = x->vy;
    dx->vx = x->x + 2.0 * x->vy - muPrime * (x->x + mu) / d1 - mu * (x->x - muPrime) / d2;
    dx->vy = x->y - 2.0 * x->vx - muPrime * x->y / d1 - mu * x->y / d2;
}

/**
 * Arenstorf orbit output equation: y = h(x)
 *
 * The outputs are the position of the satellite:
 *     px = x
 *     py = y
 *
 * Implementation notes:
 * - No inputs, hence .dependsOn = "" in variables.c
 */
void arenstorfOrbitOutputs(modelInstance* model)
{
    const States* x   = (const States*)model->states;
    Outputs*      out = model->outputs;

    out->px = x->x;
    out->py = x->y;
}
