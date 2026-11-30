#include "variables.h"

/**
 * Lorenz state equation: dx/dt = f(x)
 *
 * Implements the equations E. N. Lorenz derived from a model of convection
 * in a layer of fluid heated from below ("Deterministic nonperiodic flow",
 * J. Atmos. Sci. 20 (1963) 130-141):
 *     dx/dt = sigma*(y - x)
 *     dy/dt = x*(rho - z) - y
 *     dz/dt = x*y - beta*z
 *
 * where:
 *     sigma = Prandtl number (parameter)
 *     rho   = Rayleigh number (parameter)
 *     beta  = geometric factor (parameter)
 *     x     = intensity of the convection (state)
 *     y, z  = temperature differences (states)
 *
 * For sigma = 10, rho = 28, beta = 8/3 the solution is chaotic: it circles
 * one of the fixed points C+- = (+-sqrt(beta*(rho - 1)), +-sqrt(beta*(rho - 1)),
 * rho - 1) for a while, then switches to the other, never repeating, on a
 * strange attractor shaped like the wings of a butterfly. Neighbouring
 * solutions separate exponentially, by about e^(0.9*t).
 *
 * Implementation notes:
 * - The equations do not depend on time, and the model has no inputs
 * - They are invariant under (x, y, z) -> (-x, -y, z): the solution from
 *   (-x0, -y0, z0) is the mirror image of the one from (x0, y0, z0)
 */
void lorenzAttractor(modelInstance* model)
{
    const Params* p  = model->params;
    const States* x  = (const States*)model->states;
    States*       dx = (States*)model->stateDerivatives;

    dx->x = p->sigma * (x->y - x->x);
    dx->y = x->x * (p->rho - x->z) - x->y;
    dx->z = x->x * x->y - p->beta * x->z;
}

/**
 * Lorenz output equation: y = h(x)
 *
 * The outputs are the states:
 *     x = state_x,  y = state_y,  z = state_z
 *
 * Implementation notes:
 * - The model has no inputs, hence no feedthrough (.dependsOn = "")
 */
void lorenzAttractorOutputs(modelInstance* model)
{
    const States* x   = (const States*)model->states;
    Outputs*      out = model->outputs;

    out->x = x->x;
    out->y = x->y;
    out->z = x->z;
}
