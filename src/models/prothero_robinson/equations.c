#include <math.h>
#include "variables.h"

/**
 * Prothero-Robinson state equation: dx/dt = f(t, x)
 *
 * Implements the stiff test problem of A. Prothero and A. Robinson (Math.
 * Comp. 28 (1974) 145-162), with a cubic term:
 *     dx/dt = -k*(d + c*d^3) + dg/dt,   d = x - g(t),   g(t) = sin(omega*t)
 *
 * where:
 *     k     = stiffness (parameter)
 *     c     = weight of the cubic term (parameter)
 *     omega = angular frequency of g (parameter)
 *     x     = state
 *
 * The deviation d from g obeys dd/dt = -k*(d + c*d^3), so x falls onto the
 * smooth solution g(t) within about 1/k and follows it:
 *     d(t) = d0*exp(-k*t) / sqrt(1 + c*d0^2*(1 - exp(-2*k*t)))
 *
 * The equation depends on time explicitly. The cubic term makes it
 * nonlinear in x; on the classic, linear problem (c = 0) the Rosenbrock
 * method ROS34PW2 gives the same result with or without df/dt.
 *
 * Implementation notes:
 * - The model has no inputs
 */
void protheroRobinsonSystem(modelInstance* model)
{
    const Params* p  = model->params;
    const States* x  = (const States*)model->states;
    States*       dx = (States*)model->stateDerivatives;
    double        t  = model->time;

    double d = x->x - sin(p->omega * t);
    dx->x = -p->k * (d + p->c * d * d * d) + p->omega * cos(p->omega * t);
}

/**
 * Prothero-Robinson output equation: y = h(t, x)
 *
 * The outputs are the state and the smooth solution:
 *     y = x
 *     g = sin(omega*t)
 *
 * Implementation notes:
 * - The model has no inputs, hence no feedthrough (.dependsOn = "")
 */
void protheroRobinsonOutputs(modelInstance* model)
{
    const Params* p   = model->params;
    const States* x   = (const States*)model->states;
    Outputs*      out = model->outputs;

    out->y = x->x;
    out->g = sin(p->omega * model->time);
}

/**
 * Prothero-Robinson Jacobian: df/dx
 *
 *     df/dx = -k*(1 + 3*c*d^2)
 *
 * Implementation notes:
 * - It must be the derivative of protheroRobinsonSystem: change both
 *   together
 */
void protheroRobinsonJacobian(modelInstance* model)
{
    const Params* p = model->params;
    const States* x = (const States*)model->states;
    double*       J = model->jacobian;

    double d = x->x - sin(p->omega * model->time);
    J[0] = -p->k * (1.0 + 3.0 * p->c * d * d);
}

/**
 * Prothero-Robinson time derivative: df/dt
 *
 * The partial derivative with respect to the time, with x held fixed
 * (dd/dt = -omega*cos(omega*t)):
 *     df/dt = k*(1 + 3*c*d^2)*omega*cos(omega*t) - omega^2*sin(omega*t)
 *
 * Implementation notes:
 * - Without it, the Rosenbrock method would compute it by a finite
 *   difference in time, which costs one more evaluation of f per step
 * - It must be the derivative of protheroRobinsonSystem: change both
 *   together
 */
void protheroRobinsonTimeDerivative(modelInstance* model)
{
    const Params* p    = model->params;
    const States* x    = (const States*)model->states;
    double*       dfdt = model->timeDerivative;
    double        t    = model->time;

    double d = x->x - sin(p->omega * t);
    dfdt[0] = p->k * (1.0 + 3.0 * p->c * d * d) * p->omega * cos(p->omega * t) -
              p->omega * p->omega * sin(p->omega * t);
}
