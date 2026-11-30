#include "variables.h"

/**
 * Van der Pol state equation: dx/dt = f(x)
 *
 * Implements the differential equations:
 *     dx1/dt = x2
 *     dx2/dt = mu*(1 - x1^2)*x2 - x1
 *
 * where:
 *     mu = strength of the nonlinear damping (parameter)
 *     x1 = position (state)
 *     x2 = velocity (state)
 *
 * The damping is negative for |x1| < 1 and positive beyond, so every
 * solution except the rest point approaches a limit cycle. For mu = 1 its
 * period is 6.6633 and its amplitude max|x1| = 2.0086. For a large mu the
 * oscillator is stiff: slow phases, in which x1 creeps from +-2 to +-1,
 * alternate with fast jumps to -+2. For mu = 1000 the period is 1614.40
 * (SciPy's Radau at rtol = 1e-9; the asymptotic estimate is
 * (3 - 2*ln 2)*mu = 1613.7).
 *
 * Implementation notes:
 * - The equations do not depend on time, and the model has no inputs
 */
void vanDerPolSystem(modelInstance* model)
{
    const Params* p  = model->params;
    const States* x  = (const States*)model->states;
    States*       dx = (States*)model->stateDerivatives;

    dx->x1 = x->x2;
    dx->x2 = p->mu * (1.0 - x->x1 * x->x1) * x->x2 - x->x1;
}

/**
 * Van der Pol output equation: y = h(x)
 *
 * The outputs are the states:
 *     y1 = x1
 *     y2 = x2
 *
 * Implementation notes:
 * - The model has no inputs, hence no feedthrough (.dependsOn = "")
 */
void vanDerPolOutputs(modelInstance* model)
{
    const States* x   = (const States*)model->states;
    Outputs*      out = model->outputs;

    out->y1 = x->x1;
    out->y2 = x->x2;
}

/**
 * Van der Pol Jacobian: df/dx
 *
 * The partial derivatives of the state equation with respect to the states,
 * row by row (model->jacobian[i*nx + j] = df_i/dx_j):
 *
 *     J = [ 0                  1             ]
 *         [ -2*mu*x1*x2 - 1    mu*(1 - x1^2) ]
 *
 * Implementation notes:
 * - Without it, the Jacobian would be computed by finite differences of the
 *   state equation, which costs one evaluation per state and is accurate to
 *   about 1e-8; the analytic one is accurate to rounding
 * - It must be the derivative of vanDerPolSystem: change both together
 */
void vanDerPolJacobian(modelInstance* model)
{
    const Params* p = model->params;
    const States* x = (const States*)model->states;
    double*       J = model->jacobian;

    J[0] = 0.0;
    J[1] = 1.0;
    J[2] = -2.0 * p->mu * x->x1 * x->x2 - 1.0;
    J[3] = p->mu * (1.0 - x->x1 * x->x1);
}
