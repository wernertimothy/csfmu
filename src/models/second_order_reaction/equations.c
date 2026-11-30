#include "variables.h"

/**
 * Second-order reaction state equation: dx/dt = f(x)
 *
 * Implements the rate law of a reaction whose rate grows with the square of
 * the concentration (e.g. a dimerization 2A -> A2):
 *     dA/dt = -k*A^2
 *
 * where:
 *     k = rate constant (parameter)
 *     A = concentration of A (state)
 *
 * The solution is A(t) = A0 / (1 + k*A0*t). The model is stiff at the
 * start: the time scale of the decay is 1/(k*A), 1e-4 s for the defaults,
 * and it slows down as A falls.
 *
 * Implementation notes:
 * - The equation does not depend on time, and the model has no inputs
 */
void secondOrderReactionSystem(modelInstance* model)
{
    const Params* p  = model->params;
    const States* x  = (const States*)model->states;
    States*       dx = (States*)model->stateDerivatives;

    dx->A = -p->k * x->A * x->A;
}

/**
 * Second-order reaction output equation: y = h(x)
 *
 * The output is the state:
 *     y = A
 *
 * Implementation notes:
 * - The model has no inputs, hence no feedthrough (.dependsOn = "")
 */
void secondOrderReactionOutputs(modelInstance* model)
{
    const States* x   = (const States*)model->states;
    Outputs*      out = model->outputs;

    out->y = x->A;
}

/**
 * Second-order reaction Jacobian: df/dx
 *
 *     d(-k*A^2)/dA = -2*k*A
 *
 * Implementation notes:
 * - Backward Euler evaluates it in every iteration of Newton's method;
 *   without it, it would be computed by finite differences of the state
 *   equation
 * - It must be the derivative of secondOrderReactionSystem: change both
 *   together
 */
void secondOrderReactionJacobian(modelInstance* model)
{
    const Params* p = model->params;
    const States* x = (const States*)model->states;
    double*       J = model->jacobian;

    J[0] = -2.0 * p->k * x->A;
}
