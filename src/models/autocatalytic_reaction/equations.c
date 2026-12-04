#include "variables.h"

/**
 * Autocatalytic reaction state equation: dx/dt = f(x)
 *
 * Implements the reaction A + B -> 2B, in which the product B speeds up its
 * own production, in a closed vessel:
 *     dA/dt = -k*A*B
 *     dB/dt =  k*A*B
 *
 * where:
 *     k = rate constant (parameter)
 *     A = concentration of A (state)
 *     B = concentration of B (state)
 *
 * The total C0 = A + B stays constant, so B follows the logistic equation
 * dB/dt = k*B*(C0 - B), with the solution
 *     B(t) = C0 / (1 + (C0/B0 - 1)*exp(-k*C0*t)),   A(t) = C0 - B(t)
 *
 * A small seed B0 grows slowly at first, then turns all of A into B in a
 * burst around t = ln(C0/B0 - 1)/(k*C0), 7 ms for the defaults. After the
 * burst the model is stiff: the Jacobian
 *     J = [ -k*B  -k*A ]
 *         [  k*B   k*A ]
 * has the eigenvalues 0 and k*(A - B), which tends to -k*C0 = -1000 1/s, so
 * an explicit method would need steps below about 3 ms.
 *
 * Implementation notes:
 * - The model brings no Jacobian (.getJacobian in variables.c): ROS34PW2
 *   computes it by finite differences of this function in every step
 * - The rate is computed once and enters both derivatives with opposite
 *   signs, so they sum to exactly 0, and so do the columns of the Jacobian
 *   by finite differences: the steps keep A + B to rounding
 * - The equations do not depend on time, and the model has no inputs
 */
void autocatalyticReactionSystem(modelInstance* model)
{
    const Params* p  = model->params;
    const States* x  = (const States*)model->states;
    States*       dx = (States*)model->stateDerivatives;

    double rate = p->k * x->A * x->B;

    dx->A = -rate;
    dx->B = rate;
}

/**
 * Autocatalytic reaction output equation: y = h(x)
 *
 * The outputs are the states:
 *     y_A = A,  y_B = B
 *
 * Implementation notes:
 * - The model has no inputs, hence no feedthrough (.dependsOn = "")
 */
void autocatalyticReactionOutputs(modelInstance* model)
{
    const States* x   = (const States*)model->states;
    Outputs*      out = model->outputs;

    out->y_A = x->A;
    out->y_B = x->B;
}
