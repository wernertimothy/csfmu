#include "variables.h"

/**
 * Robertson state equation: dx/dt = f(x)
 *
 * Implements the chemical reactions of H. H. Robertson (1966), the classic
 * stiff test problem of E. Hairer and G. Wanner, Solving Ordinary
 * Differential Equations II:
 *     A -> B          (rate k1*x1)
 *     B + B -> C + B  (rate k2*x2^2)
 *     B + C -> A + C  (rate k3*x2*x3)
 *
 *     dx1/dt = -k1*x1 + k3*x2*x3
 *     dx2/dt =  k1*x1 - k3*x2*x3 - k2*x2^2
 *     dx3/dt =  k2*x2^2
 *
 * where:
 *     k1, k2, k3 = rate constants (parameters)
 *     x1, x2, x3 = concentrations of A, B and C (states)
 *
 * The derivatives sum to 0, so x1 + x2 + x3 stays 1. B is produced slowly
 * and consumed very fast: it rises to about 3.7e-5 within 1e-3 s and then
 * follows a quasi-steady state, while A turns into C over days.
 *
 * Implementation notes:
 * - The equations do not depend on time, and the model has no inputs
 */
void robertsonSystem(modelInstance* model)
{
    const Params* p  = model->params;
    const States* x  = (const States*)model->states;
    States*       dx = (States*)model->stateDerivatives;

    double reaction1 = p->k1 * x->x1;
    double reaction2 = p->k2 * x->x2 * x->x2;
    double reaction3 = p->k3 * x->x2 * x->x3;

    dx->x1 = -reaction1 + reaction3;
    dx->x2 = reaction1 - reaction3 - reaction2;
    dx->x3 = reaction2;
}

/**
 * Robertson output equation: y = h(x)
 *
 * The outputs are the states:
 *     y1 = x1,  y2 = x2,  y3 = x3
 *
 * Implementation notes:
 * - The model has no inputs, hence no feedthrough (.dependsOn = "")
 */
void robertsonOutputs(modelInstance* model)
{
    const States* x   = (const States*)model->states;
    Outputs*      out = model->outputs;

    out->y1 = x->x1;
    out->y2 = x->x2;
    out->y3 = x->x3;
}

/**
 * Robertson Jacobian: df/dx
 *
 * The partial derivatives of the state equation with respect to the states,
 * row by row (model->jacobian[i*nx + j] = df_i/dx_j):
 *
 *     J = [ -k1    k3*x3              k3*x2  ]
 *         [  k1   -k3*x3 - 2*k2*x2   -k3*x2  ]
 *         [  0     2*k2*x2            0      ]
 *
 * Implementation notes:
 * - Every column sums to 0, like the derivatives, so the steps of the
 *   integrator keep x1 + x2 + x3 to rounding
 * - It must be the derivative of robertsonSystem: change both together
 */
void robertsonJacobian(modelInstance* model)
{
    const Params* p = model->params;
    const States* x = (const States*)model->states;
    double*       J = model->jacobian;

    J[0] = -p->k1;
    J[1] = p->k3 * x->x3;
    J[2] = p->k3 * x->x2;

    J[3] = p->k1;
    J[4] = -p->k3 * x->x3 - 2.0 * p->k2 * x->x2;
    J[5] = -p->k3 * x->x2;

    J[6] = 0.0;
    J[7] = 2.0 * p->k2 * x->x2;
    J[8] = 0.0;
}
