#include <math.h>
#include "variables.h"

/**
 * State equation of the cart with an inverted pendulum: dx/dt = f(t, x, u)
 *
 * Lagrangian mechanics, with the lean psi measured from upright (positive to
 * the right, the pendulum's end at (x + l*sin(psi), l*cos(psi))) and a
 * friction torque -b*omega in the pivot:
 *
 *     x''   = (F + m*l*omega^2*sin(psi) - m*g*sin(psi)*cos(psi) + (b/l)*cos(psi)*omega)
 *             / (M + m*sin^2(psi))
 *     psi'' = (g*sin(psi) - cos(psi)*x'' - b*omega/(m*l)) / l
 *
 * where F = F_c + F_push is the force of the motor, held between the runs of
 * the controller (a discrete state), plus the force from outside (an input).
 */
void digitalBalancerSystem(modelInstance* model)
{
    const Params*         p  = model->params;
    const Inputs*         in = model->inputs;
    const States*         x  = (const States*)model->states;
    const DiscreteStates* xd = model->discreteStates;
    States*               dx = (States*)model->stateDerivatives;

    double s = sin(x->psi);
    double c = cos(x->psi);
    double force = xd->F_c + in->F_push;
    double cartAcceleration =
        (force + p->m * p->l * x->omega * x->omega * s - p->m * p->g * s * c + (p->b / p->l) * c * x->omega) /
        (p->M + p->m * s * s);

    dx->x = x->v;
    dx->v = cartAcceleration;
    dx->psi = x->omega;
    dx->omega = (p->g * s - c * cartAcceleration - p->b * x->omega / (p->m * p->l)) / p->l;
}

/**
 * Output equation: y = h(t, x, u)
 *
 * The outputs are the cart position, the lean of the pendulum and the force
 * of the motor. At a communication point that is a sample hit, the hit is
 * processed at the start of the next step, so F shows the force held over
 * the step that ends there.
 */
void digitalBalancerOutputs(modelInstance* model)
{
    const States*         x   = (const States*)model->states;
    const DiscreteStates* xd  = model->discreteStates;
    Outputs*              out = model->outputs;

    out->x = x->x;
    out->psi = x->psi;
    out->F = xd->F_c;
}

/**
 * Initialization: refuses parameters the equations or the controller cannot
 * run with (the equations divide by M + m*sin^2(psi), by m*l and by l; the
 * controller takes the sample count modulo the divider)
 */
simStatus digitalBalancerInitialize(modelInstance* model)
{
    const Params* p = model->params;

    if (!(p->M > 0.0) || !(p->m > 0.0) || !(p->l > 0.0)) {
        return modelError(model, "M, m and l must be greater than zero (M = %g kg, m = %g kg, l = %g m).", p->M,
                          p->m, p->l);
    }
    if (p->divider < 1) {
        return modelError(model, "divider must be at least 1, not %d.", p->divider);
    }
    return SIM_OK;
}

/**
 * Discrete update at the sample hits (every 0.02 s): the digital controller
 *
 * At every divider-th hit the controller samples the states and computes a
 * new force of the motor, held until it runs again:
 *
 *     F_c = clamp(K_x*x + K_v*v + K_psi*psi + K_w*omega, -F_max, F_max)
 *
 * If the pendulum leans more than psi_max when the controller runs, the
 * safety switch turns the motor off for good (armed = false, F_c = 0).
 */
simStatus digitalBalancerUpdate(modelInstance* model)
{
    const Params*   p  = model->params;
    const States*   x  = (const States*)model->states;
    DiscreteStates* xd = model->discreteStates;

    if (xd->n % p->divider == 0) {
        if (xd->armed && fabs(x->psi) > p->psi_max) {
            xd->armed = false;
        }
        if (xd->armed) {
            double force = p->K_x * x->x + p->K_v * x->v + p->K_psi * x->psi + p->K_w * x->omega;
            xd->F_c = fmax(-p->F_max, fmin(p->F_max, force));
        } else {
            xd->F_c = 0.0;
        }
    }
    xd->n += 1;
    return SIM_OK;
}
