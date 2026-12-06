#include "variables.h"

/**
 * Plant state equation: dx/dt = f(t, x, u)
 *
 * Implements the differential equation:
 *     tau*dx/dt = -x + k*u_c
 *
 * where u_c is the control signal of the last sample (a discrete state),
 * constant between two sample hits.
 */
void sampledPiPlantSystem(modelInstance* model)
{
    const Params*         p  = model->params;
    const States*         x  = (const States*)model->states;
    const DiscreteStates* xd = model->discreteStates;
    States*               dx = (States*)model->stateDerivatives;

    dx->x = (-x->x + p->k * xd->u_c) / p->tau;
}

/**
 * Output equation: y = h(t, x, u)
 *
 * The outputs are:
 *     y = x
 *     u = u_c
 *
 * Implementation notes:
 * - At a communication point that is a sample hit, the hit is processed at
 *   the start of the next step, so u shows the control signal of the
 *   previous sample there
 */
void sampledPiPlantOutputs(modelInstance* model)
{
    const States*         x   = (const States*)model->states;
    const DiscreteStates* xd  = model->discreteStates;
    Outputs*              out = model->outputs;

    out->y = x->x;
    out->u = xd->u_c;
}

/**
 * Discrete update of the PI controller at the sample hit t_k = k*T_s
 *
 * Samples the plant and computes the control signal, which is held until
 * the next sample:
 *     e_k     = r - x(t_k)
 *     u_c     = Kp*e_k + Ki*I_k
 *     I_(k+1) = I_k + T_s*e_k
 *
 * where T_s is the sample time of the model definition.
 */
simStatus sampledPiPlantUpdate(modelInstance* model)
{
    const Params*   p  = model->params;
    const Inputs*   in = model->inputs;
    const States*   x  = (const States*)model->states;
    DiscreteStates* xd = model->discreteStates;

    double e = in->r - x->x;
    xd->u_c = p->Kp * e + p->Ki * xd->I;
    xd->I += model->def->sampleTime * e;
    xd->n += 1;
    return SIM_OK;
}
