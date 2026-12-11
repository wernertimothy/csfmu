#include <math.h>
#include "variables.h"

/**
 * Current from the node to ground: through R3, or through the diode
 *
 *     i3 = v_n/R3                       (linear)
 *     i3 = I_s*(exp(v_n/V_T) - 1)       (use_diode, Shockley's diode equation)
 *
 * The diode conducts little below its forward voltage (about 0.5 V for the
 * default I_s and V_T at currents of a milliampere) and steeply more above:
 * it holds the node near that voltage, and blocks for v_n < 0.
 */
static double groundCurrent(const Params* p, double vN)
{
    return p->use_diode ? p->I_s * (exp(vN / p->V_T) - 1.0) : vN / p->R3;
}

/**
 * State equation: the capacitor is charged by the current through R2
 *
 *     C*dv_C/dt = (v_n - v_C)/R2
 *
 * where:
 *     v_n = voltage of the node (algebraic variable, solved before this
 *           function is called, see rcNetworkDaeResidual())
 *     v_C = voltage across the capacitor (state)
 */
void rcNetworkDaeSystem(modelInstance* model)
{
    const Params*     p  = model->params;
    const States*     x  = (const States*)model->states;
    const Algebraics* w  = (const Algebraics*)model->algebraics;
    States*           dx = (States*)model->stateDerivatives;

    dx->v_C = (w->v_n - x->v_C) / (p->R2 * p->C);
}

/**
 * Output equation
 *
 *     node_voltage      = v_n
 *     capacitor_voltage = v_C
 *
 * Implementation notes:
 * - v_n depends on the input u through the algebraic equation, so
 *   node_voltage declares .dependsOn = "u" in variables.c, although this
 *   function does not read u itself
 */
void rcNetworkDaeOutputs(modelInstance* model)
{
    const States*     x   = (const States*)model->states;
    const Algebraics* w   = (const Algebraics*)model->algebraics;
    Outputs*          out = model->outputs;

    out->node_voltage      = w->v_n;
    out->capacitor_voltage = x->v_C;
}

/**
 * Algebraic equation: the currents into the node add up to 0 (Kirchhoff's
 * current law)
 *
 *     0 = (u - v_n)/R1 - (v_n - v_C)/R2 - i3(v_n)
 *
 * The residual is a current (A). Its derivative with respect to v_n,
 * -(1/R1 + 1/R2 + di3/dv_n), is never 0 (di3/dv_n is 1/R3, or
 * I_s/V_T*exp(v_n/V_T) for the diode, both positive), so the equation
 * determines v_n for every v_C and u (index 1).
 *
 * With the diode the equation is nonlinear: after a step of the source the
 * full Newton step overshoots the forward voltage, where the current grows
 * exponentially, and the solver damps it.
 */
void rcNetworkDaeResidual(modelInstance* model)
{
    const Params*     p  = model->params;
    const Inputs*     in = model->inputs;
    const States*     x  = (const States*)model->states;
    const Algebraics* w  = (const Algebraics*)model->algebraics;

    model->algebraicResiduals[0] = (in->u - w->v_n) / p->R1 - (w->v_n - x->v_C) / p->R2 - groundCurrent(p, w->v_n);
}

/**
 * Initialization: checks the parameters
 *
 * Implementation notes:
 * - The variable table can only give the parameters .min = 0, which includes
 *   0 (FMI bounds are inclusive), but the equations divide by all of them.
 *   The check also refuses NaN. The parameters are fixed, so checking them
 *   once per initialization is enough
 * - It runs before the algebraic equation is solved, so a parameter that
 *   would make the solution fail is reported by its name
 */
simStatus rcNetworkDaeInitialize(modelInstance* model)
{
    const Params* p = model->params;

    if (!(p->R1 > 0.0)) {
        return modelError(model, "R1 must be greater than zero, not %g Ohm.", p->R1);
    }
    if (!(p->R2 > 0.0)) {
        return modelError(model, "R2 must be greater than zero, not %g Ohm.", p->R2);
    }
    if (!(p->R3 > 0.0)) {
        return modelError(model, "R3 must be greater than zero, not %g Ohm.", p->R3);
    }
    if (!(p->C > 0.0)) {
        return modelError(model, "C must be greater than zero, not %g F.", p->C);
    }
    if (!(p->V_T > 0.0)) {
        return modelError(model, "V_T must be greater than zero, not %g V.", p->V_T);
    }
    if (!(p->I_s >= 0.0)) {
        return modelError(model, "I_s must not be negative, not %g A.", p->I_s);
    }
    return SIM_OK;
}
