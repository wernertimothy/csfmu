#include <string.h>
#include "evaluate.h"
#include "linalg.h"

/**
 * Implementation notes for evaluateDerivatives():
 * - Today it only calls the state equation. Later steps plug in here, in
 *   this order: the input provider (inputs at the current time), the
 *   solution of the algebraic equations, the state equation, the solution
 *   with the mass matrix
 * - Calls model->getStateDerivatives (not def->getStateDerivatives), so
 *   that a caller may replace the state equation of an instance
 */
simStatus evaluateDerivatives(modelInstance* model)
{
    model->getStateDerivatives(model);
    return SIM_OK;
}

/**
 * Implementation notes for evaluateJacobian():
 * - f is evaluated through evaluateDerivatives(), so the finite differences
 *   see everything that later steps add to f (input provider, algebraic
 *   equations, mass matrix)
 * - The model's Jacobian is called through model->getJacobian, like f
 *   through model->getStateDerivatives: a caller that replaces the state
 *   equation of an instance can replace or clear the Jacobian with it, so
 *   the two never disagree
 * - f at the unperturbed states is kept in model->jacobianScratch and copied
 *   back at the end, so model->stateDerivatives holds f(t, x, u) on return
 * - A perturbed state is set back to the value it had, not by subtracting
 *   the increment, so the states are unchanged bit for bit; also after an
 *   evaluation that failed
 * - Column j divides by the increment x_j + delta_j actually takes (see
 *   finiteDifferenceIncrement())
 */
simStatus evaluateJacobian(modelInstance* model)
{
    const modelDefinition* def = model->def;
    size_t nx = def->numberOfStates;
    if (nx == 0) {
        return SIM_OK;
    }

    simStatus status = evaluateDerivatives(model);
    if (status != SIM_OK) {
        return status;
    }

    if (model->getJacobian) {
        model->getJacobian(model);
        return SIM_OK;
    }

    double* unperturbed = model->jacobianScratch;
    memcpy(unperturbed, model->stateDerivatives, nx * sizeof(double));

    for (size_t j = 0; j < nx; j++) {
        double state = model->states[j];
        double increment = finiteDifferenceIncrement(state, modelStateNominal(def, j));

        model->states[j] = state + increment;
        status = evaluateDerivatives(model);
        model->states[j] = state;
        if (status != SIM_OK) {
            return status;
        }

        for (size_t i = 0; i < nx; i++) {
            model->jacobian[i * nx + j] = (model->stateDerivatives[i] - unperturbed[i]) / increment;
        }
    }

    memcpy(model->stateDerivatives, unperturbed, nx * sizeof(double));
    return SIM_OK;
}
