/**
 * @file evaluate.h
 * @brief The single entry point for the state derivatives dx/dt = f(t, x, u),
 *        their Jacobian df/dx and the event indicators z(t, x, u).
 *
 * Every part of the simulation that needs f calls evaluateDerivatives(),
 * never the model's state equation directly. That way the steps that later
 * tasks add in front of and behind the state equation (an input provider
 * that interpolates the inputs, the solution of algebraic equations, the
 * solution with a mass matrix) apply everywhere f is used. The same holds
 * for the Jacobian and the time derivative: evaluateJacobian() and
 * evaluateTimeDerivative() take the model's own or compute them by finite
 * differences of evaluateDerivatives(). An integrator that already holds
 * f(t, x, u), as at the start of every step, uses their variants
 * ...WithCurrentDerivatives(), which do not evaluate it again. The event
 * indicators go through evaluateEventIndicators() for the same reason: they
 * depend on the inputs and the algebraic variables like f.
 *
 * FMI-agnostic: the model layer does not include an FMI header.
 */

#ifndef EVALUATE_H
#define EVALUATE_H

#include "model.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Computes the state derivatives at the current time, states and inputs.
 *
 * Writes f(model->time, model->states, model->inputs) into
 * model->stateDerivatives by calling the model's state equation.
 *
 * @param model Pointer to the model instance
 *
 * @return SIM_OK. The return value is there for the steps to come, which can
 *         fail: SIM_DISCARD for a numerical failure (e.g. an algebraic
 *         equation that does not converge), SIM_ERROR with the reason in
 *         model->message
 */
simStatus evaluateDerivatives(modelInstance* model);

/**
 * @brief Computes the Jacobian df/dx at the current time, states and inputs.
 *
 * Writes the partial derivatives of the state equation with respect to the
 * states into model->jacobian, row by row (jacobian[i*nx + j] = df_i/dx_j):
 *
 * - with the model's Jacobian (model->getJacobian, bound from
 *   def->getJacobian) if it has one;
 * - otherwise by forward differences, one column per state:
 *
 *       df/dx_j = (f(t, x + delta_j * e_j, u) - f(t, x, u)) / delta_j
 *
 *   with the increment delta_j = finiteDifferenceIncrement(x_j, nominal_j)
 *   (linalg.h), scaled by the nominal of the state (modelStateNominal()).
 *   This costs one evaluation of f per state, and the result is accurate to
 *   about 1e-8 relative to the largest entry.
 *
 * Self-contained: it evaluates f(t, x, u) itself first, so a caller needs no
 * evaluateDerivatives() before. On SIM_OK, model->stateDerivatives holds
 * f(t, x, u) on return, with either source of the Jacobian. The states and
 * the time are never changed: every perturbed state is set back exactly.
 * A model without states has nothing to compute.
 *
 * The work memory (model->jacobian, ...) is allocated by newModel() only if
 * the model's integrator is marked .needsJacobian; without it the function
 * refuses to run.
 *
 * @param model Pointer to the model instance
 *
 * @return SIM_OK; the status of an evaluation of f that did not return
 *         SIM_OK (at once; model->stateDerivatives and model->jacobian are
 *         then undefined); or SIM_ERROR with the reason in model->message if
 *         the instance has no work memory for the Jacobian
 */
simStatus evaluateJacobian(modelInstance* model);

/**
 * @brief Computes the time derivative df/dt at the current time, states and inputs.
 *
 * Writes the partial derivatives of the state equation with respect to the
 * time, with the states and inputs held fixed, into model->timeDerivative:
 *
 * - with the model's time derivative (model->getTimeDerivative, bound from
 *   def->getTimeDerivative) if it has one;
 * - otherwise by a forward difference in time:
 *
 *       df/dt = (f(t + delta, x, u) - f(t, x, u)) / delta
 *
 *   with the increment delta = timeDifferenceIncrement(t) (linalg.h). This
 *   costs one more evaluation of f; for a model that does not depend on the
 *   time explicitly, the result is exactly 0.
 *
 * Self-contained, like evaluateJacobian(): it evaluates f(t, x, u) itself
 * first, and on SIM_OK model->stateDerivatives holds f(t, x, u) on return,
 * with either source. The states and the time are never changed: the
 * perturbed time is set back exactly. A model without states has nothing to
 * compute. It uses the work memory of the Jacobian (see evaluateJacobian()).
 *
 * @param model Pointer to the model instance
 *
 * @return SIM_OK; the status of an evaluation of f that did not return
 *         SIM_OK (at once; model->stateDerivatives and model->timeDerivative
 *         are then undefined); or SIM_ERROR with the reason in model->message
 *         if the instance has no work memory for the Jacobian
 */
simStatus evaluateTimeDerivative(modelInstance* model);

/**
 * @brief Computes the Jacobian df/dx from the state derivatives the caller already holds.
 *
 * Same as evaluateJacobian(), but model->stateDerivatives must already hold
 * f(t, x, u) at model->time, the current states and the current inputs, as
 * on entry of an integrator step (see the contract of step() in
 * integrator.h). It is taken as f at the unperturbed point instead of being
 * evaluated again: the finite differences cost one evaluation of f per
 * state, the model's own Jacobian none. Derivatives that are not current give
 * a wrong Jacobian, so evaluateJacobian() is the choice whenever in doubt.
 * On SIM_OK, model->stateDerivatives is unchanged on return; the states and
 * the time are never changed.
 *
 * @param model Pointer to the model instance, with model->stateDerivatives = f(t, x, u)
 *
 * @return As evaluateJacobian()
 */
simStatus evaluateJacobianWithCurrentDerivatives(modelInstance* model);

/**
 * @brief Computes the time derivative df/dt from the state derivatives the caller already holds.
 *
 * Same as evaluateTimeDerivative(), with the precondition of
 * evaluateJacobianWithCurrentDerivatives(): model->stateDerivatives holds
 * f(t, x, u). The finite difference costs one evaluation of f, the model's
 * own time derivative none. On SIM_OK, model->stateDerivatives is unchanged
 * on return; the states and the time are never changed.
 *
 * @param model Pointer to the model instance, with model->stateDerivatives = f(t, x, u)
 *
 * @return As evaluateTimeDerivative()
 */
simStatus evaluateTimeDerivativeWithCurrentDerivatives(modelInstance* model);

/**
 * @brief Computes the event indicators at the current time, states and inputs.
 *
 * Writes z(model->time, model->states, model->inputs) into
 * model->eventIndicators by calling the model's getEventIndicators (see
 * eventIndicatorsFn in model.h), and checks that every indicator is finite.
 * The model must have event indicators (numberOfEventIndicators > 0, and the
 * work memory newModel() allocates for them).
 *
 * @param model Pointer to the model instance
 *
 * @return SIM_OK, or SIM_DISCARD with the reason in model->message if an
 *         indicator is NaN or infinite (a numerical failure; nothing is
 *         restored here, the caller does that)
 */
simStatus evaluateEventIndicators(modelInstance* model);

/**
 * @brief The time derivative of a state equation that does not depend on the time: df/dt = 0.
 *
 * A model whose equations do not depend on the time explicitly binds it as
 * its time derivative,
 *
 *     .getTimeDerivative = zeroTimeDerivative,
 *
 * so that a Rosenbrock step (ROS34PW2) needs no finite difference in time,
 * which would cost one evaluation of f to give exactly 0. Writes 0 into
 * model->timeDerivative.
 *
 * @param model Pointer to the model instance
 */
void zeroTimeDerivative(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
