/**
 * @file evaluate.h
 * @brief The single entry point for the state derivatives dx/dt = f(t, x, u),
 *        their Jacobian df/dx, the event indicators z(t, x, u), the outputs,
 *        their directional and time derivatives and the algebraic variables w
 *        of 0 = g(t, x, w, u).
 *
 * Every part of the simulation that needs f calls evaluateDerivatives(),
 * never the model's state equation directly. That way the steps in front of
 * and behind the state equation (the input provider, which moves the inputs
 * with the time, the solution of algebraic equations, the solution with a
 * mass matrix) apply everywhere f is used. The same holds
 * for the Jacobian and the time derivative: evaluateJacobian() and
 * evaluateTimeDerivative() take the model's own or compute them by finite
 * differences of evaluateDerivatives(). An integrator that already holds
 * f(t, x, u), as at the start of every step, uses their variants
 * ...WithCurrentDerivatives(), which do not evaluate it again. The event
 * indicators go through evaluateEventIndicators() and the outputs through
 * evaluateOutputs() for the same reason: they depend on the inputs and the
 * algebraic variables like f. So do the directional derivatives of the
 * outputs (evaluateDirectionalDerivative()), which take the model's own or
 * compute them by finite differences of evaluateOutputs(), and their time
 * derivatives (evaluateOutputDerivatives()), finite differences of
 * evaluateOutputs() in time and along evaluateDerivatives().
 *
 * An instance with an input provider (see inputProviderFn in model.h) has
 * its inputs written for model->time by applyInputProvider() at the start of
 * evaluateDerivatives(), evaluateOutputs() and evaluateEventIndicators(), and
 * so of every function that evaluates through them.
 *
 * A model with algebraic equations (see algebraicResidualFn in model.h) has
 * its algebraic variables solved by evaluateAlgebraics() at the start of
 * each of these functions, so the state equation, the event indicators and
 * the output equation always see algebraic variables that solve
 * 0 = g(t, x, w, u) for the current time, states and inputs.
 *
 * A model with a mass matrix (see massMatrixFn in model.h) has
 * M(t, x) * dx/dt = f solved for dx/dt by evaluateDerivatives(), right after
 * its state equation computed the right-hand side f. So the state derivatives
 * that every integrator, the Jacobian and the time derivative see are the
 * solved dx/dt = M^-1 * f.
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
 * @brief Vectors of length numberOfAlgebraics in model->algebraicScratch.
 *
 * The work memory of evaluateAlgebraics() (the residuals at the current
 * iterate, the Newton increment, the algebraic variables at its start, the
 * iterate a damped step starts from and its simplified correction) and of
 * the derivatives (evaluateJacobian(), evaluateTimeDerivative(),
 * evaluateDirectionalDerivative() and evaluateOutputDerivatives()), which
 * keep the algebraic variables and the residuals of the unperturbed point
 * there. newModel() allocates it for a model with algebraic variables.
 */
#define ALGEBRAIC_SCRATCH_VECTORS 7

/**
 * @brief Writes the inputs at the current time, if an input provider is installed.
 *
 * Calls model->inputProvider with model->time and
 * model->inputProviderContext (see inputProviderFn in model.h). Without a
 * provider it does nothing, and the inputs hold their values.
 * evaluateDerivatives(), evaluateOutputs() and evaluateEventIndicators()
 * call it first; simulateTo() also calls it before it asks the model for its
 * next time event and before an update, which read the inputs too.
 *
 * @param model Pointer to the model instance
 */
void applyInputProvider(modelInstance* model);

/**
 * @brief Solves the algebraic equations at the current time, states and inputs.
 *
 * For a model with algebraic equations 0 = g(t, x, w, u) (see
 * algebraicResidualFn in model.h), solves them for the algebraic variables w
 * (model->algebraics) by Newton's method, starting from their current
 * values (the last solution, or the guesses after an initialization started):
 *
 * - The Jacobian dg/dw is computed by forward differences in every
 *   iteration, with the increment finiteDifferenceIncrement(w_j, nominal_j)
 *   (linalg.h), scaled by the nominal of the algebraic variable
 *   (model->algebraicNominals), unless the LU of the solution before is
 *   reused (next item).
 * - While model->reuseAlgebraicJacobian is set (within a call of
 *   simulateTo(), see setAlgebraicJacobianReuse()) and
 *   model->algebraicJacobianKept, the call first reuses the LU in
 *   model->algebraicJacobian (simplified Newton): full steps
 *   dw_k = -J^-1 * g(w_k), one evaluation of g each. From the second step
 *   on, theta = |dw_k| / |dw_(k-1)| (in the norm below) measures how the
 *   iteration contracts: it has converged when
 *   theta / (1 - theta) * |dw_k|, its estimate of the error left, is within
 *   the bound below, so a contraction measured in the same call verifies
 *   every acceptance; a step that is exactly 0 (a residual exactly 0)
 *   converges too. Where theta exceeds 1/2, a residual or a step is not
 *   finite, or 10 steps do not converge, the call starts again from where
 *   it started and solves as without reuse (the items below), with a new
 *   dg/dw in every iteration: the same iterates, bit for bit, as a call
 *   that never reused the LU. A solution or a derivative within simulateTo()
 *   keeps its LU for the next solution (model->algebraicJacobianKept): the
 *   full method and a derivative always, an iteration that reused it only
 *   if every theta was at most 0.1 (else the next solution takes a new
 *   dg/dw); a failure keeps none. Within a step a solution so costs two to
 *   three evaluations of g, whatever the number of algebraic variables
 *   (a new dg/dw nw more). Outside simulateTo() (the initialization, the
 *   outputs read between steps, the derivatives of the outputs) every
 *   iteration takes a new dg/dw.
 * - Every call takes at least one Newton step, also from values that already
 *   solve the equations, so that a call at a slightly perturbed point moves
 *   the algebraic variables with it, also from a start that solves the
 *   unperturbed equations: the directional derivatives during the
 *   initialization difference whole initialization runs, each of which
 *   solves from the same guesses (see evaluateDirectionalDerivative()). The
 *   other derivatives solve at their unperturbed point only (see
 *   evaluateJacobian()).
 * - With a new dg/dw in every iteration, the iteration has converged when
 *   the root mean square of the Newton increments, each divided by
 *   atol_i + rtol * |w_i|, is at most 1e-3, with
 *   rtol = model->relTol and atol_i = 0.01 * rtol * nominal_i (the
 *   tolerances of the integrators). Below rtol = 2.2e-12 the bound is
 *   10 * DBL_EPSILON / rtol instead, so that it stays above the rounding of
 *   w. It takes at most 50 iterations, more than the 10 of a stage of an
 *   implicit integrator: many solutions have no step that a failure could
 *   shorten (the initialization, the first solution after a set or an
 *   event), and a jump of an input can take more than 10.
 * - An iteration that has not converged is damped where the full step
 *   overshoots (Deuflhard's natural monotonicity test): the step
 *   w + lambda * dw is taken with the largest lambda of 1, 1/2, ..., 1/1024
 *   at which the simplified Newton correction, computed with the same
 *   Jacobian, is at most (1 - lambda/2) times the increment, in the norm
 *   above. Close to the solution the full step passes, so the iterates are
 *   those of the undamped method.
 *
 * A model without algebraic variables has nothing to solve: the function
 * returns SIM_OK at once and calls nothing. On SIM_OK, model->algebraics
 * solve the equations and the content of model->algebraicResiduals is
 * undefined. On failure the algebraic variables keep the values they had.
 *
 * @param model Pointer to the model instance
 *
 * @return SIM_OK; SIM_DISCARD with the reason in model->message for a
 *         numerical failure (a residual that is not finite, a singular or
 *         non-finite Jacobian dg/dw, no step that reduces the correction, an
 *         iteration that does not converge);
 *         SIM_ERROR if the model has algebraic variables but no
 *         getAlgebraicResidual or the instance has no work memory for them
 */
simStatus evaluateAlgebraics(modelInstance* model);

/**
 * @brief Allows or forbids the reuse of the LU of dg/dw, and forgets the one kept.
 *
 * Sets model->reuseAlgebraicJacobian to allowed and clears
 * model->algebraicJacobianKept in either case, so that the next solution of
 * the algebraic equations computes dg/dw anew (see evaluateAlgebraics()).
 * simulateTo() allows the reuse for the duration of a call, and forgets the
 * LU kept wherever it saves or restores the model data: a computation from
 * a saved point (a replay of the event location, a rollback) never depends
 * on what was computed after it, and a snapshot needs no LU. It only sets
 * the two flags, which have no effect without algebraic variables.
 *
 * @param model Pointer to the model instance
 * @param allowed Whether the solutions may reuse the LU from now on
 */
void setAlgebraicJacobianReuse(modelInstance* model, bool allowed);

/**
 * @brief Computes the state derivatives at the current time, states and inputs.
 *
 * Writes the inputs at model->time with the input provider, if one is
 * installed (applyInputProvider()), solves the algebraic equations, if the
 * model has any (evaluateAlgebraics()), then writes f(model->time,
 * model->states, model->inputs) into model->stateDerivatives by calling the
 * model's state equation.
 *
 * For a model with a mass matrix (see massMatrixFn in model.h), the state
 * equation writes the right-hand side f, and the function then solves
 * M * dx/dt = f: it calls the model's getMassMatrix, decomposes M by LU with
 * partial pivoting (luDecompose() in linalg.h) and overwrites
 * model->stateDerivatives with dx/dt = M^-1 * f. With massMatrixFirstState
 * k > 0 only the block of the states from k on is decomposed and solved,
 * and the first k derivatives are those of the state equation. At states
 * that are not finite (the stage of a trial step that overshot), M is not
 * evaluated: model->stateDerivatives is NaN, as the state equation of the
 * same model without a mass matrix would give there, and the function
 * returns SIM_OK.
 *
 * @param model Pointer to the model instance
 *
 * @return SIM_OK, or the status of evaluateAlgebraics() (the state equation
 *         is then not called): SIM_DISCARD for a numerical failure,
 *         SIM_ERROR with the reason in model->message. With a mass matrix
 *         also SIM_DISCARD with the reason in model->message if M is singular
 *         or not finite at finite states (model->stateDerivatives then holds
 *         f, not dx/dt), and SIM_ERROR if the instance has no work memory
 *         for M or its massMatrixFirstState is not a state of the model
 */
simStatus evaluateDerivatives(modelInstance* model);

/**
 * @brief Computes the outputs and local variables at the current time, states and inputs.
 *
 * Writes the inputs at model->time with the input provider, if one is
 * installed (applyInputProvider()), solves the algebraic equations, if the
 * model has any (evaluateAlgebraics()), then calls the model's output
 * equation, which writes model->outputs and model->locals. This is how the simulation
 * computes the outputs: an output that reads an algebraic variable then
 * follows the inputs at once, through the algebraic equations.
 *
 * @param model Pointer to the model instance
 *
 * @return SIM_OK, or the status of evaluateAlgebraics() (the output
 *         equation is then not called)
 */
simStatus evaluateOutputs(modelInstance* model);

/**
 * @brief Computes a directional derivative of the outputs at the current values.
 *
 * Writes the partial derivatives of the unknowns with respect to the knowns,
 * multiplied by the seeds, into results:
 *
 *     results[i] = sum over j of d(unknown i)/d(known j) * seeds[j]
 *
 * Unknowns and knowns are indices into model->def->variables, each of type
 * VAR_REAL. Which ones are allowed depends on initialization:
 *
 * - false (after the initialization): the unknowns are the outputs, the
 *   knowns the inputs. The unperturbed point is evaluateOutputs() at the
 *   current time, states and parameters; for a model with algebraic
 *   equations the derivative is the total derivative along
 *   0 = g(t, x, w, u), and a perturbed point moves the algebraic variables
 *   by their linear response (see evaluateJacobian()) before the output
 *   equation.
 * - true (during the initialization): the unknowns are the outputs and the
 *   calculated parameters, the knowns the inputs, the parameters and the
 *   states and discrete states with .initial = VAR_EXACT. Every evaluation is
 *   an initialization run (initializeModel()) followed by evaluateOutputs(),
 *   so the derivative follows the calculated parameters and the model's
 *   initialize function too, e.g. a state with .initial = VAR_APPROX that
 *   initialize computes from an input.
 *
 * After the initialization, a model that computes the derivative itself
 * (getOutputDirectionalDerivative, see outputDirectionalDerivativeFn in
 * model.h) is called once instead: the seeds of the inputs form the
 * direction, and the results are read from the derivative it writes. The
 * algebraic variables are solved at the current values first
 * (evaluateAlgebraics()), and the part through them, which the model's
 * partial at fixed algebraic variables leaves out, is added by forward
 * differences: per input that a column would be taken for, the output
 * equation at the current inputs and the linear response of the algebraic
 * variables to that input, added only to the outputs that depend on the
 * input. During the initialization, and for a model without
 * its own, the derivatives are computed by forward differences, one column
 * per known whose seed is not 0:
 *
 *     d(unknown)/d(known j) = (unknown(k + delta_j * e_j) - unknown(k)) / delta_j
 *
 * with the increment delta_j = finiteDifferenceIncrement(k_j, nominal_j)
 * (linalg.h), scaled by the nominal of the known (modelVariableNominal()).
 * The error of a column is about sqrt(eps) * |unknown| / max(|k_j|,
 * nominal_j), with eps the machine precision: about 1e-8 relative when the
 * unknown and the known have the same scale, more for a derivative that is
 * small compared with unknown/known. A known with the seed 0 costs nothing.
 * After the initialization, an output gets exactly 0 from an input it does
 * not depend on (modelOutputDependsOn()), and a known that no requested
 * output depends on costs nothing either. The cost is one evaluation for the
 * unperturbed point plus one per column, none if there is no column; during
 * the initialization every evaluation is an initialization run. After the
 * initialization, with algebraic equations, the columns solve nothing: each
 * costs one evaluation of g and of the output equation, after
 * 2 * nw + 1 evaluations of g for dg/dw at the unperturbed point. With the
 * model's own derivative it is one solution of the algebraic equations and
 * one call, with algebraic equations plus dg/dw and one evaluation of g and
 * of the output equation per input; none if there is no column.
 *
 * Self-contained: it evaluates the unperturbed point itself. Every
 * evaluation starts from the model data the function was called with, which
 * it keeps in model->stepStart and restores on return: the model data are
 * unchanged bit for bit, also after a failure. It must therefore not be
 * called during simulateTo(), which keeps the start of its step there.
 *
 * @param model            Pointer to the model instance
 * @param initialization   true during the initialization, false after it
 * @param unknowns         Indices of the unknowns [numberOfUnknowns]
 * @param numberOfUnknowns Number of unknowns
 * @param knowns           Indices of the knowns [numberOfKnowns]
 * @param numberOfKnowns   Number of knowns
 * @param seeds            The direction: one value per known [numberOfKnowns]
 * @param results          The directional derivative: one value per unknown [numberOfUnknowns]
 *
 * @return SIM_OK; SIM_ERROR with the reason in model->message if an index
 *         is no variable or no allowed unknown or known (nothing is then
 *         evaluated and results is unchanged); SIM_ERROR if the model has
 *         its own derivative but the instance lacks its work memory (see
 *         modelInstance.inputDirection); or the status of an evaluation that
 *         did not return SIM_OK (results is then undefined)
 */
simStatus evaluateDirectionalDerivative(modelInstance* model, bool initialization, const unsigned int unknowns[],
                                        size_t numberOfUnknowns, const unsigned int knowns[], size_t numberOfKnowns,
                                        const double seeds[], double results[]);

/**
 * @brief Computes the Jacobian df/dx at the current time, states and inputs.
 *
 * Writes the partial derivatives of the state equation with respect to the
 * states into model->jacobian, row by row (jacobian[i*nx + j] = df_i/dx_j):
 *
 * - with the model's Jacobian (model->getJacobian, bound from
 *   def->getJacobian) if it has one, completed as described below for a
 *   model with algebraic equations or a mass matrix;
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
 * For a model with algebraic equations, f depends on the states also
 * through the algebraic variables, and the Jacobian is the total derivative
 * along 0 = g(t, x, w, u). The algebraic equations are solved once, at the
 * unperturbed point. At a perturbed point the algebraic variables move by
 * their linear response
 *
 *     w = w_b - (dg/dw)^-1 * (g(perturbed, w_b) - g_b)
 *
 * with w_b, the residuals g_b and dg/dw at the unperturbed point, dg/dw by
 * central differences with the increment cbrt(eps) * max(|w_j|, nominal_j):
 * 2 * nw + 1 evaluations of g once, then one per state, and no Newton
 * iteration, so no difference depends on how far a solution converged.
 * A Jacobian the model provides is the partial derivative at fixed w (see
 * jacobianFn in model.h): the part through w is added by one evaluation of
 * f per state, at the unperturbed states and the linear response of w to
 * the perturbed one. On return the algebraic variables are those of the
 * unperturbed point, also after a failure.
 *
 * For a model with a mass matrix, the Jacobian is that of the solved
 * dx/dt = M^-1 * f_rhs. M is decomposed once, at the unperturbed point
 * (M_b), with one more evaluation of f_rhs there; a perturbed point
 * evaluates f_rhs and M and gives the change of dx/dt as
 * M_b^-1 * ((f_rhs - f_rhs,b) - (M - M_b) * dx/dt), so a part of f_rhs or M
 * that does not depend on the perturbed state gives exactly 0. A Jacobian
 * the model provides is that of f_rhs at fixed M (see massMatrixFn in
 * model.h): the part of M^-1 is added by one evaluation of M per state.
 * At states that are not finite the Jacobian is NaN, as dx/dt is there (see
 * evaluateDerivatives()).
 *
 * The work memory (model->jacobian, ...) is allocated by newModel() only if
 * the model's integrator is marked .needsJacobian; without it the function
 * refuses to run.
 *
 * @param model Pointer to the model instance
 *
 * @return SIM_OK; the status of an evaluation that did not return SIM_OK
 *         (at once; model->stateDerivatives and model->jacobian are then
 *         undefined), also SIM_DISCARD with the reason in model->message if
 *         dg/dw or M is singular or not finite at the unperturbed point, or
 *         M not finite at a perturbed one; or SIM_ERROR with the reason in
 *         model->message if the instance has no work memory for the Jacobian
 */
simStatus evaluateJacobian(modelInstance* model);

/**
 * @brief Computes the time derivative df/dt at the current time, states and inputs.
 *
 * Writes the partial derivatives of the state equation with respect to the
 * time, with the states and inputs held fixed, into model->timeDerivative:
 *
 * - with the model's time derivative (model->getTimeDerivative, bound from
 *   def->getTimeDerivative) if it has one, completed as the Jacobian is for
 *   a model with algebraic equations or a mass matrix;
 * - otherwise by a forward difference in time:
 *
 *       df/dt = (f(t + delta, x, u) - f(t, x, u)) / delta
 *
 *   with the increment delta = timeDifferenceIncrement(t) (linalg.h). This
 *   costs one more evaluation of f; for a model that does not depend on the
 *   time explicitly, the result is exactly 0, also with algebraic equations
 *   and a mass matrix that do not (their residuals and M at t + delta are
 *   those at t bit for bit). zeroTimeDerivative gives the same 0 without
 *   the evaluations.
 *
 * Self-contained, like evaluateJacobian(): it evaluates f(t, x, u) itself
 * first, and on SIM_OK model->stateDerivatives holds f(t, x, u) on return,
 * with either source. The states and the time are never changed: the
 * perturbed time is set back exactly. For a model with algebraic equations
 * or a mass matrix it is the total derivative of the solved dx/dt, computed
 * as the Jacobian is (see evaluateJacobian()): the point at t + delta moves
 * the algebraic variables by their linear response and differences f_rhs
 * and M. The model's own time derivative is the partial at fixed w (see
 * timeDerivativeFn in model.h), completed by one evaluation of g, f and M,
 * those that exist. The algebraic variables are set back like the time. A
 * model without states has nothing to compute. It uses the work memory of
 * the Jacobian (see evaluateJacobian()).
 *
 * @param model Pointer to the model instance
 *
 * @return As evaluateJacobian(), with model->timeDerivative in place of
 *         model->jacobian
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
 * state, the model's own Jacobian none, both with the work at the
 * unperturbed point and the evaluations that complete the model's own for
 * a model with algebraic equations or a mass matrix (see
 * evaluateJacobian()). Derivatives that are not current give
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
 * own time derivative none, both with the work that algebraic equations or
 * a mass matrix add (see evaluateTimeDerivative()). On SIM_OK,
 * model->stateDerivatives is unchanged on return; the states and the time
 * are never changed.
 *
 * @param model Pointer to the model instance, with model->stateDerivatives = f(t, x, u)
 *
 * @return As evaluateTimeDerivative()
 */
simStatus evaluateTimeDerivativeWithCurrentDerivatives(modelInstance* model);

/**
 * @brief Computes the event indicators at the current time, states and inputs.
 *
 * Writes the inputs at model->time with the input provider, if one is
 * installed (applyInputProvider()), solves the algebraic equations, if the
 * model has any (evaluateAlgebraics()), then writes z(model->time,
 * model->states, model->inputs) into model->eventIndicators by calling the model's
 * getEventIndicators (see eventIndicatorsFn in model.h), and checks that
 * every indicator is finite. The model must have event indicators
 * (numberOfEventIndicators > 0, and the work memory newModel() allocates for
 * them).
 *
 * @param model Pointer to the model instance
 *
 * @return SIM_OK; the status of evaluateAlgebraics(); or SIM_DISCARD with the
 *         reason in model->message if an indicator is NaN or infinite (a
 *         numerical failure; nothing is restored here, the caller does that)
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

/**
 * @brief Computes the first time derivative of outputs at the current values.
 *
 * Writes the total derivative in time of each output y = h(t, x, u), with
 * the states moving along their derivatives dx/dt = f(t, x, u) and the
 * inputs held:
 *
 *     results[k] = dh/dt + dh/dx * f
 *
 * Outputs are indices into model->def->variables, each a Real output
 * (VAR_OUTPUT, VAR_REAL). The derivative is computed by two forward
 * differences, one in time and one along f:
 *
 *     results[k] = (y(t + dt, x) - y) / dt + (y(t, x + dx * f) - y) / dx
 *
 * with dt = outputTimeDifferenceIncrement(t) and
 * dx = directionDifferenceIncrement() of the states along f, scaled by the
 * nominals of the states (model->stateNominals), so that no state moves by
 * more than its own increment finiteDifferenceIncrement() (linalg.h). f
 * comes from evaluateDerivatives(), so with a mass matrix it is the solved
 * dx/dt. For a model with algebraic equations the derivative is the total
 * derivative along 0 = g(t, x, w, u): they are solved once, with f, and the
 * points of both differences move the algebraic variables by their linear
 * response (see evaluateJacobian()). The discrete states hold their values:
 * the derivative is that of the outputs between events.
 *
 * The error is about sqrt(eps) times the scale of the output over a time
 * scale of 1 (dt) or over the time the fastest state takes to move by its
 * scale (dx), with eps the machine precision: about 1e-8 relative for
 * outputs and states of the same scale. The difference along f is left out
 * if every component of f is 0 or the model has no states. If a component
 * of f is not finite, every result is NaN. The cost is one evaluation of f
 * and three of the outputs; two of the outputs, and no f without states,
 * when the difference along f is left out. With algebraic equations, add
 * their solution, 2 * nw + 1 evaluations of g for dg/dw and one per
 * difference.
 *
 * Self-contained: it evaluates the unperturbed point itself. Every
 * evaluation starts from the model data the function was called with, which
 * it keeps in model->stepStart and restores on return: the model data are
 * unchanged bit for bit, also after a failure. It must therefore not be
 * called during simulateTo(), which keeps the start of its step there. With
 * numberOfOutputs = 0 it evaluates nothing.
 *
 * @param model           Pointer to the model instance
 * @param outputs         Indices of the outputs [numberOfOutputs]
 * @param numberOfOutputs Number of outputs
 * @param results         The time derivatives: one value per output [numberOfOutputs]
 *
 * @return SIM_OK; SIM_ERROR with the reason in model->message if an index
 *         is no variable or no Real output (nothing is then evaluated and
 *         results is unchanged); SIM_ERROR if the model has algebraic
 *         variables but the instance has no memory for them; or the status
 *         of an evaluation that did not return SIM_OK (results is then
 *         undefined)
 */
simStatus evaluateOutputDerivatives(modelInstance* model, const unsigned int outputs[], size_t numberOfOutputs,
                                    double results[]);

#ifdef __cplusplus
}
#endif

#endif
