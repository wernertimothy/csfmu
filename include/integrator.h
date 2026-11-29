/**
 * @file integrator.h
 * @brief The built-in integration methods, the contract of a step and the
 *        explicit Runge-Kutta methods given by their Butcher tableau.
 *
 * A model selects its method in its definition:
 *
 *     .integrator  = &RUNGE_KUTTA_4,
 *     .maxStepSize = 1e-3,
 *
 * simulateTo() (simulation.h) cuts every interval into steps of at most
 * maxStepSize and calls the method's step() once per step: equal steps for a
 * fixed-step method, and for an adaptive one (DORMAND_PRINCE_5) steps whose
 * size the method chooses from its error estimate and the relative
 * tolerance model->relTol.
 *
 * Contract of step(model, hMax, &hTaken), for the built-in methods and for a
 * descriptor a model brings itself (see docs/csfmu_gettingStarted.md):
 *
 * - On entry model->time is the start t of the step and
 *   model->stateDerivatives holds f(t, x, u): simulateTo() has evaluated it.
 *   model->scratch holds scratchVectors * nx doubles of undefined content.
 * - For every further stage the method sets model->time to the time of the
 *   stage and calls evaluateDerivatives() (evaluate.h), never the model's
 *   state equation directly. If that does not return SIM_OK, step() returns
 *   the same status at once; simulateTo() then restores the model (SIM_DISCARD)
 *   or reports the error (SIM_ERROR).
 * - On return the states and model->time are at t + *hTaken. A fixed-step
 *   method takes the whole step: *hTaken = hMax. An adaptive method
 *   (.adaptive = true) takes 0 < *hTaken <= hMax. simulateTo() checks both,
 *   up to rounding, and fails with SIM_ERROR otherwise.
 * - The content of model->stateDerivatives is undefined on return:
 *   simulateTo() evaluates f again at the start of the next step. A method
 *   marked .firstSameAsLast instead leaves f(t + *hTaken, x, u) there, at
 *   exactly that time and the new states, and simulateTo() uses it for the
 *   next step of the same call.
 * - Memory that the method keeps from step to step (e.g. its step-size guess)
 *   lives in model->integratorState, .sizeOfState bytes: zeroed by
 *   resetModel() and part of the model data, so a restored snapshot or a
 *   rolled-back step continues with the same steps.
 *
 * Explicit Runge-Kutta methods
 *
 * An s-stage Runge-Kutta method is given by its Butcher tableau
 *
 *     c_1 | a_11 ... a_1s
 *      .  |  .        .
 *     c_s | a_s1 ... a_ss
 *     ----+--------------
 *         | b_1  ... b_s
 *
 * and takes the step
 *
 *     k_i      = f(t + c_i*h, x + h * sum_j a_ij * k_j)     i = 1 ... s
 *     x(t + h) = x(t) + h * sum_j b_j * k_j
 *
 * The method is explicit if a_ij = 0 for j >= i: every stage only uses the
 * stages before it. Its first stage is then f(t, x), so c_1 = 0.
 * explicitRungeKuttaStep() takes such a step for any explicit tableau, and
 * FORWARD_EULER and RUNGE_KUTTA_4 are built on it. A model brings its own
 * method the same way: a tableau, a step function that passes it to
 * explicitRungeKuttaStep(), and a descriptor with
 * EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(s) vectors of work memory (see
 * docs/csfmu_gettingStarted.md).
 *
 * Embedded methods
 *
 * An embedded method has a second set of weights b^ that gives a solution of
 * a lower order from the same stages. Their difference estimates the error
 * of the step,
 *
 *     err = h * sum_j (b_j - b^_j) * k_j
 *
 * and embeddedRungeKuttaStep() chooses the step size from it: it repeats a
 * step that is too inaccurate with a smaller h, and suggests the next h.
 * DORMAND_PRINCE_5 is built on it.
 *
 * FMI-agnostic: the model layer does not include an FMI header.
 */

#ifndef INTEGRATOR_H
#define INTEGRATOR_H

#include "model.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Butcher tableau of an s-stage Runge-Kutta method.
 *
 * The coefficient matrix is stored in full, row by row (a[i*s + j] = a_ij,
 * counted from 0), so that the same type also describes implicit methods.
 */
typedef struct butcherTableau {
    size_t stages;    /**< Number of stages s, at least 1 */
    const double* a;  /**< Coefficients a_ij [s*s], row-major */
    const double* b;  /**< Weights b_j [s] */
    const double* c;  /**< Nodes c_i [s]: stage i is evaluated at t + c_i*h */

    const double* bHat;  /**< Embedded weights b^_j [s] of an embedded method, NULL (default) = none */
    int embeddedOrder;   /**< Order of the solution with the embedded weights, 0 (default) = none */
} butcherTableau;

/**
 * @brief Work memory explicitRungeKuttaStep() needs for a tableau of s stages.
 *
 * In vectors of length nx, for the .scratchVectors of a descriptor: the
 * states at the start and the stages k_1 ... k_(s-1). The last stage stays
 * in model->stateDerivatives. A single stage (forward Euler) needs none.
 * A constant expression, so it can initialize a static descriptor.
 */
#define EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(stages) ((stages) > 1 ? (size_t)(stages) : (size_t)0)

/**
 * @brief Takes one step of an explicit Runge-Kutta method.
 *
 * Advances the states from model->time by exactly h with the given tableau,
 * under the contract of step() above: on entry model->stateDerivatives holds
 * f(t, x, u), which is the first stage. Every further stage is evaluated with
 * evaluateDerivatives() at its own time t + c_i*h. On return the states and
 * model->time are at t + h. Terms with a coefficient of exactly 0 are left
 * out of the sums.
 *
 * A step function of a descriptor calls it with its tableau:
 *
 *     static simStatus myStep(modelInstance* model, double hMax, double* hTaken)
 *     {
 *         *hTaken = hMax;
 *         return explicitRungeKuttaStep(model, &MY_TABLEAU, hMax);
 *     }
 *
 * @param model   Pointer to the model instance. Its work memory
 *                (model->scratch) must hold
 *                EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(tableau->stages)
 *                vectors: the .scratchVectors of the definition's integrator
 * @param tableau The Butcher tableau of an explicit method
 * @param h       Step size
 *
 * @return
 * - SIM_OK: the states and model->time are at t + h.
 * - The status of a stage evaluation that did not return SIM_OK, at once.
 *   The states then hold an intermediate value; simulateTo() restores or
 *   keeps them.
 * - SIM_ERROR with the reason in model->message if the tableau is missing or
 *   incomplete, is not explicit (c_1 != 0, or a_ij != 0 for j >= i), needs
 *   more work memory than the instance has, or the model's integrator is
 *   marked .firstSameAsLast but the tableau is not (its last row of a must
 *   equal b, and c_s must be 1). The states and model->time are then
 *   unchanged.
 */
simStatus explicitRungeKuttaStep(modelInstance* model, const butcherTableau* tableau, double h);

/**
 * @brief Memory that embeddedRungeKuttaStep() keeps from step to step.
 *
 * The descriptor of an embedded method asks for it with
 * .sizeOfState = sizeof(embeddedRungeKuttaState); it lives in
 * model->integratorState.
 */
typedef struct embeddedRungeKuttaState {
    double stepSizeGuess;  /**< Step size for the next step, 0 = none yet (after resetModel()) */
} embeddedRungeKuttaState;

/**
 * @brief Takes one step of an embedded Runge-Kutta method, with step-size control.
 *
 * Advances the states from model->time by a step of at most hMax that meets
 * the tolerance, under the contract of step() above, and writes its length
 * to *hTaken. Every attempt is a step of explicitRungeKuttaStep() with the
 * tableau; its error is estimated with the embedded weights and measured in
 * the root mean square norm
 *
 *     err = sqrt(1/nx * sum_i (err_i / sc_i)^2)
 *     sc_i = atol_i + rtol * max(|x_i(t)|, |x_i(t + h)|)
 *     atol_i = 0.01 * rtol * nominal_i
 *
 * with rtol = model->relTol (at least 100 * DBL_EPSILON, the accuracy a step
 * can reach) and the nominal value of each state (modelStateNominal()), as
 * FMI 2.0 suggests for the absolute tolerance. An attempt with err <= 1 is
 * taken. Otherwise, and also if err is not finite (a stage that cannot be
 * evaluated that far, e.g. a NaN), it is repeated from the start with a
 * smaller h; the time does not advance.
 *
 * Step size (E. Hairer, S. P. Norsett, G. Wanner, Solving Ordinary
 * Differential Equations I, section II.4):
 * - The first step after resetModel() has no guess yet; it is estimated
 *   from the derivatives at the start and one more evaluation of f
 *   (Hairer's starting step size).
 * - The step tries min(guess, hMax); a guess within 1 % of hMax takes hMax,
 *   so that no tiny step is left before the end.
 * - After an attempt, h_new = h * min(5, max(0.2, 0.9 * err^(-1/(q + 1))))
 *   with q the embeddedOrder: the next guess if the step is taken, the
 *   repetition otherwise. Right after a repetition the step does not grow.
 *   The guess is kept in model->integratorState.
 *
 * @param model   Pointer to the model instance. Its work memory must hold
 *                EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(tableau->stages)
 *                vectors, and its integrator state an embeddedRungeKuttaState
 *                (.sizeOfState of the definition's integrator)
 * @param tableau The Butcher tableau of an explicit method with embedded
 *                weights (bHat and embeddedOrder set)
 * @param hMax    Longest step to take
 * @param hTaken  Receives the length of the step taken, 0 < *hTaken <= hMax
 *
 * @return
 * - SIM_OK: the states and model->time are at t + *hTaken.
 * - SIM_DISCARD with the reason in model->message: the derivatives at the
 *   start are not finite, or the step size the error estimate asks for is
 *   below 1e-14 * max(1, |t|), the resolution of the time (a step that
 *   hMax makes that short is taken all the same).
 * - The status of a stage evaluation that did not return SIM_OK, at once.
 * - SIM_ERROR with the reason in model->message if the tableau is refused
 *   (see explicitRungeKuttaStep()), has no embedded weights, or the instance
 *   has too little integrator state. The states and model->time are then
 *   unchanged.
 */
simStatus embeddedRungeKuttaStep(modelInstance* model, const butcherTableau* tableau, double hMax, double* hTaken);

/**
 * @brief Butcher tableau of the forward Euler method.
 *
 *     0 | 0
 *     --+--
 *       | 1
 */
extern const butcherTableau FORWARD_EULER_TABLEAU;

/**
 * @brief Butcher tableau of the classic Runge-Kutta method of order 4.
 *
 *     0   |
 *     1/2 | 1/2
 *     1/2 | 0    1/2
 *     1   | 0    0    1
 *     ----+-------------------
 *         | 1/6  1/3  1/3  1/6
 */
extern const butcherTableau RUNGE_KUTTA_4_TABLEAU;

/**
 * @brief Forward (explicit) Euler method, order 1.
 *
 *     x(t + h) = x(t) + h * f(t, x)
 *
 * Uses the derivatives simulateTo() evaluated at the start, so a step costs
 * no further evaluation. Conditionally stable: maxStepSize must be small
 * enough for the fastest dynamics of the model. Needs no work memory.
 * Tableau: FORWARD_EULER_TABLEAU.
 */
extern const integratorDef FORWARD_EULER;

/**
 * @brief Classic Runge-Kutta method, order 4.
 *
 *     k1 = f(t,       x)
 *     k2 = f(t + h/2, x + h/2 * k1)
 *     k3 = f(t + h/2, x + h/2 * k2)
 *     k4 = f(t + h,   x + h * k3)
 *     x(t + h) = x(t) + h * (k1/6 + k2/3 + k3/3 + k4/6)
 *
 * k1 is the derivative simulateTo() evaluated at the start, so a step costs
 * three further evaluations, each at its own stage time. Suits most non-stiff
 * systems. Needs 4 vectors of work memory. Tableau: RUNGE_KUTTA_4_TABLEAU.
 */
extern const integratorDef RUNGE_KUTTA_4;

/**
 * @brief Butcher tableau of the Dormand-Prince method 5(4).
 *
 * 7 stages; the solution is of order 5, the embedded one of order 4. The
 * last row of a equals b, so the last stage is f at the new state (first
 * same as last). Coefficients from J. R. Dormand, P. J. Prince, "A family of
 * embedded Runge-Kutta formulae", J. Comp. Appl. Math. 6 (1980) 19-26, the
 * method of Hairer's code DOPRI5.
 */
extern const butcherTableau DORMAND_PRINCE_5_TABLEAU;

/**
 * @brief Dormand-Prince method 5(4), adaptive, order 5.
 *
 * An explicit Runge-Kutta method that chooses its step size so that the
 * estimated error of every step meets the relative tolerance model->relTol
 * (see embeddedRungeKuttaStep()). Steps are never longer than maxStepSize.
 * A step costs six evaluations of f, since the last stage of one step is
 * the first of the next (first same as last). Suits non-stiff systems whose
 * time scales change, and gives accurate results with few steps. Needs 7
 * vectors of work memory. Tableau: DORMAND_PRINCE_5_TABLEAU.
 */
extern const integratorDef DORMAND_PRINCE_5;

#ifdef __cplusplus
}
#endif

#endif
