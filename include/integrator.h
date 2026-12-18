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
 *   or reports the error (SIM_ERROR). An adaptive method may instead take a
 *   SIM_DISCARD (e.g. algebraic equations without a solution at the stage)
 *   as a failed attempt: it restores the states, f and the time of the start
 *   and tries a shorter step, as embeddedRungeKuttaStep() and
 *   rosenbrockStep() do. SIM_ERROR is always returned at once.
 * - The method counts the work only it knows, in model->statistics.total
 *   (see modelStatistics in model.h), as the built-in methods do: an
 *   adaptive method every attempt it rejects (rejectedSteps), an implicit
 *   one every LU decomposition of its matrix (decompositions) and every
 *   Newton iteration (newtonIterations). The rest is counted for it:
 *   evaluateDerivatives() counts the evaluations, evaluateJacobian() the
 *   Jacobians, simulateTo() the steps taken.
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
 * Implicit methods
 *
 * Explicit methods are stable only for steps h*|lambda| of order 1, where
 * lambda is the fastest eigenvalue of the Jacobian df/dx. A stiff model,
 * whose fastest dynamics are much faster than the solution it follows, then
 * needs far more steps than its accuracy asks for. Implicit methods are
 * stable for any step on such a model. They need the Jacobian of the state
 * equation (evaluateJacobian() in evaluate.h), and their descriptors are
 * marked .needsJacobian:
 *
 * - A diagonally implicit Runge-Kutta method has a tableau with a_ij = 0
 *   for j > i: every stage depends on itself and the stages before it.
 *   diagonallyImplicitRungeKuttaStep() solves each stage by Newton's method.
 *   BACKWARD_EULER is built on it.
 * - A Rosenbrock method (linearly implicit) builds one Newton step into its
 *   coefficients: a step solves one linear system per stage with the same
 *   matrix, without iteration. rosenbrockStep() takes such steps with
 *   step-size control; ROS34PW2 is built on it. rosenbrockFixedStep() takes
 *   them with a fixed step, at a fixed cost per step (no iteration, no
 *   rejection), as real time asks; ROS34PW2_FIXED and
 *   LINEARLY_IMPLICIT_EULER are built on it.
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
 *   The states then hold an intermediate value; the caller restores or
 *   keeps them (simulateTo(), or embeddedRungeKuttaStep() for an attempt).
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
 * evaluated that far, e.g. a NaN) or a stage evaluation returns SIM_DISCARD
 * (e.g. algebraic equations without a solution there), it is repeated from
 * the start with a smaller h; the time does not advance.
 *
 * Step size (E. Hairer, S. P. Norsett, G. Wanner, Solving Ordinary
 * Differential Equations I, section II.4):
 * - The first step after resetModel() has no guess yet; it is estimated
 *   from the derivatives at the start and one more evaluation of f
 *   (Hairer's starting step size). If that evaluation is discarded, the
 *   step starts with the estimate's first guess, the step whose Euler
 *   increment is 1 % of the states.
 * - The step tries min(guess, hMax); a guess within 1 % of hMax takes hMax,
 *   so that no tiny step is left before the end.
 * - After an attempt, h_new = h * min(5, max(0.2, 0.9 * err^(-1/(q + 1))))
 *   with q the embeddedOrder: the next guess if the step is taken, the
 *   repetition otherwise. Right after a repetition the step does not grow.
 *   A step that took all of hMax and could grow by the full factor 5 keeps
 *   a larger guess of the steps before: hMax may have been short (the end
 *   of an interval, an event), and its error then only tells that the step
 *   may grow by at least 5. The guess is kept in model->integratorState.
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
 *   hMax makes that short is taken all the same). If the last attempt had a
 *   stage that could not be evaluated, the message ends with its reason.
 * - SIM_ERROR of a stage evaluation, at once.
 * - SIM_ERROR with the reason in model->message if the tableau is refused
 *   (see explicitRungeKuttaStep()), has no embedded weights or fewer than 2
 *   stages, or the instance has too little integrator state. The states and
 *   model->time are then unchanged.
 */
simStatus embeddedRungeKuttaStep(modelInstance* model, const butcherTableau* tableau, double hMax, double* hTaken);

/**
 * @brief Work memory diagonallyImplicitRungeKuttaStep() needs for a tableau of s stages.
 *
 * In vectors of length nx, for the .scratchVectors of a descriptor: the
 * states at the start, the stages k_1 ... k_s, the explicit part of the
 * stage being solved and the Newton increment. A constant expression, so it
 * can initialize a static descriptor.
 */
#define DIAGONALLY_IMPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(stages) ((size_t)(stages) + 3)

/**
 * @brief Takes one step of a diagonally implicit Runge-Kutta method.
 *
 * Advances the states from model->time by exactly h with the given tableau,
 * under the contract of step() above. The tableau must be diagonally
 * implicit (a_ij = 0 for j > i). Stage i is evaluated at t + c_i*h; it is
 * the solution X of
 *
 *     X = x(t) + h * sum_(j<i) a_ij*k_j + h*a_ii*f(t + c_i*h, X),   k_i = f(t + c_i*h, X)
 *
 * which a stage with a_ii = 0 gives explicitly, and Newton's method finds
 * for a_ii != 0, starting from the explicit part:
 *
 * - The full Newton method: the Jacobian (evaluateJacobian(), the model's or
 *   by finite differences) and the matrix I - h*a_ii*J are evaluated and
 *   decomposed at every iterate, so a stiff and strongly nonlinear stage
 *   converges. The matrix lives in model->iterationMatrix.
 * - The stage has converged when the Newton increment is at most 1e-3 in the
 *   scaled RMS norm of embeddedRungeKuttaStep() (with the relative tolerance
 *   model->relTol and atol_i = 0.01 * rtol * nominal_i): far below the
 *   tolerance. Below rtol = 2.2e-12 the bound is 10 * DBL_EPSILON / rtol
 *   instead, so that it stays above the rounding of the states. At most 10
 *   iterations.
 *
 * On return the states and model->time are at t + h. The method is not
 * adaptive: a step it cannot complete is discarded, and a shorter
 * communication step may succeed.
 *
 * @param model   Pointer to the model instance. Its work memory must hold
 *                DIAGONALLY_IMPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(tableau->stages)
 *                vectors, and its integrator must be marked .needsJacobian
 * @param tableau The Butcher tableau of a diagonally implicit method
 * @param h       Step size
 *
 * @return
 * - SIM_OK: the states and model->time are at t + h.
 * - SIM_DISCARD with the reason in model->message: the Newton iteration of a
 *   stage does not converge in 10 iterations, its matrix is singular or not
 *   finite, or its increment is not finite.
 * - The status of an evaluation of f that did not return SIM_OK, at once.
 *   The states then hold an intermediate value; simulateTo() restores or
 *   keeps them.
 * - SIM_ERROR with the reason in model->message if the tableau is missing or
 *   incomplete, is not diagonally implicit, or the instance lacks the work
 *   memory (scratch or Jacobian). The states and model->time are then
 *   unchanged.
 */
simStatus diagonallyImplicitRungeKuttaStep(modelInstance* model, const butcherTableau* tableau, double h);

/**
 * @brief Coefficients of an s-stage Rosenbrock method.
 *
 * A Rosenbrock method takes the step
 *
 *     (I - h*gamma*J) * k_i = h * f(t + alpha_i*h, x + sum_(j<i) alpha_ij*k_j)
 *                             + h * J * sum_(j<i) gamma_ij*k_j + gamma_i * h^2 * df/dt
 *     x(t + h) = x(t) + sum_j b_j*k_j
 *
 * with the Jacobian J = df/dx and df/dt at the start (t, x), the nodes
 * alpha_i = sum_j alpha_ij, gamma_i = sum_(j<=i) gamma_ij, and the same
 * gamma_ii = gamma for every stage, so that all stages solve with one
 * matrix. The embedded weights b^ give a solution of a lower order for the
 * error estimate. A W-method keeps its order with any matrix in place of J
 * (e.g. a Jacobian by finite differences).
 *
 * The coefficients are stored as they are published, row by row
 * (alpha[i*s + j] = alpha_ij, counted from 0): alpha strictly lower
 * triangular, gamma lower triangular with gamma on the diagonal (the layout
 * of PETSc's TSRosWRegister).
 */
typedef struct rosenbrockMethod {
    size_t stages;        /**< Number of stages s, 1 ... ROSENBROCK_MAX_STAGES */
    const double* alpha;  /**< alpha_ij [s*s], row-major, 0 on and above the diagonal */
    const double* gamma;  /**< gamma_ij [s*s], row-major, 0 above the diagonal, gamma > 0 on it */
    const double* b;      /**< Weights b_j [s] */
    const double* bHat;   /**< Embedded weights b^_j [s], for rosenbrockStep(); NULL = none (fixed steps only) */
    int embeddedOrder;    /**< Order of the solution with the embedded weights, for rosenbrockStep() */
} rosenbrockMethod;

/** @brief The largest number of stages of a Rosenbrock method. */
#define ROSENBROCK_MAX_STAGES 8

/**
 * @brief Work memory rosenbrockStep() and rosenbrockFixedStep() need for a method of s stages.
 *
 * In vectors of length nx, for the .scratchVectors of a descriptor: the
 * states and the derivatives at the start, and one increment per stage. A
 * constant expression, so it can initialize a static descriptor.
 */
#define ROSENBROCK_SCRATCH_VECTORS(stages) ((size_t)(stages) + 2)

/**
 * @brief Takes one step of a Rosenbrock method, with step-size control.
 *
 * Advances the states from model->time by a step of at most hMax that meets
 * the tolerance, under the contract of step() above, and writes its length
 * to *hTaken. The Jacobian (evaluateJacobianWithCurrentDerivatives()) and
 * df/dt (evaluateTimeDerivativeWithCurrentDerivatives(): the model's
 * .getTimeDerivative or a finite difference in time) are evaluated once, at
 * the start, from the f there, which they do not evaluate again; every attempt
 * solves its stages with one LU decomposition of I/(h*gamma) - J, in
 * model->iterationMatrix: no Newton iteration. The step-size control, the
 * error norm and the tolerances are those of embeddedRungeKuttaStep(): an
 * attempt with an error estimate above 1, a singular matrix, or a stage
 * whose evaluation returns SIM_DISCARD, is repeated with a smaller step, and
 * the guess for the next step is kept in model->integratorState.
 *
 * @param model   Pointer to the model instance. Its work memory must hold
 *                ROSENBROCK_SCRATCH_VECTORS(method->stages) vectors, its
 *                integrator state an embeddedRungeKuttaState, and its
 *                integrator must be marked .needsJacobian
 * @param method  The coefficients of the method
 * @param hMax    Longest step to take
 * @param hTaken  Receives the length of the step taken, 0 < *hTaken <= hMax
 *
 * @return
 * - SIM_OK: the states and model->time are at t + *hTaken.
 * - SIM_DISCARD with the reason in model->message: the derivatives, the
 *   Jacobian or df/dt at the start are not finite, or the step size the
 *   error estimate asks for is below 1e-14 * max(1, |t|). If the last
 *   attempt had a stage that could not be evaluated, the message ends with
 *   its reason.
 * - The status of an evaluation of f for the Jacobian or df/dt at the start
 *   that did not return SIM_OK, and SIM_ERROR of a stage, at once.
 * - SIM_ERROR with the reason in model->message if the method is missing or
 *   incomplete, has more than ROSENBROCK_MAX_STAGES stages, is not linearly
 *   implicit, has different gamma_ii or no embedded weights, the instance
 *   lacks work memory, integrator state or the work memory of the Jacobian,
 *   or its integrator is marked .firstSameAsLast. The states and
 *   model->time are then unchanged.
 */
simStatus rosenbrockStep(modelInstance* model, const rosenbrockMethod* method, double hMax, double* hTaken);

/**
 * @brief Takes one step of a Rosenbrock method with a fixed step size.
 *
 * Advances the states from model->time by exactly h, under the contract of
 * step() above: the Jacobian and df/dt at the start, as in rosenbrockStep(),
 * then one attempt with one LU decomposition of I/(h*gamma) - J, without an
 * error estimate. A step therefore costs a fixed amount of work: besides f
 * at its start, one Jacobian (none with the model's .getJacobian, otherwise
 * one evaluation of f per state), one df/dt (none with .getTimeDerivative,
 * e.g. zeroTimeDerivative, otherwise one evaluation of f), one LU
 * decomposition and one evaluation of f per stage after the first. There is
 * no iteration that could fail to converge and no step that is repeated, as
 * a real-time target needs. The tolerance model->relTol is not used, and the
 * method needs no embedded weights.
 *
 * A step function of a descriptor calls it with its method:
 *
 *     static simStatus myStep(modelInstance* model, double hMax, double* hTaken)
 *     {
 *         *hTaken = hMax;
 *         return rosenbrockFixedStep(model, &MY_METHOD, hMax);
 *     }
 *
 * @param model   Pointer to the model instance. Its work memory must hold
 *                ROSENBROCK_SCRATCH_VECTORS(method->stages) vectors, and its
 *                integrator must be marked .needsJacobian
 * @param method  The coefficients of the method (bHat may be NULL)
 * @param h       Step size
 *
 * @return
 * - SIM_OK: the states and model->time are at t + h.
 * - SIM_DISCARD with the reason in model->message: the derivatives, the
 *   Jacobian or df/dt at the start are not finite, or the matrix
 *   I/(h*gamma) - J is singular. A fixed step has no shorter step to try; a
 *   shorter communication step changes the matrix.
 * - The status of an evaluation of f that did not return SIM_OK, at once.
 * - SIM_ERROR with the reason in model->message if the method is missing or
 *   incomplete, has more than ROSENBROCK_MAX_STAGES stages, is not linearly
 *   implicit or has different gamma_ii, the instance lacks work memory or
 *   the work memory of the Jacobian, or its integrator is marked
 *   .firstSameAsLast. The states and model->time are then unchanged.
 */
simStatus rosenbrockFixedStep(modelInstance* model, const rosenbrockMethod* method, double h);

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

/**
 * @brief Butcher tableau of the backward (implicit) Euler method.
 *
 *     1 | 1
 *     --+--
 *       | 1
 */
extern const butcherTableau BACKWARD_EULER_TABLEAU;

/**
 * @brief Backward (implicit) Euler method, order 1.
 *
 *     x(t + h) = x(t) + h * f(t + h, x(t + h))
 *
 * Solved by Newton's method in every step (see
 * diagonallyImplicitRungeKuttaStep()). L-stable: stable for any step on a
 * stiff model, and the fast components die out in one step. Takes steps of
 * maxStepSize like the explicit fixed-step methods; its accuracy is of order
 * 1, so it suits stiff models that need a robust rather than an accurate
 * solution, and serves as a reference. Uses the Jacobian (.getJacobian of
 * the model, or finite differences) and the tolerance model->relTol for the
 * convergence of Newton's method. Needs 4 vectors of work memory and the
 * work memory of the Jacobian. Tableau: BACKWARD_EULER_TABLEAU.
 */
extern const integratorDef BACKWARD_EULER;

/**
 * @brief Coefficients of the Rosenbrock method ROS34PW2.
 *
 * 4 stages; the solution is of order 3, the embedded one of order 2.
 * L-stable (R(inf) = 0) and stiffly accurate, and a W-method. From J. Rang,
 * L. Angermann, "New Rosenbrock W-methods of order 3 for partial
 * differential algebraic equations of index 1", BIT Numer. Math. 45 (2005)
 * 761-787, as PETSc registers it (TSROSWRA34PW2).
 */
extern const rosenbrockMethod ROS34PW2_METHOD;

/**
 * @brief Rosenbrock method ROS34PW2, adaptive, order 3, for stiff models.
 *
 * A linearly implicit method that chooses its step size so that the
 * estimated error of every step meets the relative tolerance model->relTol
 * (see rosenbrockStep()). Stable for any step on a stiff model, and the
 * fast components die out in one step (L-stable); steps are never longer
 * than maxStepSize. A step costs, besides f at its start, one Jacobian
 * (.getJacobian of the model, or one evaluation of f per state), one df/dt
 * (.getTimeDerivative, e.g. zeroTimeDerivative, or one more evaluation of
 * f), one LU decomposition and three further evaluations of f. It keeps its order with an inexact Jacobian (a W-method). Needs 6
 * vectors of work memory and the work memory of the Jacobian. Coefficients:
 * ROS34PW2_METHOD.
 */
extern const integratorDef ROS34PW2;

/**
 * @brief Rosenbrock method ROS34PW2 with a fixed step, order 3, for stiff models in real time.
 *
 * The method of ROS34PW2 with steps of maxStepSize, like the explicit
 * fixed-step methods (see rosenbrockFixedStep()): no error estimate, no
 * repeated step, so every step costs the same. A step costs, besides f at
 * its start, one Jacobian (.getJacobian of the model, or one evaluation of f
 * per state), one df/dt (.getTimeDerivative, e.g. zeroTimeDerivative, or one
 * more evaluation of f), one LU decomposition and three further evaluations
 * of f. Stable for any step on a stiff model, and the fast components die
 * out in one step (L-stable); it keeps its order with an inexact Jacobian
 * (a W-method). The tolerance has no effect. Needs 6 vectors of work memory
 * and the work memory of the Jacobian. Coefficients: ROS34PW2_METHOD.
 */
extern const integratorDef ROS34PW2_FIXED;

/**
 * @brief Coefficients of the linearly implicit Euler method.
 *
 * The Rosenbrock method of one stage with gamma = 1:
 *
 *     (I - h*J) * k = h * f(t, x) + h^2 * df/dt
 *     x(t + h) = x(t) + k
 *
 * Order 1, L-stable, and a W-method: it keeps its order with any matrix in
 * place of J. The term of df/dt makes it follow a stiff component that the
 * time drives (it is 0 for a model that does not depend on time explicitly).
 * No embedded weights: it takes fixed steps only.
 */
extern const rosenbrockMethod LINEARLY_IMPLICIT_EULER_METHOD;

/**
 * @brief Linearly implicit Euler method, order 1, for stiff models in real time.
 *
 * Takes steps of maxStepSize like the explicit fixed-step methods (see
 * rosenbrockFixedStep()), each with one linear system: no iteration, no
 * repeated step, so every step costs the same. A step costs, besides f at
 * its start, one Jacobian (.getJacobian of the model, or one evaluation of f
 * per state), one df/dt (.getTimeDerivative, e.g. zeroTimeDerivative, or one
 * more evaluation of f) and one LU decomposition: the cheapest step of the
 * stiff methods. Stable for any step on a stiff model, and the fast
 * components die out in one step (L-stable). Its accuracy is of order 1. The
 * tolerance has no effect. Needs 3 vectors of work memory and the work
 * memory of the Jacobian. Coefficients: LINEARLY_IMPLICIT_EULER_METHOD.
 */
extern const integratorDef LINEARLY_IMPLICIT_EULER;

#ifdef __cplusplus
}
#endif

#endif
