/**
 * @file model.h
 * @brief Core model infrastructure for FMU template.
 *
 * This module provides the model instance structure, the model definition
 * (the description a model publishes about itself) and memory management.
 * It knows neither FMI nor any specific model:
 *
 * - A model describes itself once in a constant ::modelDefinition: its
 *   variables (name, type, role, start value, ...), its equations and its
 *   integrator.
 * - Generic code (the FMI wrapper, the modelDescription.xml generator, a
 *   standalone simulation) works purely on that description.
 *
 * The design enables:
 * - Model-independent FMI wrapper implementation
 * - Standalone simulation without FMI overhead
 * - Model selection at link time (one MODEL_DEFINITION per binary)
 * - Variables of type double, int and bool, and string parameters
 *   (char[MODEL_STRING_SIZE]), declared in any order
 */

#ifndef MODEL_H
#define MODEL_H

#include <stddef.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Forward declaration of the model instance structure.
 *
 * Allows function pointer types to reference modelInstance before
 * the complete structure definition.
 */
typedef struct modelInstance modelInstance;

/**
 * @brief Relative tolerance used when a model suggests none.
 *
 * Applies if defaultExperiment.tolerance of the model definition is 0 (not
 * set) and the integration tool does not define a tolerance either.
 */
#define MODEL_DEFAULT_TOLERANCE 1e-6

/**
 * @brief Size of the message buffer of a model instance (see modelError()).
 *
 * Large enough for a message that names a file by its full path.
 */
#define MODEL_MESSAGE_SIZE 1024

/**
 * @brief Size of the struct field of a string parameter, including the terminating '\0'.
 *
 * A string parameter is declared as char name[MODEL_STRING_SIZE] and holds
 * at most MODEL_STRING_SIZE - 1 bytes of UTF-8 text. The text lives inside
 * the parameter block, so a snapshot of the model (see saveModelData())
 * stays a plain copy of memory.
 */
#define MODEL_STRING_SIZE 256

/**
 * @brief Result of a model-layer computation that can fail.
 *
 * FMI-agnostic; the FMI adapter maps it to its own status codes.
 */
typedef enum {
    SIM_OK,       /**< Done */
    SIM_DISCARD,  /**< Numerical failure that the caller may recover from (e.g. with a smaller step) */
    SIM_ERROR     /**< The model or its setup is invalid; the reason is in model->message */
} simStatus;

/**
 * @brief Function pointer type for computing state derivatives.
 *
 * Model-specific implementations compute dx/dt = f(t, x, u) and store
 * the derivatives in model->stateDerivatives.
 *
 * @param model Pointer to the model instance containing current states and inputs
 */
typedef void (*stateDerivativesFn)(modelInstance* model);

/**
 * @brief Function pointer type for computing the Jacobian of the state equation.
 *
 * Model-specific implementations compute the partial derivatives of
 * dx/dt = f(t, x, u) with respect to the states, at model->time and the
 * current states and inputs, and store them in model->jacobian row by row:
 *
 *     model->jacobian[i*nx + j] = df_i/dx_j
 *
 * where nx is the number of states. It must be the derivative of the state
 * equation the model uses. A model without one gets the Jacobian by finite
 * differences (see evaluateJacobian() in evaluate.h).
 *
 * With algebraic variables (see algebraicResidualFn) or a mass matrix (see
 * massMatrixFn), it is the partial derivative of what the state equation
 * computes, f(t, x, w, u) (the right-hand side with a mass matrix), at
 * fixed algebraic variables, and the simulation adds the rest of the
 * Jacobian of the solved dx/dt by finite differences: the part through the
 * algebraic variables, which move with the states along 0 = g, and that of
 * M^-1 (see evaluateJacobian()).
 *
 * @param model Pointer to the model instance containing current states and inputs
 */
typedef void (*jacobianFn)(modelInstance* model);

/**
 * @brief Function pointer type for computing the time derivative of the state equation.
 *
 * Model-specific implementations compute the partial derivatives of
 * dx/dt = f(t, x, u) with respect to the time t, with the states and inputs
 * held fixed, at model->time and the current states and inputs, and store
 * them in model->timeDerivative:
 *
 *     model->timeDerivative[i] = df_i/dt
 *
 * It is 0 for a model whose equations do not depend on the time explicitly.
 * It stays the partial derivative at fixed inputs while an input provider
 * moves the inputs over a step (see inputProviderFn): evaluateTimeDerivative()
 * adds their part df/du * du/dt itself.
 * It must be the derivative of the state equation the model uses. A model
 * without one gets it by finite differences in time (see
 * evaluateTimeDerivative() in evaluate.h).
 *
 * With algebraic variables (see algebraicResidualFn) or a mass matrix (see
 * massMatrixFn), it is the partial derivative of what the state equation
 * computes, f(t, x, w, u) (the right-hand side with a mass matrix), with
 * the algebraic variables held fixed too, and the simulation adds the part
 * through the algebraic variables and that of M^-1 by finite differences,
 * as for the Jacobian (see jacobianFn).
 *
 * @param model Pointer to the model instance containing current states and inputs
 */
typedef void (*timeDerivativeFn)(modelInstance* model);

/**
 * @brief Description of a numerical integration method.
 *
 * A model selects its method in the definition, e.g.
 * .integrator = &RUNGE_KUTTA_4. The built-in methods and the contract of
 * step() are in integrator.h; a model may also bring its own descriptor.
 */
typedef struct integratorDef {
    const char* name;  /**< Name of the method, for messages */

    /**
     * Takes one step from model->time of at most hMax and writes its length
     * to *hTaken (a fixed-step method takes hMax, an adaptive one may take
     * less). Returns SIM_OK, or the status of a failed evaluation of the state
     * derivatives. See integrator.h for the contract.
     */
    simStatus (*step)(modelInstance* model, double hMax, double* hTaken);

    size_t scratchVectors;  /**< Vectors of length nx the method needs as work memory
                                 (modelInstance.scratch), allocated once by newModel() */
    int order;              /**< Order of accuracy of the method */

    bool adaptive;          /**< The method chooses its own step size: simulateTo() offers steps of
                                 at most min(maxStepSize, tEnd - t) (what remains also if it is up
                                 to 1e-9 * maxStepSize longer) and accepts shorter ones.
                                 false (default): a fixed-step method, which takes every step whole */
    bool firstSameAsLast;   /**< After a step, model->stateDerivatives holds f at the new time and
                                 states, so simulateTo() does not evaluate f again before the next
                                 step of the same call. Adaptive methods only (the build checks it) */
    size_t sizeOfState;     /**< Bytes of memory the method keeps from step to step
                                 (modelInstance.integratorState), e.g. its step-size guess.
                                 Zeroed by resetModel() and part of the model data; 0 = none */
    bool needsJacobian;     /**< The method uses the Jacobian df/dx or the time derivative df/dt
                                 (evaluateJacobian(), evaluateTimeDerivative() in evaluate.h), as an
                                 implicit method does: newModel() allocates their work memory only
                                 then. false (default): the method uses neither */
} integratorDef;

/**
 * @brief Function pointer type for computing model outputs and locals.
 *
 * Model-specific implementations compute y = h(t, x, u) and store
 * the outputs in model->outputs and the local variables in model->locals.
 * It is called at the communication points (and whenever a variable was
 * set since the last call), never at the stages of the integrator, so the
 * state equation must not read the locals.
 *
 * It must not read model->stateDerivatives either: the state equation is
 * not evaluated for the outputs, so the vector holds what the integrator
 * left there (with RUNGE_KUTTA_4 its last stage, at x + h*k3, not the
 * derivatives at the communication point), and it does not follow a
 * variable that is set after the step. An output that needs a derivative
 * (e.g. an acceleration) computes it with a helper function that the state
 * equation calls too.
 *
 * @param model Pointer to the model instance containing current states and inputs
 */
typedef void (*outputsFn)(modelInstance* model);

/**
 * @brief Function pointer type for computing the calculated parameters.
 *
 * Model-specific implementations compute the calculated parameters (see
 * CALCULATED_PARAM()) from the parameters and store them in model->params.
 * They read nothing but the parameters, because the function is called
 * whenever a parameter may have changed: before a variable is read after a
 * set, before the initialization and at the start of a step after a set.
 *
 * @param model Pointer to the model instance
 */
typedef void (*calculateParametersFn)(modelInstance* model);

/**
 * @brief Function pointer type for the initialization of a model.
 *
 * Called by every initialization run (see initializeModel()): after all
 * start values and parameters are set and the calculated parameters are
 * computed, before the algebraic equations are solved (see
 * algebraicResidualFn) and before the outputs are computed. It may set the
 * states and discrete states that are declared with .initial = VAR_APPROX,
 * and the internals. An initialization that needs the algebraic variables
 * for the current states solves them itself with evaluateAlgebraics()
 * (evaluate.h).
 *
 * @param model Pointer to the model instance
 *
 * @return SIM_OK, or the result of modelError() if the model cannot start
 */
typedef simStatus (*initializeFn)(modelInstance* model);

/**
 * @brief Function pointer type for an update of the discrete states.
 *
 * A model has two kinds of update, both of this type:
 *
 * - The discrete update of a sampled-data model
 *   (modelDefinition.discreteUpdate) is called at every sample hit
 *   t_k = sampleOffset + k * sampleTime, with model->time at the hit (at a
 *   communication point: the communication point, which differs from the hit
 *   by rounding at most). It computes the new discrete states (see
 *   DISCRETE_STATE()) from the time, the states, the inputs, the parameters
 *   and the discrete states before the update, and may update the internals.
 * - The event update (modelDefinition.eventUpdate) is called at every time
 *   event (see nextTimeEventFn), with model->time at the event (at a
 *   communication point or at the start of a simulation step: that point,
 *   which differs from the event time by at most 1e-9 * max(1, |t|)), and at
 *   every state event (see eventIndicatorsFn), with model->time at the first
 *   point found where an event indicator has changed its domain, so that the
 *   indicator is already on its new side (with EVENT_AT_STEP_END the end of
 *   the integration step in which it changed, see eventLocationMode). It may
 *   change the discrete states, the internals and also the continuous states
 *   (a reset, e.g. a velocity that changes its sign at an impact).
 *
 * The event update is not told why it runs: it decides from the values of
 * the model what is due (e.g. "h <= 0 and v < 0" for an impact). It runs
 * once for everything that is due at one instant, and it may run when none
 * of its conditions holds (e.g. after the caller set an input that moved an
 * event indicator across its zero): it must then change nothing. A model
 * with both time events and event indicators therefore checks whether its
 * time event is due, e.g. whether the time its getNextTimeEvent returns is
 * at most 1e-9 * max(1, |t|) after model->time.
 *
 * Right before the call, the outputs and local variables are computed for
 * the values before the update, so the function may read them. A time event
 * and a sample hit at the same instant run the event update first, then the
 * discrete update, after one evaluation of the outputs; so does a state
 * event with a sample hit.
 *
 * A hit or an event at a communication point is processed at the start of
 * the step that begins there, so the update sees the inputs set at that
 * point, and the outputs read there show the values before the update (see
 * simulateTo() in simulation.h).
 *
 * @param model Pointer to the model instance
 *
 * @return SIM_OK, the result of modelDiscard() for a numerical failure (the
 *         step is rolled back), or the result of modelError()
 */
typedef simStatus (*updateFn)(modelInstance* model);

/**
 * @brief Function pointer type for the time of the next time event.
 *
 * Model-specific implementations return the time of the next time event of
 * the model: a point in time, known in advance, at which the model switches
 * (e.g. a schedule that turns a signal on at t_on and off at t_off). At that
 * time the integration ends exactly, the model's event update
 * (modelDefinition.eventUpdate) runs, and the integration starts again from
 * there, so no integration step spans the switch.
 *
 * It is called at the start of every simulation step and after every event
 * update and discrete update, with model->time at that point. It computes
 * the time from the model data only (the time, the parameters, the discrete
 * states, the internals) and changes nothing. A model usually keeps the
 * position in its schedule in a discrete state that the event update
 * advances, and returns the next time of the schedule from it.
 *
 * A time that is not after model->time (or after it by at most
 * 1e-9 * max(1, |t|)) is processed at once, at model->time: an event the
 * model scheduled before the start of a step is caught up there, without
 * integrating. This repeats while the model keeps returning such a time, at
 * most 1000 times at one point in time.
 *
 * Because an event at a communication point is processed at that point,
 * model->time in the event update may differ from the time returned here
 * (by at most the tolerance above): don't compare them, advance the
 * schedule instead.
 *
 * @param model Pointer to the model instance
 *
 * @return The time of the next time event, or INFINITY if the model has no
 *         further time event. NaN is an error.
 */
typedef double (*nextTimeEventFn)(modelInstance* model);

/**
 * @brief Function pointer type for computing the event indicators.
 *
 * Model-specific implementations compute the event indicators
 * z = z(t, x, u) of the model and store them in model->eventIndicators
 * (modelDefinition.numberOfEventIndicators values). An indicator describes
 * a switch whose time is not known in advance, e.g. the height of a ball
 * above the floor: a state event happens where an indicator changes its
 * domain, from z_j > 0 to z_j <= 0 or back, as in FMI 2.0.5 (section 3.2.2,
 * fmi2GetEventIndicators: "A state event is triggered when the domain of an
 * event indicator changes from z_j > 0 to z_j <= 0 or vice versa"). Zero
 * belongs to the domain z_j <= 0.
 *
 * After every integration step, the domains are compared with those of the
 * last event (the reference). If one has changed, the time of the change is
 * located to within max(1e-12, 1e-11 * |t|), the integration ends there, the
 * model's event update (modelDefinition.eventUpdate) runs with the
 * indicator on its new side, and the integration starts again. A model for a
 * fixed frame may have its events processed at the end of the step instead,
 * without locating them (modelDefinition.eventLocation, see
 * eventLocationMode). After the updates of an instant the domains are taken
 * as the new reference, so an indicator that an update moves across its
 * zero triggers nothing.
 *
 * An indicator is evaluated at the end of every integration step, at the
 * trial times of the location (if the events are located), at every instant
 * of events and at the start of every simulation step. It reads the time,
 * the states, the inputs, the parameters, the discrete states and the
 * internals, never the outputs or the local variables (which are only
 * computed at the communication points), and changes nothing but
 * model->eventIndicators.
 *
 * Choose the sign of an indicator so that the state the event update leaves
 * lies in the domain z_j <= 0 when it is on the switching surface: a ball
 * that the event update puts back on the floor (h = 0) uses z = -h, so the
 * next impact (h < 0, z > 0) is a change of domain again, even if the
 * flight is shorter than an integration step. An indicator that changes its
 * domain twice within one integration step is not seen; maxStepSize bounds
 * the steps. Scale the indicators to values of order one (FMI 2.0.5,
 * section 3.2.2).
 *
 * @param model Pointer to the model instance
 */
typedef void (*eventIndicatorsFn)(modelInstance* model);

/**
 * @brief Where the state events of a model are processed (modelDefinition.eventLocation).
 *
 * - EVENT_LOCATE (0, the default): the time where an event indicator changes
 *   its domain is located to within max(1e-12, 1e-11 * |t|), by integrating
 *   the step again from its start to trial times, and the event is processed
 *   there (see eventIndicatorsFn). Accurate, but each event costs a number of
 *   further steps that depends on the indicator: about 3 * log2(h / tolerance)
 *   at most for a step h.
 * - EVENT_AT_STEP_END: the event is processed at the end of the integration
 *   step in which an indicator changed its domain, without trials. It comes
 *   up to one step late, and a step costs the same whether an event happens
 *   in it or not, which is what a fixed frame (e.g. a real-time simulation)
 *   needs. For fixed-step methods only: an adaptive one may take long steps
 *   across an event, which the simulation refuses. The event update then
 *   sees the state the step ended in, past the switching surface by up to a
 *   step: write its reset for that, e.g. a ball found below the floor
 *   bounces back with the speed it had at the floor, not with the speed it
 *   has where the step ended.
 */
typedef enum {
    EVENT_LOCATE,      /**< Locate the time of the change of domain, process the event there */
    EVENT_AT_STEP_END  /**< Process the event at the end of the integration step (fixed-step methods) */
} eventLocationMode;

/**
 * @brief Function pointer type for computing the residuals of the algebraic equations.
 *
 * A model may have algebraic equations next to its state equation:
 *
 *     dx/dt = f(t, x, w, u)
 *         0 = g(t, x, w, u)
 *
 * The algebraic variables w (see ALGEBRAIC()) are not integrated but solved
 * from g = 0, given the time, the states and the inputs. Model-specific
 * implementations compute the residuals g at model->time, the current states,
 * algebraic variables (model->algebraics) and inputs, and store them in
 * model->algebraicResiduals (modelDefinition.numberOfAlgebraics values, one
 * per algebraic variable).
 *
 * The simulation solves g = 0 for w by Newton's method whenever it needs the
 * algebraic variables: before every evaluation of the state equation, of the
 * event indicators and of the output equation (see evaluateAlgebraics() in
 * evaluate.h), starting from their last solution. These functions therefore
 * read model->algebraics as solved values. The derivatives (the Jacobian,
 * the time derivative, the directional derivative after the initialization
 * and the time derivatives of the outputs) solve once, at their unperturbed
 * point: at a point of their finite differences the algebraic variables
 * move by their linear response w - (dg/dw)^-1 * dg instead, which solves
 * g = 0 to first order (see evaluateJacobian()). The Jacobian dg/dw is computed by
 * finite differences, with increments scaled by the nominal values of the
 * algebraic variables; it must be nonsingular wherever the model is
 * simulated (index 1: the algebraic equations determine every algebraic
 * variable, given t, x and u). A model of higher index is reduced to index 1
 * before it is written down. Within a call of simulateTo() a solution first
 * reuses the LU of dg/dw that the solution before it left (simplified Newton,
 * see evaluateAlgebraics()), so dg/dw is computed again only where that
 * iteration contracts slowly or not at all.
 *
 * The function reads the time, the states, the algebraic variables, the
 * inputs, the parameters, the discrete states and the internals, never the
 * outputs or the local variables, and changes nothing but
 * model->algebraicResiduals. It is called many times per integration step:
 * once per iteration that reuses the LU of dg/dw (within a step two to three
 * times per solution), numberOfAlgebraics + 1 times per iteration with a
 * new dg/dw, also at values of w the iteration only tries, and per
 * derivative 2 * numberOfAlgebraics + 1 times and once per point of its
 * finite differences. The residuals may have any unit: the iteration
 * measures its convergence in the algebraic variables.
 *
 * @param model Pointer to the model instance
 */
typedef void (*algebraicResidualFn)(modelInstance* model);

/**
 * @brief Function pointer type for computing the mass matrix.
 *
 * A model may write its state equation with a mass matrix:
 *
 *     M(t, x) * dx/dt = f(t, x, u)
 *
 * as the equations of motion of a mechanism come out of Lagrange's equations,
 * M(q) * q'' = f(q, q', u), without inverting M by hand. The state equation
 * (stateDerivativesFn) then writes the right-hand side f into
 * model->stateDerivatives, and this function writes the nx x nx matrix M into
 * model->massMatrix, row by row:
 *
 *     model->massMatrix[i*nx + j] = M_ij
 *
 * The simulation solves M * dx/dt = f by an LU decomposition with partial
 * pivoting after every evaluation of the state equation (see
 * evaluateDerivatives() in evaluate.h), so everything that uses the state
 * derivatives (the integrators, the Jacobian, the event location) sees the
 * solved dx/dt = M^-1 * f. The Jacobian and the time derivative decompose
 * M once, at their unperturbed point, and difference f and M at the points
 * of their finite differences (see evaluateJacobian()). A state whose
 * derivative the state equation gives directly, such as a position whose
 * derivative is its velocity, has the unit row: M_ii = 1 and 0 elsewhere in
 * row i.
 *
 * The states with unit rows may come first in the struct States, and the
 * definition's massMatrixFirstState names the first state after them, k:
 *
 *     M = [ I  0 ]    I of size k, the block B of the states from k on
 *         [ 0  B ]
 *
 * that is, the first k rows are unit rows, and no row of B has an entry in
 * their columns. The function then writes only the entries of B, M_ij with
 * i, j >= k, at the same indices massMatrix[i*nx + j]; the other entries are
 * not read (they are taken as 0 and 1), and dx_i/dt = f_i for i < k. The
 * simulation decomposes B instead of M: (nx - k)^3 / 3 operations instead of
 * nx^3 / 3. Measured with nx = 45 and k = 31: 1.0 instead of 9.4
 * microseconds per evaluation of the derivatives, with the same results.
 * With massMatrixFirstState = 0, the default, the function writes all of M.
 *
 * M must be nonsingular wherever the model is simulated, as the mass matrix
 * of a mechanism is (its kinetic energy is positive for every motion). A
 * matrix that is singular or not finite is a numerical failure: the step is
 * discarded and rolled back.
 *
 * The function is called once per evaluation of the state equation, right
 * after it, and once per point of the finite differences of a Jacobian or
 * a time derivative, but only at finite states: at the stage of a trial
 * step that overshot to states that are not finite, the state derivatives
 * are NaN without it, and the integrator treats them as a NaN of the state
 * equation of a model without a mass matrix. It reads what the state
 * equation reads (the time, the states, the algebraic variables, the
 * inputs, the parameters, the discrete states and the internals), never the
 * outputs or the local variables, and changes nothing but
 * model->massMatrix. A Jacobian or time derivative the model provides
 * (jacobianFn, timeDerivativeFn) is that of the right-hand side f at fixed
 * M: the simulation adds the part of M^-1.
 *
 * @param model Pointer to the model instance
 */
typedef void (*massMatrixFn)(modelInstance* model);

/**
 * @brief Function pointer type for computing a directional derivative of the outputs.
 *
 * Integration tools ask for the partial derivatives of the outputs with
 * respect to the inputs, e.g. to solve an algebraic loop between models.
 * Without this function they are computed by finite differences of the
 * output equation (see evaluateDirectionalDerivative() in evaluate.h), one
 * evaluation per input. A model that knows them computes them here, along a
 * direction du of the inputs, in one call:
 *
 *     dy = dh/du * du
 *
 * The direction is an Inputs struct in model->inputDirection, and the
 * function writes an Outputs struct into model->outputDirectionalDerivative:
 * for every Real output, its change per unit step along du. For the outputs
 * y = Kp*(r - y_m) of a controller:
 *
 *     const Params* p  = model->params;
 *     const Inputs* du = model->inputDirection;
 *     Outputs*      dy = model->outputDirectionalDerivative;
 *     dy->y = p->Kp * (du->r - du->y_m);
 *
 * The rules:
 * - It writes every Real output of the struct. The other fields of the
 *   direction (Integer and Boolean inputs) are 0.
 * - An output gets exactly 0 from an input it does not depend on
 *   (.dependsOn), even if the direction moves that input: the dependencies
 *   the modelDescription.xml publishes hold exactly, as with the finite
 *   differences.
 * - With algebraic variables, it is the partial derivative at fixed
 *   algebraic variables, as for the Jacobian (see jacobianFn). The
 *   simulation adds the part through them, in which w moves with u along
 *   0 = g (dw/du = -(dg/dw)^-1 * dg/du), by finite differences: one
 *   evaluation of g and of the output equation per input the direction
 *   moves, added only to the outputs that depend on that input.
 * - It is called after the initialization only. During the initialization
 *   the derivatives also follow the parameters and the start values through
 *   the initialization, and are always computed by finite differences.
 *
 * It reads what the output equation reads (the time, the states, the
 * algebraic variables, solved at the current values, the inputs, the
 * parameters, the discrete states and the internals) and the direction,
 * never the outputs, the local variables or the state derivatives, and
 * changes nothing but model->outputDirectionalDerivative.
 *
 * @param model Pointer to the model instance
 */
typedef void (*outputDirectionalDerivativeFn)(modelInstance* model);

/**
 * @brief Data type of a model variable.
 *
 * Corresponds to the C type of the struct field the variable lives in.
 */
typedef enum {
    VAR_REAL,     /**< double */
    VAR_INTEGER,  /**< int */
    VAR_BOOLEAN,  /**< bool */
    VAR_STRING    /**< char[MODEL_STRING_SIZE], parameters only */
} varType;

/**
 * @brief Role of a model variable.
 *
 * The role also selects the storage block of the model instance the
 * variable lives in (params, inputs, outputs, locals, states, discrete
 * states or algebraic variables).
 */
typedef enum {
    VAR_PARAMETER,  /**< Constant during a simulation run, lives in model->params */
    VAR_INPUT,      /**< Set from outside, lives in model->inputs */
    VAR_OUTPUT,     /**< Computed by the output equation, lives in model->outputs */
    VAR_STATE,      /**< Continuous state, lives in model->states */
    VAR_LOCAL,      /**< Computed by the output equation and published read-only, but not
                         part of the interface (no output), lives in model->locals */
    VAR_CALCULATED_PARAMETER, /**< Computed from the parameters by calculateParameters and
                                   published read-only, lives in model->params */
    VAR_DISCRETE_STATE,       /**< Discrete state: constant between the updates of the model
                                   (see updateFn), lives in model->discreteStates */
    VAR_ALGEBRAIC             /**< Algebraic variable: solved from the algebraic equations (see
                                   algebraicResidualFn), lives in model->algebraics */
} varRole;

/**
 * @brief Variability of a parameter.
 */
typedef enum {
    VAR_TUNABLE,  /**< May be changed between simulation steps (default) */
    VAR_FIXED     /**< May only be changed before the simulation starts */
} varVariability;

/**
 * @brief How a state or a discrete state is initialized.
 */
typedef enum {
    VAR_EXACT,   /**< The state starts with its start value (default) */
    VAR_APPROX   /**< The start value is a guess: the model's initialize function may
                      replace it (e.g. by a steady state) */
} varInitial;

/**
 * @brief One item of an enumeration type.
 */
typedef struct {
    const char* name;         /**< Published name of the item, unique within its type */
    int         value;        /**< Value of the item, unique within its type */
    const char* description;  /**< Human readable description (optional) */
} modelEnumerationItem;

/**
 * @brief An enumeration type: a named set of integer values.
 *
 * A variable of type int is published as an enumeration by pointing at its
 * type (modelVariable.declaredType). It is still accessed like an Integer
 * variable, but only the values of the items can be set. The field itself
 * stays an int: the underlying type of a C enum is implementation-defined,
 * so its type would not be recognized the same way on every compiler.
 *
 * @code
 * static const modelEnumerationItem INIT_MODE_ITEMS[] = {
 *     { .name = "fixed_start",  .value = 1, .description = "T starts at its start value" },
 *     { .name = "steady_state", .value = 2, .description = "T starts in equilibrium" },
 * };
 * static const modelEnumeration INIT_MODE = {
 *     .name = "InitMode", .items = INIT_MODE_ITEMS, .numberOfItems = ARRAY_LEN(INIT_MODE_ITEMS),
 * };
 * @endcode
 */
typedef struct {
    const char*                 name;           /**< Published name of the type, unique within the model */
    const char*                 description;    /**< Human readable description (optional) */
    const modelEnumerationItem* items;          /**< The items of the type */
    size_t                      numberOfItems;  /**< Number of entries in items */
} modelEnumeration;

/**
 * @brief Optional real value (used for bounds that may be absent).
 *
 * A zero-initialized optReal is "not set", so bounds can simply be
 * omitted from a variable declaration.
 */
typedef struct {
    bool   set;    /**< true if value is meaningful */
    double value;  /**< The value, if set */
} optReal;

/**
 * @brief Description of one model variable.
 *
 * Declared with the PARAM(), CALCULATED_PARAM(), INPUT(), OUTPUT(), LOCAL(), STATE(),
 * DISCRETE_STATE() and ALGEBRAIC() macros, which fill in name, type, role, offset and size from
 * the struct field itself.
 */
typedef struct {
    const char*             name;         /**< Published name, unique within the model */
    varType                 type;         /**< Data type of the struct field */
    varRole                 role;         /**< Role, selects the storage block */
    size_t                  offset;       /**< Byte offset of the field inside its storage block */
    size_t                  size;         /**< sizeof the struct field, filled in by the macros (the
                                               build checks it for strings: a char* pointer has the
                                               same type for _Generic, but not the same size) */
    double                  start;        /**< Start value, converted to the variable's type
                                               (not for strings, see startString) */
    const char*             startString;  /**< String parameters only: start value, NULL (default) = "" */
    const char*             unit;         /**< Unit name (optional, real variables only) */
    const char*             description;  /**< Human readable description (optional) */
    optReal                 min;          /**< Lower bound (optional) */
    optReal                 max;          /**< Upper bound (optional) */
    double                  nominal;      /**< Nominal value, 0 = not set (real variables only) */
    varVariability          variability;  /**< Parameters and calculated parameters only, defaults to VAR_TUNABLE */
    varInitial              initial;      /**< States and discrete states only, defaults to VAR_EXACT (an
                                               algebraic variable always starts from a guess and is
                                               published with initial="approx") */
    const modelEnumeration* declaredType; /**< Integer variables only: the enumeration type of the
                                               variable, NULL (default) = plain Integer */
    const char*             dependsOn;    /**< Outputs only: names of the inputs the output depends on
                                               directly, separated by spaces. "" = none,
                                               NULL (default) = all inputs (see
                                               modelOutputDependsOn()) */
} modelVariable;

/**
 * @brief Definition of a unit in terms of SI base-unit exponents.
 *
 * Example: N/m = kg * s^-2  ->  { .name = "N/m", .kg = 1, .s = -2 }
 */
typedef struct {
    const char* name;  /**< Unit name as used in modelVariable.unit */
    int kg, m, s, A, K, mol, cd, rad;  /**< Exponents of the SI base units */
} modelUnit;

/**
 * @brief Suggested simulation settings of a model.
 */
typedef struct {
    double startTime;  /**< Suggested start time */
    double stopTime;   /**< Suggested stop time */
    double tolerance;  /**< Suggested relative tolerance */
    double stepSize;   /**< Suggested (communication) step size */
} modelExperiment;

/**
 * @brief Everything a model publishes about itself.
 *
 * Each model defines exactly one constant of this type, named
 * MODEL_DEFINITION. It is the single source of truth for the model's
 * variables, equations and integration settings.
 *
 * Naming of the model's functions: a function that computes a quantity is
 * named get<Quantity> (getStateDerivatives, getOutputs, getJacobian,
 * getTimeDerivative, getEventIndicators, getAlgebraicResidual,
 * getMassMatrix, getOutputDirectionalDerivative), as in FMI
 * (fmi2GetDerivatives), here and in the model instance, where the plain name
 * is the quantity itself (model->stateDerivatives, model->outputs,
 * model->jacobian, model->timeDerivative, model->eventIndicators,
 * model->algebraicResiduals, model->massMatrix,
 * model->outputDirectionalDerivative), and getNextTimeEvent. A
 * function that performs an action is named by the action
 * (calculateParameters, initialize, discreteUpdate, eventUpdate).
 */
typedef struct {
    const char* name;         /**< Model name */
    const char* guid;         /**< Globally unique identifier of this model version */
    const char* description;  /**< Human readable description (optional) */
    const char* version;      /**< Model version (optional) */

    const modelVariable* variables;  /**< Table of all published variables */
    size_t numberOfVariables;        /**< Number of entries in variables */

    const modelUnit* units;  /**< Table of unit definitions (optional) */
    size_t numberOfUnits;    /**< Number of entries in units */

    size_t sizeOfParams;    /**< sizeof(Params), 0 if the model has no parameters */
    size_t sizeOfInputs;    /**< sizeof(Inputs), 0 if the model has no inputs */
    size_t sizeOfOutputs;   /**< sizeof(Outputs), 0 if the model has no outputs */
    size_t sizeOfLocals;    /**< sizeof(Locals), 0 if the model has no local variables */
    size_t sizeOfInternals; /**< sizeof(Internals), 0 if the model has no internals. Internals are
                                 memory of the model that is not published: zeroed by
                                 resetModel() and part of the model data (see saveModelData()) */
    size_t sizeOfDiscreteStates; /**< sizeof(DiscreteStates), 0 if the model has no discrete states.
                                      Discrete states change only in an update of the model (see
                                      discreteUpdate) and are part of the model data */
    size_t numberOfStates;  /**< Number of continuous states (nx) */

    stateDerivativesFn getStateDerivatives;  /**< dx/dt = f(t,x,u) */
    outputsFn          getOutputs;           /**< y = h(t,x,u) */
    jacobianFn         getJacobian;          /**< df/dx (optional): NULL = finite differences
                                                  (see evaluateJacobian() in evaluate.h) */
    timeDerivativeFn   getTimeDerivative;    /**< df/dt (optional): NULL = finite differences in time
                                                  (see evaluateTimeDerivative() in evaluate.h) */
    const integratorDef* integrator;         /**< Numerical integration method, e.g. &RUNGE_KUTTA_4
                                                  (see integrator.h) */
    double             maxStepSize;          /**< Largest allowed integration step */

    calculateParametersFn calculateParameters;  /**< Calculated parameters (optional, required
                                                     if the model has calculated parameters) */
    initializeFn          initialize;           /**< Initialization (optional) */

    updateFn discreteUpdate;  /**< Update of the discrete states at the sample hits
                                   t_k = sampleOffset + k * sampleTime (optional, see updateFn).
                                   simulateTo() ends an integration step at every hit */
    double   sampleTime;      /**< Time between two sample hits: greater than 0 with a
                                   discreteUpdate, 0 without one */
    double   sampleOffset;    /**< Time of the sample hit with k = 0: at least 0 and less than
                                   sampleTime (the hits lie on this grid whatever the start time) */

    nextTimeEventFn getNextTimeEvent;  /**< Time of the next time event (optional, see
                                            nextTimeEventFn): simulateTo() ends an integration
                                            step there and calls eventUpdate. Set together with
                                            eventUpdate */
    updateFn        eventUpdate;       /**< Update at the time events and the state events
                                            (optional, see updateFn): may change the discrete
                                            states, the internals and the states. Set together
                                            with getNextTimeEvent or getEventIndicators */

    size_t            numberOfEventIndicators;  /**< Number of event indicators (nz), 0 if the model has
                                                     none */
    eventIndicatorsFn getEventIndicators;       /**< Event indicators z (optional, see eventIndicatorsFn):
                                                     simulateTo() locates where one changes its domain,
                                                     ends an integration step there and calls
                                                     eventUpdate. Set together with
                                                     numberOfEventIndicators and eventUpdate */
    eventLocationMode eventLocation;            /**< Where the state events are processed (optional, see
                                                     eventLocationMode): EVENT_LOCATE (0, the default)
                                                     where an indicator changes its domain,
                                                     EVENT_AT_STEP_END at the end of the integration step
                                                     in which it changed, without locating it. Set only
                                                     with event indicators and a fixed-step integrator */

    size_t              numberOfAlgebraics;    /**< Number of algebraic variables (nw), 0 if the model has
                                                    none: the doubles of the struct Algebraics, each
                                                    declared with ALGEBRAIC() */
    algebraicResidualFn getAlgebraicResidual;  /**< Residuals g of the algebraic equations 0 = g(t,x,w,u)
                                                    (optional, see algebraicResidualFn): solved for the
                                                    algebraic variables before every evaluation of the
                                                    state equation, the event indicators and the outputs.
                                                    Set together with numberOfAlgebraics */

    massMatrixFn getMassMatrix;  /**< Mass matrix M of M(t,x)*dx/dt = f(t,x,u) (optional, see
                                      massMatrixFn): the state equation then computes the
                                      right-hand side f, and the simulation solves for dx/dt.
                                      NULL = no mass matrix (M = I) */
    size_t       massMatrixFirstState;  /**< First state of the block that getMassMatrix writes
                                             (optional, see massMatrixFn): M = blockdiag(I, B), the
                                             states before it have unit rows and columns and are not
                                             decomposed. 0 = the whole matrix.
                                             Set only with getMassMatrix, below numberOfStates */

    outputDirectionalDerivativeFn getOutputDirectionalDerivative;  /**< dy = dh/du * du after the
                                                                        initialization (optional, see
                                                                        outputDirectionalDerivativeFn):
                                                                        NULL = finite differences of the
                                                                        output equation (see
                                                                        evaluateDirectionalDerivative() in
                                                                        evaluate.h) */

    modelExperiment defaultExperiment;  /**< Suggested simulation settings */
} modelDefinition;

/**
 * @brief Function pointer type of an input provider, which moves the inputs with the time.
 *
 * Without a provider the inputs hold the values their caller set. A caller
 * that knows how the inputs change over a step (e.g. an FMI wrapper that
 * interpolates them with the derivatives the integration tool sets) installs
 * one on the instance (model->inputProvider, model->inputProviderContext).
 * It writes the inputs at the given time into model->inputs, and leaves
 * every other part of the instance as it is:
 *
 *     void interpolate(modelInstance* model, double time, void* context)
 *     {
 *         Inputs* in = model->inputs;
 *         in->u = u_k + du_k * (time - t_k);
 *     }
 *
 * The evaluations call it at model->time before they evaluate the equations
 * (see applyInputProvider() in evaluate.h), and so do the event logic and
 * the updates of simulateTo(). The same time must give the same inputs, so
 * that an evaluation repeated at a time is repeated bit for bit. The
 * provider belongs to its caller: it is not part of the definition, nor of
 * the model data, and resetModel() keeps it.
 *
 * @param model   Pointer to the model instance whose inputs it writes
 * @param time    The time of the inputs
 * @param context model->inputProviderContext, the caller's data
 */
typedef void (*inputProviderFn)(modelInstance* model, double time, void* context);

/**
 * @brief Counts of the work of the simulation, one counter per kind of work.
 *
 * The counters are raised where the work happens, so they count the methods
 * a model brings itself as well as the built-in ones (see the integrator
 * contract in integrator.h). Each counter counts one kind of work:
 *
 * - derivatives: evaluations of the state equation f, those of the finite
 *   differences of the Jacobian and of the time derivative included. With a
 *   mass matrix, an evaluation of a step at finite states includes the LU
 *   decomposition of M; a Jacobian or a time derivative decomposes M once
 *   and differences f and M at its other points
 * - jacobians: Jacobians df/dx, the model's own (getJacobian) or by finite
 *   differences, whose evaluations of f count in derivatives
 * - decompositions: LU decompositions of the integrator's matrix, the Newton
 *   matrix of an implicit stage or the matrix of a Rosenbrock attempt
 * - steps: integration steps accepted, the steps of the trials of an event
 *   location included
 * - rejectedSteps: attempts that the error estimate of an adaptive method
 *   rejected, those with a stage that could not be evaluated included
 * - newtonIterations: iterations of Newton's method of the implicit stages
 * - locationTrials: trials of the location of a state event, each of which
 *   integrates the step again to a trial time (none with EVENT_AT_STEP_END,
 *   see eventLocationMode)
 * - residuals: evaluations of the residuals g of the algebraic equations,
 *   those of the finite differences of dg/dw and those of the derivatives
 *   (see evaluateJacobian() in evaluate.h) included
 * - algebraicIterations: iterations of Newton's method of the algebraic
 *   equations, those that reuse the LU of dg/dw and those with a new one
 * - algebraicJacobians: Jacobians dg/dw of the algebraic equations by finite
 *   differences, each with its LU decomposition: those of Newton's method and
 *   those of the derivatives at fixed algebraic variables (see
 *   evaluateJacobian() in evaluate.h)
 * - dampedTrials: trials of a Newton step of the algebraic equations with a
 *   damping factor below 1 (the full step is not damped)
 */
typedef struct {
    uint64_t derivatives;
    uint64_t jacobians;
    uint64_t decompositions;
    uint64_t steps;
    uint64_t rejectedSteps;
    uint64_t newtonIterations;
    uint64_t locationTrials;
    uint64_t residuals;
    uint64_t algebraicIterations;
    uint64_t algebraicJacobians;
    uint64_t dampedTrials;
} modelCounts;

/**
 * @brief The cost of the simulation of an instance, in three sets of counts.
 *
 * - total: all the work since newModel() or resetModel(), also that outside
 *   simulateTo() (the outputs, the derivatives of the outputs, the
 *   initialization). The counters raise this set only
 * - lastCall: the work of the last simulateTo() call, the difference of
 *   total over that call; also of a call that failed (the work was done) and
 *   zero for a call that was refused
 * - maximum: each counter's largest value in one simulateTo() call; the
 *   values of one counter and another may come from different calls
 *
 * Not part of the model data: saving or restoring a snapshot (saveModelData(),
 * restoreModelData()) and the rollback of a failed step leave the counts as
 * they are. resetModel() zeroes them.
 */
typedef struct {
    modelCounts total;
    modelCounts lastCall;
    modelCounts maximum;
} modelStatistics;

/**
 * @brief Complete model instance structure.
 *
 * Represents a single instance of a dynamical system model, containing:
 * - A pointer to the model definition
 * - The current time t and the relative tolerance
 * - Storage blocks for parameters, inputs, outputs, local variables and
 *   discrete states (model-specific structs)
 * - A storage block for the internals (model-specific struct, not published)
 * - State and state derivative vectors
 * - The initial guesses of the states and discrete states, which every
 *   initialization starts from (see beginInitialization())
 * - The index of the next sample hit of a sampled-data model
 * - The domains of the event indicators at the last event, and work memory
 *   for locating a state event (see eventIndicatorsFn)
 * - The algebraic variables, their initial guesses, their nominal values and
 *   work memory for solving the algebraic equations (see
 *   algebraicResidualFn), allocated only for a model that has them
 * - Work memory for the mass matrix and its LU decomposition (see
 *   massMatrixFn), allocated only for a model that has one
 * - The nominal values of the states, taken once from the definition (see
 *   modelStateNominal())
 * - Work memory for the integrator, sized for the definition's integrator
 *   (content is undefined between calls; it is neither reset by resetModel()
 *   nor part of saveModelData())
 * - The state of the integrator, which it keeps from step to step (e.g. a
 *   step-size guess): zeroed by resetModel() and part of saveModelData()
 * - Work memory for the Jacobian and the time derivative of the state
 *   equation and the solution of linear systems of its size, allocated only
 *   for an integrator that needs it (.needsJacobian; the same rules apply)
 * - A buffer for rolling back a failed step (see stepStart), which the
 *   directional and time derivatives of the outputs use too (see
 *   evaluateDirectionalDerivative(), evaluateOutputDerivatives())
 * - Work memory for the derivatives of the outputs (see derivativeBase), and
 *   for the model's own directional derivative of the outputs (see
 *   outputDirectionalDerivativeFn), allocated only for a model that has one
 * - Function pointers for model equations and integration
 * - An input provider that its caller may install (see inputProviderFn)
 * - A message buffer that explains the last error (see modelError())
 * - The path of the folder with the model's data files (see resourcePath)
 * - The counts of the work of the simulation (see modelStatistics)
 *
 * Memory layout is managed by newModel() and freeModel().
 *
 * The states are stored as a contiguous vector of doubles because the
 * integrators treat them as such. A model may view the vector through a
 * struct consisting only of doubles (see STATE()). The same holds for the
 * algebraic variables, which Newton's method treats as a vector (see
 * ALGEBRAIC()).
 */
struct modelInstance {
    const modelDefinition* def;              /**< Definition this instance was created from */
    double time;                             /**< Current time t. simulateTo() sets it at the start of every
                                                  integration step and to the end of the interval; the
                                                  integrator sets the times of its stages in between */
    double relTol;                           /**< Relative tolerance for adaptive integrators and the Newton iteration of
                                                  implicit methods (not used by the other fixed-step methods) */
    void* params;                            /**< Parameter block [def->sizeOfParams bytes] */
    void* inputs;                            /**< Input block [def->sizeOfInputs bytes] */
    void* outputs;                           /**< Output block [def->sizeOfOutputs bytes] */
    void* locals;                            /**< Local variable block [def->sizeOfLocals bytes], computed
                                                  by the output equation together with the outputs */
    void* internals;                         /**< Internals block [def->sizeOfInternals bytes], not published.
                                                  The state and output equations only read it */
    double* states;                          /**< Array of current state values [nx] */
    double* stateDerivatives;                /**< Array of computed state derivatives [nx] */
    double* initialGuess;                    /**< The states as the initialization found them [nx]: every
                                                  initializeModel() after the first sets the states with
                                                  .initial = VAR_APPROX back to these guesses before it
                                                  runs. Part of the model data */
    bool hasInitialGuess;                    /**< true once initializeModel() has taken initialGuess (and the
                                                  guesses of the discrete states and algebraic variables); false
                                                  after newModel(), resetModel() and beginInitialization().
                                                  Part of the model data */
    double* stateNominals;                   /**< The nominal value of every state [nx], modelStateNominal() of the
                                                  definition, set once by newModel(): the scale of the absolute
                                                  tolerance and of the increments of finite differences. Read-only;
                                                  it follows from the definition, so it is neither reset by
                                                  resetModel() nor part of the model data. NULL without states */
    double* scratch;                         /**< Work memory for the integrator [def->integrator->scratchVectors
                                                  * nx], NULL if it needs none. Sized by newModel() for the
                                                  definition's integrator: don't switch model->integrator to one
                                                  that needs more */
    double* jacobian;                        /**< Jacobian df/dx [nx*nx], row by row (jacobian[i*nx + j] =
                                                  df_i/dx_j), written by evaluateJacobian() (or its variant
                                                  ...WithCurrentDerivatives()). Work memory like scratch: NULL if the model has no states or its integrator
                                                  does not need it (.needsJacobian), neither reset by
                                                  resetModel() nor part of the model data */
    double* iterationMatrix;                 /**< A matrix of the size of the Jacobian [nx*nx] for the linear
                                                  systems of an implicit method (e.g. I - h*gamma*J), decomposed
                                                  in place with luDecompose(), so that model->jacobian is kept.
                                                  Work memory like jacobian */
    size_t* pivots;                          /**< Row interchanges of an LU decomposition of an nx x nx matrix
                                                  [nx] (see luDecompose() in linalg.h). Work memory like jacobian */
    double* jacobianScratch;                 /**< Work memory of evaluateJacobian() and evaluateTimeDerivative()
                                                  (and their variants ...WithCurrentDerivatives()) [nx]: the
                                                  state derivatives at the unperturbed point. Work memory like
                                                  jacobian */
    double* timeDerivative;                  /**< Time derivative df/dt [nx], written by
                                                  evaluateTimeDerivative() (or its variant
                                                  ...WithCurrentDerivatives()). Work memory like jacobian */
    void* integratorState;                   /**< Memory the integrator keeps from step to step
                                                  [def->integrator->sizeOfState bytes], e.g. the step-size
                                                  guess of an adaptive method; NULL if it keeps none. Zeroed by
                                                  resetModel() and part of the model data, so a restored
                                                  snapshot continues with the same steps */
    void* stepStart;                         /**< Model data at the start of the current step, written by
                                                  saveModelData() and used to roll back a failed step
                                                  [modelDataSize(def) bytes]. Not part of the model data.
                                                  Outside a step, evaluateDirectionalDerivative() and
                                                  evaluateOutputDerivatives() keep the model data of their
                                                  caller here */
    stateDerivativesFn getStateDerivatives;  /**< Function to compute dx/dt = f(t,x,u) */
    const integratorDef* integrator;         /**< Numerical integration method (the definition's, bound by
                                                  resetModel()) */
    outputsFn getOutputs;                    /**< Function to compute y = h(t,x,u) */
    jacobianFn getJacobian;                  /**< Function to compute df/dx (the definition's, bound by
                                                  resetModel()), NULL = finite differences. A caller that replaces
                                                  getStateDerivatives replaces or clears it, too */
    timeDerivativeFn getTimeDerivative;      /**< Function to compute df/dt (the definition's, bound by
                                                  resetModel()), NULL = finite differences in time. A caller that
                                                  replaces getStateDerivatives replaces or clears it, too */
    outputDirectionalDerivativeFn getOutputDirectionalDerivative;  /**< Function to compute dh/du * du (the
                                                  definition's, bound by resetModel()), NULL = finite differences
                                                  of the output equation. A caller that replaces getOutputs
                                                  replaces or clears it, too */
    inputProviderFn inputProvider;           /**< Writes the inputs at a time (see inputProviderFn), NULL = the
                                                  inputs hold their values (after newModel()). Installed and
                                                  removed by the caller, kept by resetModel(), not part of the
                                                  model data */
    void* inputProviderContext;              /**< Passed to inputProvider, the caller's data */
    char message[MODEL_MESSAGE_SIZE];        /**< Reason of the last SIM_ERROR or SIM_DISCARD (see modelError(), modelDiscard()), "" if
                                                  none. Cleared by resetModel(), not part of the model data */
    char* resourcePath;                      /**< Absolute path of the folder with the model's data files
                                                  (resources), UTF-8, ending with a '/'; NULL if unknown.
                                                  Set by the caller with modelSetResourcePath(), read-only for
                                                  the model. Kept by resetModel(), not part of the model data */
    void* discreteStates;                    /**< Discrete state block [def->sizeOfDiscreteStates bytes], changed
                                                  only by an update of the model (see updateFn). Part of the
                                                  model data */
    void* discreteInitialGuess;              /**< The discrete states as the initialization found them
                                                  [def->sizeOfDiscreteStates bytes]: every initializeModel() after
                                                  the first sets the discrete states with .initial = VAR_APPROX
                                                  back to these guesses before it runs. Part of the model data */
    int64_t nextSampleIndex;                 /**< k of the next sample hit t_k = sampleOffset + k * sampleTime
                                                  that is still to be processed. Set by simulateTo() and part of
                                                  the model data of a sampled-data model (see hasSampleIndex) */
    bool hasSampleIndex;                     /**< true once simulateTo() has set nextSampleIndex from the time
                                                  of its first call; false after newModel() and resetModel(). Part
                                                  of the model data of a sampled-data model */
    double* eventIndicators;                 /**< Event indicators z [def->numberOfEventIndicators], written by
                                                  getEventIndicators (see eventIndicatorsFn). Work memory like
                                                  scratch: NULL if the model has no event indicators, neither
                                                  reset by resetModel() nor part of the model data */
    double* eventIndicatorsLeft;             /**< Work memory of simulateTo() [nz]: the indicators at the start of
                                                  the integration step, the left end of the bracket of a state
                                                  event. Work memory like eventIndicators */
    double* eventIndicatorsRight;            /**< Work memory of simulateTo() [nz]: the indicators at the right end
                                                  of the bracket of a state event. Work memory like
                                                  eventIndicators */
    void* eventStepStart;                    /**< Work memory of simulateTo() [modelDataSize(def) bytes]: the model
                                                  data at the start of the current integration step, from which
                                                  the location of a state event steps again (saved only if the
                                                  events are located, see eventLocationMode). Work memory like
                                                  eventIndicators */
    void* eventStepEnd;                      /**< Work memory of simulateTo() [modelDataSize(def) bytes]: the model
                                                  data at the end of the step in which a domain changed. Work
                                                  memory like eventIndicators */
    void* eventBracketEnd;                   /**< Work memory of simulateTo() [modelDataSize(def) bytes]: the model
                                                  data at the right end of the bracket of a state event. Work
                                                  memory like eventIndicators */
    bool* eventIndicatorReference;           /**< The domains of the event indicators at the last event
                                                  [nz]: true where z_j > 0. A domain that differs from it is a
                                                  state event. Set by simulateTo(); part of the model data of a
                                                  model with event indicators (see hasEventIndicatorReference) */
    bool hasEventIndicatorReference;         /**< true once simulateTo() has taken eventIndicatorReference at
                                                  the start of its first call; false after newModel() and
                                                  resetModel(). Part of the model data of a model with event
                                                  indicators */
    double* algebraics;                      /**< Algebraic variables w [def->numberOfAlgebraics], solved by
                                                  evaluateAlgebraics() (see algebraicResidualFn); a model views
                                                  them through a struct of doubles (see ALGEBRAIC()). Part of the
                                                  model data: the last solution is where the next one starts.
                                                  NULL without algebraic variables */
    double* algebraicInitialGuess;           /**< The algebraic variables as the initialization found them [nw]:
                                                  every initializeModel() after the first sets them back to these
                                                  guesses before it runs (see hasInitialGuess). Part of the model
                                                  data */
    double* algebraicNominals;               /**< The nominal value of every algebraic variable [nw],
                                                  modelAlgebraicNominal() of the definition, set once by
                                                  newModel(): the scale of the absolute tolerance and of the
                                                  finite-difference increments of the Newton iteration. Read-only,
                                                  like stateNominals */
    double* algebraicResiduals;              /**< Residuals g of the algebraic equations [nw], written by
                                                  getAlgebraicResidual. Work memory like scratch: NULL without
                                                  algebraic variables, neither reset by resetModel() nor part of
                                                  the model data */
    double* algebraicJacobian;               /**< The Jacobian dg/dw [nw*nw], row by row, decomposed in place by
                                                  the Newton iteration and by the derivatives at fixed algebraic
                                                  variables. Within a call of simulateTo() its LU is kept from one
                                                  solution to the next (see algebraicJacobianKept). Work memory
                                                  like algebraicResiduals */
    size_t* algebraicPivots;                 /**< Row interchanges of the LU decomposition of algebraicJacobian
                                                  [nw]. Work memory like algebraicResiduals */
    double* algebraicScratch;                /**< Work memory of evaluateAlgebraics() and of the derivatives at
                                                  fixed algebraic variables [ALGEBRAIC_SCRATCH_VECTORS * nw, see
                                                  evaluate.h]. Work memory like algebraicResiduals */
    bool reuseAlgebraicJacobian;             /**< Whether a solution of the algebraic equations may reuse the LU
                                                  in algebraicJacobian: set by setAlgebraicJacobianReuse() for
                                                  the duration of a call of simulateTo() (see
                                                  evaluateAlgebraics()). Work state: not part of the model data;
                                                  cleared by resetModel() */
    bool algebraicJacobianKept;              /**< Whether algebraicJacobian holds an LU of dg/dw that the next
                                                  solution may reuse: set by a solution and by a derivative while
                                                  reuseAlgebraicJacobian is set, cleared by
                                                  setAlgebraicJacobianReuse(), by a failed solution and by one
                                                  whose reuse contracted slowly (see evaluateAlgebraics()). Work
                                                  state like reuseAlgebraicJacobian */
    double* massMatrix;                      /**< Mass matrix M [nx*nx], row by row (massMatrix[i*nx + j] = M_ij),
                                                  written by getMassMatrix (see massMatrixFn); evaluateDerivatives()
                                                  gathers the block from massMatrixFirstState on to the front of the
                                                  array and decomposes it there. Work memory like scratch: NULL
                                                  if the model has no mass matrix, neither reset by resetModel()
                                                  nor part of the model data */
    size_t* massMatrixPivots;                /**< Row interchanges of the LU decomposition of massMatrix [nx], and of
                                                  massMatrixDecomposition while the derivatives use it. Work memory
                                                  like massMatrix */
    double* massMatrixDecomposition;         /**< Work memory of the Jacobian and the time derivative of a model
                                                  with a mass matrix [nx*nx]: the LU decomposition of M (of its
                                                  block from massMatrixFirstState on, at the front of the array) at
                                                  the unperturbed point, kept while getMassMatrix writes M at perturbed
                                                  points into massMatrix (see evaluateJacobian()). Allocated for a
                                                  model with a mass matrix whose integrator asks for the work memory
                                                  of the Jacobian (.needsJacobian), NULL otherwise; neither reset by
                                                  resetModel() nor part of the model data */
    double* massMatrixScratch;               /**< Work memory of the same derivatives [2*nx]: the right-hand side f
                                                  and M * dx/dt at the unperturbed point. Allocated like
                                                  massMatrixDecomposition */
    void* derivativeBase;                    /**< Work memory of evaluateDirectionalDerivative() and
                                                  evaluateOutputDerivatives() [def->sizeOfParams +
                                                  def->sizeOfOutputs bytes]: the parameter block and then the
                                                  output block at the unperturbed point.
                                                  Neither reset by resetModel() nor part of the model data */
    void* inputDirection;                    /**< The direction du of the inputs [def->sizeOfInputs bytes], an
                                                  Inputs struct, written by evaluateDirectionalDerivative() for
                                                  getOutputDirectionalDerivative (see
                                                  outputDirectionalDerivativeFn). Work memory like
                                                  derivativeBase: NULL if the definition has no
                                                  getOutputDirectionalDerivative */
    void* outputDirectionalDerivative;       /**< dy = dh/du * du [def->sizeOfOutputs bytes], an Outputs struct,
                                                  written by getOutputDirectionalDerivative. Work memory like
                                                  inputDirection */
    modelStatistics statistics;              /**< The counts of the work of the simulation (see modelStatistics).
                                                  Raised by the core, and by an integrator of a model's own for
                                                  the work only it knows (see the integrator contract in
                                                  integrator.h); read-only for every other caller. Zeroed by
                                                  resetModel(), not part of the model data */
};

/**
 * @brief Creates and initializes a new model instance.
 *
 * Allocates memory for a model instance and all its storage blocks as
 * described by the definition, then calls resetModel() so that every
 * variable holds its start value and the function pointers are bound.
 *
 * On allocation failure, any partially allocated memory is freed before
 * returning NULL to prevent memory leaks.
 *
 * @param def Definition of the model to instantiate (must outlive the instance)
 *
 * @return Pointer to newly allocated model instance, or NULL if def is NULL
 *         or allocation fails
 *
 * @note The caller is responsible for freeing the returned instance using freeModel()
 *
 * @see freeModel(), resetModel()
 */
modelInstance* newModel(const modelDefinition* def);

/**
 * @brief Brings a model instance back to its state right after newModel().
 *
 * Sets the time to 0 and the relative tolerance to the model's default
 * (see modelDefaultTolerance()), zeroes all storage blocks (including the
 * internals, which have no start values), writes the start value of every
 * variable in the definition's variable table, (re-)binds the function
 * pointers from the definition, forgets the initial guesses (see
 * beginInitialization()) of the states, discrete states and algebraic
 * variables, the index of the next sample hit and the
 * reference domains of the event indicators (see simulateTo()), zeroes the
 * counts of the work (see modelStatistics) and clears the message. The
 * resource path
 * (see modelSetResourcePath()) is kept: it belongs to the instance, not to
 * a simulation. This function is NULL-safe.
 *
 * @param model Pointer to the model instance to reset. May be NULL.
 */
void resetModel(modelInstance* model);

/**
 * @brief Returns the default relative tolerance of a model.
 *
 * @param def Definition of the model
 *
 * @return def->defaultExperiment.tolerance if it is set (> 0), otherwise
 *         MODEL_DEFAULT_TOLERANCE (also if def is NULL)
 */
double modelDefaultTolerance(const modelDefinition* def);

/**
 * @brief Computes the calculated parameters of a model.
 *
 * Calls def->calculateParameters if the model has one, otherwise does
 * nothing. It may be called any number of times.
 *
 * @param model Pointer to the model instance
 */
void computeCalculatedParameters(modelInstance* model);

/**
 * @brief Starts a new initialization of a model.
 *
 * The next initializeModel() takes the states, the discrete states and the
 * algebraic variables as they are then as the initial guesses, which it and
 * every later call start from. The guesses (the start values of the states
 * and discrete states with .initial = VAR_APPROX, and of the algebraic
 * variables) can therefore still be set until that call. Call it when a new initialization begins
 * (FMI: fmi2EnterInitializationMode). This function is NULL-safe.
 *
 * @param model Pointer to the model instance. May be NULL.
 *
 * @see initializeModel()
 */
void beginInitialization(modelInstance* model);

/**
 * @brief Initializes a model for a simulation.
 *
 * Computes the calculated parameters, then calls def->initialize if the
 * model has one, then solves the algebraic equations, if the model has any
 * (evaluateAlgebraics() in evaluate.h). Call it after the start values and
 * parameters are set and before the outputs are computed for the first time.
 *
 * It may be called more than once, e.g. whenever the caller has changed a
 * parameter or an input during the initialization: every call initializes
 * the model for the current values. The first call after newModel(),
 * resetModel() or beginInitialization() takes the current states, discrete
 * states and algebraic variables as the initial guesses (model->initialGuess,
 * model->discreteInitialGuess, model->algebraicInitialGuess). Every later
 * call first sets the states and discrete states with .initial = VAR_APPROX
 * and all algebraic variables back to these guesses, so its result does not
 * depend on the calls before; the others keep the values the caller set. A
 * single call behaves exactly like an initialization without guesses.
 *
 * @param model Pointer to the model instance
 *
 * @return SIM_OK, or the status of the model's initialize function or of the
 *         solution of the algebraic equations (the reason is in
 *         model->message); SIM_ERROR if model is NULL
 *
 * @see beginInitialization()
 */
simStatus initializeModel(modelInstance* model);

/**
 * @brief Reports why a model cannot continue.
 *
 * Formats the message like printf into model->message (truncated to
 * MODEL_MESSAGE_SIZE) and returns SIM_ERROR, so that a model function can
 * fail with "return modelError(model, ...)".
 *
 * @param model  Pointer to the model instance
 * @param format printf-like format of the message
 *
 * @return SIM_ERROR
 */
simStatus modelError(modelInstance* model, const char* format, ...);

/**
 * @brief Reports a numerical failure that the caller may recover from.
 *
 * Like modelError(), but returns SIM_DISCARD: the computation failed for
 * numerical reasons (e.g. a state became NaN), not because the model or its
 * setup is invalid. The caller restores the model and may try again, e.g.
 * with a smaller step.
 *
 * @param model  Pointer to the model instance
 * @param format printf-like format of the message
 *
 * @return SIM_DISCARD
 */
simStatus modelDiscard(modelInstance* model, const char* format, ...);

/**
 * @brief Returns the published name of a state, for messages.
 *
 * @param def   The model definition
 * @param index Index of the state in the state vector (0 ... nx - 1)
 *
 * @return The name of the state's variable, or "?" if there is none
 */
const char* modelStateName(const modelDefinition* def, size_t index);

/**
 * @brief Returns the nominal value of a state.
 *
 * The nominal is the typical magnitude of a state. It scales the absolute
 * tolerance and the increments of finite differences (see
 * finiteDifferenceIncrement() in linalg.h). The function searches the
 * variable table, so newModel() calls it once per state and keeps the
 * results in model->stateNominals, which the integrators read. As in
 * FMI 2.0.5 (section 2.2.3, nominal: "If not defined and no other information
 * about the nominal value is available, then nominal = 1 is assumed"), a
 * state without .nominal has the nominal 1. The build refuses a state whose
 * nominal is negative (FMI 2.0.5, section 3.2.2: "it is required that
 * x_nominal[i] > 0.0"); a definition that bypasses the build gets 1 for it.
 *
 * @param def   The model definition
 * @param index Index of the state in the state vector (0 ... nx - 1)
 *
 * @return The .nominal of the state's variable if it is greater than 0,
 *         otherwise 1 (also if there is no such state or def is NULL)
 */
double modelStateNominal(const modelDefinition* def, size_t index);

/**
 * @brief Returns the nominal value of an algebraic variable.
 *
 * The counterpart of modelStateNominal() for the algebraic variables (see
 * ALGEBRAIC()): the scale of the absolute tolerance and of the
 * finite-difference increments of the Newton iteration that solves the
 * algebraic equations. newModel() calls it once per algebraic variable and
 * keeps the results in model->algebraicNominals. The build refuses a
 * negative nominal, as for the states.
 *
 * @param def   The model definition
 * @param index Index of the algebraic variable in model->algebraics (0 ... nw - 1)
 *
 * @return The .nominal of the variable if it is greater than 0, otherwise 1
 *         (also if there is no such variable or def is NULL)
 */
double modelAlgebraicNominal(const modelDefinition* def, size_t index);

/**
 * @brief Returns the nominal value of a Real variable of the variable table.
 *
 * The counterpart of modelStateNominal() for any Real variable: the scale of
 * the finite-difference increment with which the directional derivatives
 * perturb an input, a parameter or a state (see
 * evaluateDirectionalDerivative()). As in FMI 2.0.5 (section 2.2.3, nominal),
 * a variable without .nominal has the nominal 1. The build refuses a
 * negative nominal on every Real variable.
 *
 * @param def   The model definition
 * @param index Index into def->variables
 *
 * @return The .nominal of the variable if it is greater than 0, otherwise 1
 *         (also if there is no such variable or def is NULL)
 */
double modelVariableNominal(const modelDefinition* def, size_t index);

/**
 * @brief Tells whether an output depends directly on an input.
 *
 * Reads the .dependsOn of the output: NULL means all inputs, otherwise the
 * inputs it names (separated by spaces) and no others. The generator of the
 * modelDescription.xml publishes the same answer as the dependencies of the
 * output, and the directional derivative of an output with respect to an
 * input it does not depend on is exactly 0 (see
 * evaluateDirectionalDerivative()).
 *
 * @param def    The model definition
 * @param output Index into def->variables of an output
 * @param input  Index into def->variables of an input
 *
 * @return true if the output depends on the input; false if it does not, or
 *         if output is no output, input is no input or def is NULL
 */
bool modelOutputDependsOn(const modelDefinition* def, size_t output, size_t input);

/**
 * @brief Finds the first state that is NaN or infinite.
 *
 * @param model Pointer to the model instance
 *
 * @return Index of that state, or numberOfStates if all states are finite
 */
size_t modelFirstNonFiniteState(const modelInstance* model);

/**
 * @brief Finds the first Real discrete state that is NaN or infinite.
 *
 * @param model Pointer to the model instance
 *
 * @return Index of that variable in model->def->variables, or
 *         numberOfVariables if all Real discrete states are finite
 */
size_t modelFirstNonFiniteDiscreteState(modelInstance* model);

/**
 * @brief Tells whether a model updates its discrete states at sample hits.
 *
 * @param def Definition of the model (may be NULL)
 *
 * @return true if def has a discreteUpdate and a sampleTime greater than 0,
 *         false otherwise
 */
bool modelIsSampled(const modelDefinition* def);

/**
 * @brief Finds the first result of the output equation that is NaN or infinite.
 *
 * The results are the Real outputs and the Real local variables, which an
 * importer can read.
 *
 * @param model Pointer to the model instance
 *
 * @return Index of that variable in model->def->variables, or
 *         numberOfVariables if all of them are finite
 */
size_t modelFirstNonFiniteResult(modelInstance* model);

/**
 * @brief Returns what kind of result a variable is, for messages.
 *
 * @param variable An output or a local variable
 *
 * @return "Local variable" or "Output"
 */
const char* modelResultKind(const modelVariable* variable);

/**
 * @brief Checks whether a value is the value of an item of an enumeration.
 *
 * @param type  The enumeration type (may be NULL)
 * @param value The value to check
 *
 * @return true if one of the items of type has the value, false otherwise
 *         (also if type is NULL)
 */
bool modelEnumerationHasValue(const modelEnumeration* type, int value);

/**
 * @brief Sets the value of a string variable.
 *
 * Copies value (including the terminating '\0') into the variable's
 * char[MODEL_STRING_SIZE] field. A value that does not fit is refused, never
 * cut: the variable then keeps its value. value may point into the variable
 * itself (e.g. a pointer the caller read before), the copy handles the overlap.
 *
 * @param model Pointer to the model instance
 * @param index Index into model->def->variables
 * @param value '\0'-terminated text of at most MODEL_STRING_SIZE - 1 bytes
 *
 * @return true if the value was set; false if model or value is NULL, index
 *         is out of range, the variable is not a string of MODEL_STRING_SIZE
 *         bytes or the value does not fit (the variable is unchanged in all
 *         these cases)
 */
bool modelSetString(modelInstance* model, size_t index, const char* value);

/**
 * @brief Returns the address of a variable's storage.
 *
 * The returned pointer must be cast according to the variable's type
 * (VAR_REAL: double*, VAR_INTEGER: int*, VAR_BOOLEAN: bool*, VAR_STRING:
 * char*, pointing at a '\0'-terminated text in a char[MODEL_STRING_SIZE]).
 * Write strings with modelSetString(), which checks the length.
 *
 * @param model Pointer to the model instance
 * @param index Index into model->def->variables
 *
 * @return Pointer to the variable's storage, or NULL if model is NULL or
 *         index is out of range
 */
void* modelVariableAddress(modelInstance* model, size_t index);

/**
 * @brief Returns the number of bytes needed to store the data of a model.
 *
 * The data of a model are its time, its relative tolerance, its parameter,
 * input and output blocks, its states, its state derivatives, its internals,
 * its local variables, the initial guesses of its states (see
 * beginInitialization()), the state of its integrator
 * (modelInstance.integratorState), its discrete states and their initial
 * guesses, for a sampled-data model (see modelIsSampled()) the index of its
 * next sample hit, for a model with event indicators the reference domains
 * of the indicators (see eventIndicatorsFn), and for a model with algebraic
 * variables these and their initial guesses (see algebraicResidualFn).
 *
 * @param def Definition of the model
 *
 * @return Size in bytes of the buffer used by saveModelData() and
 *         restoreModelData(), or 0 if def is NULL
 */
size_t modelDataSize(const modelDefinition* def);

/**
 * @brief Returns a hash of the layout of the data of a model.
 *
 * Two definitions with the same hash keep the same variables at the same
 * places of their model data (see saveModelData()). The hash covers the
 * name, type, role, offset and size of every variable of the table, the
 * sizes of the storage blocks, the number of states, the size of the
 * state of the integrator, whether the model is sampled, the number of its
 * event indicators and the number of its algebraic variables. The discrete
 * states, the sample index, the reference domains of the event indicators
 * and the algebraic variables count only if the model has them, so a model
 * without them keeps the hash it had before they existed. Model data saved by a build with another layout
 * (e.g. an older version of the model whose variables moved, but whose
 * blocks kept their sizes) can be told apart with it before it is restored.
 * The internals are not published, so only their size counts. Start values,
 * units and descriptions change no layout and do not count either.
 *
 * The hash is 32-bit FNV-1a over a fixed byte representation of these
 * values, so equal definitions give equal hashes; like the model data
 * itself, it is meant for one platform.
 *
 * @param def Definition of the model
 *
 * @return The hash, or 0 if def is NULL
 */
uint32_t modelDataLayoutHash(const modelDefinition* def);

/**
 * @brief Copies the data of a model instance into a buffer.
 *
 * Together with restoreModelData() this allows taking a snapshot of a model
 * and returning to it later. The buffer is a plain copy of the time, the
 * relative tolerance and the storage blocks (including the internals, the
 * initial guesses, the state of the integrator, the discrete states, the
 * index of the next sample hit, the reference domains of the event
 * indicators and the algebraic variables), so it
 * is only valid for the same model definition on the same platform. For the
 * same reason the internals hold plain values and fixed-size arrays only: a
 * pointer would be copied, not the memory it points to.
 *
 * @param model  Pointer to the model instance
 * @param buffer Buffer of at least modelDataSize(model->def) bytes
 *
 * @see restoreModelData(), modelDataSize()
 */
void saveModelData(const modelInstance* model, void* buffer);

/**
 * @brief Copies data saved with saveModelData() back into a model instance.
 *
 * @param model  Pointer to the model instance
 * @param buffer Buffer filled by saveModelData() for the same model definition
 *
 * @see saveModelData(), modelDataSize()
 */
void restoreModelData(modelInstance* model, const void* buffer);

/**
 * @brief Makes restored model data valid for the C types of its values.
 *
 * For model data that came from outside (e.g. a serialized FMU state read
 * from a file), whose bytes may be damaged or crafted: ends every string
 * variable within its field ('\0' in its last byte) and sets every bool of
 * the model data to true or false, the bool variables and the flags of the
 * engine (hasInitialGuess, hasSampleIndex and the reference domains of the
 * event indicators). So a read cannot run past a string, and no bool holds
 * a value other than 0 or 1. Other values are kept as they are: the
 * internals and the state of the integrator belong to the model and its
 * method, whose layout csfmu does not know.
 *
 * restoreModelData() does not call it: the engine also restores data it
 * saved itself, which needs no check.
 *
 * @param model Pointer to the model instance (NULL is ignored)
 *
 * @see restoreModelData()
 */
void normalizeModelData(modelInstance* model);

/**
 * @brief Sets the path of the folder with the model's data files.
 *
 * Copies path into model->resourcePath and appends a '/' unless it already
 * ends with one (or with a backslash on Windows), so that a model can append a
 * file name directly. The path belongs to the instance, like its definition:
 * resetModel() keeps it and it is not part of the model data.
 *
 * @param model Pointer to the model instance
 * @param path  Absolute path, UTF-8 encoded; NULL or "" means unknown
 *              (model->resourcePath becomes NULL)
 *
 * @return true on success, false if model is NULL or memory allocation
 *         fails (model->resourcePath is then NULL)
 */
bool modelSetResourcePath(modelInstance* model, const char* path);

/**
 * @brief Opens a file whose path is UTF-8 encoded.
 *
 * Same as fopen(), but the path is always UTF-8, also on Windows, where
 * fopen() would read it in the local code page and fail on non-ASCII
 * characters (e.g. a temporary folder below a user name with an umlaut).
 *
 * @param path UTF-8 encoded path
 * @param mode Mode as for fopen(), e.g. "rb"
 *
 * @return The opened file (close it with fclose()), or NULL if path or mode
 *         is NULL, path is not valid UTF-8 (Windows) or the file cannot be
 *         opened
 */
FILE* modelOpenFile(const char* path, const char* mode);

/**
 * @brief Deallocates a model instance and all its associated memory.
 *
 * Safely frees all dynamically allocated memory within the model instance
 * (including the resource path) and the instance itself. This function is
 * NULL-safe and can be called with a NULL pointer without causing errors.
 *
 * @param model Pointer to the model instance to free. May be NULL.
 *
 * @note After calling this function, the model pointer becomes invalid.
 *       Set the pointer to NULL after calling if reuse might be attempted.
 *
 * @see newModel()
 */
void freeModel(modelInstance* model);

/**
 * @brief Definition of the model selected for this binary.
 *
 * Every model defines this constant in src/models/<model_name>/variables.c.
 * The model is selected at link time: whichever model is linked into the
 * binary provides the symbol (CMake option -DMODEL=<model_name>).
 */
extern const modelDefinition MODEL_DEFINITION;

#ifdef __cplusplus
}
#endif

/**
 * @brief Macros for declaring model variables.
 *
 * A model declares its storage as plain structs named Params, Inputs,
 * Outputs, Locals, States, DiscreteStates and Algebraics, and lists the
 * fields it wants to publish:
 *
 * @code
 * typedef struct { double tau; int mode; } Params;
 *
 * static const modelVariable VARIABLES[] = {
 *     { PARAM(tau),  .start = 0.15, .unit = "s", .min = SOME(0.001) },
 *     { PARAM(mode), .start = 1 },
 * };
 * @endcode
 *
 * Each macro derives name, role, offset, size and type from the struct field
 * itself, so these can never disagree with the struct. A field whose type
 * is not double, int or bool (or not double for a state or an algebraic
 * variable) fails to compile.
 * Parameters may also be strings, declared as char name[MODEL_STRING_SIZE]
 * (the start value goes into .startString); the array is seen as char* by
 * _Generic, and the build checks its size.
 *
 * The macros rely on C11 designated initializers and _Generic and are
 * therefore only available in C. Variable tables always live in a .c file,
 * also for models whose equations are written in C++.
 */
#ifndef __cplusplus

#define MODEL_VARIABLE(roleValue, structType, field, publishedName, ...) \
    .name   = (publishedName), \
    .role   = (roleValue), \
    .offset = offsetof(structType, field), \
    .size   = sizeof(((structType*)0)->field), \
    .type   = _Generic(((structType*)0)->field, __VA_ARGS__)

#define MODEL_VARIABLE_TYPES double: VAR_REAL, int: VAR_INTEGER, bool: VAR_BOOLEAN

/* Parameters may also be strings: _Generic sees a char array as char* */
#define MODEL_PARAMETER_TYPES MODEL_VARIABLE_TYPES, char*: VAR_STRING

/** Declares a field of the struct Params as a parameter (also a string: char name[MODEL_STRING_SIZE]). */
#define PARAM(field)           MODEL_VARIABLE(VAR_PARAMETER, Params, field, #field, MODEL_PARAMETER_TYPES)

/** Declares a field of the struct Params as a calculated parameter (computed, published read-only). */
#define CALCULATED_PARAM(field) \
    MODEL_VARIABLE(VAR_CALCULATED_PARAMETER, Params, field, #field, MODEL_VARIABLE_TYPES)

/** Declares a field of the struct Inputs as an input. */
#define INPUT(field)           MODEL_VARIABLE(VAR_INPUT, Inputs, field, #field, MODEL_VARIABLE_TYPES)

/** Declares a field of the struct Outputs as an output. */
#define OUTPUT(field)          MODEL_VARIABLE(VAR_OUTPUT, Outputs, field, #field, MODEL_VARIABLE_TYPES)

/** Declares a field of the struct Locals as a local variable (published, read-only). */
#define LOCAL(field)           MODEL_VARIABLE(VAR_LOCAL, Locals, field, #field, MODEL_VARIABLE_TYPES)

/** Declares a field of the struct States as a continuous state (double only). */
#define STATE(field)           MODEL_VARIABLE(VAR_STATE, States, field, #field, double: VAR_REAL)

/** Declares a field of the struct DiscreteStates as a discrete state (see updateFn). */
#define DISCRETE_STATE(field) \
    MODEL_VARIABLE(VAR_DISCRETE_STATE, DiscreteStates, field, #field, MODEL_VARIABLE_TYPES)

/**
 * Declares a field of the struct Algebraics as an algebraic variable (double only, see
 * algebraicResidualFn). Published as a local variable with initial="approx": its start value is
 * the guess from which the first solution of the algebraic equations starts.
 */
#define ALGEBRAIC(field)       MODEL_VARIABLE(VAR_ALGEBRAIC, Algebraics, field, #field, double: VAR_REAL)

/**
 * Same as above, but published under a name different from the field name.
 * Needed when two structs use the same field name (e.g. States.x and
 * Outputs.x), since published names must be unique within a model.
 */
#define PARAM_AS(field, name)  MODEL_VARIABLE(VAR_PARAMETER, Params, field, name, MODEL_PARAMETER_TYPES)
#define INPUT_AS(field, name)  MODEL_VARIABLE(VAR_INPUT, Inputs, field, name, MODEL_VARIABLE_TYPES)
#define OUTPUT_AS(field, name) MODEL_VARIABLE(VAR_OUTPUT, Outputs, field, name, MODEL_VARIABLE_TYPES)
#define LOCAL_AS(field, name)  MODEL_VARIABLE(VAR_LOCAL, Locals, field, name, MODEL_VARIABLE_TYPES)
#define CALCULATED_PARAM_AS(field, name) \
    MODEL_VARIABLE(VAR_CALCULATED_PARAMETER, Params, field, name, MODEL_VARIABLE_TYPES)
#define STATE_AS(field, name)  MODEL_VARIABLE(VAR_STATE, States, field, name, double: VAR_REAL)
#define DISCRETE_STATE_AS(field, name) \
    MODEL_VARIABLE(VAR_DISCRETE_STATE, DiscreteStates, field, name, MODEL_VARIABLE_TYPES)
#define ALGEBRAIC_AS(field, name) MODEL_VARIABLE(VAR_ALGEBRAIC, Algebraics, field, name, double: VAR_REAL)

/** Sets an optional bound: .min = SOME(0.0) */
#define SOME(realValue) { .set = true, .value = (realValue) }

/** Number of elements of an array (not a pointer). */
#define ARRAY_LEN(array) (sizeof(array) / sizeof((array)[0]))

/** Number of states (or algebraic variables) in a struct consisting only of doubles. */
#define NUMBER_OF_DOUBLES(structType) (sizeof(structType) / sizeof(double))

#endif /* !__cplusplus */

#endif
