#include <float.h>
#include <math.h>
#include <string.h>
#include "evaluate.h"
#include "linalg.h"

/* Newton's method for the algebraic equations: the rules of the implicit
   integrators (integrator.c), which measure the increment in the same
   scaled norm and stop at the same bound, but with more iterations. Their
   10 suit a stage, which a shorter step can rescue. Many solutions have no
   step to shorten: the initialization, the first solution after the master
   sets an input or a parameter (at the start of a step, or for the outputs
   it reads) and after an event. There a jump of an input or a rough guess
   can need far more iterations: on the diode network of rc_network_dae, 12
   for jumps of the source between -50 and 50 V, and 17 to 43 from a guess
   of 1 to 1.5 V at 5 to 24 V (measured). A solution that converges in 10
   iterations is unchanged by the larger limit */
#define ALGEBRAIC_NEWTON_MAX_ITERATIONS 50
#define ALGEBRAIC_NEWTON_TOLERANCE      1e-3

/* ... and the same floor above rounding: the bound is at least
   ALGEBRAIC_NEWTON_ROUNDING_FLOOR * DBL_EPSILON / rtol (as RADAU5), since
   1e-3 * rtol * |w| is less than one ulp of w for rtol below about 2e-13.
   The floor takes over below rtol = 2.2e-12 */
#define ALGEBRAIC_NEWTON_ROUNDING_FLOOR 10.0

/* Smallest damping factor of a Newton step: the step is halved at most 10
   times (1, 1/2, ..., 1/1024) */
#define ALGEBRAIC_MIN_DAMPING (1.0 / 1024.0)

/* The iteration that reuses the LU of dg/dw within simulateTo()
   (simplifiedNewton()): at most as many steps as a stage of an implicit
   integrator takes, and only while every step is at most half the one
   before (it converges linearly with that rate). A solution keeps the LU
   for the next one only if no step was more than 0.1 times the one before
   (RADAU5's THET at the value Hairer and Wanner give for costly Jacobians):
   a solution stops only on a contraction it measured itself, so it needs a
   fast one to finish in two steps. Measured with the bound 1/2 alone: the
   LU went stale along the trajectory, at up to 4.7 iterations per
   evaluation of f, as dear as a new dg/dw in every solution with one
   algebraic variable */
#define ALGEBRAIC_SIMPLIFIED_MAX_ITERATIONS 10
#define ALGEBRAIC_MAX_CONTRACTION           0.5
#define ALGEBRAIC_KEEP_CONTRACTION          0.1

/* atol_i = ABSOLUTE_TOLERANCE_FRACTION * rtol * nominal_i (FMI 2.0.5,
   nominal, "absoluteTolerance = nominal*tolerance*0.01"), with rtol not
   below MIN_RELATIVE_TOLERANCE, as in integrator.c */
#define ABSOLUTE_TOLERANCE_FRACTION 0.01
#define MIN_RELATIVE_TOLERANCE      (100.0 * DBL_EPSILON)

/* The vectors of model->algebraicScratch (ALGEBRAIC_SCRATCH_VECTORS) */
enum {
    ALGEBRAIC_BASE_RESIDUALS,  /* evaluateAlgebraics(): the residuals at the current iterate */
    ALGEBRAIC_INCREMENT,       /* evaluateAlgebraics(): the Newton increment; centralDifferenceColumns(): the
                                  residuals at w - delta */
    ALGEBRAIC_START,           /* evaluateAlgebraics(): the algebraic variables at its start */
    ALGEBRAIC_UNPERTURBED,     /* the derivatives at fixed algebraic variables: the algebraic variables at the
                                  unperturbed point (see prepareAlgebraicResponse()) */
    ALGEBRAIC_ITERATE,         /* evaluateAlgebraics(): the current iterate, from which a damped step starts */
    ALGEBRAIC_CORRECTION,      /* evaluateAlgebraics(): the simplified correction of a damped step */
    ALGEBRAIC_UNPERTURBED_RESIDUALS  /* the derivatives at fixed algebraic variables: the residuals at the
                                        unperturbed point */
};

/* Vector k of model->algebraicScratch */
static double* algebraicVector(modelInstance* model, size_t k)
{
    return model->algebraicScratch + k * model->def->numberOfAlgebraics;
}

/* An evaluation that the finite differences repeat at perturbed values; it
   writes its result (e.g. the state derivatives) and returns its status */
typedef simStatus (*perturbedEvaluation)(modelInstance* model);

/**
 * Implementation notes for forwardDifferenceColumns():
 * - Forward differences of an evaluation with respect to the n entries of a
 *   vector: column j of the m x n matrix (row by row) is
 *       (result(v + delta_j * e_j) - base) / delta_j
 *   with delta_j = finiteDifferenceIncrement(v_j, nominals[j]), the increment
 *   actually taken. base holds the result at the unperturbed vector; NULL
 *   means that the evaluation writes the difference itself (the state
 *   derivatives with a mass matrix, see derivativesAtLinearResponse()), and
 *   the column is result / delta_j
 * - A perturbed entry is set back to the value it had, not by subtracting
 *   the increment, so the vector is unchanged bit for bit; also after an
 *   evaluation that failed
 * - Shared by the Jacobian df/dx of the states (evaluateJacobian()) and the
 *   Jacobian dg/dw of Newton's method (evaluateAlgebraics())
 */
static simStatus forwardDifferenceColumns(modelInstance* model, perturbedEvaluation evaluate, double* vector,
                                          const double* nominals, size_t n, const double* result,
                                          const double* base, size_t m, double* matrix)
{
    for (size_t j = 0; j < n; j++) {
        double value = vector[j];
        double increment = finiteDifferenceIncrement(value, nominals[j]);

        vector[j] = value + increment;
        simStatus status = evaluate(model);
        vector[j] = value;
        if (status != SIM_OK) {
            return status;
        }

        for (size_t i = 0; i < m; i++) {
            matrix[i * n + j] = (base ? result[i] - base[i] : result[i]) / increment;
        }
    }
    return SIM_OK;
}

/***************************************************
 * Algebraic equations
 ***************************************************/

/**
 * Refuses a model with algebraic variables but without the function or the
 * work memory to solve for them
 */
static simStatus checkAlgebraicSetup(modelInstance* model)
{
    if (!model->def->getAlgebraicResidual) {
        return modelError(model, "The model has %zu algebraic variables, but no getAlgebraicResidual.",
                          model->def->numberOfAlgebraics);
    }
    if (!model->algebraics || !model->algebraicInitialGuess || !model->algebraicNominals ||
        !model->algebraicResiduals || !model->algebraicJacobian || !model->algebraicPivots ||
        !model->algebraicScratch) {
        return modelError(model, "The instance has no memory for the algebraic variables: create it with "
                                 "newModel() from the definition it simulates.");
    }
    return SIM_OK;
}

/**
 * Computes the residuals of the algebraic equations at the current values and
 * checks that they are finite
 */
static simStatus evaluateResiduals(modelInstance* model)
{
    size_t nw = model->def->numberOfAlgebraics;

    model->statistics.total.residuals++;
    model->def->getAlgebraicResidual(model);
    for (size_t i = 0; i < nw; i++) {
        if (!isfinite(model->algebraicResiduals[i])) {
            return modelDiscard(model, "Residual %zu (counted from 0) of the algebraic equations is not finite at "
                                       "t = %.16g.", i, model->time);
        }
    }
    return SIM_OK;
}

/* Scale of algebraic variable i in the norm of the Newton iteration:
   atol_i + rtol * magnitude, the rule of the integrators */
static double algebraicScale(const modelInstance* model, size_t i, double rtol, double magnitude)
{
    return ABSOLUTE_TOLERANCE_FRACTION * rtol * model->algebraicNominals[i] + rtol * magnitude;
}

/* The failure of a Jacobian dg/dw that cannot be decomposed: SIM_DISCARD */
static simStatus singularAlgebraicJacobian(modelInstance* model)
{
    return modelDiscard(model, "The Jacobian dg/dw of the algebraic equations is singular or not finite at "
                               "t = %.16g: the algebraic equations must determine every algebraic variable "
                               "(index 1).", model->time);
}

/**
 * Implementation notes for dampedNewtonStep():
 * - Deuflhard's natural monotonicity test: the trial w_k + lambda * dw is
 *   accepted when the simplified Newton correction there, -J^-1 g(trial)
 *   with the LU of the iteration, is shorter than (1 - lambda/2) times the
 *   Newton increment dw. Otherwise lambda is halved, down to
 *   ALGEBRAIC_MIN_DAMPING. Both corrections are measured with the scale of
 *   the full step w_k + dw, so the test compares lengths in one norm and
 *   needs no scale of the residuals, whatever their units
 * - The first trial is the full step (lambda = 1), which a Newton iteration
 *   close to the solution accepts: the iterates are then those of the
 *   undamped method, bit for bit
 * - A trial whose residual is NaN or infinite counts as rejected (an
 *   exponential that overflows beyond a diode's forward voltage, for
 *   example): no message is written, so that a solution that succeeds leaves
 *   none behind
 * - On SIM_OK the algebraic variables hold the accepted trial and base its
 *   residual, the start of the next iteration (no second evaluation)
 */
static simStatus dampedNewtonStep(modelInstance* model, const double* iterate, const double* increment,
                                  double norm, double rtol, double* base)
{
    const modelDefinition* def = model->def;
    size_t nw = def->numberOfAlgebraics;
    double* w = model->algebraics;
    double* residual = model->algebraicResiduals;
    double* correction = algebraicVector(model, ALGEBRAIC_CORRECTION);

    for (double damping = 1.0; damping >= ALGEBRAIC_MIN_DAMPING; damping *= 0.5) {
        for (size_t i = 0; i < nw; i++) {
            w[i] = iterate[i] + damping * increment[i];
        }
        if (damping < 1.0) {
            model->statistics.total.dampedTrials++;
        }
        model->statistics.total.residuals++;
        def->getAlgebraicResidual(model);

        bool finite = true;
        for (size_t i = 0; i < nw; i++) {
            finite = finite && isfinite(residual[i]);
            correction[i] = -residual[i];
        }
        if (!finite) {
            continue;
        }
        luSolve(nw, model->algebraicJacobian, model->algebraicPivots, correction);

        double sum = 0.0;
        for (size_t i = 0; i < nw; i++) {
            double scaled = correction[i] / algebraicScale(model, i, rtol, fabs(iterate[i] + increment[i]));
            sum += scaled * scaled;
        }
        double simplifiedNorm = sqrt(sum / (double)nw);
        if (simplifiedNorm <= (1.0 - 0.5 * damping) * norm) {
            memcpy(base, residual, nw * sizeof(double));
            return SIM_OK;
        }
    }
    return modelDiscard(model, "The Newton iteration of the algebraic equations found no step that reduces its "
                               "correction (the step was halved down to %g) at t = %.16g.", ALGEBRAIC_MIN_DAMPING,
                        model->time);
}

/**
 * Implementation notes for simplifiedNewton():
 * - The iteration of evaluateAlgebraics() that reuses the LU kept in
 *   model->algebraicJacobian (simplified Newton): from w_0, whose residuals
 *   are in model->algebraicResiduals, full steps dw_k = -J^-1 * g(w_k),
 *   w_(k+1) = w_k + dw_k, one evaluation of g per step after the first. The
 *   steps are measured in the norm of the full iteration (at the new
 *   iterate), and the bound is the same
 * - theta_k = |dw_k| / |dw_(k-1)| from the second step on: the iteration
 *   contracts like a fixed-point iteration with this rate, so the error left
 *   at w_(k+1) is about theta_k / (1 - theta_k) * |dw_k| (Hairer's estimate),
 *   which must be within the bound. The first step alone never converges:
 *   nothing has measured the contraction yet, and the LU may be far from
 *   dg/dw here. Only a step that is exactly 0 needs no measure: its
 *   residual is exactly 0
 * - Gives up (returns false) where theta_k exceeds ALGEBRAIC_MAX_CONTRACTION,
 *   a residual or a step is not finite, or
 *   ALGEBRAIC_SIMPLIFIED_MAX_ITERATIONS steps do not converge. No message is
 *   written, so that a solution that succeeds leaves none behind (as
 *   dampedNewtonStep())
 * - A solution that converges keeps the LU for the next one only if every
 *   theta_k was at most ALGEBRAIC_KEEP_CONTRACTION; otherwise the next
 *   solution takes the full method with a new dg/dw at its own start
 * - Not damped: the natural monotonicity test needs the Jacobian of the
 *   current iterate, so the caller solves anew with it instead
 * - Writes only the algebraic variables, model->algebraicResiduals and the
 *   increment; on true the algebraic variables hold the solution
 */
static bool simplifiedNewton(modelInstance* model, double rtol, double tolerance)
{
    const modelDefinition* def = model->def;
    size_t nw = def->numberOfAlgebraics;
    double* w = model->algebraics;
    double* residual = model->algebraicResiduals;
    double* increment = algebraicVector(model, ALGEBRAIC_INCREMENT);
    double previousNorm = 0.0;
    double largestContraction = 0.0;

    for (int iteration = 1; iteration <= ALGEBRAIC_SIMPLIFIED_MAX_ITERATIONS; iteration++) {
        model->statistics.total.algebraicIterations++;
        for (size_t i = 0; i < nw; i++) {
            increment[i] = -residual[i];
        }
        luSolve(nw, model->algebraicJacobian, model->algebraicPivots, increment);

        double sum = 0.0;
        for (size_t i = 0; i < nw; i++) {
            w[i] += increment[i];
            double scaled = increment[i] / algebraicScale(model, i, rtol, fabs(w[i]));
            sum += scaled * scaled;
        }
        double norm = sqrt(sum / (double)nw);
        if (!isfinite(norm)) {
            return false;
        }
        double theta = 0.0;
        if (iteration > 1) {
            theta = norm / previousNorm;  /* previousNorm > 0: a step of 0 has converged */
            if (theta > ALGEBRAIC_MAX_CONTRACTION) {
                return false;
            }
            largestContraction = fmax(largestContraction, theta);
        }
        if (norm == 0.0 || (iteration > 1 && theta / (1.0 - theta) * norm <= tolerance)) {
            model->algebraicJacobianKept = largestContraction <= ALGEBRAIC_KEEP_CONTRACTION;
            return true;
        }
        previousNorm = norm;

        model->statistics.total.residuals++;
        def->getAlgebraicResidual(model);
        for (size_t i = 0; i < nw; i++) {
            if (!isfinite(residual[i])) {
                return false;
            }
        }
    }
    return false;
}

/**
 * Implementation notes for evaluateAlgebraics():
 * - Calls def->getAlgebraicResidual: the algebraic equations belong to the
 *   definition, like the event indicators, and are not bound on the instance
 * - Where no LU is reused (see below): Newton's method, every iteration
 *   with a new Jacobian dg/dw by forward differences (the full Newton
 *   method, like the implicit integrators):
 *   residuals g(w), the columns of dg/dw, LU, the increment dw = -J^-1 g(w),
 *   w += dw, damped where the full step does not reduce the correction
 *   (dampedNewtonStep()). The convergence test comes after the increment is
 *   applied, so every call takes at least one step: a test of the residual
 *   before the first step would accept the start of a call at a slightly
 *   perturbed point as converged. The directional derivatives during the
 *   initialization difference whole initialization runs (see
 *   evaluateDirectionalDerivative()), and every run starts its solution from
 *   the same guesses: where these already solve the unperturbed equations, a
 *   perturbed run that took no step would not see the algebraic variables
 *   move (an error of percent instead of about 1e-8 in a finite difference
 *   through a solution, measured on a diode network). The other derivatives
 *   do not solve at their perturbed points (see prepareAlgebraicResponse())
 * - The increment is measured in the scaled root mean square norm of the
 *   integrators: dw_i / (atol_i + rtol * |w_i|) at the new iterate, and the
 *   bound is ALGEBRAIC_NEWTON_TOLERANCE, or 10 * DBL_EPSILON / rtol where
 *   that is larger. Without that floor the bound falls below the rounding of
 *   w for rtol below about 2e-13, and the damping cannot see a reduction
 *   there either: 0 = w + w^3 - sin(10t) with DORMAND_PRINCE_5 was solved at
 *   rtol 2e-13 and failed at 1e-13 ("no step that reduces its correction",
 *   measured)
 * - With the finite-difference dg/dw (exact to about 1e-9 relative) every
 *   iteration reduces the error by about that factor, so the error left
 *   after the last increment is far below the bound; it is also why a
 *   linear equation takes three iterations from a far guess (the bound of
 *   about 3e-10 at rtol 1e-6 is below the error of the first step)
 * - A converged increment is applied in full; only an iteration that goes
 *   on is damped. The last iteration is not, as nothing follows it
 * - Damping makes Newton's method converge from far away where the full
 *   step overshoots: on the diode equation of rc_network_dae (measured in
 *   Python before it was built) the undamped iteration needs 84 iterations
 *   from v_n = 0 at u = 5 V and 32 after an input jump from 1 to 5 V, the
 *   damped one at most 9
 * - On failure the algebraic variables are set back to the values they had
 *   at the start of the call, so a failure changes nothing a caller could
 *   later read or start from
 * - Within simulateTo() (model->reuseAlgebraicJacobian) a call first reuses
 *   the LU that the solution or derivative before it kept
 *   (simplifiedNewton()): within a step the next solution starts close to
 *   the last one, so dg/dw changes little and the iteration contracts fast,
 *   for two to three evaluations of g instead of 2 + 2 * nw (measured with
 *   RUNGE_KUTTA_4 and DORMAND_PRINCE_5 on a diode network, nw = 1, and a
 *   ladder of eight diode nodes, nw = 8: 2.7 to 4.2 per evaluation of f,
 *   new Jacobians included, against 4.7 to 5.3 and 22 to 25). Where it does not
 *   converge, the call starts again from w_0 with g(w_0) from base (not
 *   from the last iterate, which a step with an old LU may have thrown far
 *   off): the full method then computes what it computes without reuse, bit
 *   for bit, so the reuse never makes a solution fail that would succeed
 *   without it. The full method keeps its last LU for the next call
 * - Outside simulateTo() every call takes the full method: the
 *   initialization (whose directional derivatives difference whole runs and
 *   need the full accuracy of a solution, see above), the outputs read
 *   between steps and the derivatives of the outputs give what they gave
 *   before the reuse existed
 * - A failure keeps no LU: model->algebraicJacobianKept is cleared, and the
 *   next solution computes dg/dw anew
 */
simStatus evaluateAlgebraics(modelInstance* model)
{
    const modelDefinition* def = model->def;
    size_t nw = def->numberOfAlgebraics;
    if (nw == 0) {
        return SIM_OK;
    }

    simStatus status = checkAlgebraicSetup(model);
    if (status != SIM_OK) {
        return status;
    }

    double rtol = fmax(model->relTol, MIN_RELATIVE_TOLERANCE);
    double tolerance = fmax(ALGEBRAIC_NEWTON_TOLERANCE, ALGEBRAIC_NEWTON_ROUNDING_FLOOR * DBL_EPSILON / rtol);
    double* w = model->algebraics;
    double* base = algebraicVector(model, ALGEBRAIC_BASE_RESIDUALS);
    double* increment = algebraicVector(model, ALGEBRAIC_INCREMENT);
    double* start = algebraicVector(model, ALGEBRAIC_START);
    double* iterate = algebraicVector(model, ALGEBRAIC_ITERATE);
    memcpy(start, w, nw * sizeof(double));

    /* The residuals at the start; later iterations start from those of the
       accepted step. Within simulateTo() the LU kept from the solution
       before is tried first; where it does not converge, the full method
       starts again from w_0 */
    if ((status = evaluateResiduals(model)) == SIM_OK) {
        memcpy(base, model->algebraicResiduals, nw * sizeof(double));
        if (model->reuseAlgebraicJacobian && model->algebraicJacobianKept) {
            if (simplifiedNewton(model, rtol, tolerance)) {
                return SIM_OK;
            }
            memcpy(w, start, nw * sizeof(double));
        }
    }

    for (int iteration = 1; status == SIM_OK && iteration <= ALGEBRAIC_NEWTON_MAX_ITERATIONS; iteration++) {
        model->statistics.total.algebraicIterations++;
        model->statistics.total.algebraicJacobians++;
        memcpy(iterate, w, nw * sizeof(double));
        status = forwardDifferenceColumns(model, evaluateResiduals, w, model->algebraicNominals, nw,
                                          model->algebraicResiduals, base, nw, model->algebraicJacobian);
        if (status != SIM_OK) {
            break;
        }
        if (luDecompose(nw, model->algebraicJacobian, model->algebraicPivots) < nw) {
            status = singularAlgebraicJacobian(model);
            break;
        }

        for (size_t i = 0; i < nw; i++) {
            increment[i] = -base[i];
        }
        luSolve(nw, model->algebraicJacobian, model->algebraicPivots, increment);

        double sum = 0.0;
        for (size_t i = 0; i < nw; i++) {
            w[i] += increment[i];
            double scaled = increment[i] / algebraicScale(model, i, rtol, fabs(w[i]));
            sum += scaled * scaled;
        }
        double norm = sqrt(sum / (double)nw);
        if (!isfinite(norm)) {
            status = modelDiscard(model, "The Newton iteration of the algebraic equations is not finite at "
                                         "t = %.16g.", model->time);
            break;
        }
        if (norm <= tolerance) {
            model->algebraicJacobianKept = model->reuseAlgebraicJacobian;
            return SIM_OK;
        }
        if (iteration == ALGEBRAIC_NEWTON_MAX_ITERATIONS) {
            status = modelDiscard(model, "The Newton iteration of the algebraic equations did not converge in %d "
                                         "iterations at t = %.16g.", ALGEBRAIC_NEWTON_MAX_ITERATIONS, model->time);
            break;
        }
        status = dampedNewtonStep(model, iterate, increment, norm, rtol, base);
    }

    model->algebraicJacobianKept = false;
    memcpy(w, start, nw * sizeof(double));
    return status;
}

void setAlgebraicJacobianReuse(modelInstance* model, bool allowed)
{
    model->reuseAlgebraicJacobian = allowed;
    model->algebraicJacobianKept = false;
}

/***************************************************
 * Mass matrix
 ***************************************************/

/* The failure of a mass matrix that cannot be decomposed at finite states:
   SIM_DISCARD, naming the pivot, counted among the states */
static simStatus singularMassMatrix(modelInstance* model, size_t pivot)
{
    return modelDiscard(model, "The mass matrix is singular or not finite at t = %.16g (pivot %zu, counted from 0): "
                               "it must be nonsingular wherever the model is simulated.", model->time, pivot);
}

/* The work memory of the mass matrix and the first state of its block (see
   massMatrixFn), for an instance whose definition did not pass the checks of
   the build: SIM_ERROR instead of a write through NULL or past the matrix */
static simStatus checkMassMatrixSetup(modelInstance* model)
{
    const modelDefinition* def = model->def;
    size_t nx = def->numberOfStates;

    if (nx > 0 && (!model->massMatrix || !model->massMatrixPivots)) {
        return modelError(model, "The instance has no memory for the mass matrix: create it with newModel() from "
                                 "the definition it simulates.");
    }
    if (def->massMatrixFirstState > 0 && def->massMatrixFirstState >= nx) {
        return modelError(model, "The block of the mass matrix starts at state %zu (massMatrixFirstState, counted "
                                 "from 0), but the model has %zu states.", def->massMatrixFirstState, nx);
    }
    return SIM_OK;
}

/**
 * Implementation notes for gatherMassMatrixBlock():
 * - Copies the block of M from the state first on, M_ij with i, j >= first,
 *   row by row to block[(i - first) * nb + (j - first)], nb = nx - first:
 *   the contiguous nb x nb matrix that luDecompose() takes. The entries
 *   outside the block are never read, so a model with unit rows need not
 *   write them (see massMatrixFn)
 * - block may be model->massMatrix itself: every entry moves to an index at
 *   or before its own, and the entries are taken in increasing order, so
 *   none is overwritten before it is read. With first = 0 nothing moves
 *   there, and into another array it is a copy of the whole matrix
 */
static void gatherMassMatrixBlock(const modelInstance* model, size_t first, double* block)
{
    size_t nx = model->def->numberOfStates;
    size_t nb = nx - first;
    const double* matrix = model->massMatrix;

    if (first == 0 && block == matrix) {
        return;
    }
    for (size_t i = 0; i < nb; i++) {
        for (size_t j = 0; j < nb; j++) {
            block[i * nb + j] = matrix[(first + i) * nx + first + j];
        }
    }
}

/**
 * Implementation notes for solveMassMatrix():
 * - Calls def->getMassMatrix: like the algebraic equations, the mass matrix
 *   belongs to the definition and is not bound on the instance
 * - The state equation has written the right-hand side f into
 *   model->stateDerivatives; M * dx/dt = f is solved there in place, so the
 *   vector holds dx/dt on return
 * - States that are not finite (the stage of a trial step that overshot) are
 *   no failure of the matrix: M is not evaluated, dx/dt is NaN, as the state
 *   equation of the same model without a mass matrix would give there, and
 *   the integrator decides as it does for that NaN (a rejected attempt, or a
 *   state that is not finite at the end of the step). So getMassMatrix is
 *   called at finite states only. A NaN in f at finite states needs no such
 *   rule: the solution spreads it to every component of dx/dt
 * - LU with partial pivoting (luDecompose()), decomposed again at every call:
 *   M depends on the states, which change at every stage. A pivot that is
 *   exactly 0 or not finite (also a NaN or an infinite entry of M, which
 *   always reaches a pivot) is a failure of M at finite states, a numerical
 *   failure: SIM_DISCARD, and the caller rolls back. A matrix that is only
 *   close to singular is solved, as luDecompose() leaves the judgment to the
 *   caller; the integrator's error estimate or the check of the states sees
 *   what follows from it
 * - With massMatrixFirstState = k > 0 only the block of the states from k on
 *   is gathered to the front of model->massMatrix, decomposed there and
 *   solved: the first k entries of f already are dx/dt (unit rows). For
 *   M = blockdiag(I, B) that is what the LU of the whole M computes, whose
 *   first k pivots are 1 with multipliers 0. A failing pivot is named among
 *   the states
 * - The work memory and the first state of the block are checked
 *   (checkMassMatrixSetup()), so an instance created from another definition
 *   gets an error instead of a write through NULL
 */
static simStatus solveMassMatrix(modelInstance* model)
{
    const modelDefinition* def = model->def;
    size_t nx = def->numberOfStates;
    size_t first = def->massMatrixFirstState;

    simStatus status = checkMassMatrixSetup(model);
    if (status != SIM_OK) {
        return status;
    }

    if (modelFirstNonFiniteState(model) < nx) {
        for (size_t i = 0; i < nx; i++) {
            model->stateDerivatives[i] = NAN;
        }
        return SIM_OK;
    }

    def->getMassMatrix(model);
    gatherMassMatrixBlock(model, first, model->massMatrix);
    size_t pivot = luDecompose(nx - first, model->massMatrix, model->massMatrixPivots);
    if (pivot < nx - first) {
        return singularMassMatrix(model, first + pivot);
    }
    luSolve(nx - first, model->massMatrix, model->massMatrixPivots, model->stateDerivatives + first);
    return SIM_OK;
}

void applyInputProvider(modelInstance* model)
{
    if (model->inputProvider) {
        model->inputProvider(model, model->time, model->inputProviderContext);
    }
}

/**
 * Implementation notes for derivativesAtCurrentInputs():
 * - evaluateDerivatives() without the input provider: dx/dt at the inputs
 *   as they are
 * - The steps in this order: the solution of the algebraic equations, the
 *   state equation, the solution with the mass matrix
 * - A model without algebraic variables calls the state equation only
 *   (evaluateAlgebraics() returns at once), as before they existed; a model
 *   without a mass matrix takes its state equation's result as it is, as
 *   before the mass matrix existed
 * - Calls model->getStateDerivatives (not def->getStateDerivatives), so
 *   that a caller may replace the state equation of an instance
 * - The mass matrix comes after the algebraic solve, so it may read the
 *   solved algebraic variables, as the state equation does
 */
static simStatus derivativesAtCurrentInputs(modelInstance* model)
{
    simStatus status = evaluateAlgebraics(model);
    if (status != SIM_OK) {
        return status;
    }
    model->statistics.total.derivatives++;
    model->getStateDerivatives(model);
    if (model->def->getMassMatrix) {
        return solveMassMatrix(model);
    }
    return SIM_OK;
}

/**
 * Implementation notes for evaluateDerivatives():
 * - The input provider first (the inputs at the current time), then
 *   derivativesAtCurrentInputs()
 */
simStatus evaluateDerivatives(modelInstance* model)
{
    applyInputProvider(model);
    return derivativesAtCurrentInputs(model);
}

/**
 * Implementation notes for evaluateOutputs():
 * - The input provider first, as in evaluateDerivatives(), so the outputs
 *   see the same inputs as f
 * - Calls model->getOutputs, bound from the definition like the state
 *   equation
 */
simStatus evaluateOutputs(modelInstance* model)
{
    applyInputProvider(model);
    simStatus status = evaluateAlgebraics(model);
    if (status != SIM_OK) {
        return status;
    }
    model->getOutputs(model);
    return SIM_OK;
}

/***************************************************
 * Derivatives at fixed algebraic variables
 ***************************************************/

/* Sets n values to NaN: a derivative at states that are not finite, where the
   mass matrix is not evaluated (see solveMassMatrix()) */
static void setNotANumber(double* values, size_t n)
{
    for (size_t i = 0; i < n; i++) {
        values[i] = NAN;
    }
}

/* Whether the differences of the state derivatives need what
   prepareLinearResponse() keeps: with algebraic variables or a mass matrix */
static bool needsLinearResponse(const modelDefinition* def)
{
    return def->numberOfAlgebraics > 0 || def->getMassMatrix;
}

/* Sets the algebraic variables back to those of the unperturbed point, kept
   by prepareAlgebraicResponse() (nothing to set without algebraic variables) */
static void restoreUnperturbedAlgebraics(modelInstance* model)
{
    size_t nw = model->def->numberOfAlgebraics;
    if (nw > 0) {
        memcpy(model->algebraics, algebraicVector(model, ALGEBRAIC_UNPERTURBED), nw * sizeof(double));
    }
}

/* The increment of a central difference: cbrt(eps) * max(|x|, nominal), the
   balance of its truncation error (of order delta^2) and its rounding error
   (of order eps / delta) */
static double centralDifferenceIncrement(double x, double nominal)
{
    return cbrt(DBL_EPSILON) * fmax(fabs(x), nominal);
}

/**
 * Implementation notes for centralDifferenceColumns():
 * - Central differences of the residuals with respect to the algebraic
 *   variables: column j of dg/dw is
 *       (g(w + delta_j * e_j) - g(w - delta_j * e_j)) / (w_j+ - w_j-)
 *   with the values w_j+ and w_j- the entry actually takes, and delta_j from
 *   centralDifferenceIncrement() with the nominal of w_j
 * - The residuals at w - delta wait in the vector ALGEBRAIC_INCREMENT, free
 *   while no solution runs
 * - A perturbed entry is set back to the value it had, also after an
 *   evaluation that failed
 */
static simStatus centralDifferenceColumns(modelInstance* model)
{
    size_t nw = model->def->numberOfAlgebraics;
    double* w = model->algebraics;
    double* below = algebraicVector(model, ALGEBRAIC_INCREMENT);
    const double* residuals = model->algebraicResiduals;

    for (size_t j = 0; j < nw; j++) {
        double value = w[j];
        double delta = centralDifferenceIncrement(value, model->algebraicNominals[j]);
        double upper = value + delta;
        double lower = value - delta;

        w[j] = lower;
        simStatus status = evaluateResiduals(model);
        if (status == SIM_OK) {
            memcpy(below, residuals, nw * sizeof(double));
            w[j] = upper;
            status = evaluateResiduals(model);
        }
        w[j] = value;
        if (status != SIM_OK) {
            return status;
        }

        for (size_t i = 0; i < nw; i++) {
            model->algebraicJacobian[i * nw + j] = (residuals[i] - below[i]) / (upper - lower);
        }
    }
    return SIM_OK;
}

/**
 * Implementation notes for prepareAlgebraicResponse():
 * - The derivatives of a model with algebraic variables (the Jacobian, the
 *   time derivative, the directional derivative and the time derivatives of
 *   the outputs) are computed at fixed algebraic variables and made total by
 *   the linear response of the algebraic variables (moveAlgebraicsLinearly()):
 *       dw = -(dg/dw)^-1 * dg
 *   for a change dg of the residuals at fixed w. No perturbed point solves
 *   g = 0, so no difference depends on how far a solution converged
 * - At the unperturbed point, whose algebraic variables w_b solve g = 0: keeps
 *   w_b and the residuals g_b there (not exactly 0, the solution stops at its
 *   tolerance), and decomposes dg/dw at w_b by central differences
 *   (centralDifferenceColumns()): 1 + 2 * nw evaluations of g, no Newton
 *   iteration
 * - Central, not forward differences: the error of dg/dw goes into the
 *   derivatives in full, as no Newton iteration absorbs it. A forward
 *   difference errs by about delta * |g_ww| / (2 * |g_w|), up to 1.7e-7
 *   relative on a diode, where Newton's method only needs a dg/dw good
 *   enough to converge. Measured on a diode network, the derivative of the
 *   node voltage by the input: 1.9e-7 ... 3.8e-7 relative with forward
 *   differences, 8.9e-9 ... 1.2e-7 with central ones
 * - dg/dw is computed here for every derivative, at w_b: the LU of the last
 *   solution belongs to its last iterate, one increment before w_b, and it is
 *   work memory, not part of the model data, so a derivative that read it
 *   would depend on what was solved before (and differ after a snapshot is
 *   restored)
 * - The LU is kept in model->algebraicJacobian, which no solution overwrites
 *   before the derivative is done
 * - On failure the algebraic variables are as they were (the differences set
 *   them back), so the caller has nothing to set back
 * - Within simulateTo() the LU is kept for the next solution (see
 *   simplifiedNewton()): dg/dw at a solution, the best start the stages of
 *   the step can have. A failure keeps none, since the differences may have
 *   overwritten part of the matrix
 * - A model without algebraic variables has nothing to prepare
 */
static simStatus prepareAlgebraicResponse(modelInstance* model)
{
    size_t nw = model->def->numberOfAlgebraics;
    if (nw == 0) {
        return SIM_OK;
    }

    simStatus status = checkAlgebraicSetup(model);
    if (status != SIM_OK) {
        return status;
    }

    model->algebraicJacobianKept = false;
    memcpy(algebraicVector(model, ALGEBRAIC_UNPERTURBED), model->algebraics, nw * sizeof(double));
    if ((status = evaluateResiduals(model)) != SIM_OK) {
        return status;
    }
    memcpy(algebraicVector(model, ALGEBRAIC_UNPERTURBED_RESIDUALS), model->algebraicResiduals, nw * sizeof(double));

    model->statistics.total.algebraicJacobians++;
    if ((status = centralDifferenceColumns(model)) != SIM_OK) {
        return status;
    }
    if (luDecompose(nw, model->algebraicJacobian, model->algebraicPivots) < nw) {
        return singularAlgebraicJacobian(model);
    }
    model->algebraicJacobianKept = model->reuseAlgebraicJacobian;
    return SIM_OK;
}

/**
 * Implementation notes for moveAlgebraicsLinearly():
 * - At a perturbed point (the time, the states or the inputs moved from the
 *   unperturbed point of prepareAlgebraicResponse()), sets the algebraic
 *   variables to their linear response
 *       w = w_b - (dg/dw)^-1 * (g(perturbed, w_b) - g_b)
 *   One evaluation of g, no Newton iteration
 * - g_b is subtracted, so the residual that the solution left at the
 *   unperturbed point does not enter: divided by the increment it would be
 *   an error of the order of the tolerance over sqrt(eps)
 * - A g that does not read what was moved gives the same residuals bit for
 *   bit, so the algebraic variables stay w_b exactly
 */
static simStatus moveAlgebraicsLinearly(modelInstance* model)
{
    size_t nw = model->def->numberOfAlgebraics;
    if (nw == 0) {
        return SIM_OK;
    }

    const double* unperturbed = algebraicVector(model, ALGEBRAIC_UNPERTURBED);
    const double* base = algebraicVector(model, ALGEBRAIC_UNPERTURBED_RESIDUALS);
    double* w = model->algebraics;
    double* change = model->algebraicResiduals;

    memcpy(w, unperturbed, nw * sizeof(double));
    simStatus status = evaluateResiduals(model);
    if (status != SIM_OK) {
        return status;
    }
    for (size_t i = 0; i < nw; i++) {
        change[i] = base[i] - change[i];
    }
    luSolve(nw, model->algebraicJacobian, model->algebraicPivots, change);
    for (size_t i = 0; i < nw; i++) {
        w[i] = unperturbed[i] + change[i];
    }
    return SIM_OK;
}

/* The state equation at the current algebraic variables and inputs, without a
   solution and without the mass matrix: the right-hand side f in
   model->stateDerivatives, counted as an evaluation */
static void rightHandSide(modelInstance* model)
{
    model->statistics.total.derivatives++;
    model->getStateDerivatives(model);
}

/* The outputs at a perturbed point: the inputs of the provider at the current
   time, the algebraic variables at their linear response, the output
   equation (evaluateOutputs() without a solution) */
static simStatus outputsAtLinearResponse(modelInstance* model)
{
    applyInputProvider(model);
    simStatus status = moveAlgebraicsLinearly(model);
    if (status != SIM_OK) {
        return status;
    }
    model->getOutputs(model);
    return SIM_OK;
}

/* Row i of M times a (M n x n, row by row), from column first on: a row of
   the block of the states from massMatrixFirstState on. Every product M * a
   goes through this function, so the same M gives the same bits at every
   point */
static double massMatrixRowTimes(size_t n, const double* matrix, size_t first, size_t i, const double* a)
{
    double sum = 0.0;
    for (size_t j = first; j < n; j++) {
        sum += matrix[i * n + j] * a[j];
    }
    return sum;
}

/**
 * Implementation notes for prepareMassMatrixResponse():
 * - The derivatives of a model with a mass matrix are those of the solved
 *   dx/dt = M^-1 * f. To first order a change of f and M changes dx/dt by
 *       M_b^-1 * ((f - f_b) - (M - M_b) * a)
 *   with a = dx/dt at the unperturbed point, so one LU of M serves every
 *   perturbed point of a derivative instead of one per point
 * - At the unperturbed point, with a in model->jacobianScratch and the states
 *   finite: f_b and M_b * a in model->massMatrixScratch, and the LU of M_b in
 *   model->massMatrixDecomposition (the pivots in model->massMatrixPivots).
 *   One evaluation of f and of M
 * - With massMatrixFirstState = k > 0, M_b * a in the rows of the block only,
 *   and the LU of the block, gathered to the front of the decomposition (see
 *   solveMassMatrix()): in a unit row the change of dx/dt is that of f
 */
static simStatus prepareMassMatrixResponse(modelInstance* model)
{
    size_t nx = model->def->numberOfStates;
    size_t first = model->def->massMatrixFirstState;
    double* rhs = model->massMatrixScratch;

    simStatus status = checkMassMatrixSetup(model);
    if (status != SIM_OK) {
        return status;
    }

    rightHandSide(model);
    memcpy(rhs, model->stateDerivatives, nx * sizeof(double));
    model->def->getMassMatrix(model);
    for (size_t i = first; i < nx; i++) {
        rhs[nx + i] = massMatrixRowTimes(nx, model->massMatrix, first, i, model->jacobianScratch);
    }
    gatherMassMatrixBlock(model, first, model->massMatrixDecomposition);
    size_t pivot = luDecompose(nx - first, model->massMatrixDecomposition, model->massMatrixPivots);
    if (pivot < nx - first) {
        return singularMassMatrix(model, first + pivot);
    }
    return SIM_OK;
}

/* Solves with the LU of M_b (see prepareMassMatrixResponse()): the block of
   the states from massMatrixFirstState on; in a unit row the entry is its
   own solution */
static void solveWithMassMatrixDecomposition(modelInstance* model, double* v)
{
    size_t first = model->def->massMatrixFirstState;
    luSolve(model->def->numberOfStates - first, model->massMatrixDecomposition, model->massMatrixPivots, v + first);
}

/**
 * Implementation notes for subtractMassMatrixChange():
 * - Subtracts the change of M times a, (M - M_b) * a, from d at a perturbed
 *   point: the difference of the two products, so an M that does not depend
 *   on what was moved gives exactly 0
 * - At states that are not finite M is not evaluated, and d is NaN (see
 *   solveMassMatrix())
 * - M is not decomposed at a perturbed point, so only an entry that is not
 *   finite is a failure of M there: SIM_DISCARD, as solveMassMatrix() gives
 *   at the same point
 * - With massMatrixFirstState = k > 0 only the block is read: (M - M_b) * a
 *   is exactly 0 in a unit row, so d keeps its entry there
 */
static simStatus subtractMassMatrixChange(modelInstance* model, double* d)
{
    size_t nx = model->def->numberOfStates;
    size_t first = model->def->massMatrixFirstState;
    const double* a = model->jacobianScratch;
    const double* unperturbedProduct = model->massMatrixScratch + nx;

    if (modelFirstNonFiniteState(model) < nx) {
        setNotANumber(d, nx);
        return SIM_OK;
    }

    model->def->getMassMatrix(model);
    for (size_t i = first; i < nx; i++) {
        for (size_t j = first; j < nx; j++) {
            if (!isfinite(model->massMatrix[i * nx + j])) {
                return modelDiscard(model, "The mass matrix is not finite at t = %.16g (row %zu, column %zu, "
                                           "counted from 0): it must be finite and nonsingular wherever the model "
                                           "is simulated.",
                                    model->time, i, j);
            }
        }
    }
    for (size_t i = first; i < nx; i++) {
        d[i] -= massMatrixRowTimes(nx, model->massMatrix, first, i, a) - unperturbedProduct[i];
    }
    return SIM_OK;
}

/**
 * Implementation notes for derivativesAtLinearResponse():
 * - The state derivatives at a perturbed point whose inputs are set: the
 *   algebraic variables at their linear response, then the right-hand side f
 * - Without a mass matrix that is dx/dt there, and a column of a finite
 *   difference is (dx/dt - a) / delta. Without algebraic variables either,
 *   it is the evaluation of evaluateDerivatives() without the input provider,
 *   call for call
 * - With a mass matrix, model->stateDerivatives holds the change of dx/dt
 *   instead, M_b^-1 * ((f - f_b) - (M - M_b) * a) (see
 *   prepareMassMatrixResponse()), which a column divides by delta as it is.
 *   The differences come before the solution, so a part of f or M that does
 *   not depend on what was moved gives exactly 0. In a unit row before
 *   massMatrixFirstState it is the change of f
 */
static simStatus derivativesAtLinearResponse(modelInstance* model)
{
    simStatus status = moveAlgebraicsLinearly(model);
    if (status != SIM_OK) {
        return status;
    }
    rightHandSide(model);

    if (model->def->getMassMatrix) {
        size_t nx = model->def->numberOfStates;
        double* d = model->stateDerivatives;
        const double* rhs = model->massMatrixScratch;
        for (size_t i = 0; i < nx; i++) {
            d[i] -= rhs[i];
        }
        if ((status = subtractMassMatrixChange(model, d)) != SIM_OK) {
            return status;
        }
        solveWithMassMatrixDecomposition(model, d);
    }
    return SIM_OK;
}

/* derivativesAtLinearResponse() with the inputs of the provider at the current
   time: a perturbed point of the differences in the states or in time */
static simStatus perturbedDerivatives(modelInstance* model)
{
    applyInputProvider(model);
    return derivativesAtLinearResponse(model);
}

/**
 * Implementation notes for prepareLinearResponse():
 * - What the differences of the state derivatives of a model with algebraic
 *   variables or a mass matrix need at the unperturbed point, with
 *   a = dx/dt in model->jacobianScratch: the inputs of the provider at the
 *   current time (the perturbed points read them too), then
 *   prepareAlgebraicResponse() and, with a mass matrix,
 *   prepareMassMatrixResponse()
 * - With a mass matrix at states that are not finite, M is not evaluated and
 *   *finite is false: the derivative is NaN there, as the state derivatives
 *   are (see solveMassMatrix())
 * - On failure the algebraic variables are as they were
 */
static simStatus prepareLinearResponse(modelInstance* model, bool* finite)
{
    *finite = true;
    applyInputProvider(model);
    simStatus status = prepareAlgebraicResponse(model);
    if (status != SIM_OK || !model->def->getMassMatrix) {
        return status;
    }
    if (modelFirstNonFiniteState(model) < model->def->numberOfStates) {
        *finite = false;
        return SIM_OK;
    }
    return prepareMassMatrixResponse(model);
}

/**
 * Implementation notes for partialCorrection():
 * - The part of a total derivative that the model's own partial derivative
 *   (at fixed algebraic variables, of the right-hand side) leaves out, along
 *   one value (a state or the time) moved by its increment:
 *       d = (f(unperturbed, w_b + dw) - f_b) - (M(perturbed, w_b + dw) - M_b) * a
 *   with the linear response dw of the algebraic variables to the move. f is
 *   evaluated at the unperturbed value, whose part the partial covers; M at
 *   the perturbed one, whose part no partial covers
 * - Written to model->stateDerivatives; the caller divides it by the
 *   increment, adds the partial and solves with M_b. Only the parts that
 *   exist are evaluated: without algebraic variables f does not change, so
 *   d starts at 0, and without a mass matrix there is no M
 * - The inputs are held: the partial in time is the one at fixed inputs
 * - The value and the algebraic variables are set back exactly
 */
static simStatus partialCorrection(modelInstance* model, double* value, double increment)
{
    const modelDefinition* def = model->def;
    size_t nx = def->numberOfStates;
    double unperturbed = *value;
    double* d = model->stateDerivatives;
    const double* rhs = def->getMassMatrix ? model->massMatrixScratch : model->jacobianScratch;

    *value = unperturbed + increment;
    simStatus status = moveAlgebraicsLinearly(model);
    *value = unperturbed;
    if (status != SIM_OK) {
        return status;
    }

    if (def->numberOfAlgebraics > 0) {
        rightHandSide(model);
        for (size_t i = 0; i < nx; i++) {
            d[i] -= rhs[i];
        }
    } else {
        for (size_t i = 0; i < nx; i++) {
            d[i] = 0.0;
        }
    }
    if (def->getMassMatrix) {
        *value = unperturbed + increment;
        status = subtractMassMatrixChange(model, d);
        *value = unperturbed;
    }
    restoreUnperturbedAlgebraics(model);
    return status;
}

/***************************************************
 * Directional derivatives
 ***************************************************/

/* Whether a variable can be an unknown of a directional derivative: the Real
   outputs, during the initialization also the Real calculated parameters */
static bool isDirectionalUnknown(const modelVariable* variable, bool initialization)
{
    if (variable->type != VAR_REAL) {
        return false;
    }
    return variable->role == VAR_OUTPUT || (initialization && variable->role == VAR_CALCULATED_PARAMETER);
}

/* Whether a variable can be a known of a directional derivative: the Real
   inputs, during the initialization also the Real parameters and the Real
   states and discrete states whose start value is exact */
static bool isDirectionalKnown(const modelVariable* variable, bool initialization)
{
    if (variable->type != VAR_REAL) {
        return false;
    }
    if (variable->role == VAR_INPUT) {
        return true;
    }
    if (!initialization) {
        return false;
    }
    if (variable->role == VAR_PARAMETER) {
        return true;
    }
    return (variable->role == VAR_STATE || variable->role == VAR_DISCRETE_STATE) &&
           variable->initial == VAR_EXACT;
}

/* Refuses an index that is no variable, or no allowed unknown (or known) */
static simStatus checkDirectionalVariables(modelInstance* model, bool initialization, const unsigned int indices[],
                                           size_t count, bool unknowns)
{
    const modelDefinition* def = model->def;

    for (size_t k = 0; k < count; k++) {
        if (indices[k] >= def->numberOfVariables) {
            return modelError(model, "Variable %u does not exist (the model has %zu variables).", indices[k],
                              def->numberOfVariables);
        }

        const modelVariable* variable = &def->variables[indices[k]];
        if (unknowns && !isDirectionalUnknown(variable, initialization)) {
            return modelError(model, "'%s' cannot be an unknown of a directional derivative %s: the unknowns are "
                                     "the Real outputs%s.", variable->name,
                              initialization ? "during the initialization" : "after the initialization",
                              initialization ? " and the Real calculated parameters" : "");
        }
        if (!unknowns && !isDirectionalKnown(variable, initialization)) {
            return modelError(model, "'%s' cannot be a known of a directional derivative %s: the knowns are the "
                                     "Real inputs%s.", variable->name,
                              initialization ? "during the initialization" : "after the initialization",
                              initialization ? ", the Real parameters and the Real states and discrete states "
                                               "whose start value is exact (not a guess)" : "");
        }
    }
    return SIM_OK;
}

/* Whether the column of known j is needed: its seed is not 0, and some
   unknown depends on it (during the initialization every unknown may) */
static bool needsDirectionalColumn(const modelDefinition* def, bool initialization, const unsigned int unknowns[],
                                   size_t numberOfUnknowns, unsigned int known, double seed)
{
    if (seed == 0.0) {
        return false;
    }
    for (size_t i = 0; i < numberOfUnknowns; i++) {
        if (initialization || modelOutputDependsOn(def, unknowns[i], known)) {
            return true;
        }
    }
    return false;
}

/* One evaluation of the unknowns: an initialization run first during the
   initialization */
static simStatus evaluateDirectionalPoint(modelInstance* model, bool initialization)
{
    if (initialization) {
        simStatus status = initializeModel(model);
        if (status != SIM_OK) {
            return status;
        }
    }
    return evaluateOutputs(model);
}

/* The unknowns at a perturbed point: during the initialization a whole run,
   after it the outputs at the linear response of the algebraic variables */
static simStatus perturbedDirectionalPoint(modelInstance* model, bool initialization)
{
    return initialization ? evaluateDirectionalPoint(model, true) : outputsAtLinearResponse(model);
}

/* The value of an unknown at the unperturbed point, kept in
   model->derivativeBase (the parameter block, then the output block). Read
   with memcpy: the output block starts at sizeOfParams, which need not be a
   multiple of the alignment of a double */
static double unperturbedValue(const modelInstance* model, unsigned int unknown)
{
    const modelVariable* variable = &model->def->variables[unknown];
    size_t start = (variable->role == VAR_OUTPUT) ? model->def->sizeOfParams : 0;
    double value;

    memcpy(&value, (const char*)model->derivativeBase + start + variable->offset, sizeof(value));
    return value;
}

/**
 * Implementation notes for addAlgebraicDirectionalPart():
 * - The part of the directional derivative that the model's own derivative,
 *   the partial at fixed algebraic variables, leaves out: per needed known
 *   j, the outputs at the unperturbed inputs and at the linear response of
 *   the algebraic variables to the move of known j, differenced against the
 *   outputs at the solution, divided by the increment and times the seed
 * - An output gets the part of known j only if it depends on it
 *   (modelOutputDependsOn()): the dependencies the modelDescription.xml
 *   publishes hold exactly, as for the model's partial
 * - Runs at the solution of the unperturbed point; the caller sets back the
 *   model data. As the model's function, it does not apply the input
 *   provider
 */
static simStatus addAlgebraicDirectionalPart(modelInstance* model, const unsigned int unknowns[],
                                             size_t numberOfUnknowns, const unsigned int knowns[],
                                             size_t numberOfKnowns, const double seeds[], double results[])
{
    const modelDefinition* def = model->def;

    simStatus status = prepareAlgebraicResponse(model);
    if (status != SIM_OK) {
        return status;
    }
    model->getOutputs(model);
    memcpy((char*)model->derivativeBase + def->sizeOfParams, model->outputs, def->sizeOfOutputs);

    for (size_t j = 0; j < numberOfKnowns; j++) {
        if (!needsDirectionalColumn(def, false, unknowns, numberOfUnknowns, knowns[j], seeds[j])) {
            continue;
        }

        double* known = (double*)modelVariableAddress(model, knowns[j]);
        double value = *known;
        double increment = finiteDifferenceIncrement(value, modelVariableNominal(def, knowns[j]));
        *known = value + increment;
        status = moveAlgebraicsLinearly(model);
        *known = value;
        if (status != SIM_OK) {
            return status;
        }

        model->getOutputs(model);
        for (size_t i = 0; i < numberOfUnknowns; i++) {
            if (modelOutputDependsOn(def, unknowns[i], knowns[j])) {
                double perturbed = *(const double*)modelVariableAddress(model, unknowns[i]);
                results[i] += (perturbed - unperturbedValue(model, unknowns[i])) / increment * seeds[j];
            }
        }
    }
    return SIM_OK;
}

/* After the initialization, the directional derivative of a model that
   computes it itself (see outputDirectionalDerivativeFn): the seeds go into
   the direction, the model's function is called once, and the unknowns are
   read from the derivative it writes. The algebraic variables are solved at
   the current values first, from the model data the call started with, and
   their part is added (addAlgebraicDirectionalPart()); the model data are
   set back afterwards */
static simStatus directionalDerivativeOfModel(modelInstance* model, const unsigned int unknowns[],
                                              size_t numberOfUnknowns, const unsigned int knowns[],
                                              size_t numberOfKnowns, const double seeds[], double results[])
{
    const modelDefinition* def = model->def;

    /* There is a column, so the model has a Real input and a Real output, and
       both blocks exist if newModel() allocated them */
    if (!model->inputDirection || !model->outputDirectionalDerivative) {
        return modelError(model, "The model's directional derivative of the outputs needs its work memory, which "
                                 "newModel() allocates only for a model definition with "
                                 ".getOutputDirectionalDerivative.");
    }

    memset(model->inputDirection, 0, def->sizeOfInputs);
    memset(model->outputDirectionalDerivative, 0, def->sizeOfOutputs);
    for (size_t j = 0; j < numberOfKnowns; j++) {
        if (needsDirectionalColumn(def, false, unknowns, numberOfUnknowns, knowns[j], seeds[j])) {
            *(double*)((char*)model->inputDirection + def->variables[knowns[j]].offset) += seeds[j];
        }
    }

    saveModelData(model, model->stepStart);
    simStatus status = evaluateAlgebraics(model);
    if (status == SIM_OK) {
        model->getOutputDirectionalDerivative(model);
        for (size_t i = 0; i < numberOfUnknowns; i++) {
            results[i] = *(const double*)((const char*)model->outputDirectionalDerivative +
                                          def->variables[unknowns[i]].offset);
        }
    }
    if (status == SIM_OK && def->numberOfAlgebraics > 0) {
        status = addAlgebraicDirectionalPart(model, unknowns, numberOfUnknowns, knowns, numberOfKnowns, seeds,
                                             results);
    }
    restoreModelData(model, model->stepStart);
    return status;
}

/**
 * Implementation notes for evaluateDirectionalDerivative():
 * - All indices are checked before anything is evaluated, so a refused call
 *   changes nothing, results included
 * - Without a column (every seed 0, or no requested output depends on the
 *   knowns) nothing is evaluated, not even the unperturbed point
 * - The model data are kept in model->stepStart, the rollback buffer of
 *   simulateTo(), which is not in use between steps. Every evaluation, the
 *   unperturbed point included, starts from them: during the initialization
 *   every run starts from the same guesses and the same hasInitialGuess, and
 *   solves the algebraic equations from them (each solution takes at least
 *   one Newton step, see evaluateAlgebraics())
 * - After the initialization the algebraic equations are solved at the
 *   unperturbed point only: at a perturbed one the algebraic variables move
 *   by their linear response (see prepareAlgebraicResponse()), one
 *   evaluation of g and no Newton iteration per column
 * - The parameter block (the calculated parameters) and the output block of
 *   the unperturbed point are copied to model->derivativeBase, allocated by
 *   newModel(), so the function allocates nothing
 * - A perturbed known is set back by restoreModelData(), so every column
 *   starts from the unperturbed point bit for bit
 * - Column j divides by the increment k_j + delta_j actually takes (see
 *   finiteDifferenceIncrement()); the column times the seed is added to the
 *   results, so a known that is listed twice counts twice
 * - After the initialization, an output that does not depend on an input
 *   (modelOutputDependsOn()) gets nothing from its column, even if its
 *   output equation reads the input: the dependencies the modelDescription.xml
 *   publishes hold exactly
 * - The model's own derivative is called through
 *   model->getOutputDirectionalDerivative, like the output equation through
 *   model->getOutputs, and only after the initialization. Its direction holds
 *   the seeds of the knowns a finite difference would take a column for, so
 *   both ways leave out the same knowns; the model's function gives exactly
 *   0 for an input an output does not depend on by its contract, and so does
 *   the part of the algebraic variables added to it
 */
simStatus evaluateDirectionalDerivative(modelInstance* model, bool initialization, const unsigned int unknowns[],
                                        size_t numberOfUnknowns, const unsigned int knowns[], size_t numberOfKnowns,
                                        const double seeds[], double results[])
{
    const modelDefinition* def = model->def;

    simStatus status = checkDirectionalVariables(model, initialization, unknowns, numberOfUnknowns, true);
    if (status == SIM_OK) {
        status = checkDirectionalVariables(model, initialization, knowns, numberOfKnowns, false);
    }
    if (status != SIM_OK) {
        return status;
    }

    for (size_t i = 0; i < numberOfUnknowns; i++) {
        results[i] = 0.0;
    }

    bool anyColumn = false;
    for (size_t j = 0; j < numberOfKnowns && !anyColumn; j++) {
        anyColumn = needsDirectionalColumn(def, initialization, unknowns, numberOfUnknowns, knowns[j], seeds[j]);
    }
    if (!anyColumn) {
        return SIM_OK;
    }

    if (!initialization && model->getOutputDirectionalDerivative) {
        return directionalDerivativeOfModel(model, unknowns, numberOfUnknowns, knowns, numberOfKnowns, seeds,
                                            results);
    }

    saveModelData(model, model->stepStart);

    status = evaluateDirectionalPoint(model, initialization);
    if (status == SIM_OK) {
        if (def->sizeOfParams > 0) {
            memcpy(model->derivativeBase, model->params, def->sizeOfParams);
        }
        if (def->sizeOfOutputs > 0) {
            memcpy((char*)model->derivativeBase + def->sizeOfParams, model->outputs, def->sizeOfOutputs);
        }
    }
    if (status == SIM_OK && !initialization) {
        status = prepareAlgebraicResponse(model);
    }

    for (size_t j = 0; j < numberOfKnowns && status == SIM_OK; j++) {
        if (!needsDirectionalColumn(def, initialization, unknowns, numberOfUnknowns, knowns[j], seeds[j])) {
            continue;
        }

        restoreModelData(model, model->stepStart);
        double* known = (double*)modelVariableAddress(model, knowns[j]);
        double value = *known;
        double increment = finiteDifferenceIncrement(value, modelVariableNominal(def, knowns[j]));
        *known = value + increment;

        status = perturbedDirectionalPoint(model, initialization);
        if (status != SIM_OK) {
            break;
        }

        for (size_t i = 0; i < numberOfUnknowns; i++) {
            if (initialization || modelOutputDependsOn(def, unknowns[i], knowns[j])) {
                double perturbed = *(const double*)modelVariableAddress(model, unknowns[i]);
                results[i] += (perturbed - unperturbedValue(model, unknowns[i])) / increment * seeds[j];
            }
        }
    }

    restoreModelData(model, model->stepStart);
    return status;
}

/**
 * Implementation notes for evaluateJacobian():
 * - The columns by finite differences are those of the solved dx/dt: a
 *   perturbed point applies the input provider, moves the algebraic
 *   variables by their linear response (see prepareAlgebraicResponse()) and,
 *   with a mass matrix, differences f and M against the unperturbed point
 *   (see prepareMassMatrixResponse()). Without algebraic variables and a
 *   mass matrix a perturbed point is evaluateDerivatives(), call for call
 * - The model's Jacobian is called through model->getJacobian, like f
 *   through model->getStateDerivatives: a caller that replaces the state
 *   equation of an instance can replace or clear the Jacobian with it, so
 *   the two never disagree. With algebraic variables or a mass matrix it is
 *   the partial at fixed w (see jacobianFn), and jacobianFromPartials()
 *   adds the rest
 * - dx/dt at the unperturbed states is kept in model->jacobianScratch and
 *   copied back at the end, so model->stateDerivatives holds it on return
 * - A perturbed state is set back to the value it had, not by subtracting
 *   the increment, so the states are unchanged bit for bit; also after an
 *   evaluation that failed
 * - Column j divides by the increment x_j + delta_j actually takes (see
 *   finiteDifferenceIncrement()), scaled by the nominal of state j that
 *   newModel() took from the definition (model->stateNominals)
 * - The algebraic variables are set back to those of the unperturbed point
 *   at the end, also after a failure
 * - With a mass matrix at states that are not finite, the Jacobian is NaN,
 *   as the state derivatives are there (see solveMassMatrix())
 */
/**
 * Refuses an instance without the work memory of the Jacobian: newModel()
 * allocates it only for an integrator marked .needsJacobian
 */
static simStatus checkJacobianMemory(modelInstance* model, const char* function)
{
    bool massMatrixMemory = !model->def->getMassMatrix || (model->massMatrix && model->massMatrixPivots &&
                                                           model->massMatrixDecomposition && model->massMatrixScratch);
    if (!model->jacobian || !model->iterationMatrix || !model->pivots || !model->jacobianScratch ||
        !model->timeDerivative || !massMatrixMemory) {
        const integratorDef* integrator = model->def->integrator;
        return modelError(model, "%s() needs the work memory of the Jacobian, but the integrator '%s' of the "
                                 "model does not ask for it: set .needsJacobian = true in its descriptor.",
                          function, (integrator && integrator->name) ? integrator->name : "(none)");
    }
    return SIM_OK;
}

/**
 * Implementation notes for jacobianFromPartials():
 * - The model's own Jacobian J is the partial of its right-hand side at
 *   fixed algebraic variables (see jacobianFn). Column j of the Jacobian of
 *   the solved dx/dt is
 *       M_b^-1 * (J * e_j + d_j / delta_j)
 *   with the correction d_j of partialCorrection() along state j: the part
 *   through the algebraic variables and, with a mass matrix, that of M.
 *   Without a mass matrix M_b^-1 is left out
 * - The model's function sees dx/dt in model->stateDerivatives, as without
 *   algebraic variables and a mass matrix; that vector then holds d_j and
 *   the column while it is solved
 */
static simStatus jacobianFromPartials(modelInstance* model)
{
    const modelDefinition* def = model->def;
    size_t nx = def->numberOfStates;
    double* column = model->stateDerivatives;

    memcpy(column, model->jacobianScratch, nx * sizeof(double));
    model->getJacobian(model);
    for (size_t j = 0; j < nx; j++) {
        double increment = finiteDifferenceIncrement(model->states[j], model->stateNominals[j]);
        simStatus status = partialCorrection(model, &model->states[j], increment);
        if (status != SIM_OK) {
            return status;
        }
        for (size_t i = 0; i < nx; i++) {
            column[i] = model->jacobian[i * nx + j] + column[i] / increment;
        }
        if (def->getMassMatrix) {
            solveWithMassMatrixDecomposition(model, column);
        }
        for (size_t i = 0; i < nx; i++) {
            model->jacobian[i * nx + j] = column[i];
        }
    }
    return SIM_OK;
}

/**
 * The Jacobian from dx/dt in model->stateDerivatives, shared by
 * evaluateJacobian() and evaluateJacobianWithCurrentDerivatives(), so both
 * compute it the same way: the model's own (with the rest added with
 * algebraic variables or a mass matrix), or the columns by finite
 * differences against the derivatives the caller holds. The work memory is
 * checked by the caller
 */
static simStatus jacobianFromCurrentDerivatives(modelInstance* model)
{
    const modelDefinition* def = model->def;
    size_t nx = def->numberOfStates;
    bool response = needsLinearResponse(def);

    model->statistics.total.jacobians++;
    if (model->getJacobian && !response) {
        model->getJacobian(model);
        return SIM_OK;
    }

    double* unperturbed = model->jacobianScratch;
    memcpy(unperturbed, model->stateDerivatives, nx * sizeof(double));

    bool finite = true;
    simStatus status = response ? prepareLinearResponse(model, &finite) : SIM_OK;
    if (status != SIM_OK) {
        return status;
    }
    if (!finite) {
        setNotANumber(model->jacobian, nx * nx);
    } else if (model->getJacobian) {
        status = jacobianFromPartials(model);
    } else {
        status = forwardDifferenceColumns(model, perturbedDerivatives, model->states, model->stateNominals, nx,
                                          model->stateDerivatives, def->getMassMatrix ? NULL : unperturbed, nx,
                                          model->jacobian);
    }
    restoreUnperturbedAlgebraics(model);
    if (status != SIM_OK) {
        return status;
    }

    memcpy(model->stateDerivatives, unperturbed, nx * sizeof(double));
    return SIM_OK;
}

simStatus evaluateJacobian(modelInstance* model)
{
    if (model->def->numberOfStates == 0) {
        return SIM_OK;
    }

    simStatus status = checkJacobianMemory(model, "evaluateJacobian");
    if (status != SIM_OK || (status = evaluateDerivatives(model)) != SIM_OK) {
        return status;
    }
    return jacobianFromCurrentDerivatives(model);
}

/**
 * Implementation notes for evaluateJacobianWithCurrentDerivatives():
 * - The precondition (model->stateDerivatives = f(t, x, u)) cannot be
 *   checked: the model cannot see writes through its block pointers
 * - Bit for bit the Jacobian of evaluateJacobian() at the same point, since
 *   f is a function of t, x and u only
 */
simStatus evaluateJacobianWithCurrentDerivatives(modelInstance* model)
{
    if (model->def->numberOfStates == 0) {
        return SIM_OK;
    }

    simStatus status = checkJacobianMemory(model, "evaluateJacobianWithCurrentDerivatives");
    if (status != SIM_OK) {
        return status;
    }
    return jacobianFromCurrentDerivatives(model);
}

/**
 * Implementation notes for evaluateTimeDerivative():
 * - The counterpart of evaluateJacobian() for the time: the same sources
 *   (the model's function through model->getTimeDerivative, otherwise
 *   finite differences of evaluateDerivatives()), the same promise on
 *   return (model->stateDerivatives = f(t, x, u), states and time unchanged)
 * - The finite difference moves the time only, so everything that is
 *   time-dependent inside evaluateDerivatives() (the inputs that an input
 *   provider moves over the step) is part of the derivative. Its perturbed
 *   point is that of a column of the Jacobian (see evaluateJacobian()), at
 *   t + delta
 * - The model's own time derivative is the partial derivative at fixed
 *   inputs, with algebraic variables or a mass matrix also at fixed w (see
 *   timeDerivativeFn): partialCorrection() adds the part through w and M as
 *   for the Jacobian. With an input provider installed,
 *   addInputTimeDerivative() adds the part of the moving inputs,
 *   df/du * du/dt, as the difference of f at the inputs of t + delta and of
 *   t, both at the time t, with the increment of the difference in time. So
 *   a model that does not read the time gets the same bits with its own
 *   derivative as with the difference in time. It costs one evaluation of f,
 *   only while a provider is installed
 * - The time is set back to the value it had, not by subtracting the
 *   increment, so it is unchanged bit for bit; also after an evaluation that
 *   failed. So are the algebraic variables, and, after the part of the
 *   moving inputs, the inputs, which the provider writes for the time t
 *   again (the same time gives the same inputs, see inputProviderFn)
 * - A model that does not read the time, with algebraic equations that do
 *   not either and a mass matrix that does not, gets exactly 0: the
 *   residuals and f at t + delta are those at t bit for bit, so the
 *   algebraic variables do not move
 */
static simStatus addInputTimeDerivative(modelInstance* model)
{
    const modelDefinition* def = model->def;
    size_t nx = def->numberOfStates;
    const double* unperturbed = model->jacobianScratch;

    double time = model->time;
    double increment = timeDifferenceIncrement(time);
    model->inputProvider(model, time + increment, model->inputProviderContext);
    simStatus status = derivativesAtLinearResponse(model);
    model->inputProvider(model, time, model->inputProviderContext);
    if (status != SIM_OK) {
        return status;
    }

    for (size_t i = 0; i < nx; i++) {
        double change = def->getMassMatrix ? model->stateDerivatives[i] : model->stateDerivatives[i] - unperturbed[i];
        model->timeDerivative[i] += change / increment;
    }
    return SIM_OK;
}

/* The model's own time derivative, with the part through the algebraic
   variables and the mass matrix added as for the Jacobian (see
   jacobianFromPartials()), and the part of the moving inputs */
static simStatus timeDerivativeFromPartial(modelInstance* model)
{
    const modelDefinition* def = model->def;
    size_t nx = def->numberOfStates;
    double* column = model->stateDerivatives;

    memcpy(column, model->jacobianScratch, nx * sizeof(double));
    model->getTimeDerivative(model);
    if (needsLinearResponse(def)) {
        double increment = timeDifferenceIncrement(model->time);
        simStatus status = partialCorrection(model, &model->time, increment);
        if (status != SIM_OK) {
            return status;
        }
        for (size_t i = 0; i < nx; i++) {
            column[i] = model->timeDerivative[i] + column[i] / increment;
        }
        if (def->getMassMatrix) {
            solveWithMassMatrixDecomposition(model, column);
        }
        memcpy(model->timeDerivative, column, nx * sizeof(double));
    }
    return model->inputProvider ? addInputTimeDerivative(model) : SIM_OK;
}

/* The time derivative by a forward difference in time */
static simStatus timeDerivativeByDifference(modelInstance* model)
{
    const modelDefinition* def = model->def;
    size_t nx = def->numberOfStates;
    const double* unperturbed = model->jacobianScratch;

    double time = model->time;
    double increment = timeDifferenceIncrement(time);
    model->time = time + increment;
    simStatus status = perturbedDerivatives(model);
    model->time = time;
    if (status != SIM_OK) {
        return status;
    }

    for (size_t i = 0; i < nx; i++) {
        double change = def->getMassMatrix ? model->stateDerivatives[i] : model->stateDerivatives[i] - unperturbed[i];
        model->timeDerivative[i] = change / increment;
    }
    return SIM_OK;
}

/* The time derivative from dx/dt in model->stateDerivatives, shared by
   evaluateTimeDerivative() and evaluateTimeDerivativeWithCurrentDerivatives()
   as jacobianFromCurrentDerivatives() is by the Jacobians */
static simStatus timeDerivativeFromCurrentDerivatives(modelInstance* model)
{
    const modelDefinition* def = model->def;
    size_t nx = def->numberOfStates;
    bool response = needsLinearResponse(def);

    if (model->getTimeDerivative && !response && !model->inputProvider) {
        model->getTimeDerivative(model);
        return SIM_OK;
    }

    double* unperturbed = model->jacobianScratch;
    memcpy(unperturbed, model->stateDerivatives, nx * sizeof(double));

    bool finite = true;
    simStatus status = response ? prepareLinearResponse(model, &finite) : SIM_OK;
    if (status != SIM_OK) {
        return status;
    }
    if (!finite) {
        setNotANumber(model->timeDerivative, nx);
    } else if (model->getTimeDerivative) {
        status = timeDerivativeFromPartial(model);
    } else {
        status = timeDerivativeByDifference(model);
    }
    restoreUnperturbedAlgebraics(model);
    if (status != SIM_OK) {
        return status;
    }

    memcpy(model->stateDerivatives, unperturbed, nx * sizeof(double));
    return SIM_OK;
}

simStatus evaluateTimeDerivative(modelInstance* model)
{
    if (model->def->numberOfStates == 0) {
        return SIM_OK;
    }

    simStatus status = checkJacobianMemory(model, "evaluateTimeDerivative");
    if (status != SIM_OK || (status = evaluateDerivatives(model)) != SIM_OK) {
        return status;
    }
    return timeDerivativeFromCurrentDerivatives(model);
}

simStatus evaluateTimeDerivativeWithCurrentDerivatives(modelInstance* model)
{
    if (model->def->numberOfStates == 0) {
        return SIM_OK;
    }

    simStatus status = checkJacobianMemory(model, "evaluateTimeDerivativeWithCurrentDerivatives");
    if (status != SIM_OK) {
        return status;
    }
    return timeDerivativeFromCurrentDerivatives(model);
}

void zeroTimeDerivative(modelInstance* model)
{
    for (size_t i = 0; i < model->def->numberOfStates; i++) {
        model->timeDerivative[i] = 0.0;
    }
}

/**
 * Implementation notes for evaluateEventIndicators():
 * - Calls def->getEventIndicators: like getNextTimeEvent, the indicators
 *   belong to the event logic of the definition and are not bound on the
 *   instance
 * - The input provider and the solution of the algebraic equations first, as
 *   in evaluateDerivatives(), so the indicators see the same inputs and
 *   algebraic variables as f
 */
simStatus evaluateEventIndicators(modelInstance* model)
{
    const modelDefinition* def = model->def;

    applyInputProvider(model);
    simStatus status = evaluateAlgebraics(model);
    if (status != SIM_OK) {
        return status;
    }
    def->getEventIndicators(model);
    for (size_t j = 0; j < def->numberOfEventIndicators; j++) {
        if (!isfinite(model->eventIndicators[j])) {
            return modelDiscard(model, "Event indicator %zu (counted from 0) is not finite at t = %.16g.", j,
                                model->time);
        }
    }
    return SIM_OK;
}

/***************************************************
 * Time derivatives of the outputs
 ***************************************************/

/* Refuses an index that is no variable or no Real output */
static simStatus checkOutputDerivativeVariables(modelInstance* model, const unsigned int outputs[], size_t count)
{
    const modelDefinition* def = model->def;

    for (size_t k = 0; k < count; k++) {
        if (outputs[k] >= def->numberOfVariables) {
            return modelError(model, "Variable %u does not exist (the model has %zu variables).", outputs[k],
                              def->numberOfVariables);
        }

        const modelVariable* variable = &def->variables[outputs[k]];
        if (variable->type != VAR_REAL || variable->role != VAR_OUTPUT) {
            return modelError(model, "'%s' is not a Real output: the output derivatives are those of the Real "
                                     "outputs.", variable->name);
        }
    }
    return SIM_OK;
}

/**
 * Implementation notes for evaluateOutputDerivatives():
 * - Two forward differences, one in time and one along the state
 *   derivatives f, each with its own increment. One difference along (1, f)
 *   would take the shorter of both increments for both: a fast state then
 *   shortens the step in time, and the derivative of an output that depends
 *   on the time loses accuracy at a large time (the excitation sin(2 pi t)
 *   of forced_pt1 at t = 1e5: error 1.5e-3 with one difference, 1.8e-5 with
 *   two, measured)
 * - The difference along f comes first, while f is in model->stateDerivatives:
 *   that vector is part of the model data, which every other evaluation
 *   restores, and the function allocates no vector to keep f elsewhere
 * - The algebraic equations are solved once, with f at the unperturbed
 *   point. The perturbed points move the algebraic variables by their
 *   linear response (see prepareAlgebraicResponse()), and the unperturbed
 *   outputs are evaluated at the solution; restoring the model data between
 *   the points does not touch the algebraic variables these use. Without
 *   algebraic variables every point is evaluateOutputs(), call for call
 * - The outputs of the difference along f wait in results until the
 *   unperturbed outputs are known
 * - The outputs at the unperturbed point are copied to model->derivativeBase,
 *   behind the parameter block, as in evaluateDirectionalDerivative(), and
 *   read with unperturbedValue()
 * - A state derivative that is not finite makes the increment along f NaN
 *   (directionDifferenceIncrement()): no step follows it, so the outputs are
 *   not evaluated there and every result is NaN
 */
simStatus evaluateOutputDerivatives(modelInstance* model, const unsigned int outputs[], size_t numberOfOutputs,
                                    double results[])
{
    const modelDefinition* def = model->def;
    size_t nx = def->numberOfStates;

    simStatus status = checkOutputDerivativeVariables(model, outputs, numberOfOutputs);
    if (status != SIM_OK || numberOfOutputs == 0) {
        return status;
    }
    if (def->numberOfAlgebraics > 0 && (status = checkAlgebraicSetup(model)) != SIM_OK) {
        return status;
    }

    double time = model->time;
    double timeIncrement = outputTimeDifferenceIncrement(time);
    double stateIncrement = 0.0;

    saveModelData(model, model->stepStart);

    /* The solution at the unperturbed point, with f */
    if (nx > 0) {
        status = evaluateDerivatives(model);
        if (status == SIM_OK) {
            stateIncrement = directionDifferenceIncrement(nx, model->states, model->stateNominals,
                                                          model->stateDerivatives);
        }
    } else if (def->numberOfAlgebraics > 0) {
        applyInputProvider(model);
        status = evaluateAlgebraics(model);
    }
    if (status == SIM_OK) {
        status = prepareAlgebraicResponse(model);
    }

    /* Along the state derivatives f */
    if (status == SIM_OK && stateIncrement > 0.0) {
        for (size_t i = 0; i < nx; i++) {
            model->states[i] += stateIncrement * model->stateDerivatives[i];
        }
        status = outputsAtLinearResponse(model);
        for (size_t k = 0; k < numberOfOutputs && status == SIM_OK; k++) {
            results[k] = *(const double*)modelVariableAddress(model, outputs[k]);
        }
    }

    /* The unperturbed point */
    if (status == SIM_OK) {
        restoreModelData(model, model->stepStart);
        applyInputProvider(model);
        restoreUnperturbedAlgebraics(model);
        model->getOutputs(model);
    }
    if (status == SIM_OK && def->sizeOfOutputs > 0) {
        memcpy((char*)model->derivativeBase + def->sizeOfParams, model->outputs, def->sizeOfOutputs);
    }

    /* In time */
    if (status == SIM_OK) {
        restoreModelData(model, model->stepStart);
        model->time = time + timeIncrement;
        status = outputsAtLinearResponse(model);
    }
    for (size_t k = 0; k < numberOfOutputs && status == SIM_OK; k++) {
        double unperturbed = unperturbedValue(model, outputs[k]);
        double perturbed = *(const double*)modelVariableAddress(model, outputs[k]);
        double derivative = (perturbed - unperturbed) / timeIncrement;

        if (stateIncrement > 0.0) {
            derivative += (results[k] - unperturbed) / stateIncrement;
        } else if (isnan(stateIncrement)) {
            derivative = NAN;
        }
        results[k] = derivative;
    }

    restoreModelData(model, model->stepStart);
    return status;
}
