/**
 * @file linalg.h
 * @brief Dense linear algebra and the increment of finite differences.
 *
 * Numerics on plain arrays: the functions know no model instance, so the
 * same code serves every caller that solves a linear system or differences a
 * function (the Jacobian of the state equation, see evaluateJacobian() in
 * evaluate.h, the Newton iteration of algebraic equations and the
 * derivatives of the outputs).
 *
 * Matrices are stored in full, row by row: element (i, j) of an n x n matrix
 * a, counted from 0, is a[i*n + j], the layout of butcherTableau.a. None of
 * the functions allocates memory; the caller provides it (a model instance
 * has it in model->jacobian and model->pivots).
 *
 * FMI-agnostic: the model layer does not include an FMI header.
 */

#ifndef LINALG_H
#define LINALG_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Decomposes a square matrix into P*A = L*U with partial pivoting.
 *
 * In place: on return the strict lower triangle of a holds L (whose diagonal
 * is 1 and not stored) and the upper triangle U. Column by column, the row
 * with the largest magnitude in the column becomes the pivot row; pivots[k]
 * is the row that was swapped with row k in step k (as LAPACK's dgetrf
 * reports it, counted from 0). Solve with luSolve().
 *
 * A pivot that is exactly 0, or NaN or infinite, stops the decomposition:
 * the matrix is singular, or contains a non-finite entry (which always
 * reaches a pivot). A matrix that is only close to singular is decomposed;
 * the caller judges the result (e.g. by an error estimate or the
 * convergence of a Newton iteration).
 *
 * @param n      Order of the matrix (0 is allowed: nothing to do)
 * @param a      Matrix [n*n], row-major, overwritten by L and U
 * @param pivots Row interchanges [n]
 *
 * @return n on success, otherwise the index k (0 ... n - 1) of the step
 *         whose pivot is 0 or not finite; a and pivots are then undefined
 */
size_t luDecompose(size_t n, double* a, size_t* pivots);

/**
 * @brief Solves A*x = b with the decomposition of luDecompose().
 *
 * @param n      Order of the matrix
 * @param lu     L and U as luDecompose() left them in a [n*n]
 * @param pivots Row interchanges from luDecompose() [n]
 * @param b      Right-hand side [n], overwritten by the solution x
 */
void luSolve(size_t n, const double* lu, const size_t* pivots, double* b);

/**
 * @brief The increment of a forward difference in a variable x.
 *
 *     delta = sqrt(eps) * max(|x|, nominal)
 *
 * A forward difference (f(x + delta) - f(x)) / delta has a truncation error
 * proportional to delta and a rounding error proportional to eps / delta;
 * delta = sqrt(eps) * (scale of x) balances the two, which gives about half
 * the digits of a double (relative error near 1e-8). The nominal sets the
 * scale where x itself is small, e.g. 0, and keeps delta positive there.
 *
 * The returned increment is the one that x + delta actually takes in
 * floating point, (x + delta) - x, so the difference quotient divides by the
 * step that was taken and not by a rounded one.
 *
 * @param x       Value of the variable
 * @param nominal Nominal value of the variable, > 0 (for a state:
 *                modelStateNominal())
 *
 * @return The increment, > 0 for finite x
 */
double finiteDifferenceIncrement(double x, double nominal);

/**
 * @brief The increment of a forward difference in time.
 *
 *     delta = sqrt(eps * max(|t|, 1e-5))
 *
 * The time has no nominal value, and the time scale of a model's equations
 * is not known, so finiteDifferenceIncrement() does not apply: its increment
 * sqrt(eps) * |t| would grow with the time itself, to 0.015 at t = 1e6, far
 * beyond the time scales of most models. This increment grows with sqrt(|t|)
 * instead. It stays far above the resolution of the time, eps * |t|, by the
 * factor sqrt(1 / (eps * |t|)) (1e5 at t = 1e6), so that t + delta is a
 * different time. And it stays short against a time scale of 1 (1.5e-8 at
 * t = 1, 1.5e-5 at t = 1e6). Near t = 0 the bound 1e-5 keeps it at 4.7e-11.
 *
 * As finiteDifferenceIncrement(), it returns the increment (t + delta) - t
 * that the time actually takes in floating point.
 *
 * @param t The time
 *
 * @return The increment, > 0 for finite t
 */
double timeDifferenceIncrement(double t);

/**
 * @brief The increment of a forward difference in time of the outputs.
 *
 *     delta = sqrt(eps * max(|t|, 1))
 *
 * The rule of timeDifferenceIncrement(), with the bound 1 instead of 1e-5.
 * Near t = 0 the increment stays at sqrt(eps) = 1.5e-8, the balance of the
 * truncation and the rounding error for a time scale of 1: the bound 1e-5
 * gives 4.7e-11 there, at which the rounding error of an output of size 1
 * is eps / 4.7e-11 = 4.7e-6, while the bound 1 keeps it at 1.5e-8. Above
 * t = 1 both rules give the same increment. timeDifferenceIncrement() keeps
 * its bound: the integrators use it, and their steps stay as they are.
 *
 * As finiteDifferenceIncrement(), it returns the increment (t + delta) - t
 * that the time actually takes in floating point.
 *
 * @param t The time
 *
 * @return The increment, > 0 for finite t
 */
double outputTimeDifferenceIncrement(double t);

/**
 * @brief The increment of a forward difference along a direction.
 *
 *     delta = min over i with direction[i] != 0 of
 *             sqrt(eps) * max(|x[i]|, nominals[i]) / |direction[i]|
 *
 * A difference along the direction moves every entry, x + delta * direction.
 * The increment is the largest at which no entry moves by more than its own
 * increment finiteDifferenceIncrement(x[i], nominals[i]): the entry that
 * moves fastest relative to its scale takes exactly that step, the others
 * less. So a fast component (a stiff state) does not leave the range in
 * which the difference is accurate, which a step scaled by the slower ones
 * would.
 *
 * Unlike finiteDifferenceIncrement(), it returns delta itself: every entry
 * takes a different step, and x[i] + delta * direction[i] rounds each by at
 * most eps * |x[i]|, which is within the rounding error of the difference.
 *
 * @param n         Number of entries
 * @param x         The point [n]
 * @param nominals  Nominal value of every entry, > 0 [n] (for the states:
 *                  modelInstance.stateNominals)
 * @param direction The direction [n] (for the states: dx/dt)
 *
 * @return The increment: > 0 and finite for finite x and a direction that
 *         is finite and not 0; 0 if every entry of the direction is 0 (n = 0
 *         included), as nothing moves; NaN if an entry of the direction is
 *         not finite, as no step follows it
 */
double directionDifferenceIncrement(size_t n, const double* x, const double* nominals, const double* direction);

#ifdef __cplusplus
}
#endif

#endif
