#include <float.h>
#include <math.h>
#include "linalg.h"

/**
 * Implementation notes for luDecompose():
 * - Doolittle elimination with partial pivoting, column by column; the
 *   multipliers l_ik overwrite the eliminated entries
 * - A non-finite entry always ends up in a pivot and is reported: a NaN
 *   never wins the comparison of the pivot search, so a NaN on the diagonal
 *   stays the pivot, an infinite entry wins it, and a non-finite entry that
 *   is not taken as pivot spreads through the elimination (x - l*NaN and
 *   0*inf are NaN) until it reaches a pivot
 * - Rows are swapped in full (also the columns of L), so that pivots
 *   describes the permutation of the original rows, as in LAPACK
 * - The elimination does not skip a multiplier of 0: 0 * inf must give NaN,
 *   otherwise an infinite entry of the pivot row could pass unreported
 */
size_t luDecompose(size_t n, double* a, size_t* pivots)
{
    for (size_t k = 0; k < n; k++) {
        /* Pivot search: the largest magnitude in column k on and below the diagonal */
        size_t pivotRow = k;
        double largest = fabs(a[k * n + k]);
        for (size_t i = k + 1; i < n; i++) {
            double magnitude = fabs(a[i * n + k]);
            if (magnitude > largest) {
                largest = magnitude;
                pivotRow = i;
            }
        }
        pivots[k] = pivotRow;
        if (!(largest > 0.0) || !isfinite(largest)) {
            return k;
        }

        if (pivotRow != k) {
            for (size_t j = 0; j < n; j++) {
                double swapped = a[k * n + j];
                a[k * n + j] = a[pivotRow * n + j];
                a[pivotRow * n + j] = swapped;
            }
        }

        /* Elimination below the pivot */
        double pivot = a[k * n + k];
        for (size_t i = k + 1; i < n; i++) {
            double multiplier = a[i * n + k] / pivot;
            a[i * n + k] = multiplier;
            for (size_t j = k + 1; j < n; j++) {
                a[i * n + j] -= multiplier * a[k * n + j];
            }
        }
    }
    return n;
}

/**
 * Implementation notes for luSolve():
 * - The row interchanges are applied to b in the order they were made, then
 *   L*y = P*b is solved forward (unit diagonal) and U*x = y backward
 */
void luSolve(size_t n, const double* lu, const size_t* pivots, double* b)
{
    for (size_t k = 0; k < n; k++) {
        if (pivots[k] != k) {
            double swapped = b[k];
            b[k] = b[pivots[k]];
            b[pivots[k]] = swapped;
        }
    }

    for (size_t i = 1; i < n; i++) {
        double sum = b[i];
        for (size_t j = 0; j < i; j++) {
            sum -= lu[i * n + j] * b[j];
        }
        b[i] = sum;
    }

    for (size_t i = n; i-- > 0;) {
        double sum = b[i];
        for (size_t j = i + 1; j < n; j++) {
            sum -= lu[i * n + j] * b[j];
        }
        b[i] = sum / lu[i * n + i];
    }
}

/**
 * Implementation notes for finiteDifferenceIncrement():
 * - sqrt(DBL_EPSILON) = 2^-26 exactly (DBL_EPSILON = 2^-52, and sqrt is
 *   correctly rounded)
 * - (x + delta) - x is not simplified to delta by the compiler: C does not
 *   allow reassociating floating-point expressions (unless a fast-math
 *   option is given, which the build does not use)
 */
double finiteDifferenceIncrement(double x, double nominal)
{
    double delta = sqrt(DBL_EPSILON) * fmax(fabs(x), nominal);
    double perturbed = x + delta;
    return perturbed - x;
}

/* Smallest time scale of timeDifferenceIncrement(): its increment is
   sqrt(eps * 1e-5) = 4.7e-11 near t = 0 */
#define TIME_DIFFERENCE_FLOOR 1e-5

double timeDifferenceIncrement(double t)
{
    double delta = sqrt(DBL_EPSILON * fmax(fabs(t), TIME_DIFFERENCE_FLOOR));
    double perturbed = t + delta;
    return perturbed - t;
}

/* Smallest time scale of outputTimeDifferenceIncrement(): its increment is
   sqrt(eps) = 1.5e-8 near t = 0 */
#define OUTPUT_TIME_DIFFERENCE_FLOOR 1.0

double outputTimeDifferenceIncrement(double t)
{
    double delta = sqrt(DBL_EPSILON * fmax(fabs(t), OUTPUT_TIME_DIFFERENCE_FLOOR));
    double perturbed = t + delta;
    return perturbed - t;
}

/**
 * Implementation notes for directionDifferenceIncrement():
 * - An entry of the direction that is not finite is tested for first: a NaN
 *   fails every ordered comparison, and fmin() returns its other operand, so
 *   a minimum by either would pass a NaN over without notice (an infinite
 *   entry would give the increment 0)
 * - fmax() ignores a NaN in x (it returns the nominal), so a state that is
 *   NaN does not make the increment NaN; x + delta * direction is NaN there,
 *   and so is every output that depends on it
 */
double directionDifferenceIncrement(size_t n, const double* x, const double* nominals, const double* direction)
{
    double delta = 0.0;

    for (size_t i = 0; i < n; i++) {
        double speed = fabs(direction[i]);
        if (!isfinite(speed)) {
            return NAN;
        }
        if (speed == 0.0) {
            continue;
        }

        double increment = sqrt(DBL_EPSILON) * fmax(fabs(x[i]), nominals[i]) / speed;
        if (delta == 0.0 || increment < delta) {
            delta = increment;
        }
    }
    return delta;
}
