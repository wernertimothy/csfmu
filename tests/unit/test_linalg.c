/**
 * Test of the dense linear algebra (luDecompose, luSolve) and of the
 * increments of finite differences (finiteDifferenceIncrement,
 * timeDifferenceIncrement, outputTimeDifferenceIncrement,
 * directionDifferenceIncrement), see include/linalg.h.
 */

#include <float.h>
#include <math.h>
#include <string.h>
#include "unity.h"
#include "linalg.h"

/* Largest matrix of this test (fixed-size arrays, no VLA) */
#define MAX_ORDER 4

/* sqrt(DBL_EPSILON), exactly */
#define SQRT_EPSILON 1.4901161193847656e-08

void setUp(void) {}
void tearDown(void) {}

/**
 * Solves a*x = b with luDecompose() and luSolve() on copies; returns the
 * result of luDecompose()
 */
static size_t solve(size_t n, const double* a, const double* b, double* x)
{
    double lu[MAX_ORDER * MAX_ORDER];
    size_t pivots[MAX_ORDER];
    memcpy(lu, a, n * n * sizeof(double));
    memcpy(x, b, n * sizeof(double));

    size_t result = luDecompose(n, lu, pivots);
    if (result == n) {
        luSolve(n, lu, pivots, x);
    }
    return result;
}

/***************************************************
 * Solutions
 ***************************************************/

void test_luSolve_identityGivesTheRightHandSide(void)
{
    static const double A[] = {
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        0.0, 0.0, 1.0,
    };
    static const double B[] = { 2.0, -3.5, 7.25 };
    double x[3];

    TEST_ASSERT_EQUAL_size_t(3, solve(3, A, B, x));
    TEST_ASSERT_EQUAL_MEMORY(B, x, sizeof(B));
}

void test_luDecompose_swapsRowsForAZeroOnTheDiagonal(void)
{
    /* Without pivoting the first step would divide by 0 */
    double a[] = {
        0.0, 1.0,
        1.0, 0.0,
    };
    size_t pivots[2];
    double x[] = { 2.0, 3.0 };

    TEST_ASSERT_EQUAL_size_t(2, luDecompose(2, a, pivots));
    TEST_ASSERT_EQUAL_size_t(1, pivots[0]);
    TEST_ASSERT_EQUAL_size_t(1, pivots[1]);
    luSolve(2, a, pivots, x);
    TEST_ASSERT_EQUAL_DOUBLE(3.0, x[0]);
    TEST_ASSERT_EQUAL_DOUBLE(2.0, x[1]);
}

void test_luDecompose_takesTheLargestPivot(void)
{
    /* Without pivoting, l = 1e20 wipes out the second row (1 - 1e20 = -1e20)
     * and gives x = (0, 1). With the larger pivot the solution is accurate:
     * x = (1/(1 - 1e-20), (1 - 2e-20)/(1 - 1e-20)) = (1, 1) in doubles */
    static const double A[] = {
        1e-20, 1.0,
        1.0,   1.0,
    };
    static const double B[] = { 1.0, 2.0 };
    double x[2];

    TEST_ASSERT_EQUAL_size_t(2, solve(2, A, B, x));
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 1.0, x[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-15, 1.0, x[1]);
}

void test_luSolve_findsTheKnownSolutionOf3x3(void)
{
    /* A*(1, 1, 2) = (5, -2, 9); the first step takes the second row as pivot */
    static const double A[] = {
         2.0,  1.0, 1.0,
         4.0, -6.0, 0.0,
        -2.0,  7.0, 2.0,
    };
    static const double B[] = { 5.0, -2.0, 9.0 };
    static const double X[] = { 1.0, 1.0, 2.0 };
    double x[3];

    TEST_ASSERT_EQUAL_size_t(3, solve(3, A, B, x));
    for (size_t i = 0; i < 3; i++) {
        TEST_ASSERT_DOUBLE_WITHIN(1e-14, X[i], x[i]);
    }
}

void test_luSolve_findsTheKnownSolutionOf4x4(void)
{
    /* Non-symmetric, entries of different magnitude; b = A*x for a known x.
     * The condition number is about 291, so the error may reach
     * 291 * eps * |x| = 2e-13 */
    static const double A[] = {
         4.0, -2.0,  1.0,   3.0,
         0.5,  7.0, -1.5,   2.0,
        -3.0,  1.0,  8.0,  -0.25,
         1e3,  2.0,  0.0,  -5.0,
    };
    static const double X[] = { 0.1, -2.0, 3.5, 1e-3 };
    double b[4];
    for (size_t i = 0; i < 4; i++) {
        b[i] = 0.0;
        for (size_t j = 0; j < 4; j++) {
            b[i] += A[i * 4 + j] * X[j];
        }
    }
    double x[4];

    TEST_ASSERT_EQUAL_size_t(4, solve(4, A, b, x));
    for (size_t i = 0; i < 4; i++) {
        TEST_ASSERT_DOUBLE_WITHIN(1e-12, X[i], x[i]);
    }
}

void test_luSolve_solvesAMatrixOfOrder1(void)
{
    static const double A[] = { 4.0 };
    static const double B[] = { 8.0 };
    double x[1];

    TEST_ASSERT_EQUAL_size_t(1, solve(1, A, B, x));
    TEST_ASSERT_EQUAL_DOUBLE(2.0, x[0]);
}

void test_luDecompose_acceptsAMatrixOfOrder0(void)
{
    /* Nothing to do, and nothing is accessed */
    TEST_ASSERT_EQUAL_size_t(0, luDecompose(0, NULL, NULL));
    luSolve(0, NULL, NULL, NULL);
}

/***************************************************
 * Singular and non-finite matrices
 ***************************************************/

void test_luDecompose_reportsAZeroColumn(void)
{
    double a[] = {
        0.0, 1.0,
        0.0, 2.0,
    };
    size_t pivots[2];

    TEST_ASSERT_EQUAL_size_t(0, luDecompose(2, a, pivots));
}

void test_luDecompose_reportsDependentRows(void)
{
    /* The second row is twice the first: the second pivot is exactly 0 */
    double a[] = {
        1.0, 2.0,
        2.0, 4.0,
    };
    size_t pivots[2];

    TEST_ASSERT_EQUAL_size_t(1, luDecompose(2, a, pivots));
}

void test_luDecompose_reportsAZeroMatrixOfOrder1(void)
{
    double a[] = { 0.0 };
    size_t pivots[1];

    TEST_ASSERT_EQUAL_size_t(0, luDecompose(1, a, pivots));
}

void test_luDecompose_reportsNaNOnTheDiagonal(void)
{
    double a[] = {
        NAN, 1.0,
        1.0, 1.0,
    };
    size_t pivots[2];

    TEST_ASSERT_EQUAL_size_t(0, luDecompose(2, a, pivots));
}

void test_luDecompose_reportsNaNThatIsNoPivot(void)
{
    /* The NaN below the diagonal loses the pivot search, but its row turns NaN */
    double a[] = {
        2.0, 1.0,
        NAN, 1.0,
    };
    size_t pivots[2];

    TEST_ASSERT_EQUAL_size_t(1, luDecompose(2, a, pivots));
}

void test_luDecompose_reportsInfinityInThePivotRow(void)
{
    /* The multiplier of the second row is 0, and 0 * inf is NaN */
    double a[] = {
        1.0, INFINITY,
        0.0, 1.0,
    };
    size_t pivots[2];

    TEST_ASSERT_EQUAL_size_t(1, luDecompose(2, a, pivots));
}

void test_luDecompose_reportsAnInfinitePivot(void)
{
    double a[] = {
        1.0,      0.0,
        INFINITY, 1.0,
    };
    size_t pivots[2];

    TEST_ASSERT_EQUAL_size_t(0, luDecompose(2, a, pivots));
}

/***************************************************
 * Increment of finite differences
 ***************************************************/

void test_finiteDifferenceIncrement_isScaledByTheNominalNearZero(void)
{
    TEST_ASSERT_EQUAL_DOUBLE(SQRT_EPSILON, finiteDifferenceIncrement(0.0, 1.0));
    TEST_ASSERT_EQUAL_DOUBLE(300.0 * SQRT_EPSILON, finiteDifferenceIncrement(0.0, 300.0));
    TEST_ASSERT_EQUAL_DOUBLE(300.0 * SQRT_EPSILON, finiteDifferenceIncrement(2.0, 300.0));
}

void test_finiteDifferenceIncrement_isScaledByTheValueAboveTheNominal(void)
{
    /* Equal up to the rounding of x + delta */
    TEST_ASSERT_DOUBLE_WITHIN(1e3 * SQRT_EPSILON * 1e-7, 1e3 * SQRT_EPSILON, finiteDifferenceIncrement(1e3, 1.0));
    TEST_ASSERT_DOUBLE_WITHIN(1e3 * SQRT_EPSILON * 1e-7, 1e3 * SQRT_EPSILON, finiteDifferenceIncrement(-1e3, 1.0));
}

void test_finiteDifferenceIncrement_isTheStepThatIsTaken(void)
{
    /* (x + delta) - x is exactly delta: the difference quotient divides by
     * the step the variable actually takes */
    static const double VALUES[] = { 0.0, 0.1, -7.3, 3.0, 1e5, 293.15, -1e-20 };
    static const double NOMINALS[] = { 1.0, 300.0, 1e-3 };

    for (size_t k = 0; k < sizeof(VALUES) / sizeof(VALUES[0]); k++) {
        for (size_t m = 0; m < sizeof(NOMINALS) / sizeof(NOMINALS[0]); m++) {
            double x = VALUES[k];
            double delta = finiteDifferenceIncrement(x, NOMINALS[m]);
            TEST_ASSERT_TRUE(delta > 0.0);
            TEST_ASSERT_TRUE((x + delta) - x == delta);
        }
    }
}

void test_timeDifferenceIncrement_isBoundedNearZero(void)
{
    TEST_ASSERT_EQUAL_DOUBLE(sqrt(DBL_EPSILON * 1e-5), timeDifferenceIncrement(0.0));
    TEST_ASSERT_EQUAL_DOUBLE(sqrt(DBL_EPSILON * 1e-5), timeDifferenceIncrement(1e-9));
}

void test_timeDifferenceIncrement_growsWithTheSquareRootOfTheTime(void)
{
    /* Equal up to the rounding of t + delta */
    double expected = sqrt(DBL_EPSILON * 1e6);
    TEST_ASSERT_DOUBLE_WITHIN(expected * 1e-6, expected, timeDifferenceIncrement(1e6));
    TEST_ASSERT_DOUBLE_WITHIN(expected * 1e-6, expected, timeDifferenceIncrement(-1e6));
    TEST_ASSERT_DOUBLE_WITHIN(1e-20, sqrt(DBL_EPSILON), timeDifferenceIncrement(1.0));

    /* far above the resolution of the time: t + delta is another time */
    TEST_ASSERT_TRUE(timeDifferenceIncrement(1e6) >= 1e4 * DBL_EPSILON * 1e6);
}

void test_timeDifferenceIncrement_isTheStepThatIsTaken(void)
{
    static const double TIMES[] = { 0.0, 0.3, 1.0, -3.0, 1e3 + 0.3, 1e6 + 0.3, 1e9 };

    for (size_t k = 0; k < sizeof(TIMES) / sizeof(TIMES[0]); k++) {
        double t = TIMES[k];
        double delta = timeDifferenceIncrement(t);
        TEST_ASSERT_TRUE(delta > 0.0);
        TEST_ASSERT_TRUE((t + delta) - t == delta);
    }
}

void test_outputTimeDifferenceIncrement_isBoundedByTheTimeScaleOne(void)
{
    /* sqrt(eps) = 2^-26 up to t = 1, where 1 + 2^-26 is exact */
    TEST_ASSERT_EQUAL_DOUBLE(SQRT_EPSILON, outputTimeDifferenceIncrement(0.0));
    TEST_ASSERT_EQUAL_DOUBLE(SQRT_EPSILON, outputTimeDifferenceIncrement(1e-9));
    TEST_ASSERT_EQUAL_DOUBLE(SQRT_EPSILON, outputTimeDifferenceIncrement(1.0));
    TEST_ASSERT_TRUE(outputTimeDifferenceIncrement(0.0) > timeDifferenceIncrement(0.0));
}

void test_outputTimeDifferenceIncrement_growsLikeTheTimeDifferenceAboveOne(void)
{
    static const double TIMES[] = { 3.0, -3.0, 1e3 + 0.3, 1e6 + 0.3, 1e9 };

    for (size_t k = 0; k < sizeof(TIMES) / sizeof(TIMES[0]); k++) {
        TEST_ASSERT_TRUE(outputTimeDifferenceIncrement(TIMES[k]) == timeDifferenceIncrement(TIMES[k]));
    }
}

void test_outputTimeDifferenceIncrement_isTheStepThatIsTaken(void)
{
    static const double TIMES[] = { 0.0, 0.3, 1.0, -3.0, 1e3 + 0.3, 1e6 + 0.3, 1e9 };

    for (size_t k = 0; k < sizeof(TIMES) / sizeof(TIMES[0]); k++) {
        double t = TIMES[k];
        double delta = outputTimeDifferenceIncrement(t);
        TEST_ASSERT_TRUE(delta > 0.0);
        TEST_ASSERT_TRUE((t + delta) - t == delta);
    }
}

void test_directionDifferenceIncrement_isTheIncrementOfTheOnlyEntry(void)
{
    const double x[] = { 3.0 };
    const double nominals[] = { 1.0 };
    const double direction[] = { -2.0 };

    /* x moves by delta * |direction| = sqrt(eps) * |x| */
    TEST_ASSERT_EQUAL_DOUBLE(SQRT_EPSILON * 3.0 / 2.0, directionDifferenceIncrement(1, x, nominals, direction));
}

void test_directionDifferenceIncrement_isLimitedByTheFastestEntry(void)
{
    /* Entry 1 moves fastest relative to its scale max(|x|, nominal) = 2:
     * 2 / 1000 is less than 4 / 1 and 300 / 0.5 */
    const double x[] = { 4.0, 0.5, 0.0 };
    const double nominals[] = { 1.0, 2.0, 300.0 };
    const double direction[] = { 1.0, -1000.0, 0.5 };

    double delta = directionDifferenceIncrement(3, x, nominals, direction);

    TEST_ASSERT_EQUAL_DOUBLE(SQRT_EPSILON * 2.0 / 1000.0, delta);
    for (size_t i = 0; i < 3; i++) {
        /* no entry moves by more than its own increment */
        TEST_ASSERT_TRUE(delta * fabs(direction[i]) <= SQRT_EPSILON * fmax(fabs(x[i]), nominals[i]) * (1 + 1e-15));
    }
}

void test_directionDifferenceIncrement_ignoresEntriesThatDoNotMove(void)
{
    const double x[] = { 1e6, 1.0 };
    const double nominals[] = { 1.0, 1.0 };
    const double direction[] = { 0.0, 4.0 };

    TEST_ASSERT_EQUAL_DOUBLE(SQRT_EPSILON / 4.0, directionDifferenceIncrement(2, x, nominals, direction));
}

void test_directionDifferenceIncrement_isZeroIfNothingMoves(void)
{
    const double x[] = { 1.0, -2.0 };
    const double nominals[] = { 1.0, 1.0 };
    const double direction[] = { 0.0, -0.0 };

    TEST_ASSERT_EQUAL_DOUBLE(0.0, directionDifferenceIncrement(2, x, nominals, direction));
    TEST_ASSERT_EQUAL_DOUBLE(0.0, directionDifferenceIncrement(0, NULL, NULL, NULL));
}

void test_directionDifferenceIncrement_isNaNForADirectionThatIsNotFinite(void)
{
    const double x[] = { 1.0, 1.0 };
    const double nominals[] = { 1.0, 1.0 };
    const double nanFirst[] = { NAN, 1.0 };
    const double nanLast[] = { 1.0, NAN };
    const double infinite[] = { 1.0, -INFINITY };

    TEST_ASSERT_TRUE(isnan(directionDifferenceIncrement(2, x, nominals, nanFirst)));
    TEST_ASSERT_TRUE(isnan(directionDifferenceIncrement(2, x, nominals, nanLast)));
    TEST_ASSERT_TRUE(isnan(directionDifferenceIncrement(2, x, nominals, infinite)));
}

void test_directionDifferenceIncrement_takesTheNominalForAStateThatIsNaN(void)
{
    const double x[] = { NAN };
    const double nominals[] = { 2.0 };
    const double direction[] = { 1.0 };

    TEST_ASSERT_EQUAL_DOUBLE(SQRT_EPSILON * 2.0, directionDifferenceIncrement(1, x, nominals, direction));
}

// ============ Test Runner ============

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_luSolve_identityGivesTheRightHandSide);
    RUN_TEST(test_luDecompose_swapsRowsForAZeroOnTheDiagonal);
    RUN_TEST(test_luDecompose_takesTheLargestPivot);
    RUN_TEST(test_luSolve_findsTheKnownSolutionOf3x3);
    RUN_TEST(test_luSolve_findsTheKnownSolutionOf4x4);
    RUN_TEST(test_luSolve_solvesAMatrixOfOrder1);
    RUN_TEST(test_luDecompose_acceptsAMatrixOfOrder0);

    RUN_TEST(test_luDecompose_reportsAZeroColumn);
    RUN_TEST(test_luDecompose_reportsDependentRows);
    RUN_TEST(test_luDecompose_reportsAZeroMatrixOfOrder1);
    RUN_TEST(test_luDecompose_reportsNaNOnTheDiagonal);
    RUN_TEST(test_luDecompose_reportsNaNThatIsNoPivot);
    RUN_TEST(test_luDecompose_reportsInfinityInThePivotRow);
    RUN_TEST(test_luDecompose_reportsAnInfinitePivot);

    RUN_TEST(test_finiteDifferenceIncrement_isScaledByTheNominalNearZero);
    RUN_TEST(test_finiteDifferenceIncrement_isScaledByTheValueAboveTheNominal);
    RUN_TEST(test_finiteDifferenceIncrement_isTheStepThatIsTaken);

    RUN_TEST(test_timeDifferenceIncrement_isBoundedNearZero);
    RUN_TEST(test_timeDifferenceIncrement_growsWithTheSquareRootOfTheTime);
    RUN_TEST(test_timeDifferenceIncrement_isTheStepThatIsTaken);

    RUN_TEST(test_outputTimeDifferenceIncrement_isBoundedByTheTimeScaleOne);
    RUN_TEST(test_outputTimeDifferenceIncrement_growsLikeTheTimeDifferenceAboveOne);
    RUN_TEST(test_outputTimeDifferenceIncrement_isTheStepThatIsTaken);

    RUN_TEST(test_directionDifferenceIncrement_isTheIncrementOfTheOnlyEntry);
    RUN_TEST(test_directionDifferenceIncrement_isLimitedByTheFastestEntry);
    RUN_TEST(test_directionDifferenceIncrement_ignoresEntriesThatDoNotMove);
    RUN_TEST(test_directionDifferenceIncrement_isZeroIfNothingMoves);
    RUN_TEST(test_directionDifferenceIncrement_isNaNForADirectionThatIsNotFinite);
    RUN_TEST(test_directionDifferenceIncrement_takesTheNominalForAStateThatIsNaN);

    return UNITY_END();
}
