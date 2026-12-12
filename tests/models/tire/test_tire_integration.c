/**
 * C tests of the tire model (src/models/tire/), through simulateTo(), the
 * path of fmi2DoStep, on copies of its definition:
 *
 * - The model's Jacobian equals finite differences of its state equation,
 *   at free rolling, braking, combined slip, a slip of almost 0 (the Taylor
 *   series of G'(s)/s), low speed (the low-speed damping) and a locked wheel.
 * - A step of LINEARLY_IMPLICIT_EULER costs one evaluation of the state
 *   equation: the Jacobian is the model's, the time derivative 0.
 * - Short relaxation lengths make the model stiff: with sigma = 1 mm the
 *   tire relaxes at |v_x|/sigma = 25000 1/s, and RUNGE_KUTTA_4 at the 1 ms
 *   step of the model fails, while LINEARLY_IMPLICIT_EULER reaches the
 *   steady state. With the default sigma both reach it.
 *
 * The integrator is fixed per FMU at build time (ROADMAP D4), so the methods
 * are compared here, where the definition can be copied. Every copy sets its
 * integrator and step itself (copyWith()), so the test checks the model's
 * equations and these methods whatever integrator the model is built with.
 */

#include <math.h>
#include <stdio.h>
#include <string.h>
#include "unity.h"
#include "model.h"
#include "integrator.h"
#include "evaluate.h"
#include "simulation.h"
#include "tire/variables.h"

#define STEP 1e-3  /* the model's maxStepSize: one integration step per call */

static modelInstance* model;
static modelInstance* reference;
static long evaluations;

static void countingSystem(modelInstance* m)
{
    evaluations++;
    tireSystem(m);
}

void setUp(void)
{
    model = NULL;
    reference = NULL;
    evaluations = 0;
}

void tearDown(void)
{
    freeModel(model);
    freeModel(reference);
}

/* A copy of the definition with the given integrator and a step of STEP */
static modelDefinition copyWith(const integratorDef* integrator)
{
    modelDefinition copy = MODEL_DEFINITION;
    copy.integrator = integrator;
    copy.maxStepSize = STEP;
    return copy;
}

/* An instance of a copy of the definition (static: the instance keeps a
   pointer to it), initialized with the start values */
static modelInstance* instantiate(modelDefinition* copy, double sigma)
{
    modelInstance* m = newModel(copy);
    TEST_ASSERT_NOT_NULL(m);
    if (sigma > 0.0) {
        Params* p = m->params;
        p->sigma_x = sigma;
        p->sigma_y = sigma;
    }
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, initializeModel(m), m->message);
    return m;
}

/***************************************************
 * The Jacobian
 ***************************************************/

/* Sets a point: hub velocities, the states (u_x and u_y as slips) */
static void setPoint(modelInstance* m, double v_x, double v_y, double omega, double kappa, double alpha)
{
    Inputs* in = m->inputs;
    const Params* p = m->params;
    States* x = (States*)m->states;
    in->v_x = v_x;
    in->v_y = v_y;
    x->omega = omega;
    x->u_x = kappa * p->sigma_x;
    x->u_y = alpha * p->sigma_y;
}

void test_jacobian_equalsFiniteDifferencesOfTheStateEquation(void)
{
    /* LINEARLY_IMPLICIT_EULER for the work memory of the Jacobian */
    static modelDefinition withJacobian;
    static modelDefinition withoutJacobian;
    withJacobian = copyWith(&LINEARLY_IMPLICIT_EULER);
    withoutJacobian = copyWith(&LINEARLY_IMPLICIT_EULER);
    withoutJacobian.getJacobian = NULL;
    model = instantiate(&withJacobian, 0.0);
    reference = instantiate(&withoutJacobian, 0.0);

    static const struct {
        const char* name;
        double v_x, v_y, omega, kappa, alpha;
    } POINTS[] = {
        { "free rolling",               25.0,  0.0,  83.3, 0.0,    0.0 },
        { "braking near the peak",      25.0,  0.0,  77.0, -0.07,  0.0 },
        { "combined slip",              25.0, -2.2,  77.0, -0.05,  0.08 },
        { "slip of almost 0 (series)",  25.0,  0.0,  83.3, 2e-5,   -1e-5 },
        { "low speed (damping)",         0.5,  0.1,   1.0, 0.02,   -0.01 },
        { "locked wheel",               10.0,  0.0,   0.0, -1.0,   0.0 },
    };
    double worst = 0.0;  /* the largest deviation relative to its row's scale */
    for (size_t k = 0; k < ARRAY_LEN(POINTS); k++) {
        setPoint(model, POINTS[k].v_x, POINTS[k].v_y, POINTS[k].omega, POINTS[k].kappa, POINTS[k].alpha);
        setPoint(reference, POINTS[k].v_x, POINTS[k].v_y, POINTS[k].omega, POINTS[k].kappa, POINTS[k].alpha);
        TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateJacobian(model));
        TEST_ASSERT_EQUAL_INT(SIM_OK, evaluateJacobian(reference));

        /* forward differences are accurate to about 1e-7 of a row's scale */
        for (size_t i = 0; i < 3; i++) {
            double scale = 0.0;
            for (size_t j = 0; j < 3; j++) {
                scale = fmax(scale, fabs(model->jacobian[i * 3 + j]));
            }
            for (size_t j = 0; j < 3; j++) {
                worst = fmax(worst, fabs(model->jacobian[i * 3 + j] - reference->jacobian[i * 3 + j]) / scale);
                char message[160];
                snprintf(message, sizeof(message), "%s: J[%zu][%zu] = %.10g, finite differences %.10g",
                         POINTS[k].name, i, j, model->jacobian[i * 3 + j], reference->jacobian[i * 3 + j]);
                TEST_ASSERT_DOUBLE_WITHIN_MESSAGE(1e-5 * scale, reference->jacobian[i * 3 + j],
                                                  model->jacobian[i * 3 + j], message);
            }
        }
    }
    char summary[96];
    snprintf(summary, sizeof(summary), "largest deviation from finite differences: %.2g of the row's scale", worst);
    TEST_MESSAGE(summary);
}

/***************************************************
 * The cost of a step
 ***************************************************/

void test_aStep_costsOneEvaluationOfTheStateEquation(void)
{
    /* The braking rig of the default experiment, one step per call */
    static modelDefinition counting;
    counting = copyWith(&LINEARLY_IMPLICIT_EULER);
    counting.getStateDerivatives = countingSystem;
    model = instantiate(&counting, 0.0);

    long other = 0;
    for (int k = 0; k < 1000; k++) {
        evaluations = 0;
        TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, simulateTo(model, (double)(k + 1) * STEP), model->message);
        other += (evaluations != 1);
    }
    TEST_ASSERT_EQUAL_INT(0, other);
}

/***************************************************
 * Stiffness
 ***************************************************/

/* Simulates the braking rig for 1 s in calls of STEP with the integrator;
   returns the status of the first call that does not succeed (or SIM_OK)
   and the time it was called for */
static simStatus brakingRig(modelInstance* m, double* failedAt)
{
    for (int k = 0; k < 1000; k++) {
        double t = (double)(k + 1) * STEP;
        simStatus status = simulateTo(m, t);
        if (status != SIM_OK) {
            *failedAt = t;
            return status;
        }
    }
    return SIM_OK;
}

static double steadyBrakingForce(const modelInstance* m)
{
    const Params* p = m->params;
    const Inputs* in = m->inputs;
    return -in->T_brake / p->r;
}

void test_shortRelaxationLengths_needTheImplicitMethod(void)
{
    static modelDefinition explicitMethod;
    explicitMethod = copyWith(&RUNGE_KUTTA_4);
    double failedAt = 0.0;

    /* sigma = 1 mm: RUNGE_KUTTA_4 fails, LINEARLY_IMPLICIT_EULER brakes */
    model = instantiate(&explicitMethod, 1e-3);
    TEST_ASSERT_EQUAL_INT(SIM_DISCARD, brakingRig(model, &failedAt));
    char message[MODEL_MESSAGE_SIZE + 64];
    snprintf(message, sizeof(message), "RUNGE_KUTTA_4 with sigma = 1 mm fails at t = %.3f s: %s", failedAt,
             model->message);
    TEST_MESSAGE(message);

    static modelDefinition implicitMethod;
    implicitMethod = copyWith(&LINEARLY_IMPLICIT_EULER);
    reference = instantiate(&implicitMethod, 1e-3);
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, brakingRig(reference, &failedAt), reference->message);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9 * 3333.0, steadyBrakingForce(reference), ((const Outputs*)reference->outputs)->F_x);

    /* the default sigma (0.3 m, 0.5 m) is not stiff: both brake */
    freeModel(model);
    model = instantiate(&explicitMethod, 0.0);
    TEST_ASSERT_EQUAL_INT_MESSAGE(SIM_OK, brakingRig(model, &failedAt), model->message);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9 * 3333.0, steadyBrakingForce(model), ((const Outputs*)model->outputs)->F_x);
}

// ============ Test Runner ============

int main(void)
{
    UNITY_BEGIN();

    RUN_TEST(test_jacobian_equalsFiniteDifferencesOfTheStateEquation);
    RUN_TEST(test_aStep_costsOneEvaluationOfTheStateEquation);
    RUN_TEST(test_shortRelaxationLengths_needTheImplicitMethod);

    return UNITY_END();
}
