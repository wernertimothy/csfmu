#include <math.h>
#include "variables.h"

/**
 * Double pendulum on a cart, written with a mass matrix.
 *
 * Lagrange's equations of the cart and the two point masses give the
 * equations of motion in the form
 *
 *     M(q) * q'' = f(q, q', F),    q = (x, theta1, theta2)
 *
 * with the symmetric, positive definite mass matrix
 *
 *         [ M+m1+m2            (m1+m2)*l1*c1        m2*l2*c2     ]
 *  M(q) = [ (m1+m2)*l1*c1      (m1+m2)*l1^2         m2*l1*l2*c12 ]
 *         [ m2*l2*c2           m2*l1*l2*c12         m2*l2^2      ]
 *
 * and the right-hand side (centrifugal forces, gravity, the friction in the
 * pivots and the force F)
 *
 *         [ F + (m1+m2)*l1*s1*omega1^2 + m2*l2*s2*omega2^2                               ]
 *  f    = [ -m2*l1*l2*s12*omega2^2 - (m1+m2)*g*l1*s1 - b1*omega1 + b2*(omega2 - omega1) ]
 *         [ m2*l1*l2*s12*omega1^2 - m2*g*l2*s2 - b2*(omega2 - omega1)                    ]
 *
 * where c_i = cos(theta_i), s_i = sin(theta_i), c12 = cos(theta1 - theta2)
 * and s12 = sin(theta1 - theta2).
 *
 * The friction torques of the pivots follow from Rayleigh's dissipation
 * function D = b1*omega1^2/2 + b2*(omega2 - omega1)^2/2, as the generalized
 * forces -dD/domega. Like every force, they enter the right-hand side only:
 * the mass matrix stays as it is. They act between the bodies, so the
 * horizontal momentum is not changed by them, while the energy falls by the
 * power 2*D.
 *
 * The model never inverts M(q). It writes the first-order system
 *
 *     blockdiag(I, M(q)) * d/dt (q, q') = (q', f)
 *
 * as it stands: the state equation computes the right-hand side, the mass
 * matrix function the matrix, and the FMU solves for the derivatives.
 */

/**
 * State equation, right-hand side: M(q) * dx/dt = f(x, F)
 *
 * The first three rows say that the positions change with their velocities
 * (the unit rows of the mass matrix), the last three are the right-hand side
 * of the equations of motion above.
 */
void doublePendulumOnCartSystem(modelInstance* model)
{
    const Params* p  = model->params;
    const Inputs* in = model->inputs;
    const States* x  = (const States*)model->states;
    States*       f  = (States*)model->stateDerivatives;

    double s1 = sin(x->theta1);
    double s2 = sin(x->theta2);
    double s12 = sin(x->theta1 - x->theta2);
    double m12 = p->m1 + p->m2;

    f->x      = x->v;
    f->theta1 = x->omega1;
    f->theta2 = x->omega2;
    f->v      = in->F + m12 * p->l1 * s1 * x->omega1 * x->omega1 + p->m2 * p->l2 * s2 * x->omega2 * x->omega2;
    f->omega1 = -p->m2 * p->l1 * p->l2 * s12 * x->omega2 * x->omega2 - m12 * p->g * p->l1 * s1
              - p->b1 * x->omega1 + p->b2 * (x->omega2 - x->omega1);
    f->omega2 = p->m2 * p->l1 * p->l2 * s12 * x->omega1 * x->omega1 - p->m2 * p->g * p->l2 * s2
              - p->b2 * (x->omega2 - x->omega1);
}

/**
 * Mass matrix: blockdiag(I, M(q)), row by row (6 x 6)
 */
void doublePendulumOnCartMassMatrix(modelInstance* model)
{
    enum { N = 6 };  /* number of states */
    const Params* p = model->params;
    const States* x = (const States*)model->states;
    double*       M = model->massMatrix;

    double c1 = cos(x->theta1);
    double c2 = cos(x->theta2);
    double c12 = cos(x->theta1 - x->theta2);
    double m12 = p->m1 + p->m2;

    for (int k = 0; k < N * N; k++) {
        M[k] = 0.0;
    }

    /* positions: dq/dt = q' */
    M[0 * N + 0] = 1.0;
    M[1 * N + 1] = 1.0;
    M[2 * N + 2] = 1.0;

    /* velocities: M(q) * q'' = f */
    M[3 * N + 3] = p->M + m12;
    M[3 * N + 4] = m12 * p->l1 * c1;
    M[3 * N + 5] = p->m2 * p->l2 * c2;
    M[4 * N + 3] = M[3 * N + 4];
    M[4 * N + 4] = m12 * p->l1 * p->l1;
    M[4 * N + 5] = p->m2 * p->l1 * p->l2 * c12;
    M[5 * N + 3] = M[3 * N + 5];
    M[5 * N + 4] = M[4 * N + 5];
    M[5 * N + 5] = p->m2 * p->l2 * p->l2;
}

/**
 * Output equation: the cart position and both angles
 */
void doublePendulumOnCartOutputs(modelInstance* model)
{
    const States* x = (const States*)model->states;
    Outputs*      y = model->outputs;

    y->cart_position = x->x;
    y->angle1        = x->theta1;
    y->angle2        = x->theta2;
}
