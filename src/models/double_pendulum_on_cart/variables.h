#ifndef DOUBLE_PENDULUM_ON_CART_VARIABLES_H
#define DOUBLE_PENDULUM_ON_CART_VARIABLES_H

#include "model.h"

/*
 * A cart on a horizontal track carries a double pendulum: two point masses
 * m1 and m2 on massless rods l1 and l2, the first hinged on the cart, the
 * second on the first mass. Both angles are measured from the downward
 * vertical (0 = hanging down, positive = counterclockwise).
 *
 *        F -> [  cart  ]
 *                 o
 *                  \  l1, theta1
 *                   o m1
 *                   |  l2, theta2
 *                   o m2
 *
 * The pivots may be damped: a viscous friction torque against the rotation of
 * the first rod relative to the cart (b1) and of the second rod relative to
 * the first (b2). Without damping (the default) the system is conservative.
 */

/* parameters */
typedef struct {
    double M;   /* cart mass */
    double m1;  /* mass at the end of the first rod */
    double m2;  /* mass at the end of the second rod */
    double l1;  /* length of the first rod */
    double l2;  /* length of the second rod */
    double g;   /* gravity */
    double b1;  /* viscous damping in the pivot on the cart */
    double b2;  /* viscous damping in the pivot between the rods */
} Params;

/* inputs */
typedef struct {
    double F;  /* horizontal force on the cart */
} Inputs;

/* outputs */
typedef struct {
    double cart_position;  /* position of the cart */
    double angle1;         /* angle of the first rod */
    double angle2;         /* angle of the second rod */
} Outputs;

/*
 * continuous states (doubles only): the positions q = (x, theta1, theta2)
 * first, then their velocities, so that the mass matrix of the first-order
 * system is blockdiag(I, M(q))
 */
typedef struct {
    double x;       /* cart position */
    double theta1;  /* angle of the first rod from the downward vertical */
    double theta2;  /* angle of the second rod from the downward vertical */
    double v;       /* cart velocity */
    double omega1;  /* angular velocity of the first rod */
    double omega2;  /* angular velocity of the second rod */
} States;

/* right-hand side of M(q)*dx/dt = f */
void doublePendulumOnCartSystem(modelInstance* model);

/* mass matrix M(q) */
void doublePendulumOnCartMassMatrix(modelInstance* model);

/* output equation */
void doublePendulumOnCartOutputs(modelInstance* model);

#endif
