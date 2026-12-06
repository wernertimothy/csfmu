#ifndef DIGITAL_BALANCER_VARIABLES_H
#define DIGITAL_BALANCER_VARIABLES_H

#include "model.h"

/* parameters */
typedef struct {
    double M;        /* mass of the cart */
    double m;        /* mass of the pendulum (a point mass at its end) */
    double l;        /* length of the pendulum */
    double g;        /* gravitational acceleration */
    double b;        /* friction in the pivot of the pendulum */
    double K_x;      /* gain of the cart position */
    double K_v;      /* gain of the cart velocity */
    double K_psi;    /* gain of the lean of the pendulum */
    double K_w;      /* gain of the angular velocity of the pendulum */
    double F_max;    /* largest force of the motor */
    double psi_max;  /* lean beyond which the safety switch turns the motor off */
    int    divider;  /* the controller runs at every divider-th sample hit */
} Params;

/* inputs */
typedef struct {
    double F_push;   /* force from outside, e.g. a push */
} Inputs;

/* outputs */
typedef struct {
    double x;        /* cart position */
    double psi;      /* lean of the pendulum from upright */
    double F;        /* force of the motor */
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double x;        /* cart position */
    double v;        /* cart velocity */
    double psi;      /* lean of the pendulum from upright, positive to the right */
    double omega;    /* angular velocity of the pendulum */
} States;

/* discrete states: changed only by the discrete update at the sample hits */
typedef struct {
    double F_c;      /* force of the motor, held until the controller runs again */
    int    n;        /* number of sample hits so far */
    bool   armed;    /* false once the safety switch has turned the motor off */
} DiscreteStates;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation */
void digitalBalancerSystem(modelInstance* model);

/* output equation */
void digitalBalancerOutputs(modelInstance* model);

/* initialization: refuses parameters the equations cannot run with */
simStatus digitalBalancerInitialize(modelInstance* model);

/* discrete update at the sample hits: the digital controller */
simStatus digitalBalancerUpdate(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
