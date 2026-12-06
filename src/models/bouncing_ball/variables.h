#ifndef BOUNCING_BALL_VARIABLES_H
#define BOUNCING_BALL_VARIABLES_H

#include "model.h"

/* parameters */
typedef struct {
    double g;         /* gravitational acceleration */
    double e;         /* coefficient of restitution */
    double v_min;     /* speed below which the ball comes to rest */
} Params;

/* outputs */
typedef struct {
    double height;    /* height of the ball above the floor */
    double velocity;  /* velocity of the ball, positive upwards */
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double h;         /* height above the floor */
    double v;         /* velocity, positive upwards */
} States;

/* discrete states: changed only by the event update at the impacts */
typedef struct {
    int    bounces;   /* number of impacts so far */
    bool   resting;   /* the ball has come to rest on the floor */
    double t_impact;  /* time of the last impact */
} DiscreteStates;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation */
void bouncingBallSystem(modelInstance* model);

/* output equation */
void bouncingBallOutputs(modelInstance* model);

/* event indicator: the floor */
void bouncingBallEventIndicators(modelInstance* model);

/* update at an impact */
simStatus bouncingBallEventUpdate(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
