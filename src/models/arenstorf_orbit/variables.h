#ifndef ARENSTORF_ORBIT_VARIABLES_H
#define ARENSTORF_ORBIT_VARIABLES_H

#include "model.h"

/* Period of the orbit for the start values of variables.c (Hairer, Norsett,
   Wanner, Solving ODEs I): after it the satellite is back at its start */
#define ARENSTORF_PERIOD 17.0652165601579625588917206249

/* parameters */
typedef struct {
    double mu;   /* mass of the moon, relative to the masses of earth and moon together */
} Params;

/* outputs */
typedef struct {
    double px;   /* position of the satellite, x (equal to state x) */
    double py;   /* position of the satellite, y (equal to state y) */
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double x;    /* position, x */
    double y;    /* position, y */
    double vx;   /* velocity, x */
    double vy;   /* velocity, y */
} States;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation */
void arenstorfOrbitSystem(modelInstance* model);

/* output equation */
void arenstorfOrbitOutputs(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
