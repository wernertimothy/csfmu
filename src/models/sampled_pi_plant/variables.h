#ifndef SAMPLED_PI_PLANT_VARIABLES_H
#define SAMPLED_PI_PLANT_VARIABLES_H

#include "model.h"

/* parameters */
typedef struct {
    double tau;  /* time constant of the plant */
    double k;    /* gain of the plant */
    double Kp;   /* proportional gain of the controller */
    double Ki;   /* integral gain of the controller */
} Params;

/* inputs */
typedef struct {
    double r;    /* reference (setpoint) */
} Inputs;

/* outputs */
typedef struct {
    double y;    /* plant output */
    double u;    /* control signal, held between the samples */
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double x;    /* state of the plant */
} States;

/* discrete states: changed only by the discrete update at the sample hits */
typedef struct {
    double I;    /* sum of the sampled control errors times the sample time */
    double u_c;  /* control signal of the last sample, held until the next one */
    int    n;    /* number of samples taken */
} DiscreteStates;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation */
void sampledPiPlantSystem(modelInstance* model);

/* output equation */
void sampledPiPlantOutputs(modelInstance* model);

/* discrete update at the sample hits */
simStatus sampledPiPlantUpdate(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
