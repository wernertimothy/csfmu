#ifndef LORENZ_ATTRACTOR_VARIABLES_H
#define LORENZ_ATTRACTOR_VARIABLES_H

#include "model.h"

/* parameters */
typedef struct {
    double sigma;  /* Prandtl number */
    double rho;    /* Rayleigh number */
    double beta;   /* geometric factor */
} Params;

/* outputs */
typedef struct {
    double x;
    double y;
    double z;
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double x;
    double y;
    double z;
} States;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation */
void lorenzAttractor(modelInstance* model);

/* output equation */
void lorenzAttractorOutputs(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
