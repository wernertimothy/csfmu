#ifndef VAN_DER_POL_VARIABLES_H
#define VAN_DER_POL_VARIABLES_H

#include "model.h"

/* parameters */
typedef struct {
    double mu;   /* strength of the nonlinear damping */
} Params;

/* outputs */
typedef struct {
    double y1;   /* position (equal to state x1) */
    double y2;   /* velocity (equal to state x2) */
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double x1;   /* position */
    double x2;   /* velocity */
} States;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation */
void vanDerPolSystem(modelInstance* model);

/* output equation */
void vanDerPolOutputs(modelInstance* model);

/* Jacobian of the state equation, df/dx */
void vanDerPolJacobian(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
