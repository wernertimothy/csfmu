#ifndef ROBERTSON_VARIABLES_H
#define ROBERTSON_VARIABLES_H

#include "model.h"

/* parameters */
typedef struct {
    double k1;   /* rate constant of A -> B */
    double k2;   /* rate constant of B + B -> C + B */
    double k3;   /* rate constant of B + C -> A + C */
} Params;

/* outputs */
typedef struct {
    double y1;   /* concentration of A (equal to state x1) */
    double y2;   /* concentration of B (equal to state x2) */
    double y3;   /* concentration of C (equal to state x3) */
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double x1;   /* concentration of A */
    double x2;   /* concentration of B */
    double x3;   /* concentration of C */
} States;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation */
void robertsonSystem(modelInstance* model);

/* output equation */
void robertsonOutputs(modelInstance* model);

/* Jacobian of the state equation, df/dx */
void robertsonJacobian(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
