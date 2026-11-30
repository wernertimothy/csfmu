#ifndef PROTHERO_ROBINSON_VARIABLES_H
#define PROTHERO_ROBINSON_VARIABLES_H

#include "model.h"

/* parameters */
typedef struct {
    double k;      /* stiffness: rate at which x relaxes to g(t) */
    double c;      /* weight of the cubic term */
    double omega;  /* angular frequency of g(t) */
} Params;

/* outputs */
typedef struct {
    double y;      /* equal to state x */
    double g;      /* the smooth solution g(t) = sin(omega*t) */
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double x;
} States;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation */
void protheroRobinsonSystem(modelInstance* model);

/* output equation */
void protheroRobinsonOutputs(modelInstance* model);

/* Jacobian of the state equation, df/dx */
void protheroRobinsonJacobian(modelInstance* model);

/* time derivative of the state equation, df/dt */
void protheroRobinsonTimeDerivative(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
