#ifndef SECOND_ORDER_REACTION_VARIABLES_H
#define SECOND_ORDER_REACTION_VARIABLES_H

#include "model.h"

/* parameters */
typedef struct {
    double k;    /* rate constant */
} Params;

/* outputs */
typedef struct {
    double y;    /* concentration of A (equal to state A) */
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double A;    /* concentration of A */
} States;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation */
void secondOrderReactionSystem(modelInstance* model);

/* output equation */
void secondOrderReactionOutputs(modelInstance* model);

/* Jacobian of the state equation, df/dx */
void secondOrderReactionJacobian(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
