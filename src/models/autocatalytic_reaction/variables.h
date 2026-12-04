#ifndef AUTOCATALYTIC_REACTION_VARIABLES_H
#define AUTOCATALYTIC_REACTION_VARIABLES_H

#include "model.h"

/* parameters */
typedef struct {
    double k;    /* rate constant */
} Params;

/* outputs */
typedef struct {
    double y_A;  /* concentration of A (equal to state A) */
    double y_B;  /* concentration of B (equal to state B) */
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double A;    /* concentration of A */
    double B;    /* concentration of B */
} States;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation */
void autocatalyticReactionSystem(modelInstance* model);

/* output equation */
void autocatalyticReactionOutputs(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
