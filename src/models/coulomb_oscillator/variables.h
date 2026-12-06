#ifndef COULOMB_OSCILLATOR_VARIABLES_H
#define COULOMB_OSCILLATOR_VARIABLES_H

#include "model.h"

/* the modes (values of the discrete state mode) */
#define COULOMB_SLIP_NEGATIVE (-1)  /* sliding with v < 0: the friction force is +F_c */
#define COULOMB_STICK         0     /* at rest, held by friction: |k*x| <= F_c */
#define COULOMB_SLIP_POSITIVE 1     /* sliding with v > 0: the friction force is -F_c */

/* parameters */
typedef struct {
    double m;         /* mass */
    double k;         /* spring constant */
    double F_c;       /* Coulomb friction force */
} Params;

/* outputs */
typedef struct {
    double position;  /* position of the mass */
    double velocity;  /* velocity of the mass */
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double x;         /* position, 0 where the spring is relaxed */
    double v;         /* velocity */
} States;

/* discrete states: changed only by the initialization and the event update */
typedef struct {
    int    mode;      /* COULOMB_SLIP_NEGATIVE, COULOMB_STICK or COULOMB_SLIP_POSITIVE */
    int    switches;  /* number of mode switches so far */
    double t_switch;  /* time of the last mode switch */
    double x_switch;  /* position at the last mode switch: a turning point */
} DiscreteStates;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation */
void coulombOscillatorSystem(modelInstance* model);

/* output equation */
void coulombOscillatorOutputs(modelInstance* model);

/* initialization: the mode of the start values */
simStatus coulombOscillatorInitialize(modelInstance* model);

/* event indicators: the end of a slip phase, the end of sticking */
void coulombOscillatorEventIndicators(modelInstance* model);

/* update at a mode switch */
simStatus coulombOscillatorEventUpdate(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
