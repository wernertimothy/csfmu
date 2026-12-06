#ifndef STEP_SCHEDULE_VARIABLES_H
#define STEP_SCHEDULE_VARIABLES_H

#include "model.h"

/* the phases of the schedule (values of the discrete state phase) */
#define STEP_SCHEDULE_BEFORE 0  /* t < t_on: u_s = u_lo */
#define STEP_SCHEDULE_ON     1  /* t_on <= t < t_off: u_s = u_hi */
#define STEP_SCHEDULE_AFTER  2  /* t_off <= t: u_s = u_lo */

/* parameters */
typedef struct {
    double tau;    /* time constant of the lag */
    double t_on;   /* time at which u_s switches to u_hi */
    double t_off;  /* time at which u_s switches back to u_lo */
    double u_lo;   /* value of u_s outside [t_on, t_off) */
    double u_hi;   /* value of u_s in [t_on, t_off) */
} Params;

/* outputs */
typedef struct {
    double y;      /* output of the lag */
    double u_s;    /* scheduled signal */
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double x;      /* state of the lag */
} States;

/* discrete states: changed only by the event update at the time events */
typedef struct {
    int phase;     /* position in the schedule: STEP_SCHEDULE_BEFORE, _ON or _AFTER */
} DiscreteStates;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation */
void stepScheduleSystem(modelInstance* model);

/* output equation */
void stepScheduleOutputs(modelInstance* model);

/* initialization: the phase of the start time */
simStatus stepScheduleInitialize(modelInstance* model);

/* time of the next switch of the schedule */
double stepScheduleNextTimeEvent(modelInstance* model);

/* update at a switch: the next phase */
simStatus stepScheduleEventUpdate(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
