#include "variables.h"
#include "integrator.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(tau),   .start = 0.5,  .unit = "s", .min = SOME(1e-6), .nominal = 1.0,
      .description = "Time constant of the lag" },
    { PARAM(t_on),  .start = 0.33, .unit = "s", .variability = VAR_FIXED,
      .description = "Time at which u_s switches to u_hi" },
    { PARAM(t_off), .start = 1.71, .unit = "s", .variability = VAR_FIXED,
      .description = "Time at which u_s switches back to u_lo (after t_on)" },
    { PARAM(u_lo),  .start = 0.0,  .unit = "1",
      .description = "Value of u_s before t_on and from t_off on" },
    { PARAM(u_hi),  .start = 1.0,  .unit = "1",
      .description = "Value of u_s from t_on until t_off" },
    /* no inputs: u_s depends on the time only */
    { OUTPUT(y),                   .unit = "1", .dependsOn = "",
      .description = "Output of the lag y = x" },
    { OUTPUT(u_s),                 .unit = "1", .dependsOn = "",
      .description = "Scheduled signal: u_hi for t_on <= t < t_off, else u_lo" },
    { STATE(x),     .start = 0.0,  .unit = "1",
      .description = "State of the lag" },
    /* approx: the initialization sets the phase of the start time */
    { DISCRETE_STATE(phase), .start = STEP_SCHEDULE_BEFORE, .initial = VAR_APPROX,
      .description = "Position in the schedule: 0 before t_on, 1 from t_on, 2 from t_off" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "1" },
    { .name = "s", .s = 1 },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "step_schedule",
    .guid        = "{554898e7-a191-4efb-ac56-9c967e9aee9a}",
    .description = "First-order lag tau*dx/dt = -x + u_s driven by a pulse u_s from t_on to t_off (time events)",
    .version     = "1.0.0",

    /* variables and units */
    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),
    .units             = UNITS,
    .numberOfUnits     = ARRAY_LEN(UNITS),

    /* system dimensions */
    .sizeOfParams         = sizeof(Params),
    .sizeOfOutputs        = sizeof(Outputs),
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    .numberOfStates       = NUMBER_OF_DOUBLES(States),

    /* model equations */
    .getStateDerivatives = stepScheduleSystem,
    .getOutputs          = stepScheduleOutputs,

    /* method for numerical integration; the integration ends at every switch,
     * so the steps of at most 0.25 never span one */
    .integrator  = &RUNGE_KUTTA_4,
    .maxStepSize = 0.25,

    /* the phase of the start time */
    .initialize = stepScheduleInitialize,

    /* the switches at t_on and t_off */
    .getNextTimeEvent = stepScheduleNextTimeEvent,
    .eventUpdate      = stepScheduleEventUpdate,

    /* suggested simulation settings: the switches fall inside communication steps */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 3.0, .tolerance = 1e-6, .stepSize = 0.1 },
};
