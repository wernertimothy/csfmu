#include "variables.h"
#include "integrator.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(g),     .start = 9.81, .unit = "m/s2", .min = SOME(0.0),
      .description = "Gravitational acceleration" },
    { PARAM(e),     .start = 0.7,  .unit = "1",    .min = SOME(0.0), .max = SOME(1.0),
      .description = "Coefficient of restitution: the ball leaves the floor with e times its speed of impact" },
    { PARAM(v_min), .start = 1e-3, .unit = "m/s",  .min = SOME(0.0),
      .description = "Speed below which the ball comes to rest instead of bouncing" },
    { OUTPUT(height),               .unit = "m",   .dependsOn = "",
      .description = "Height of the ball above the floor" },
    { OUTPUT(velocity),             .unit = "m/s", .dependsOn = "",
      .description = "Velocity of the ball, positive upwards" },
    { STATE(h),     .start = 1.0,  .unit = "m",    .nominal = 1.0,
      .description = "Height above the floor (its start value: the height the ball is dropped from)" },
    { STATE(v),     .start = 0.0,  .unit = "m/s",  .nominal = 1.0,
      .description = "Velocity, positive upwards" },
    { DISCRETE_STATE(bounces),  .start = 0,
      .description = "Number of impacts so far" },
    { DISCRETE_STATE(resting),  .start = 0,
      .description = "true once the ball has come to rest on the floor" },
    { DISCRETE_STATE(t_impact), .start = 0.0, .unit = "s",
      .description = "Time of the last impact (0 before the first)" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "1" },
    { .name = "m",    .m = 1 },
    { .name = "s",    .s = 1 },
    { .name = "m/s",  .m = 1, .s = -1 },
    { .name = "m/s2", .m = 1, .s = -2 },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "bouncing_ball",
    .guid        = "{9ca5ec3e-e5f7-447c-b256-ba193b2f1624}",
    .description = "Ball that bounces on a floor until it comes to rest (state events)",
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
    .getStateDerivatives = bouncingBallSystem,
    .getOutputs          = bouncingBallOutputs,

    /* method for numerical integration: exact on the parabolas between the
     * impacts, so the error of the impact times is the one of their location */
    .integrator  = &RUNGE_KUTTA_4,
    .maxStepSize = 0.01,

    /* the impacts: where z = -h changes its domain */
    .eventUpdate             = bouncingBallEventUpdate,
    .numberOfEventIndicators = 1,
    .getEventIndicators      = bouncingBallEventIndicators,

    /* suggested simulation settings: the last bounces fall within one
     * communication step */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 3.0, .tolerance = 1e-6, .stepSize = 0.01 },
};
