#include "variables.h"
#include "integrator.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(mu),  .start = 0.012277471, .unit = "1", .min = SOME(0.0), .max = SOME(1.0), .nominal = 0.01,
      .variability = VAR_FIXED,
      .description = "Mass of the moon, relative to the masses of earth and moon together" },
    { OUTPUT(px),               .unit = "1", .dependsOn = "",
      .description = "Position of the satellite, x (equal to state x)" },
    { OUTPUT(py),               .unit = "1", .dependsOn = "",
      .description = "Position of the satellite, y (equal to state y)" },
    { STATE(x),   .start = 0.994, .unit = "1",
      .description = "Position, x" },
    { STATE(y),   .start = 0.0, .unit = "1",
      .description = "Position, y" },
    { STATE(vx),  .start = 0.0, .unit = "1",
      .description = "Velocity, x" },
    { STATE(vy),  .start = -2.00158510637908252240537862224, .unit = "1",
      .description = "Velocity, y" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "1" },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "arenstorf_orbit",
    .guid        = "{2a5e72df-dbc8-4e22-b267-e68bd4fb6010}",
    .description = "Arenstorf orbit: a satellite in the restricted three-body problem of earth and moon, "
                   "integrated with step-size control",
    .version     = "1.0.0",

    /* variables and units */
    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),
    .units             = UNITS,
    .numberOfUnits     = ARRAY_LEN(UNITS),

    /* system dimensions (no inputs) */
    .sizeOfParams   = sizeof(Params),
    .sizeOfOutputs  = sizeof(Outputs),
    .numberOfStates = NUMBER_OF_DOUBLES(States),

    /* model equations */
    .getStateDerivatives = arenstorfOrbitSystem,
    .getOutputs          = arenstorfOrbitOutputs,

    /* method for numerical integration: the step size follows the tolerance.
     * The orbit is fast close to the moon and slow far out, so the steps differ
     * by orders of magnitude; maxStepSize only caps them and is never reached */
    .integrator  = &DORMAND_PRINCE_5,
    .maxStepSize = 1.0,

    /* suggested simulation settings: one period, in 100 communication steps */
    .defaultExperiment = { .startTime = 0.0, .stopTime = ARENSTORF_PERIOD, .tolerance = 1e-6,
                           .stepSize = ARENSTORF_PERIOD / 100.0 },
};
