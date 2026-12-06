#include "variables.h"
#include "integrator.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(m),   .start = 1.0, .unit = "kg",  .min = SOME(0.0), .variability = VAR_FIXED,
      .description = "Mass" },
    { PARAM(k),   .start = 1.0, .unit = "N/m", .min = SOME(0.0), .variability = VAR_FIXED,
      .description = "Spring constant" },
    { PARAM(F_c), .start = 0.1, .unit = "N",   .min = SOME(0.0),
      .description = "Coulomb friction force: opposes the motion while sliding, holds the mass while |k*x| <= F_c" },
    { OUTPUT(position),          .unit = "m",   .dependsOn = "",
      .description = "Position of the mass" },
    { OUTPUT(velocity),          .unit = "m/s", .dependsOn = "",
      .description = "Velocity of the mass" },
    { STATE(x),   .start = 1.05, .unit = "m",   .nominal = 1.0,
      .description = "Position, 0 where the spring is relaxed" },
    { STATE(v),   .start = 0.0,  .unit = "m/s", .nominal = 1.0,
      .description = "Velocity" },
    /* approx: the initialization sets the mode of the start values */
    { DISCRETE_STATE(mode),     .start = COULOMB_STICK, .initial = VAR_APPROX,
      .description = "Mode: -1 sliding with v < 0, 0 sticking, 1 sliding with v > 0" },
    { DISCRETE_STATE(switches), .start = 0,
      .description = "Number of mode switches so far" },
    { DISCRETE_STATE(t_switch), .start = 0.0, .unit = "s",
      .description = "Time of the last mode switch (0 before the first)" },
    { DISCRETE_STATE(x_switch), .start = 0.0, .unit = "m",
      .description = "Position at the last mode switch, a turning point (0 before the first)" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "kg",  .kg = 1 },
    { .name = "N/m", .kg = 1, .s = -2 },
    { .name = "N",   .kg = 1, .m = 1, .s = -2 },
    { .name = "m",   .m = 1 },
    { .name = "m/s", .m = 1, .s = -1 },
    { .name = "s",   .s = 1 },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "coulomb_oscillator",
    .guid        = "{83d041cd-c017-448e-ad95-7337683a4867}",
    .description = "Mass on a spring with Coulomb friction: slips back and forth until friction holds it (state events)",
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
    .getStateDerivatives = coulombOscillatorSystem,
    .getOutputs          = coulombOscillatorOutputs,

    /* method for numerical integration: steps from the tolerance, at most 1 s */
    .integrator  = &DORMAND_PRINCE_5,
    .maxStepSize = 1.0,

    /* the mode of the start values */
    .initialize = coulombOscillatorInitialize,

    /* the mode switches: where an indicator changes its domain */
    .eventUpdate             = coulombOscillatorEventUpdate,
    .numberOfEventIndicators = 2,
    .getEventIndicators      = coulombOscillatorEventIndicators,

    /* suggested simulation settings: the mass sticks at 5*pi = 15.7 s */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 20.0, .tolerance = 1e-8, .stepSize = 0.1 },
};
