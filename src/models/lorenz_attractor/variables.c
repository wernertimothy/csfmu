#include "variables.h"
#include "integrator.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(sigma), .start = 10.0,      .min = SOME(0.0), .description = "Prandtl number" },
    { PARAM(rho),   .start = 28.0,      .min = SOME(0.0), .description = "Rayleigh number" },
    { PARAM(beta),  .start = 8.0 / 3.0, .min = SOME(0.0), .description = "Geometric factor" },
    { OUTPUT(x), .dependsOn = "" },
    { OUTPUT(y), .dependsOn = "" },
    { OUTPUT(z), .dependsOn = "" },
    { STATE_AS(x, "state_x"), .start = 1.0 },
    { STATE_AS(y, "state_y"), .start = 1.0 },
    { STATE_AS(z, "state_z"), .start = 1.0 },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "lorenz_attractor",
    .guid        = "{8f2b38bf-0364-4276-913c-e8454dabf021}",
    .description = "Lorenz attractor",
    .version     = "1.0.0",

    /* variables */
    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),

    /* system dimensions */
    .sizeOfParams   = sizeof(Params),
    .sizeOfOutputs  = sizeof(Outputs),
    .numberOfStates = NUMBER_OF_DOUBLES(States),

    /* model equations */
    .getStateDerivatives = lorenzAttractor,
    .getOutputs          = lorenzAttractorOutputs,

    /* method for numerical integration */
    .integrator  = &DORMAND_PRINCE_5,
    .maxStepSize = 0.1,

    /* suggested simulation settings */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 30.0, .tolerance = 1e-6, .stepSize = 0.01 },
};
