#include "variables.h"
#include "integrator.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(mu),  .start = 1.0, .unit = "1", .min = SOME(0.0), .nominal = 1.0, .variability = VAR_FIXED,
      .description = "Strength of the nonlinear damping (the larger, the stiffer)" },
    { OUTPUT(y1),               .unit = "1", .dependsOn = "",
      .description = "Position (equal to state x1)" },
    { OUTPUT(y2),               .unit = "1", .dependsOn = "",
      .description = "Velocity (equal to state x2)" },
    { STATE(x1),  .start = 2.0, .unit = "1",
      .description = "Position" },
    { STATE(x2),  .start = 0.0, .unit = "1",
      .description = "Velocity" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "1" },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "van_der_pol",
    .guid        = "{695f0961-bf9c-4420-91b2-97f856cccb67}",
    .description = "Van der Pol oscillator dx1/dt = x2, dx2/dt = mu*(1 - x1^2)*x2 - x1, "
                   "with its analytic Jacobian",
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

    /* model equations, and the Jacobian of the state equation, which
     * replaces the finite differences that would compute it otherwise */
    .getStateDerivatives = vanDerPolSystem,
    .getOutputs          = vanDerPolOutputs,
    .getJacobian         = vanDerPolJacobian,

    /* method for numerical integration: for mu = 1 the oscillator is not
     * stiff, and with this step the period of its limit cycle is accurate to
     * about 2e-5 */
    .integrator  = &RUNGE_KUTTA_4,
    .maxStepSize = 0.01,

    /* suggested simulation settings: about three periods for mu = 1 */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 20.0, .tolerance = 1e-6, .stepSize = 0.01 },
};
