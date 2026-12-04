#include "variables.h"
#include "evaluate.h"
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
                   "stiff for a large mu, with its analytic Jacobian",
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

    /* model equations, and the Jacobian of the state equation, which the
     * stiff integrator uses in every step (without it, it would be computed
     * by finite differences). The equations do not depend on time, so df/dt
     * is 0: zeroTimeDerivative saves the integrator the finite difference
     * in time, one evaluation of the state equation per step */
    .getStateDerivatives = vanDerPolSystem,
    .getOutputs          = vanDerPolOutputs,
    .getJacobian         = vanDerPolJacobian,
    .getTimeDerivative   = zeroTimeDerivative,

    /* method for numerical integration: the oscillator is stiff for a large
     * mu (for mu = 1000 an explicit method would need steps below about
     * 1e-3 on the slow branches), so a linearly implicit method with
     * step-size control; its steps follow the tolerance and are at most
     * maxStepSize. It uses the Jacobian and df/dt above */
    .integrator  = &ROS34PW2,
    .maxStepSize = 1.0,

    /* suggested simulation settings: about three periods for mu = 1 */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 20.0, .tolerance = 1e-6, .stepSize = 0.01 },
};
