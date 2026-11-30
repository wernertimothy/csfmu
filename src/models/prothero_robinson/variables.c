#include "variables.h"
#include "integrator.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(k),     .start = 1e4, .unit = "1/s", .min = SOME(0.0), .nominal = 1e4,
      .description = "Stiffness: the rate at which x relaxes to g(t)" },
    { PARAM(c),     .start = 1.0, .unit = "1", .min = SOME(0.0),
      .description = "Weight of the cubic term (0: the classic, linear problem)" },
    { PARAM(omega), .start = 6.283185307179586, .unit = "rad/s", .nominal = 1.0,
      .description = "Angular frequency of g(t) = sin(omega*t)" },
    { OUTPUT(y),    .unit = "1", .dependsOn = "",
      .description = "Equal to state x" },
    { OUTPUT(g),    .unit = "1", .dependsOn = "",
      .description = "The smooth solution g(t) = sin(omega*t) that x relaxes to" },
    { STATE(x),     .start = 1.0, .unit = "1",
      .description = "Relaxes to g(t) within about 1/k" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "1" },
    { .name = "1/s", .s = -1 },
    { .name = "rad/s", .rad = 1, .s = -1 },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "prothero_robinson",
    .guid        = "{ac32a64a-a521-47e2-bb11-0cb070df7f04}",
    .description = "Stiff, time-dependent Prothero-Robinson problem with a cubic term: "
                   "dx/dt = -k*((x - g) + c*(x - g)^3) + dg/dt with g = sin(omega*t)",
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

    /* model equations, with the Jacobian df/dx and the time derivative
     * df/dt that the Rosenbrock method uses in every step (without them,
     * they would be computed by finite differences) */
    .getStateDerivatives = protheroRobinsonSystem,
    .getOutputs          = protheroRobinsonOutputs,
    .getJacobian         = protheroRobinsonJacobian,
    .getTimeDerivative   = protheroRobinsonTimeDerivative,

    /* method for numerical integration: stiff (k = 1e4 1/s, an explicit
     * method would need steps below 3e-4 s), so a linearly implicit method
     * with step-size control; the steps follow the tolerance and are at
     * most maxStepSize */
    .integrator  = &ROS34PW2,
    .maxStepSize = 0.1,

    /* suggested simulation settings: two periods of g */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 2.0, .tolerance = 1e-6, .stepSize = 0.01 },
};
