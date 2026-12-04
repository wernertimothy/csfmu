#include "variables.h"
#include "evaluate.h"
#include "integrator.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(k1),  .start = 0.04, .unit = "1/s", .min = SOME(0.0),
      .description = "Rate constant of A -> B (slow)" },
    { PARAM(k2),  .start = 3e7,  .unit = "1/s", .min = SOME(0.0), .nominal = 3e7,
      .description = "Rate constant of B + B -> C + B (very fast)" },
    { PARAM(k3),  .start = 1e4,  .unit = "1/s", .min = SOME(0.0), .nominal = 1e4,
      .description = "Rate constant of B + C -> A + C (fast)" },
    { OUTPUT(y1),               .unit = "1", .dependsOn = "",
      .description = "Concentration of A (equal to state x1)" },
    { OUTPUT(y2),               .unit = "1", .dependsOn = "",
      .description = "Concentration of B (equal to state x2)" },
    { OUTPUT(y3),               .unit = "1", .dependsOn = "",
      .description = "Concentration of C (equal to state x3)" },
    { STATE(x1),  .start = 1.0,  .unit = "1", .min = SOME(0.0),
      .description = "Concentration of A" },
    { STATE(x2),  .start = 0.0,  .unit = "1", .min = SOME(0.0), .nominal = 1e-5,
      .description = "Concentration of B (at most about 3.7e-5)" },
    { STATE(x3),  .start = 0.0,  .unit = "1", .min = SOME(0.0),
      .description = "Concentration of C" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "1" },
    { .name = "1/s", .s = -1 },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "robertson",
    .guid        = "{0338816e-7361-4691-beac-1d9aa4f876db}",
    .description = "Robertson's chemical reactions A -> B, B + B -> C + B, B + C -> A + C: "
                   "severely stiff, with the invariant y1 + y2 + y3 = 1",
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

    /* model equations, and the Jacobian of the state equation: the stiff
     * integrator uses it in every step, and as its column sums are exactly
     * 0, the steps keep y1 + y2 + y3 = 1 to rounding (finite differences
     * would keep it only to their accuracy). The equations do not depend
     * on time, so df/dt is 0: zeroTimeDerivative saves the integrator the
     * finite difference in time, one evaluation of the state equation per
     * step */
    .getStateDerivatives = robertsonSystem,
    .getOutputs          = robertsonOutputs,
    .getJacobian         = robertsonJacobian,
    .getTimeDerivative   = zeroTimeDerivative,

    /* method for numerical integration: the rates differ by 9 orders of
     * magnitude, so a linearly implicit method with step-size control. Its
     * steps grow from about 1e-6 s at the start to about 1e9 s late in a run
     * to t = 4e10 s; maxStepSize only caps them */
    .integrator  = &ROS34PW2,
    .maxStepSize = 1e10,

    /* suggested simulation settings */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 40.0, .tolerance = 1e-6, .stepSize = 0.1 },
};
