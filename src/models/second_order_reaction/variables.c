#include "variables.h"
#include "integrator.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(k),  .start = 1e4, .unit = "m3/(mol.s)", .min = SOME(0.0), .nominal = 1e4,
      .description = "Rate constant of the reaction (the larger, the stiffer)" },
    { OUTPUT(y),              .unit = "mol/m3", .dependsOn = "",
      .description = "Concentration of A (equal to state A)" },
    { STATE(A),  .start = 1.0, .unit = "mol/m3", .min = SOME(0.0),
      .description = "Concentration of A" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "mol/m3",     .mol = 1, .m = -3 },
    { .name = "m3/(mol.s)", .m = 3, .mol = -1, .s = -1 },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "second_order_reaction",
    .guid        = "{e042c550-c3df-4be4-83fb-caaa685272b6}",
    .description = "Fast second-order reaction dA/dt = -k*A^2, stiff at the start, "
                   "integrated with backward Euler",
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
     * Newton's method of backward Euler uses in every iteration */
    .getStateDerivatives = secondOrderReactionSystem,
    .getOutputs          = secondOrderReactionOutputs,
    .getJacobian         = secondOrderReactionJacobian,

    /* method for numerical integration: implicit, so the step is not limited
     * by the stiffness, which is k*A = 1e4 1/s at the start; an explicit
     * method would need steps below 2e-4 s there */
    .integrator  = &BACKWARD_EULER,
    .maxStepSize = 0.01,

    /* suggested simulation settings */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 1.0, .tolerance = 1e-6, .stepSize = 0.01 },
};
