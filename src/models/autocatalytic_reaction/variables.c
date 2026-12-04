#include "variables.h"
#include "integrator.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(k),   .start = 1e3, .unit = "m3/(mol.s)", .min = SOME(0.0), .nominal = 1e3,
      .description = "Rate constant of the reaction (the larger, the stiffer after the burst)" },
    { OUTPUT(y_A),             .unit = "mol/m3", .dependsOn = "",
      .description = "Concentration of A (equal to state A)" },
    { OUTPUT(y_B),             .unit = "mol/m3", .dependsOn = "",
      .description = "Concentration of B (equal to state B)" },
    { STATE(A),   .start = 1.0,  .unit = "mol/m3", .min = SOME(0.0),
      .description = "Concentration of A" },
    { STATE(B),   .start = 1e-3, .unit = "mol/m3", .min = SOME(0.0),
      .description = "Concentration of B, the seed that starts the reaction" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "mol/m3",     .mol = 1, .m = -3 },
    { .name = "m3/(mol.s)", .m = 3, .mol = -1, .s = -1 },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "autocatalytic_reaction",
    .guid        = "{1e823523-17fb-4405-ab0e-0398f10fd56d}",
    .description = "Autocatalytic reaction A + B -> 2B: a burst, then stiff, integrated with ROS34PW2 "
                   "and a Jacobian by finite differences",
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

    /* model equations. No .getJacobian: ROS34PW2 computes df/dx by finite
     * differences of the state equation. No .getTimeDerivative either, on
     * purpose, so the model covers that finite difference too: df/dt is 0,
     * and a model of your own that does not depend on time binds
     * zeroTimeDerivative (evaluate.h) and saves an evaluation per step */
    .getStateDerivatives = autocatalyticReactionSystem,
    .getOutputs          = autocatalyticReactionOutputs,

    /* method for numerical integration: linearly implicit with step-size
     * control, so the steps after the burst follow the tolerance, not the
     * stiffness; they are at most maxStepSize */
    .integrator  = &ROS34PW2,
    .maxStepSize = 1.0,

    /* suggested simulation settings: the burst at 7 ms and its end */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 0.03, .tolerance = 1e-6, .stepSize = 1e-3 },
};
