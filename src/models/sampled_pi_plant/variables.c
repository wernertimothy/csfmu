#include "variables.h"
#include "integrator.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(tau),  .start = 1.0, .unit = "s", .min = SOME(1e-6), .nominal = 1.0,
      .description = "Time constant of the plant" },
    { PARAM(k),    .start = 1.0, .unit = "1", .nominal = 1.0,
      .description = "Gain of the plant" },
    { PARAM(Kp),   .start = 1.0, .unit = "1", .nominal = 1.0,
      .description = "Proportional gain of the controller" },
    { PARAM(Ki),   .start = 0.5, .unit = "1/s", .nominal = 1.0,
      .description = "Integral gain of the controller" },
    { INPUT(r),    .start = 1.0, .unit = "1",
      .description = "Reference (setpoint), sampled by the controller" },
    /* no direct feedthrough: y is a state, u a discrete state */
    { OUTPUT(y),                 .unit = "1", .dependsOn = "",
      .description = "Plant output y = x" },
    { OUTPUT(u),                 .unit = "1", .dependsOn = "",
      .description = "Control signal u = u_c, held between the samples" },
    { STATE(x),    .start = 0.0, .unit = "1",
      .description = "State of the plant" },
    { DISCRETE_STATE(I),   .start = 0.0, .unit = "s",
      .description = "Sum of the sampled control errors times the sample time" },
    { DISCRETE_STATE(u_c), .start = 0.0, .unit = "1",
      .description = "Control signal of the last sample" },
    { DISCRETE_STATE(n),   .start = 0,
      .description = "Number of samples taken" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "1" },
    { .name = "1/s", .s = -1 },
    { .name = "s", .s = 1 },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "sampled_pi_plant",
    .guid        = "{6503cc78-f64b-4551-86f5-ab0124233e91}",
    .description = "First-order plant tau*dx/dt = -x + k*u_c under a PI controller sampled every 0.1 s",
    .version     = "1.0.0",

    /* variables and units */
    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),
    .units             = UNITS,
    .numberOfUnits     = ARRAY_LEN(UNITS),

    /* system dimensions */
    .sizeOfParams         = sizeof(Params),
    .sizeOfInputs         = sizeof(Inputs),
    .sizeOfOutputs        = sizeof(Outputs),
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    .numberOfStates       = NUMBER_OF_DOUBLES(States),

    /* model equations */
    .getStateDerivatives = sampledPiPlantSystem,
    .getOutputs          = sampledPiPlantOutputs,

    /* method for numerical integration; the integration ends at every sample
     * hit, so maxStepSize = sampleTime/10 gives the same sub-steps for every
     * communication step that is a multiple of 0.01 */
    .integrator  = &RUNGE_KUTTA_4,
    .maxStepSize = 0.01,

    /* the controller samples at t_k = k*0.1 */
    .discreteUpdate = sampledPiPlantUpdate,
    .sampleTime     = 0.1,
    .sampleOffset   = 0.0,

    /* suggested simulation settings: the step size suggests the sample time */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 10.0, .tolerance = 1e-6, .stepSize = 0.1 },
};
