#include "variables.h"
#include "integrator.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(R1), .start = 1000.0, .unit = "Ohm", .min = SOME(0.0), .nominal = 1000.0, .variability = VAR_FIXED,
      .description = "Resistor from the source to the node" },
    { PARAM(R2), .start = 1000.0, .unit = "Ohm", .min = SOME(0.0), .nominal = 1000.0, .variability = VAR_FIXED,
      .description = "Resistor from the node to the capacitor" },
    { PARAM(R3), .start = 1000.0, .unit = "Ohm", .min = SOME(0.0), .nominal = 1000.0, .variability = VAR_FIXED,
      .description = "Resistor from the node to ground" },
    { PARAM(C),  .start = 1e-3,   .unit = "F",   .min = SOME(0.0), .nominal = 1e-3,   .variability = VAR_FIXED,
      .description = "Capacitance" },
    { PARAM(I_s), .start = 1e-12, .unit = "A",   .min = SOME(0.0), .nominal = 1e-12,  .variability = VAR_FIXED,
      .description = "Saturation current of the diode" },
    { PARAM(V_T), .start = 0.025, .unit = "V",   .min = SOME(0.0), .nominal = 0.025,  .variability = VAR_FIXED,
      .description = "Thermal voltage of the diode" },
    { PARAM(use_diode), .start = 0, .variability = VAR_FIXED,
      .description = "A diode instead of R3 from the node to ground: i3 = I_s*(exp(v_n/V_T) - 1)" },
    { INPUT(u),  .start = 1.0,    .unit = "V",
      .description = "Source voltage" },
    /* the node voltage follows the source at once, through the algebraic equation */
    { OUTPUT(node_voltage),       .unit = "V",   .dependsOn = "u",
      .description = "Voltage of the node (equal to the algebraic variable v_n)" },
    { OUTPUT(capacitor_voltage),  .unit = "V",   .dependsOn = "",
      .description = "Voltage across the capacitor (equal to state v_C)" },
    { STATE(v_C), .start = 0.0,   .unit = "V",
      .description = "Voltage across the capacitor" },
    /* the start value is the guess from which the first solution starts */
    { ALGEBRAIC(v_n), .start = 0.0, .unit = "V",
      .description = "Voltage of the node, solved from the current balance at the node" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "Ohm", .kg = 1, .m = 2, .s = -3, .A = -2 },
    { .name = "F",   .kg = -1, .m = -2, .s = 4, .A = 2 },
    { .name = "V",   .kg = 1, .m = 2, .s = -3, .A = -1 },
    { .name = "A",   .A = 1 },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "rc_network_dae",
    .guid        = "{0988c978-a2e9-40e3-9cec-35a69a0d770a}",
    .description = "Resistor network with a capacitor, an index-1 DAE: "
                   "C*dv_C/dt = (v_n - v_C)/R2, 0 = (u - v_n)/R1 - (v_n - v_C)/R2 - i3(v_n), "
                   "i3 = v_n/R3 or, with use_diode, I_s*(exp(v_n/V_T) - 1)",
    .version     = "1.0.0",

    /* variables and units */
    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),
    .units             = UNITS,
    .numberOfUnits     = ARRAY_LEN(UNITS),

    /* system dimensions */
    .sizeOfParams       = sizeof(Params),
    .sizeOfInputs       = sizeof(Inputs),
    .sizeOfOutputs      = sizeof(Outputs),
    .numberOfStates     = NUMBER_OF_DOUBLES(States),
    .numberOfAlgebraics = NUMBER_OF_DOUBLES(Algebraics),

    /* model equations */
    .getStateDerivatives  = rcNetworkDaeSystem,
    .getOutputs           = rcNetworkDaeOutputs,
    .getAlgebraicResidual = rcNetworkDaeResidual,

    /* initialization */
    .initialize = rcNetworkDaeInitialize,

    /* method for numerical integration (time constant (R2 + R1*R3/(R1 + R3))*C = 1.5 s;
       about 1.0 to 1.3 s with the diode, not stiff) */
    .integrator  = &RUNGE_KUTTA_4,
    .maxStepSize = 0.1,

    /* suggested simulation settings */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 10.0, .tolerance = 1e-6, .stepSize = 0.1 },
};
