#include "variables.h"
#include "integrator.h"

/*
 * published variables (order is free)
 *
 * The states are published with the prefix state_ because the names x and
 * psi are already taken by the outputs.
 *
 * The gains are those of a discrete linear-quadratic regulator for the
 * linearized model at 50 Hz (Q = diag(10, 1, 100, 1), R = 0.1).
 */
static const modelVariable VARIABLES[] = {
    { PARAM(M),       .start = 1.0,  .unit = "kg",    .min = SOME(0.001), .nominal = 1.0,
      .description = "Mass of the cart" },
    { PARAM(m),       .start = 0.1,  .unit = "kg",    .min = SOME(0.001), .nominal = 0.1,
      .description = "Mass of the pendulum (a point mass at its end)" },
    { PARAM(l),       .start = 0.5,  .unit = "m",     .min = SOME(0.01),  .nominal = 0.5,
      .description = "Length of the pendulum" },
    { PARAM(g),       .start = 9.81, .unit = "m/s2",  .min = SOME(0.0),   .nominal = 9.81,
      .description = "Gravitational acceleration" },
    { PARAM(b),       .start = 0.05, .unit = "N.m.s", .min = SOME(0.0),   .nominal = 0.05,
      .description = "Friction in the pivot of the pendulum" },
    { PARAM(K_x),     .start = 8.36617747,  .unit = "N/m",
      .description = "Gain of the cart position" },
    { PARAM(K_v),     .start = 9.81308363,  .unit = "N.s/m",
      .description = "Gain of the cart velocity" },
    { PARAM(K_psi),   .start = 63.14505833, .unit = "N/rad",
      .description = "Gain of the lean of the pendulum" },
    { PARAM(K_w),     .start = 12.98033967, .unit = "N.s/rad",
      .description = "Gain of the angular velocity of the pendulum" },
    { PARAM(F_max),   .start = 15.0, .unit = "N",     .min = SOME(0.0),
      .description = "Largest force of the motor" },
    { PARAM(psi_max), .start = 0.5235987755982988, .unit = "rad", .min = SOME(0.0),
      .description = "Lean beyond which the safety switch turns the motor off (30 deg)" },
    { PARAM(divider), .start = 1, .min = SOME(1), .variability = VAR_FIXED,
      .description = "The controller runs at every divider-th sample hit (1: 50 Hz, 5: 10 Hz, 10: 5 Hz)" },
    { INPUT(F_push),  .start = 0.0,  .unit = "N",
      .description = "Force on the cart from outside, e.g. a push" },
    { OUTPUT(x),                     .unit = "m",   .dependsOn = "",
      .description = "Cart position" },
    { OUTPUT(psi),                   .unit = "rad", .dependsOn = "",
      .description = "Lean of the pendulum from upright (positive to the right)" },
    { OUTPUT(F),                     .unit = "N",   .dependsOn = "",
      .description = "Force of the motor, held between the runs of the controller" },
    { STATE_AS(x, "state_x"),         .start = 0.0, .unit = "m",
      .description = "State: cart position" },
    { STATE_AS(v, "state_v"),         .start = 0.0, .unit = "m/s",
      .description = "State: cart velocity" },
    { STATE_AS(psi, "state_psi"),     .start = 0.0, .unit = "rad",
      .description = "State: lean of the pendulum from upright" },
    { STATE_AS(omega, "state_omega"), .start = 0.0, .unit = "rad/s",
      .description = "State: angular velocity of the pendulum" },
    { DISCRETE_STATE(F_c),   .start = 0.0, .unit = "N",
      .description = "Force of the motor, held until the controller runs again" },
    { DISCRETE_STATE(n),     .start = 0,
      .description = "Number of sample hits so far" },
    { DISCRETE_STATE(armed), .start = 1,
      .description = "False once the safety switch has turned the motor off (it stays off)" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "kg",      .kg = 1 },
    { .name = "m",       .m = 1 },
    { .name = "m/s",     .m = 1, .s = -1 },
    { .name = "m/s2",    .m = 1, .s = -2 },
    { .name = "N",       .kg = 1, .m = 1, .s = -2 },
    { .name = "N/m",     .kg = 1, .s = -2 },
    { .name = "N.s/m",   .kg = 1, .s = -1 },
    { .name = "N/rad",   .kg = 1, .m = 1, .s = -2, .rad = -1 },
    { .name = "N.s/rad", .kg = 1, .m = 1, .s = -1, .rad = -1 },
    { .name = "N.m.s",   .kg = 1, .m = 2, .s = -1 },
    { .name = "rad",     .rad = 1 },
    { .name = "rad/s",   .rad = 1, .s = -1 },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "digital_balancer",
    .guid        = "{edcb3260-790c-4607-aede-8b205cf235b4}",
    .description = "Inverted pendulum on a cart, balanced by a digital controller at the sample hits",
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
    .getStateDerivatives = digitalBalancerSystem,
    .getOutputs          = digitalBalancerOutputs,

    /* method for numerical integration */
    .integrator  = &RUNGE_KUTTA_4,
    .maxStepSize = 1e-3,

    /* initialization */
    .initialize = digitalBalancerInitialize,

    /* the digital controller: sample hits at 50 Hz */
    .discreteUpdate = digitalBalancerUpdate,
    .sampleTime     = 0.02,
    .sampleOffset   = 0.0,

    /* suggested simulation settings: the step size suggests the sample time */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 6.0, .tolerance = 1e-6, .stepSize = 0.02 },
};
