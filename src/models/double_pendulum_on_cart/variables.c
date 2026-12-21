#include "variables.h"
#include "integrator.h"

/*
 * published variables (order is free)
 *
 * The outputs have names of their own, so the states are published under
 * the names of their fields.
 */
static const modelVariable VARIABLES[] = {
    { PARAM(M),  .start = 1.0,  .unit = "kg",   .min = SOME(0.001), .max = SOME(1000.0), .nominal = 1.0,
      .description = "Cart mass" },
    { PARAM(m1), .start = 0.5,  .unit = "kg",   .min = SOME(0.001), .max = SOME(100.0),  .nominal = 0.5,
      .description = "Mass at the end of the first rod (a point mass)" },
    { PARAM(m2), .start = 0.5,  .unit = "kg",   .min = SOME(0.001), .max = SOME(100.0),  .nominal = 0.5,
      .description = "Mass at the end of the second rod (a point mass)" },
    { PARAM(l1), .start = 0.5,  .unit = "m",    .min = SOME(0.01),  .max = SOME(10.0),   .nominal = 0.5,
      .description = "Length of the first rod (massless), from the cart to the first mass" },
    { PARAM(l2), .start = 0.5,  .unit = "m",    .min = SOME(0.01),  .max = SOME(10.0),   .nominal = 0.5,
      .description = "Length of the second rod (massless), from the first mass to the second" },
    { PARAM(g),  .start = 9.81, .unit = "m/s2", .min = SOME(0.0),   .max = SOME(100.0),  .nominal = 9.81,
      .description = "Gravitational acceleration" },
    { PARAM(b1), .start = 0.0,  .unit = "N.m.s", .min = SOME(0.0),
      .description = "Viscous damping in the pivot on the cart (torque -b1*omega1 on the first rod)" },
    { PARAM(b2), .start = 0.0,  .unit = "N.m.s", .min = SOME(0.0),
      .description = "Viscous damping in the pivot between the rods (torque -b2*(omega2 - omega1) on the second rod)" },
    { INPUT(F),  .start = 0.0,  .unit = "N",
      .description = "Horizontal force applied to the cart" },
    { OUTPUT(cart_position), .unit = "m",   .dependsOn = "",
      .description = "Cart position" },
    { OUTPUT(angle1),        .unit = "rad", .dependsOn = "",
      .description = "Angle of the first rod from the downward vertical (0 = hanging down, positive = counterclockwise)" },
    { OUTPUT(angle2),        .unit = "rad", .dependsOn = "",
      .description = "Angle of the second rod from the downward vertical (0 = hanging down, positive = counterclockwise)" },
    { STATE(x),      .start = 0.0, .unit = "m",
      .description = "State: cart position" },
    { STATE(theta1), .start = 1.0, .unit = "rad",
      .description = "State: angle of the first rod from the downward vertical" },
    { STATE(theta2), .start = 1.5, .unit = "rad",
      .description = "State: angle of the second rod from the downward vertical" },
    { STATE(v),      .start = 0.0, .unit = "m/s",
      .description = "State: cart velocity" },
    { STATE(omega1), .start = 0.0, .unit = "rad/s",
      .description = "State: angular velocity of the first rod" },
    { STATE(omega2), .start = 0.0, .unit = "rad/s",
      .description = "State: angular velocity of the second rod" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "kg",    .kg = 1 },
    { .name = "m",     .m = 1 },
    { .name = "m/s",   .m = 1, .s = -1 },
    { .name = "m/s2",  .m = 1, .s = -2 },
    { .name = "rad",   .rad = 1 },
    { .name = "rad/s", .rad = 1, .s = -1 },
    { .name = "N",     .kg = 1, .m = 1, .s = -2 },
    { .name = "N.m.s", .kg = 1, .m = 2, .s = -1 },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "double_pendulum_on_cart",
    .guid        = "{1b9e285f-3c73-47d1-a8a1-399c03e99246}",
    .description = "Double pendulum hanging from a cart, optionally damped in its pivots, written with a mass matrix: M(q)*q'' = f(q, q', F)",
    .version     = "1.0.0",

    /* variables and units */
    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),
    .units             = UNITS,
    .numberOfUnits     = ARRAY_LEN(UNITS),

    /* system dimensions */
    .sizeOfParams   = sizeof(Params),
    .sizeOfInputs   = sizeof(Inputs),
    .sizeOfOutputs  = sizeof(Outputs),
    .numberOfStates = NUMBER_OF_DOUBLES(States),

    /* model equations: the state equation computes the right-hand side f,
       and the simulation solves M*dx/dt = f with the mass matrix */
    .getStateDerivatives  = doublePendulumOnCartSystem,
    .getMassMatrix        = doublePendulumOnCartMassMatrix,
    .massMatrixFirstState = 3,  /* x, theta1, theta2 have unit rows: M writes the block from v on */
    .getOutputs           = doublePendulumOnCartOutputs,

    /* method for numerical integration */
    .integrator  = &RUNGE_KUTTA_4,
    .maxStepSize = 1e-3,

    /* suggested simulation settings */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 10.0, .tolerance = 1e-6, .stepSize = 0.01 },
};
