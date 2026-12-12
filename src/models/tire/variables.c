#include "variables.h"
#include "integrator.h"
#include "evaluate.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(r),         .start = 0.3,    .unit = "m",     .min = SOME(0.01),  .max = SOME(10.0),
      .description = "Rolling radius of the wheel" },
    { PARAM(J),         .start = 1.2,    .unit = "kg.m2", .min = SOME(1e-3),  .max = SOME(1000.0),
      .description = "Inertia of the wheel about its axle" },
    { PARAM(B),         .start = 10.0,   .unit = "1",     .min = SOME(0.1),   .max = SOME(100.0),
      .description = "Stiffness factor of the Magic Formula F = mu*F_z*sin(C*atan(B*s))" },
    { PARAM(C),         .start = 1.6,    .unit = "1",     .min = SOME(0.1),   .max = SOME(2.0),
      .description = "Shape factor of the Magic Formula; a locked wheel keeps sin(C*pi/2) of the peak force" },
    { PARAM(mu0),       .start = 1.0,    .unit = "1",     .min = SOME(0.0),   .max = SOME(5.0),
      .description = "Peak friction coefficient at the nominal load Fz0" },
    { PARAM(mu1),       .start = -0.1,   .unit = "1",     .min = SOME(-5.0),  .max = SOME(5.0),
      .description = "Change of the peak friction coefficient per nominal load of extra load: mu = mu0 + mu1*(F_z - Fz0)/Fz0" },
    { PARAM(Fz0),       .start = 4000.0, .unit = "N",     .min = SOME(1.0),   .max = SOME(1e6),  .nominal = 4000.0,
      .description = "Nominal load" },
    { PARAM(sigma_x),   .start = 0.3,    .unit = "m",     .min = SOME(1e-6),  .max = SOME(10.0),
      .description = "Longitudinal relaxation length: the distance over which the longitudinal slip builds up" },
    { PARAM(sigma_y),   .start = 0.5,    .unit = "m",     .min = SOME(1e-6),  .max = SOME(10.0),
      .description = "Lateral relaxation length: the distance over which the lateral slip builds up" },
    { PARAM(v_low),     .start = 1.0,    .unit = "m/s",   .min = SOME(1e-3),  .max = SOME(100.0),
      .description = "Speed below which the low-speed damping acts" },
    { PARAM(d_low),     .start = 2000.0, .unit = "N.s/m", .min = SOME(0.0),   .max = SOME(1e7),  .nominal = 2000.0,
      .description = "Low-speed damping of the slip velocity at standstill, faded out towards v_low" },
    { PARAM(omega_eps), .start = 1.0,    .unit = "rad/s", .min = SOME(1e-3),  .max = SOME(100.0),
      .description = "Wheel speed below which the brake torque is smoothed: T_brake*tanh(omega/omega_eps)" },
    { INPUT(v_x),       .start = 25.0,   .unit = "m/s",
      .description = "Longitudinal velocity of the wheel hub" },
    { INPUT(v_y),       .start = 0.0,    .unit = "m/s",
      .description = "Lateral velocity of the wheel hub" },
    { INPUT(F_z),       .start = 4000.0, .unit = "N",                                            .nominal = 4000.0,
      .description = "Vertical load on the tire (no force when it is not positive)" },
    { INPUT(T_drive),   .start = 0.0,    .unit = "N.m",
      .description = "Drive torque on the wheel" },
    { INPUT(T_brake),   .start = 1000.0, .unit = "N.m",   .min = SOME(0.0),                      .nominal = 1000.0,
      .description = "Brake torque (magnitude), against the wheel spin" },
    { OUTPUT(F_x),      .unit = "N", .dependsOn = "v_x v_y F_z", .nominal = 4000.0,
      .description = "Longitudinal tire force on the hub" },
    { OUTPUT(F_y),      .unit = "N", .dependsOn = "v_x v_y F_z", .nominal = 4000.0,
      .description = "Lateral tire force on the hub" },
    { LOCAL(slip_x),    .unit = "1",
      .description = "Longitudinal slip the force comes from (steady state: (r*omega - v_x)/|v_x|)" },
    { LOCAL(slip_y),    .unit = "1",
      .description = "Lateral slip the force comes from (steady state: -v_y/|v_x|)" },
    /* approx: the initialization lets the wheel roll freely at the start */
    { STATE(omega),     .start = 0.0,    .unit = "rad/s", .initial = VAR_APPROX, .nominal = 100.0,
      .description = "State: wheel spin" },
    { STATE(u_x),       .start = 0.0,    .unit = "m",     .initial = VAR_APPROX, .nominal = 0.01,
      .description = "State: longitudinal deflection of the contact patch (slip times sigma_x)" },
    { STATE(u_y),       .start = 0.0,    .unit = "m",     .initial = VAR_APPROX, .nominal = 0.01,
      .description = "State: lateral deflection of the contact patch (slip times sigma_y)" },
};

/* units in terms of SI base units */
static const modelUnit UNITS[] = {
    { .name = "1" },
    { .name = "m",     .m = 1 },
    { .name = "m/s",   .m = 1, .s = -1 },
    { .name = "rad/s", .rad = 1, .s = -1 },
    { .name = "N",     .kg = 1, .m = 1, .s = -2 },
    { .name = "N.m",   .kg = 1, .m = 2, .s = -2 },
    { .name = "N.s/m", .kg = 1, .s = -1 },
    { .name = "kg.m2", .kg = 1, .m = 2 },
};

const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "tire",
    .guid        = "{79e32924-b569-4029-a028-c904bc7b9362}",
    .description = "Wheel with a tire for a HiL bench: combined slip with the simplified Magic Formula, load sensitivity, relaxation lengths and low-speed damping",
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
    .sizeOfLocals   = sizeof(Locals),
    .numberOfStates = NUMBER_OF_DOUBLES(States),

    /* model equations. The Jacobian is the model's, and the equations do not
     * depend on time, so a step of the integrator costs one evaluation of the
     * state equation */
    .getStateDerivatives = tireSystem,
    .getOutputs          = tireOutputs,
    .getJacobian         = tireJacobian,
    .getTimeDerivative   = zeroTimeDerivative,
    .initialize          = tireInitialize,

    /* method for numerical integration: a linearly implicit method with a
     * fixed step, so every step costs the same (real time), and stable for
     * the short relaxation lengths, where the model is stiff */
    .integrator  = &LINEARLY_IMPLICIT_EULER,
    .maxStepSize = 1e-3,

    /* suggested simulation settings: a tire test rig, the hub held at 25 m/s
     * and the brake applied */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 1.0, .tolerance = 1e-6, .stepSize = 1e-3 },
};
