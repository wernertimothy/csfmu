#ifndef TIRE_VARIABLES_H
#define TIRE_VARIABLES_H

#include "model.h"

/*
 * A wheel with its tire, for a vehicle model that runs elsewhere (e.g. on a
 * HiL bench): the vehicle sets the velocities of the wheel hub and the load,
 * the driveline and the brake their torques, and the tire returns the
 * forces on the hub.
 *
 *            hub, v_x ->
 *           .---------.
 *          /     o     \     omega: wheel spin, from T_drive, T_brake
 *          \           /            and the tire force
 *           '----+----'
 *        ________|________   contact patch, deflected by u_x, u_y
 *              F_x <-
 *
 * The tire force follows the simplified Magic Formula (stiffness factor B,
 * shape factor C) of the combined slip, with a peak friction that falls with
 * the load. The slips relax over the relaxation lengths sigma_x, sigma_y
 * (the contact patch deflects before it slides), and a damping below the
 * speed v_low lets the wheel come to rest. Short relaxation lengths make the
 * model stiff.
 */

/* parameters */
typedef struct {
    double r;          /* rolling radius */
    double J;          /* inertia of the wheel about its axle */
    double B;          /* stiffness factor of the Magic Formula */
    double C;          /* shape factor of the Magic Formula */
    double mu0;        /* peak friction coefficient at the nominal load */
    double mu1;        /* change of the peak friction coefficient per nominal load of extra load */
    double Fz0;        /* nominal load */
    double sigma_x;    /* longitudinal relaxation length */
    double sigma_y;    /* lateral relaxation length */
    double v_low;      /* speed below which the low-speed damping acts */
    double d_low;      /* low-speed damping at standstill */
    double omega_eps;  /* wheel speed below which the brake torque is smoothed */
} Params;

/* inputs */
typedef struct {
    double v_x;      /* longitudinal velocity of the wheel hub */
    double v_y;      /* lateral velocity of the wheel hub */
    double F_z;      /* vertical load */
    double T_drive;  /* drive torque on the wheel */
    double T_brake;  /* brake torque (magnitude), against the wheel spin */
} Inputs;

/* outputs */
typedef struct {
    double F_x;  /* longitudinal tire force on the hub */
    double F_y;  /* lateral tire force on the hub */
} Outputs;

/* local variables */
typedef struct {
    double slip_x;  /* longitudinal slip the force comes from */
    double slip_y;  /* lateral slip the force comes from */
} Locals;

/* continuous states (doubles only) */
typedef struct {
    double omega;  /* wheel spin */
    double u_x;    /* longitudinal deflection of the contact patch */
    double u_y;    /* lateral deflection of the contact patch */
} States;

/* state equation */
void tireSystem(modelInstance* model);

/* output equation */
void tireOutputs(modelInstance* model);

/* Jacobian of the state equation */
void tireJacobian(modelInstance* model);

/* initialization: the wheel rolls freely at the start */
simStatus tireInitialize(modelInstance* model);

#endif
