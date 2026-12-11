#ifndef RC_NETWORK_DAE_VARIABLES_H
#define RC_NETWORK_DAE_VARIABLES_H

#include "model.h"

/*
 * Circuit: the source u feeds the node v_n through R1; R3 (or, with
 * use_diode, a diode) connects the node to ground; R2 and the capacitor C in
 * series connect it to ground too, with v_C across the capacitor.
 *
 *     u --R1--+--R2--+
 *             |      |
 *            R3      C  (v_C)
 *        (or diode)  |
 *             |      |
 *            ground ground
 */

/* parameters */
typedef struct {
    double R1;         /* resistor from the source to the node */
    double R2;         /* resistor from the node to the capacitor */
    double R3;         /* resistor from the node to ground */
    double C;          /* capacitance */
    double I_s;        /* saturation current of the diode */
    double V_T;        /* thermal voltage of the diode */
    bool   use_diode;  /* a diode instead of R3 from the node to ground */
} Params;

/* inputs */
typedef struct {
    double u;   /* source voltage */
} Inputs;

/* outputs */
typedef struct {
    double node_voltage;       /* voltage of the node (the algebraic variable v_n) */
    double capacitor_voltage;  /* voltage across the capacitor (the state v_C) */
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double v_C;  /* voltage across the capacitor */
} States;

/* algebraic variables: solved from the current balance at the node (doubles only) */
typedef struct {
    double v_n;  /* voltage of the node */
} Algebraics;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation: the capacitor is charged through R2 */
void rcNetworkDaeSystem(modelInstance* model);

/* output equation */
void rcNetworkDaeOutputs(modelInstance* model);

/* initialization: checks the parameters */
simStatus rcNetworkDaeInitialize(modelInstance* model);

/* algebraic equation: the currents into the node add up to 0 */
void rcNetworkDaeResidual(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
