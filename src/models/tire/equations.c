#include <math.h>
#include "variables.h"

/* Below this B*s, G'(s)/s comes from its Taylor series: the difference
 * quotient (F'(s)*s - F(s))/s^3 cancels, with a relative error of about
 * 1e-16/(B*s)^2, while the series, cut after s^2, is off by about (B*s)^4 */
#define SERIES_LIMIT 1e-3

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* What the forces come from, at the current states and inputs */
typedef struct {
    double D;      /* peak force mu(F_z)*F_z */
    double cLow;   /* low-speed damping of the slip: k_low/C_F, 1/(m/s) */
    double kappa;  /* longitudinal slip */
    double alpha;  /* lateral slip */
    double G;      /* F(s)/s: F_x = G*kappa, F_y = G*alpha */
    double H;      /* G'(s)/s, for the Jacobian */
} TireSlip;

/**
 * Implementation notes for tireSlip():
 * - Load sensitivity: mu = mu0 + mu1*(F_z - Fz0)/Fz0, the peak force
 *   D = mu*F_z; a tire without load (F_z <= 0), or a mu that the load has
 *   driven below 0, has no force
 * - Low-speed damping (the shape of MF-Tyre's): k_low = d_low*(1 +
 *   cos(pi*|v_x|/v_low))/2 below v_low, 0 above. It enters the slips as
 *   k_low/C_F times the slip velocity, with the slip stiffness C_F = B*C*D,
 *   so that it adds about k_low times the slip velocity to the force
 * - The slips are the deflections over the relaxation lengths, plus the
 *   damping: kappa = u_x/sigma_x + k_low/C_F*(r*omega - v_x), alpha =
 *   u_y/sigma_y - k_low/C_F*v_y
 * - Combined slip, isotropic: s = |(kappa, alpha)|, the force
 *   F(s) = D*sin(C*atan(B*s)) acts along the slip, F_x = G*kappa,
 *   F_y = G*alpha with G = F(s)/s (G(0) = B*C*D, its limit)
 */
static void tireSlip(const modelInstance* model, TireSlip* slip)
{
    const Params* p  = model->params;
    const Inputs* in = model->inputs;
    const States* x  = (const States*)model->states;

    double mu = p->mu0 + p->mu1 * (in->F_z - p->Fz0) / p->Fz0;
    slip->D = (in->F_z > 0.0 && mu > 0.0) ? mu * in->F_z : 0.0;

    double speed = fabs(in->v_x);
    double kLow = (speed < p->v_low) ? 0.5 * p->d_low * (1.0 + cos(M_PI * speed / p->v_low)) : 0.0;
    double stiffness = p->B * p->C * slip->D;
    slip->cLow = (stiffness > 0.0) ? kLow / stiffness : 0.0;

    slip->kappa = x->u_x / p->sigma_x + slip->cLow * (p->r * x->omega - in->v_x);
    slip->alpha = x->u_y / p->sigma_y - slip->cLow * in->v_y;

    double s = sqrt(slip->kappa * slip->kappa + slip->alpha * slip->alpha);
    double Bs = p->B * s;
    slip->G = (s > 0.0) ? slip->D * sin(p->C * atan(Bs)) / s : slip->D * p->B * p->C;

    /* G'(s)/s = (F'(s)*s - F(s))/s^3 */
    if (Bs < SERIES_LIMIT) {
        double C = p->C;
        double B3 = p->B * p->B * p->B;
        double g2 = -B3 * (C / 3.0 + C * C * C / 6.0);
        double g4 = B3 * p->B * p->B * (C / 5.0 + C * C * C / 6.0 + C * C * C * C * C / 120.0);
        slip->H = slip->D * (2.0 * g2 + 4.0 * g4 * s * s);
    } else {
        double angle = p->C * atan(Bs);
        double F = slip->D * sin(angle);
        double dF = slip->D * cos(angle) * p->C * p->B / (1.0 + Bs * Bs);
        slip->H = (dF * s - F) / (s * s * s);
    }
}

/**
 * Tire state equation: dx/dt = f(x, u)
 *
 *     d omega/dt = (T_drive - T_brake*tanh(omega/omega_eps) - r*F_x)/J
 *     d u_x/dt   = (r*omega - v_x) - |v_x|*u_x/sigma_x
 *     d u_y/dt   = -v_y - |v_x|*u_y/sigma_y
 *
 * Implementation notes:
 * - The deflections relax: in the steady state u_x/sigma_x is the slip
 *   (r*omega - v_x)/|v_x| and u_y/sigma_y the slip -v_y/|v_x|, reached
 *   within about one relaxation length of travel. At standstill the
 *   deflection takes up the slip velocity, so the tire holds the wheel like
 *   a spring, and nothing divides by the speed
 * - The brake torque acts against the spin; tanh smooths its switch at
 *   omega = 0 over omega_eps
 * - The equation does not depend on time (zeroTimeDerivative in variables.c)
 */
void tireSystem(modelInstance* model)
{
    const Params* p  = model->params;
    const Inputs* in = model->inputs;
    const States* x  = (const States*)model->states;
    States*       dx = (States*)model->stateDerivatives;

    TireSlip slip;
    tireSlip(model, &slip);
    double F_x = slip.G * slip.kappa;
    double speed = fabs(in->v_x);

    dx->omega = (in->T_drive - in->T_brake * tanh(x->omega / p->omega_eps) - p->r * F_x) / p->J;
    dx->u_x = (p->r * x->omega - in->v_x) - speed * x->u_x / p->sigma_x;
    dx->u_y = -in->v_y - speed * x->u_y / p->sigma_y;
}

/**
 * Tire output equation: the forces on the hub and the slips
 *
 * Implementation notes:
 * - Direct feedthrough of v_x, v_y (low-speed damping) and F_z (the peak
 *   force), hence .dependsOn = "v_x v_y F_z" in variables.c
 */
void tireOutputs(modelInstance* model)
{
    Outputs* out    = model->outputs;
    Locals*  locals = model->locals;

    TireSlip slip;
    tireSlip(model, &slip);
    out->F_x = slip.G * slip.kappa;
    out->F_y = slip.G * slip.alpha;
    locals->slip_x = slip.kappa;
    locals->slip_y = slip.alpha;
}

/**
 * Tire Jacobian: df/dx, the states in the order (omega, u_x, u_y)
 *
 * Implementation notes:
 * - F_x = G(s)*kappa with s = |(kappa, alpha)|:
 *       dF_x/dkappa = G + (G'(s)/s)*kappa^2,  dF_x/dalpha = (G'(s)/s)*kappa*alpha
 * - kappa depends on omega (through the low-speed damping, cLow*r) and on
 *   u_x (1/sigma_x), alpha on u_y (1/sigma_y)
 * - d tanh(w)/dw = 1 - tanh(w)^2, which does not overflow as cosh would
 */
void tireJacobian(modelInstance* model)
{
    const Params* p  = model->params;
    const Inputs* in = model->inputs;
    const States* x  = (const States*)model->states;
    double*       J  = model->jacobian;

    TireSlip slip;
    tireSlip(model, &slip);
    double dFdKappa = slip.G + slip.H * slip.kappa * slip.kappa;
    double dFdAlpha = slip.H * slip.kappa * slip.alpha;
    double spin = tanh(x->omega / p->omega_eps);
    double speed = fabs(in->v_x);

    /* d omega/dt */
    J[0] = (-in->T_brake * (1.0 - spin * spin) / p->omega_eps - p->r * dFdKappa * slip.cLow * p->r) / p->J;
    J[1] = -p->r * dFdKappa / (p->sigma_x * p->J);
    J[2] = -p->r * dFdAlpha / (p->sigma_y * p->J);

    /* d u_x/dt */
    J[3] = p->r;
    J[4] = -speed / p->sigma_x;
    J[5] = 0.0;

    /* d u_y/dt */
    J[6] = 0.0;
    J[7] = 0.0;
    J[8] = -speed / p->sigma_y;
}

/**
 * Tire initialization: the wheel rolls freely at the hub velocity, the
 * contact patch is not deflected
 *
 * Implementation notes:
 * - The states are declared with .initial = VAR_APPROX, so that this
 *   function may set them
 * - The parameters that the equations divide by must be positive; the
 *   bounds in variables.c keep them so for an FMU, this also for a caller of
 *   the C interface
 */
simStatus tireInitialize(modelInstance* model)
{
    const Params* p  = model->params;
    const Inputs* in = model->inputs;
    States*       x  = (States*)model->states;

    if (!(p->r > 0.0) || !(p->J > 0.0) || !(p->Fz0 > 0.0) || !(p->sigma_x > 0.0) || !(p->sigma_y > 0.0) ||
        !(p->v_low > 0.0) || !(p->omega_eps > 0.0)) {
        return modelError(model, "r, J, Fz0, sigma_x, sigma_y, v_low and omega_eps must be greater than 0.");
    }

    x->omega = in->v_x / p->r;
    x->u_x = 0.0;
    x->u_y = 0.0;
    return SIM_OK;
}
