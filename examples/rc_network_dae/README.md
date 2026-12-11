# Algebraic equations: `rc_network_dae`

![A circuit: the source u feeds through R1 a node, which is connected to ground through R3 and to a capacitor C through R2; the node voltage v_n and the capacitor voltage v_C are written at their places. On the right, over time: the source voltage u steps from 0 to 3 V at 1 s and back to 0 V at 6 s; the node voltage v_n jumps with every step, the capacitor voltage v_C follows smoothly](../../docs/figures/rc_network_dae.gif)

A capacitor is charged through a network of three resistors. The source voltage `u` steps from 0 to 3 V at 1 s and back to 0 V at 6 s.

- The **node voltage `v_n`** is an **algebraic variable**. The currents into the node add up to 0 at every instant, and the FMU solves this equation for `v_n` before every evaluation of the model. So `v_n` jumps the moment `u` steps.
- The **capacitor voltage `v_C`** is a **state**. The integrator advances it, and it follows smoothly.

## The model

```
u --R1--+--R2--+
        |      |
       R3      C  v_C
        |      |
```

```
C*dv_C/dt = (v_n - v_C)/R2                          (state v_C)
        0 = (u - v_n)/R1 - (v_n - v_C)/R2 - v_n/R3     (algebraic variable v_n)
```

With `R1 = R2 = R3 = 1 kΩ` and `C = 1 mF`, `v_n = (u + v_C)/3`, and `v_C` approaches `u/2` with the time constant 1.5 s.

The model writes the second equation as a residual, and names it in its definition. The FMU does the rest (see [algebraic equations](../../docs/csfmu_gettingStarted.md#algebraic-equations)):

```c
void rcNetworkDaeResidual(modelInstance* model)
{
    ...
    model->algebraicResiduals[0] = (in->u - w->v_n) / p->R1 - (w->v_n - x->v_C) / p->R2 - groundCurrent(p, w->v_n);
}
```

`groundCurrent()` is the current through `R3`, `v_n/R3`.

```c
.numberOfAlgebraics   = NUMBER_OF_DOUBLES(Algebraics),
.getAlgebraicResidual = rcNetworkDaeResidual,
```

It lives in [`src/models/rc_network_dae/`](../../src/models/rc_network_dae/).

## Run it

```bash
uv run csfmu build rc_network_dae
uv run python examples/rc_network_dae/example_rc_network_dae.py
uv run python examples/rc_network_dae/example_rc_network_dae.py --save docs/figures/rc_network_dae.gif
```

The script simulates the FMU over 10 s with a communication step of 0.05 s and compares both voltages with the exact solution. The largest errors are 5.8e-9 V (`v_C`) and 1.9e-9 V (`v_n`), the accuracy of the integrator.

## What to look for

- At each step of `u`, `v_n` jumps by a third of the step (`v_n = (u + v_C)/3`), while `v_C` does not jump.
