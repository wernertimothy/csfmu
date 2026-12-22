# The cost of a step

csfmu counts the work of the simulation where it happens: every evaluation of the state equation, every integration step, every Jacobian, LU decomposition and Newton iteration, every trial of the location of a state event, and the work of the algebraic equations. So you can choose an integrator, a step size or a frame for a real-time target from measured numbers instead of guesses.

## What is counted

| Count | What |
|---|---|
| `derivatives` | Evaluations of the state equation, those of the finite differences of the Jacobian and of the time derivative included. With a mass matrix, each one in a step includes the LU decomposition of M (of its block from `massMatrixFirstState` on); the Jacobian and the time derivative decompose M once each |
| `jacobians` | Jacobians of the state equation, your own or by finite differences |
| `decompositions` | LU decompositions of the integrator's matrix: the Newton matrix of an implicit stage (`BACKWARD_EULER`, a [diagonally implicit method](csfmu_gettingStarted.md#a-diagonally-implicit-runge-kutta-method) of your own), the matrix of every attempt of `ROS34PW2`, of every step of `ROS34PW2_FIXED` and `LINEARLY_IMPLICIT_EULER` |
| `steps` | Integration steps taken, the steps of the trials of an event location included |
| `rejectedSteps` | Attempts that an adaptive method rejected and repeated with a shorter step |
| `newtonIterations` | Newton iterations of the implicit stages (`BACKWARD_EULER`, a diagonally implicit method of your own) |
| `locationTrials` | Trials of the location of a [state event](csfmu_gettingStarted.md#state-events): each one integrates the step again, up to a trial time. None with `.eventLocation = EVENT_AT_STEP_END`, which processes the events at the end of the step |
| `residuals` | Evaluations of the residuals of the [algebraic equations](csfmu_gettingStarted.md#algebraic-equations), those of the finite differences of Newton's method and of the derivatives included |
| `algebraicIterations` | Newton iterations of the algebraic equations: those that reuse the LU decomposition of the solution before (within a communication step) and those with a new Jacobian of the residuals |
| `algebraicJacobians` | Jacobians of the residuals of the algebraic equations by finite differences, each with its LU decomposition: those of Newton's method (within a communication step only where the reused one no longer converges fast) and those of the derivatives at fixed algebraic variables |
| `dampedTrials` | Shortened Newton steps of the algebraic equations, where the full step did not reduce the correction |

What one step of each integrator costs is in the table "Cost of a step" of [getting started](csfmu_gettingStarted.md#choosing-the-integrator).

The counts come in three sets:

- **lastCall**: the work of the last communication step (`fmi2DoStep`, or `simulateTo()` in C), also of a step that failed: its work was done
- **maximum**: each count's largest value in one communication step, the frame a real-time target must budget for. The largest values of two counts may come from different steps
- **total**: all the work since the instantiation, also the work outside the communication steps (the initialization, outputs read after a variable was set)

`fmi2Reset` starts all three again. The counts are not part of the FMU state: restoring a state with `fmi2SetFMUstate` does not undo the work done since.

## Reading the counts through FMI

The log category `logStatistics` reports them (see [log categories](csfmu_fmi2Reference.md#log-categories)). Every `fmi2DoStep` logs the counts of its step, and `fmi2Terminate` logs the total and the largest values. Every count has its name, so a master can parse the line:

```
Step from 1498 to 1499: derivatives=4 jacobians=1 decompositions=1 steps=1 rejectedSteps=0 newtonIterations=0 locationTrials=0 residuals=0 algebraicIterations=0 algebraicJacobians=0 dampedTrials=0
```

The category is on when the FMU is instantiated with `loggingOn = fmi2True`. To log the counts alone, switch all categories off and this one on:

```c
fmi2SetDebugLogging(fmu, fmi2False, 0, NULL);
fmi2String statistics[] = {"logStatistics"};
fmi2SetDebugLogging(fmu, fmi2True, 1, statistics);
```

## Reading the counts in C

A program that calls the simulation directly reads them from the instance:

```c
simulateTo(model, t0 + (n + 1) * h);
const modelCounts* step = &model->statistics.lastCall;
printf("%llu evaluations in %llu steps\n", (unsigned long long)step->derivatives, (unsigned long long)step->steps);
```

## Example: `van_der_pol`

`van_der_pol` with `mu = 1000` is stiff and is integrated with `ROS34PW2`, with its own Jacobian and `zeroTimeDerivative`. Simulated from 0 to 3000 s in communication steps of 1 s, `logStatistics` shows:

- On the slow branches a communication step is one integration step of 4 evaluations: the state equation at the start of the step and in the 3 stages of `ROS34PW2`. The Jacobian and the time derivative cost none, because the model provides them.
- Around a fast jump the steps get short. The step from 806 to 807 s takes 145 integration steps and 4 rejected attempts, 592 evaluations.
- At `fmi2Terminate`: 6527 steps, 25 rejected attempts, 26184 evaluations, which is 4.01 per step. The largest step took 1067 integration steps. That is why a method with step-size control does not suit a fixed real-time frame: its cost follows the solution.

The [example of the model](../examples/van_der_pol/) reads these lines with fmpy and shows in its movie the mean step of every communication step, next to the step an explicit method could take.
