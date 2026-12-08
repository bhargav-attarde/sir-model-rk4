# SIR model with my own RK4 solver

SIR epidemic model with my own RK4 solver, checked against scipy, and a study of how outbreaks slow down at R0 = 1

<p align="center">
  <img src="sir_curves.png" width="600">
</p>

## The model

```math
\frac{ds}{dt} = -\beta s i, \qquad \frac{di}{dt} = \beta s i - \gamma i, \qquad \frac{dr}{dt} = \gamma i, \qquad R_0 = \frac{\beta}{\gamma}
```

## How to run

```
pip install numpy scipy matplotlib
python main.py
```

`main.py` has three parts:
- `check_rk4()`: RK4 vs scipy, error ratios, `sir_curves.png`
- `final_size_sweep()`: fraction ever infected vs R0 for three seeds, and the log plots
- `threshold_slowdown()`: how long the outbreak takes to finish at R0 = 1

## What I found

### Checking RK4

| time step halved | error ratio |
|---|---|
| 1 → 0.5 | 15.12 |
| 0.5 → 0.25 | 15.55 |
| 0.25 → 0.125 | 15.75 |

The ratio between errors when time step is halved is close to 16, signaling 4th order convergence as expected of RK4 method.

### Final size vs R0

How the fraction of people ever infected by the virus changes as we change R0

<p align="center">
  <img src="final_size_vs_r0.png" width="49%">
  <img src="final_size_vs_i0.png" width="49%">
</p>

### Slowdown at R0 = 1

<p align="center">
  <img src="final_size_zoom_log.png" width="600">
</p>

We can see that at R0 = 1, the simulation gives a lower value than the theory. This is because the outbreak had not finished within 3000 days. On further analysis we can see that only 6.7% of the theoretical value was reached at day 3000 (for I0 = 1e-7), and it took 118,362 days, or about 324 years, to reach 99% of the theoretical value. We also found that each 10-fold decrease in the seed made it take √10 times longer to get within 1%.

Why is it so slow at R0 = 1? Because at R0 = 1 each infected person infects almost exactly one other, so the outbreak fades very slowly.

| I0 | reached after 3000 days | days to reach 99% |
|---|---|---|
| 1e-5 | 58.7% | 11,836 (32 years) |
| 1e-6 | 21.0% | 37,430 (103 years) |
| 1e-7 | 6.7% | 118,362 (324 years) |


