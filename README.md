# SIR model with my own RK4 solver
SIR epidemic model with my own RK4 solver, checked against scipy, and a study of how outbreaks slow down at R0 = 1

## How to run
pip install numpy scipy matplotlib
python main.py

## What I found
**Checking RK4:**
15.117148119723792
15.547718241556778
15.750435950085915
the ratio between errors when time step is halved is close to 16, signaling 4th order convergence as expected of RK4 method

**Final size vs R0:** How the fraction of people ever affected by the virus change as we change R0
![final size vs R0](final_size_vs_r0.png)

**Slowdown at R0 = 1:** We can see that at R0 = 1, we find a relatively high error, this is because the simulation could not converge to the theoretical value in just 3000 days, on further analysis we can see that only 6.7% of the theoretical value was reached at day 3000 (for I0 = 1e-7). Further it took 118632 days or 324 years for it to reach 99% of the theoretical value. we also find that with each 10 fold decrease in the seed it took root(10) times longer to get within 1%.
![zoom near R0 = 1](final_size_zoom_log.png)
