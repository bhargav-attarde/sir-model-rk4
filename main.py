import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

GAMMA = 0.1
I0 = 1e-3
Y0 = np.array([1 - I0, I0, 0.0])


def sir(t, y, beta, gamma):
    s, i, r = y
    return np.array([-beta * s * i, beta * s * i - gamma * i, gamma * i])


def rk4(f, y0, t0, t1, dt, args=()):
    n = int(round((t1 - t0)/dt))
    t, y = t0, y0
    ts = [t0]
    ys = [y0]

    for i in range(n):
        k1 = f(t, y, *args)
        k2 = f(t + dt/2, y + (dt/2)*k1, *args)
        k3 = f(t + dt/2, y + (dt/2)*k2, *args)
        k4 = f(t + dt, y + (dt)*k3, *args)
        y = y + (dt/6)*(k1 + 2*k2 + 2*k3 + k4)
        ys.append(y)
        t = t + dt
        ts.append(t)

    return np.array(ts), np.array(ys)


def check_rk4():
    beta = 0.25
    T = 160
    ref = solve_ivp(sir, (0, T), Y0, args=(beta, GAMMA),
                    rtol=1e-12, atol=1e-14, dense_output=True)

    e = []
    for dt in [1, 0.5, 0.25, 0.125]:
        ts, ys = rk4(sir, Y0, 0, T, dt, args=(beta, GAMMA))
        emax = np.max(np.abs(ys - ref.sol(ts).T))
        e.append(emax)

    print("ratio between errors when time step is halved:")
    for i in range(len(e) - 1):
        print(e[i]/e[i + 1])
    
    ts, ys = rk4(sir, Y0, 0, T, 0.25, (beta, GAMMA))
    plt.figure()
    plt.plot(ts, ys[:, 0], label="s")
    plt.plot(ts, ys[:, 1], label="i")
    plt.plot(ts, ys[:, 2], label="r")
    plt.xlabel("time")
    plt.ylabel("sir")
    plt.title("sir vs time")
    plt.legend()
    plt.grid(True)
    plt.savefig("sir_curves.png")
    plt.close()


def final_size_theory(R0, s0):
    def g(x):
        return x - s0 * np.exp(-R0*(1 - x))

    s_inf = brentq(g, 0, s0)
    return 1 - s_inf


def final_size_sweep():
    R0s = np.linspace(0.5, 4, 36)
    plt.figure()

    for i0, c in [(1e-5, "r"), (1e-6, "g"), (1e-7, "b")]:
        y0 = np.array([1 - i0, i0, 0.0])
        fs, fst = [], []
        for R0 in R0s:
            ts, ys = rk4(sir, y0, 0, 3000, 0.5, args=(R0 * GAMMA, GAMMA))
            fs.append(ys[-1, 1] + ys[-1, 2])
            fst.append(final_size_theory(R0, 1 - i0))
        plt.plot(R0s, fs, "o", color=c, label=f"simulation, I0 = {i0}")
        plt.plot(R0s, fst, "-", color=c, label=f"theory, I0 = {i0}")

    plt.xlabel("R0")
    plt.ylabel("fraction ever infected")
    plt.legend()
    plt.grid(True)
    plt.savefig("final_size_vs_r0.png")
    plt.xlim(0.5, 1.5)
    plt.savefig("final_size_zoom.png")
    plt.yscale("log")
    plt.savefig("final_size_zoom_log.png")
    plt.close()

    i0s = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7]
    plt.figure()

    for R0 in [0.9, 1.0, 1.5]:
        z = [final_size_theory(R0, 1 - i0) for i0 in i0s]
        plt.loglog(i0s, z, "o-", label=f"R0 = {R0}")

    plt.xlabel("I0")
    plt.ylabel("fraction ever infected")
    plt.legend()
    plt.grid(True)
    plt.savefig("final_size_vs_i0.png")
    plt.close()


def threshold_slowdown():
    R0 = 1.0
    beta = R0 * GAMMA
    dt = 2.0
    T = 400000

    for i0 in [1e-5, 1e-6, 1e-7]:
        y0 = np.array([1 - i0, i0, 0.0])
        ts, ys = rk4(sir, y0, 0, T, dt, args=(beta, GAMMA))
        fst = final_size_theory(R0, 1 - i0)
        fp = (ys[:, 1] + ys[:, 2]) / fst

        print(f"\nI0 = {i0}:")
        print(f"From theoretical calculation we can see that {fst:.3e} of the population is ever infected")
        for day in [3000, 30000, 100000]:
            n = int(round(day/dt))
            print(f"    after {day} days: {round(fp[n]*100, 1)}% of theoretical value is infected, still infected = {ys[n, 1]:.1e}")

        if(fp[-1] >= 0.99):
            nt = np.argmax(fp >= 0.99)
            days = ts[nt]
            print(f"99% of the theoretical value is reached after {days:.0f} days ({round(days/365)} years)")
        else:
            print(f"99% of the theoretical value is not reached after {T} days")


if __name__ == "__main__":
    check_rk4()
    final_size_sweep()
    threshold_slowdown()