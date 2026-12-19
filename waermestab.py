#del_t u(x,t) = k del_xx u(x,t) - gamma u(x,t), 0<x<L
#u = T - T_inf (Übertemperatur), gamma = 2h / (rho c_p r): Wärmeabgabe an die Luft
#del_x u(0,t) = del_x u(L,t) = 0 (isolierte Enden)
#u(x,0) = (T_0 - T_inf) exp(-(x - L/2)^2 / (2 sigma^2))

import numpy as np
import matplotlib.pyplot as plt

def anfangsbedingungen( x , T_inf, T_0, L, sigma):

    x0 = 0.5 * L
    A = T_0 - T_inf
    u0 = A * np.exp(-0.5 * ((x - x0)/ sigma)**2)

    return u0

def laplacian(u, dx):

    u_xx = np.zeros(len(u))
    uu = u.copy()
    uu[0] = uu[1]
    uu[-1] = uu[-2]

    for i in range(1, len(u) - 1):
        u_xx[i] = (uu[i+1] - 2 * uu[i] + uu[i-1])/dx**2

    u_xx[0] = u_xx[1]
    u_xx[-1] = u_xx[-2]

    return u_xx

def solve_heat(u0, k, dx, dt, t_max, gamma):

    u = u0.copy()
    times_to_save = [0, 0.03, 0.1, 0.3, 1, 3, 10, 30]
    saved_u = []
    saved_t = []
    saved_u.append(u.copy())
    saved_t.append(0.0)
    u_xx = laplacian(u, dx)
    u_new = u0.copy()
    t = 0
    j = 1

    while t < t_max:
        u_xx = laplacian(u, dx)

        for i in range(1, len(u) - 1):
            u_new[i] = u[i] + dt * (k * u_xx[i] - gamma * u[i])

        u_new[0] = u_new[1]
        u_new[-1] = u_new[-2]
        u = u_new.copy()
        t = t + dt

        while j < len(times_to_save) and t >= times_to_save[j]:
            saved_u.append(u.copy())
            saved_t.append(t)
            j +=1

    return saved_t, saved_u


def main():

    L = 100.0 #in mm
    k = 98 #Alluminium
    Nx = 101
    t_max = 1800 # in Sekunden
    T_inf = 20
    T_0 = 300
    h = 10 # Wärmeübergangskoeffizient
    r_mm = 5
    r_m = r_mm / 1000
    rho = 2700
    c_p = 900
    gamma = (2 * h) / (rho * c_p * r_m)
    sigma = 2

    dx = L / (Nx-1)
    x = np.zeros(Nx)
    dt = 0.4 * dx ** 2 / (2 * k)

    for i in range(Nx):
        x[i] = i * dx

    u0 = anfangsbedingungen(x , T_inf, T_0, L, sigma)

    saved_t, saved_u = solve_heat(u0, k, dx, dt, t_max, gamma)
    for m in range(len(saved_t)):
        plt.plot(x, saved_u[m] + T_inf, label=f"t≈{saved_t[m]:.3f}")
    plt.xlabel("x [mm]")
    plt.ylabel("T [°C]")
    plt.legend()
    plt.ylim(0, 320)
    plt.savefig("media/waermestab.png", dpi=150)
    plt.show()

if __name__ == "__main__":
    main()