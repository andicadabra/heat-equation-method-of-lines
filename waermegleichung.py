#del_t u(x,t) = k del_xx u(x,t), 0<x<L
#u(0,t) = u(L,t) = 0
#u(x,0) = sin(pi *x/L)

import numpy as np
import matplotlib.pyplot as plt

# Temperaturleitfähigkeit k (thermal diffusivity) bei Raumtemperatur in mm²/s
MATERIALIEN = {
    "Aluminium": 98,
    "Kupfer": 111,
    "Silber": 166,
    "Messing": 34,
    "Eisen": 23,
    "Stahl": 12,
    "Edelstahl": 4,
}

# Hier das Material auswählen (muss ein Name aus MATERIALIEN sein)
MATERIAL = "Aluminium"

def anfangsbedingungen( x , L):

    u = np.zeros(len(x))

    for i in range(len(x)):
        u[i] = np.sin(x[i]*np.pi/L)

    u[0] = 0
    u[-1] = 0

    return u

def laplacian( u, dx):

    u_xx = np.zeros(len(u))

    for i in range(1, len(u) - 1):
        u_xx[i] = (u[i+1] - 2 * u[i] + u[i-1])/dx**2


    return u_xx

def solve_heat(u0, k, dx, dt, t_max):

    u = u0.copy()
    time_to_saves = [0.0, 10, 25, 50, 75, 100, 102]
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
            u_new[i] = u[i] + dt * k * u_xx[i]

        u_new[0] = 0
        u_new[-1] = 0
        u = u_new.copy()
        t = t + dt

        while j < len(time_to_saves) and t >= time_to_saves[j]:
            saved_u.append(u.copy())
            saved_t.append(t)
            j +=1

    return saved_t, saved_u


def main(material=MATERIAL):

    if material not in MATERIALIEN:
        raise ValueError(f"Unbekanntes Material '{material}'. Verfügbar: {', '.join(MATERIALIEN)}")

    L = 100.0 #in mm
    k = MATERIALIEN[material] # in mm²/s
    Nx = 101
    t_max = 102 # in Sekunden
    T_inf = 20
    T_0 = 80

    dx = L / (Nx-1)
    x = np.zeros(Nx)
    dt = 0.4 * dx ** 2 / (2 * k)

    for i in range(Nx):
        x[i] = i * dx

    u0 = anfangsbedingungen(x, L)

    saved_t, saved_u = solve_heat(u0, k, dx, dt, t_max)
    for m in range(len(saved_t)):
        plt.plot(x, saved_u[m], label=f"t≈{saved_t[m]:.3f}")
    plt.xlabel("x [mm]")
    plt.ylabel("u(x, t)")
    plt.title(f"Wärmeleitung in {material} (k = {k} mm²/s)")
    plt.legend()
    plt.savefig(f"media/waermegleichung_{material}.png", dpi=150)
    plt.show()
if __name__ == "__main__":
    main()