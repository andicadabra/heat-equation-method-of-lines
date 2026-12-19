# Heat Conduction in a Rod – Method of Lines

Numerical solution of the 1D heat equation for an aluminium rod using the **Method of Lines**:
the spatial derivative is discretised with second-order central finite differences, which turns
the PDE into a system of ODEs in time that is integrated with the **explicit Euler** method.
The time step is chosen inside the stability limit, Δt = 0.4 · Δx² / (2k).

## 1. Rod with heat loss to the surroundings – `waermestab.py`

A 100 mm aluminium rod (radius 5 mm) is heated locally in the middle to 300 °C and cools down in
air at 20 °C. The ends are insulated (Neumann boundary conditions) and the rod loses heat through
its surface by convection:

$$ \partial_t u = k\,\partial_x^2 u - \gamma\,u, \qquad u = T - T_\infty, \qquad \gamma = \frac{2h}{\rho\,c_p\,r} $$

with thermal diffusivity k = 98 mm²/s, h = 10 W/(m² K), ρ = 2700 kg/m³, c_p = 900 J/(kg K).

![Rod with heat loss](media/waermestab.png)

## 2. Basic case – `waermegleichung.py`

Pure diffusion with fixed ends (Dirichlet, u(0) = u(L) = 0) and initial condition
u(x, 0) = sin(πx/L). The analytic solution decays as exp(−k π² t / L²), which makes this case a
simple check of the solver.

![Basic heat equation](media/waermegleichung.png)

## Running

```bash
pip install -r requirements.txt
python waermegleichung.py
python waermestab.py
```

## Author

Andreas Rössler – MSc Physics student, University of Vienna
