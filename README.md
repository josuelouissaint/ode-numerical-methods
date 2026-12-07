# Numerical Methods for Ordinary Differential Equations

Implementation and comparison of four classical time-stepping schemes for solving
initial value problems `y' = f(t, y)`, `y(t0) = y0`, written in Python from scratch:

| Method | Type | Theoretical order |
| --- | --- | --- |
| Euler (forward) | explicit | 1 |
| Euler (backward) | implicit, solved by fixed-point iteration or Newton's method | 1 |
| RK2 (Heun) | explicit | 2 |
| RK4 (classical Runge-Kutta) | explicit | 4 |

The methods are tested on three problems chosen to probe **accuracy**, **stability**
and **long-time behavior**.

*Scientific Computing course project — B.Sc. in Physics, École Normale Supérieure,
Université d'État d'Haïti (ENS-UEH). Code comments are in French.*

## Test problems

1. **Radioactive decay** — `y' = -λy` (λ = 0.5), with exact solution `y(t) = y0·e^(-λt)`.
   Used to measure the observed order of convergence.
2. **Stiff problem** — `y' = -k(y - cos t)` with k = 500. The fast transient
   (time constant 1/k = 0.002) makes explicit methods unstable unless the step is very small.
3. **Harmonic oscillator** — `x'' + ω²x = 0` (ω = 1), written as a first-order system.
   Used to check conservation of mechanical energy over long times (t = 50).

When no exact solution is available, errors are measured against a high-accuracy
reference computed with SciPy's `solve_ivp` (RK45, tolerances 1e-12).

## Results

### 1. Convergence order (radioactive decay)

![Convergence](figures/convergence_radioactive.png)

Maximum error (L∞ norm) on [0, 5]:

| Method | h = 0.1 | h = 0.01 | h = 0.002 | Observed order |
| --- | --- | --- | --- | --- |
| Euler explicit | 9.39e-03 | 9.22e-04 | 1.84e-04 | 1.0 |
| Euler implicit | 9.01e-03 | 9.18e-04 | 1.84e-04 | 1.0 |
| RK2 | 1.59e-04 | 1.54e-06 | 6.14e-08 | 2.0 |
| RK4 | 2.00e-08 | 1.92e-12 | 4.88e-15 | 4.0 |

The observed order is the slope of a least-squares fit of `log(error)` versus `log(h)`.
All four methods reach their theoretical order.

**Round-off floor.** For RK4 at h = 0.002 the error (≈ 5e-15) is within a few tens of
machine epsilon (2.2e-16): round-off error, not truncation error, dominates. Estimating the order from
the two smallest steps alone gave a misleading value of 3.49. Errors below 1e-13 are
therefore excluded from the fit.

### 2. Stability on a stiff problem (h = 0.01, so h·k = 5)

![Stiff problem](figures/probleme_raide.png)

- **Forward Euler diverges** immediately: its stability condition requires h·k < 2.
- **Backward Euler solved with Newton's method** stays stable and follows the reference
  solution, illustrating A-stability.
- Backward Euler solved by **fixed-point iteration fails** at this step size, because the
  iteration only converges when h·k < 1. With h = 0.001 (h·k = 0.5) it converges again.
  The code detects this and raises a dedicated `DivergenceError`.

### 3. Energy conservation (harmonic oscillator, h = 0.05, t ∈ [0, 50])

![Energy](figures/energie_oscillateur.png)

Energy drift at t = 50 (initial energy E(0) = 0.5):

| Method | E(50) − E(0) |
| --- | --- |
| Euler explicit | +5.57 |
| Euler implicit | −0.46 |
| RK2 | +7.8e-04 |
| RK4 | −1.1e-07 |

- Forward Euler **adds** energy (spurious amplification): the energy is multiplied by about 12.
- Backward Euler **removes** energy (numerical damping): almost all of it is lost.
- RK2 drifts slightly; RK4 conserves energy to about 1e-7.

## Run it

```bash
pip install -r requirements.txt
python main.py
```

The script prints the error tables and saves the three figures to `figures/`.

## Project structure

| File | Content |
| --- | --- |
| `methodes.py` | Forward Euler, RK2, RK4 |
| `euler_implicite.py` | Backward Euler with fixed-point or Newton solver (finite-difference Jacobian) |
| `problemes.py` | The three test problems, exact solution and energy function |
| `erreurs.py` | Error norms, reference solution, convergence plots and tables |
| `main.py` | Runs all experiments and produces the figures |

## Author

Josue Louissaint — physics undergraduate, ENS-UEH, Port-au-Prince, Haiti.
