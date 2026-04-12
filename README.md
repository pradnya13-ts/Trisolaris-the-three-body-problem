# 🌟 Trisolaris: The Three-Body Problem

> *A numerical simulation of coplanar stellar systems — from stable binary orbits to chaotic three-body interactions and beyond-Newtonian gravity.*

---

## Table of Contents

- [Overview](#overview)
- [Physics Background](#physics-background)
- [Project Structure](#project-structure)
- [Part 1 — Binary Star System](#part-1--binary-star-system)
- [Part 2 — Triple Star System](#part-2--triple-star-system)
- [Part 3 — Modified Gravity](#part-3--modified-gravity)
- [Numerical Methods](#numerical-methods)
- [Classes & Architecture](#classes--architecture)
- [Requirements](#requirements)
- [Usage](#usage)
- [Results Summary](#results-summary)

---

## Overview

This project models **coplanar stellar systems** — gravitational systems where all motion occurs in the x-y plane — for up to three stars. It explores the full spectrum from the elegant predictability of a binary orbit to the irreversible chaos of a three-body ejection event.

The project is structured in three parts:

| Part | Topic | Key Concepts |
|------|-------|-------------|
| 1 | Binary Star System | Two-body gravity, midpoint integrator, convergence testing |
| 2 | Triple Star System | Figure-eight orbit, chaos, stellar ejection |
| 3 | Modified Gravity | Angular-momentum-dependent correction, orbital precession |

All simulations use **normalised units** where masses and separations are order-1 numbers and the gravitational constant G = 1.

---

## Physics Background

### Equations of Motion

For N coplanar stars with masses $M_i$ and positions $(x_i, y_i)$, Newton's second law gives:

$$\frac{d^2 x_i}{dt^2} = \sum_{j \neq i} \frac{M_j}{r_{ij}^2} \cos\theta$$

$$\frac{d^2 y_i}{dt^2} = \sum_{j \neq i} \frac{M_j}{r_{ij}^2} \sin\theta$$

where:

- $r_{ij} = \sqrt{(x_j - x_i)^2 + (y_j - y_i)^2}$ — separation between stars $i$ and $j$
- $\cos\theta = (x_j - x_i)\, /\, r_{ij}$
- $\sin\theta = (y_j - y_i)\, /\, r_{ij}$

These are a set of **coupled second-order ODEs**, converted to first-order form by treating positions and velocities together as the state vector. For N stars the state vector has **4N components** (x, y, vx, vy per star).

### Centre-of-Mass Frame

The coordinate frame is fixed to the stars' centre of mass, requiring zero total initial momentum:

$$\sum_{i=1}^{N} M_i \frac{dx_i}{dt} = 0, \qquad \sum_{i=1}^{N} M_i \frac{dy_i}{dt} = 0$$

---

## Project Structure

```
Trisolaris_Three_Body_Problem.ipynb
│
├── Shared Infrastructure
│   ├── class Star               — mass, position, velocity of a single star
│   └── class BaseSystem         — reusable integrators (solve_ivp + midpoint)
│
├── Part 1: Binary System
│   ├── class StarSystem         — two-body gravitational ODE, energy computation
│   ├── make_initial_conditions_problem1()
│   ├── convergence_test()
│   └── main_problem1()
│
├── Part 2: Triple System
│   ├── class NBodySystem        — general N-body ODE (extends BaseSystem)
│   ├── make_three_body_system() — figure-eight initial conditions
│   ├── make_chaotic_three_body_existing()
│   ├── main_problem2()
│   └── main_chaotic_three_body()
│
└── Part 3: Modified Gravity
    ├── class ModifiedTwoBodySystem    — inherits StarSystem, overrides rhs()
    ├── class ModifiedThreeBodySystem  — modified N-body ODE
    ├── problem3_two_body()
    └── problem3_three_body()
```

---

## Part 1 — Binary Star System

### Setup

| Parameter | Value |
|-----------|-------|
| $M_1$ | 0.6 |
| $M_2$ | 0.3 |
| Star 1 position | $[2.0,\ 0.0]$ |
| Star 1 velocity | $[0.0,\ -0.1]$ |
| Star 2 position | $[-2.0,\ 0.0]$ |
| Star 2 velocity | Computed from momentum conservation |

Star 2's initial velocity is derived analytically from the zero-momentum condition:

$$\vec{v}_2 = -\frac{M_1}{M_2}\,\vec{v}_1$$

### What is Simulated

- **Orbital trajectories** of both stars over multiple periods, compared between `solve_ivp` (adaptive) and the midpoint method (fixed-step)
- **Phase diagram** — x-position vs x-velocity for Star 1, revealing a closed loop (periodic orbit)
- **Energy conservation** — relative drift in total mechanical energy over time, used as a proxy for numerical accuracy
- **Convergence test** — midpoint method error in Star 2's x-position vs step size, confirming second-order (O(h²)) convergence

### Why Midpoint over Euler?

1. **Higher accuracy** — the midpoint method uses the slope at the centre of each timestep rather than the start, halving the local truncation error and achieving O(h²) global accuracy vs O(h) for Euler
2. **Improved stability** — Euler's method can go unstable at step sizes where the midpoint method remains controlled, particularly in oscillatory systems like gravitational orbits

---

## Part 2 — Triple Star System

### 2a: The Figure-Eight Orbit (Stable)

The famous periodic solution discovered by Cris Moore (1993) and rigorously proved by Chenciner & Montgomery (2000): three equal-mass stars chasing each other around a shared figure-eight path indefinitely.

**Reference:** [arXiv:math/0011268](https://arxiv.org/abs/math/0011268)

| Parameter | Value |
|-----------|-------|
| $M_1 = M_2 = M_3$ | 1.0 |
| Star 1 position | $[0.97000436,\ -0.24308753]$ |
| Star 2 position | $[-0.97000436,\ 0.24308753]$ |
| Star 3 position | $[0.0,\ 0.0]$ |
| $v_1 = v_2$ | $[0.4662036850,\ 0.4323657300]$ |
| $v_3$ | $-(v_1 + v_2)$ (momentum conservation) |
| Orbital period T | 6.32591398 |

**What is simulated:**
- Trajectory plot showing all three stars tracing the figure-eight
- Phase diagram (y vs vy) for Star 1 — forms a **closed loop**, confirming periodicity
- Convergence test for midpoint integrator — confirms O(h²) accuracy

### 2b: Chaotic Three-Body System (Ejection)

A configuration in which two stars form a close binary pair and a third star intrudes, producing a chaotic gravitational scattering event. The interaction is **non-periodic and sensitive to initial conditions** — a hallmark of chaos.

| Star | Initial Position | Initial Velocity |
|------|-----------------|-----------------|
| Star 1 | $[-0.5,\ 0.0]$ | $[0.0,\ 0.6]$ |
| Star 2 | $[0.5,\ 0.0]$ | $[0.0,\ -0.6]$ |
| Star 3 (intruder) | $[0.0,\ 3.0]$ | $[0.9,\ -1.6]$ |

**What is simulated:**
- Full spatial trajectories with start/end markers — one star is visibly flung away
- Phase diagram for the ejected star — an **open, drifting curve** (non-periodic)
- Distance from origin vs time — clearly shows the moment of ejection

### Stable vs Chaotic: Phase Diagram Comparison

| System | Phase Diagram Shape | Explanation |
|--------|---------------------|-------------|
| Figure-eight (stable) | Closed loop | Motion is periodic; the star revisits the same states |
| Chaotic (ejection) | Open, outward-spiralling curve | The star gains energy and escapes; states never repeat |

In the stable system, energy and angular momentum are exchanged smoothly between bodies in a regular, repeating pattern. In the chaotic system, a close encounter transfers enough energy to one star for it to permanently escape the gravitational potential of the other two — an irreversible transition reflected in the phase plot.

---

## Part 3 — Modified Gravity

### The Modified Force Law

A correction to Newtonian gravity is introduced in which the force depends on the **relative angular momentum** $L_{ij}$ of each interacting pair:

$$\frac{d^2 x_i}{dt^2} = \sum_{j \neq i} \left[1 + \frac{3\lambda^2 L_{ij}^2}{r_{ij}^2}\right] \frac{M_j}{r_{ij}^2} \cos\theta$$

$$\frac{d^2 y_i}{dt^2} = \sum_{j \neq i} \left[1 + \frac{3\lambda^2 L_{ij}^2}{r_{ij}^2}\right] \frac{M_j}{r_{ij}^2} \sin\theta$$

where:

$$L_{ij} = \left(\dot{y}_j - \dot{y}_i\right)(x_j - x_i) - \left(\dot{x}_j - \dot{x}_i\right)(y_j - y_i)$$

and $\lambda = 0.1$ is the modification strength parameter.

This type of correction appears in post-Newtonian approximations to General Relativity, where orbital dynamics depend not just on distance but also on rotational motion.

### Implementation via Inheritance

The modified systems are implemented by **inheriting** from the Newtonian classes and overriding only the `rhs()` method:

```
StarSystem          →  ModifiedTwoBodySystem
NBodySystem (base)  →  ModifiedThreeBodySystem
```

The rest of the simulation infrastructure (integrators, energy computation, plotting) is reused without modification.

### Effect on Orbits

**Binary system:** The Newtonian system produces closed elliptical orbits. The modified system introduces **orbital precession** — the orbit rotates gradually over time rather than closing on itself, because the enhanced gravitational pull at high angular momentum shifts the periapsis on each revolution.

**Three-body figure-eight:** The figure-eight orbit is an extremely delicate periodic solution that exists only in pure Newtonian gravity. The angular-momentum correction breaks the symmetry that allows this orbit to close, causing the three stars to **drift away from the figure-eight path** after only a fraction of a period.

### Why Mercury, Not Jupiter?

The modification is best tested observationally by studying **Mercury** rather than Jupiter, for two reasons:

1. **Proximity to the Sun** — Mercury orbits deep in the Sun's gravitational well where gravitational gradients are strongest. Any correction to the force law produces a far larger and more measurable effect at short range. This is why Mercury's anomalous perihelion precession was the first observational evidence that Newton's law was incomplete.

2. **Low mass** — Jupiter's enormous inertia means small changes in the force law are washed out. Mercury is a lightweight test particle: small deviations in the gravitational law produce noticeable orbital shifts. Mercury's orbit acts as a **magnifying glass** for subtle deviations from Newtonian gravity.

---

## Numerical Methods

### `solve_ivp` (SciPy, DOP853)

- Adaptive step-size control using the Dormand–Prince 8th-order Runge–Kutta scheme
- Tight tolerances: `rtol=1e-9`, `atol=1e-12`
- Used as the high-accuracy reference solution

### Midpoint Method (RK2, custom implementation)

- Fixed step-size, explicit second-order Runge–Kutta integrator
- At each step:
  1. Compute slope $k_1 = f(t_n,\, y_n)$
  2. Estimate midpoint state: $y_{n+1/2} = y_n + \tfrac{h}{2} k_1$
  3. Update: $y_{n+1} = y_n + h \cdot f(t_n + \tfrac{h}{2},\, y_{n+1/2})$
- Global error O(h²) — confirmed by convergence tests

### Convergence Testing

Error is measured by comparing the midpoint solution at the final time against a DOP853 reference with extremely tight tolerances (`rtol=1e-13`, `atol=1e-15`). The observed order is estimated from adjacent error pairs:

$$p \approx \frac{\log(e_{n+1}/e_n)}{\log(\Delta t_{n+1}/\Delta t_n)}$$

Confirmed order ≈ 2 across both Part 1 and Part 2 tests.

---

## Classes & Architecture

```
BaseSystem
├── integrate_solve_ivp()     # Wrapper around scipy solve_ivp (DOP853)
├── integrate_midpoint()      # Custom RK2 fixed-step integrator
└── plot_energy_comparison()  # Utility: relative energy drift plot

Star
├── mass
├── position  (np.array, 2D)
└── velocity  (np.array, 2D)

StarSystem(BaseSystem)               # Two-body system
├── initial_state()
├── unpack()
├── rhs()                            # Newton's law, two-body
└── total_energy()

NBodySystem(BaseSystem)              # General N-body
├── initial_state()
├── rhs()                            # Newton's law, N-body
└── total_energy()

ModifiedTwoBodySystem(StarSystem)    # Inherits StarSystem
└── rhs()                            # Overrides with angular-momentum correction

ModifiedThreeBodySystem              # Standalone modified N-body
├── get_state()
├── rhs()                            # Modified N-body force law
└── integrate()
```

---

## Requirements

```
python >= 3.8
numpy
scipy
matplotlib
pandas
```

Install dependencies:

```bash
pip install numpy scipy matplotlib pandas
```

---

## Usage

Open the notebook and run all cells:

```bash
jupyter notebook Trisolaris_Three_Body_Problem.ipynb
```

Each part has a dedicated `main_*()` driver function that runs the simulation and generates all plots and printed output. To run individual parts:

```python
# Part 1 — Binary system
main_problem1()

# Part 2a — Figure-eight orbit
main_problem2()

# Part 2b — Chaotic ejection
main_chaotic_three_body()

# Part 3 — Modified gravity
problem3_two_body(lambda_param=0.1)
problem3_three_body(lambda_param=0.1)
```

---

## Results Summary

| Simulation | Result |
|-----------|--------|
| Binary orbit (Newtonian) | Stable closed elliptical orbit; midpoint and solve_ivp agree closely |
| Binary orbit energy drift | solve_ivp: ~10⁻¹⁰; midpoint: ~10⁻⁴ over 3 periods |
| Midpoint convergence (Part 1) | Observed order ≈ 2.0 ✓ |
| Figure-eight (3-body) | Perfectly repeating closed orbit over one full period |
| Midpoint convergence (Part 2) | Observed order ≈ 2.0 ✓ |
| Chaotic ejection | One star escapes; open phase curve confirms non-periodicity |
| Modified gravity (binary) | Orbital precession observed; orbit does not close |
| Modified gravity (figure-eight) | Figure-eight symmetry broken within one period |

---

## References

- Chenciner, A. & Montgomery, R. (2000). *A remarkable periodic solution of the three-body problem in the case of equal masses.* [arXiv:math/0011268](https://arxiv.org/abs/math/0011268)
- Moore, C. (1993). *Braids in classical dynamics.* Physical Review Letters, 70(24), 3675.
- Dormand, J.R. & Prince, P.J. (1980). *A family of embedded Runge-Kutta formulae.* Journal of Computational and Applied Mathematics, 6(1), 19–26.

---

*Inspired by Liu Cixin's* The Three-Body Problem *— where the unpredictability of three-star systems drives civilisational collapse. Here, we just simulate it.*

