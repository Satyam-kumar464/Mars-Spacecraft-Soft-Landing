# Mars Spacecraft Soft Landing Simulation

### Three-Phase Atmospheric Entry, Parachute Descent and PID-Controlled Landing Using MATLAB, Simulink and Simscape

<p align="center">
  <img src="animation/landing_animation.gif" alt="Mars spacecraft soft landing animation" width="90%">
</p>

This project presents the mathematical modelling and simulation of a spacecraft performing a controlled soft landing on Mars. The descent is divided into three phases: atmospheric entry, parachute-assisted deceleration, and final powered descent using a PID-based control system.

The project combines classical mechanics, atmospheric modelling, numerical integration, control-system design and physical-system simulation.

---

## Table of Contents

1. [Project Overview](#1-project-overview)
2. [Simulation Parameters](#2-simulation-parameters)
3. [Mathematical Modelling](#3-mathematical-modelling)
4. [Simulation Results](#4-simulation-results)
5. [Visual Results](#5-visual-results)
6. [MATLAB, Simulink and Simscape Implementation](#6-matlab-simulink-and-simscape-implementation)
7. [Landing Animation](#7-landing-animation)
8. [Repository Structure](#8-repository-structure)
9. [Software and Tools](#9-software-and-tools)
10. [Limitations and Future Improvements](#10-limitations-and-future-improvements)
11. [Technical Report](#11-technical-report)

---

## 1. Project Overview

The spacecraft begins its descent at an altitude of **80 km**, with an initial downward velocity of **1500 m/s** and an initial mass of **500 kg**.

The landing sequence consists of three phases:

1. **Phase 1 – Atmospheric Entry:** The spacecraft decelerates under body drag only.
2. **Phase 2 – Parachute Descent:** A parachute provides additional drag to reduce the spacecraft velocity.
3. **Phase 3 – Powered Descent:** After parachute and backshell separation, eight thrusters control the final descent using a PID controller.

The main objective is to achieve a touchdown velocity close to zero while respecting the available thrust and propellant limits.

| Phase | Altitude range | Active forces |
|---|---|---|
| 1. Entry | 80 km → 11.2 km | Gravity, body drag |
| 2. Parachute | 11.2 km → 2.1 km | Gravity, body drag, parachute drag |
| 3. Powered descent | 2.1 km → 0 | Gravity, body drag, thrust |

---

## 2. Simulation Parameters

| Parameter | Value |
|---|---:|
| Initial altitude | 80,000 m |
| Initial downward velocity | 1500 m/s |
| Initial spacecraft mass | 500 kg |
| Body frontal area (phases 1 and 2) | 15.96 m² |
| Body drag coefficient | 1.5 |
| Parachute deployment altitude | 11,200 m |
| Parachute diameter | 21.5 m |
| Separation altitude | 2100 m |
| Target velocity at separation | 89 m/s |
| Mass removed at separation | 100 kg |
| Mass after separation | 400 kg (300 kg dry + 100 kg propellant) |
| Number of thrusters | 8 |
| Maximum thrust per thruster | 3100 N |
| Total maximum thrust | 24,800 N |
| Specific impulse | 225 s |
| Powered-phase frontal area | 4.0 m² |

---

## 3. Mathematical Modelling

Altitude **h** is positive upward. Velocity **v** is the downward speed.

### 3.1 Mars Gravity and Atmosphere

Gravity follows the inverse-square law, with μ = G·M:

```text
g(h) = μ / (R + h)²
```

Atmospheric density is interpolated from tabulated data using PCHIP on ln ρ, which keeps the density positive:

```text
ρ(h) = exp( PCHIP( hᵢ, ln ρᵢ ; h ) )
```

Aerodynamic drag:

```text
D = ½ · ρ(h) · C_d · A · v²
```

### 3.2 Phase 1 – Atmospheric Entry

Only body drag acts on the vehicle:

```text
dv/dt = g − D/m
dh/dt = −v
```

Dividing by dh/dt = −v gives equations with altitude as the independent variable. They are integrated with `ode45`, and elapsed time comes out of the same integration:

```text
dv/dh = (D/m − g) / v
dt/dh = −1 / v
```

### 3.3 Phase 2 – Parachute Descent

The parachute adds drag area, so the total drag is:

```text
D₂ = ½ · ρ · ( C_d1·A₁ + C_dp·A_p ) · v²
```

The effective parachute coefficient C_dp is calibrated with `fzero` so that v = 89 m/s at h = 2100 m. The result is **C_dp = 0.0482906**. This is a calibrated effective value, not a measured parachute coefficient.

### 3.4 Phase 3 – Powered Descent and PID Control

**Equations of motion** (thrust T acts upward):

```text
dv/dt = g − D/m − T/m
dh/dt = −v
dm/dt = −T / (Isp · gₑ)
```

where gₑ = 9.80665 m/s² is standard Earth gravity, used only in the specific-impulse definition.

**Reference velocity** (constant deceleration, reaching zero speed at the ground):

```text
v_ref(h) = √( v_td² + 2 · a_ref · h )
```

With v_td = 0 and v_ref(h_sep) = 89 m/s:

```text
a_ref = 89² / (2 · 2100) = 1.886 m/s²
t₃    = v_target / a_ref ≈ 47.2 s
```

**Feed-forward deceleration:**

```text
a_req = ( v² − v_td² ) / ( 2 · max(h, h_ε) )        h_ε = 10⁻³ m
```

**PID controller** with a filtered derivative, acting on the velocity error e = v − v_ref:

```text
u_PID = Kp·e + Ki·∫e dt + Kd·N·(e − x_f)
dx_f/dt = N·(e − x_f)
```

**Thrust command:**

```text
T_raw = m·g − D + m·( u_PID + a_req )
T     = min( max(T_raw, 0), T_max )
```

Thrust is set to zero when the dry mass is reached.

**Controller gains:**

| Gain | Value |
|---|---:|
| Kp | 0.1 |
| Ki | 0.005 |
| Kd | 0.02 |
| Derivative filter coefficient N | 100 |

The gains come from a local error model with a chosen natural frequency of 0.07 rad/s and damping ratio of 0.85. The full nonlinear simulation is then used to check the response, thrust limits and propellant use.

### 3.5 Local Linear Model

Linearising the drag about an operating speed v₀ gives the local thrust-to-altitude transfer function:

```text
δH(s) / δT(s) = 1 / ( m · s · (s + a) )
a = ρ · C_d · A · v₀ / m
```

At separation, a ≈ 0.0172 s⁻¹, so the plant is close to a double integrator.

---

## 4. Simulation Results

The MATLAB simulation produces the following results:

| Result | Value |
|---|---:|
| Peak speed in phase 1 | 1542.1 m/s |
| Velocity at parachute deployment | 420.085 m/s |
| Calibrated parachute coefficient | 0.0482906 |
| Velocity at separation | 89.000 m/s |
| Powered descent duration | 47.18 s |
| Total descent time | 164.27 s |
| Touchdown velocity | 0.037 m/s |
| Initial thrust at separation | 1938 N |
| Maximum commanded thrust | 2045 N |
| Propellant consumed | 43.08 kg |
| Propellant remaining | 56.92 kg |
| Final spacecraft mass | 356.92 kg |

These values are from the MATLAB simulation, under the assumptions described in the technical report.

---

## 5. Visual Results

### 5.1 Mars Atmospheric Density

![Mars Atmospheric Density](graphs/density_profile.png)

### 5.2 Complete Descent – Velocity vs Altitude

![Velocity vs Altitude](graphs/v_h.png)

### 5.3 Complete Descent – Velocity vs Time

![Velocity vs Time](graphs/v_t.png)

### 5.4 Powered Descent – Actual vs Reference Velocity

![Powered Descent Velocity](graphs/phase3_v.png)

### 5.5 Powered Descent – Thrust Profile

![Powered Descent Thrust](graphs/phase3_thrust.png)

Additional plots, including altitude, drag, mass, temperature and pressure, are in the `graphs` directory.

---

## 6. MATLAB, Simulink and Simscape Implementation

The project uses three simulation approaches.

### MATLAB

- Numerical modelling using `ode45`.
- Atmospheric property interpolation (PCHIP).
- Parachute coefficient calibration using `fzero`.
- PID-based powered descent control.
- Result plotting and animation.

### Simulink

- Block-diagram implementation of the complete descent.
- Altitude-based phase-selection logic.
- Velocity, altitude and mass integration.
- PID controller and thrust saturation.

![Simulink Model](graphs/simulink_pdf.png)

### Simscape

- Translational physical-system implementation.
- A fixed reference mass driven by an equivalent force, calculated in Simulink from the true (changing) mass:

```text
F_source = M_ref · ( g − (D + T) / m_true )
```

- Motion sensing and physical signal conversion.

![Simscape Model](graphs/simscape_pdf.png)

The three implementations are included as separate modelling approaches. Numerical equivalence should be assessed using their logged simulation outputs.

---

## 7. Landing Animation

The animation is shown at the top of this page and plays automatically. It is generated by the MATLAB script: a lander falls toward the Martian surface while five live graphs are drawn from the same simulation data.

### What the animation shows

| Panel | Content |
|---|---|
| Scene (left) | Lander descending, parachute opening at 11.2 km and being released at 2.1 km, thruster flame growing with the commanded thrust |
| Altitude vs time | Altitude falling to zero |
| Velocity vs time | Deceleration through all three phases |
| Velocity vs altitude | Descent profile; speed approaches zero at h = 0 |
| Thrust vs time | Thruster command during powered descent |
| Mass vs time | Mass drop at separation, then propellant burn |
| Telemetry | Phase, time, altitude, velocity, thrust, mass and propellant used |

In each graph, the full path is shown faintly in the background and the live trace is drawn on top as the lander moves. The vertical scale of the scene is compressed so that the final 2.1 km of powered descent stays readable.

> **Note:** the orange glow during entry is a visual effect only. Heating is not modelled in this project.

### How to run it

1. Open the main MATLAB script.
2. Set `runAnimation = true` at the top of the script.
3. Run the script. The animation starts after the simulation and plots finish.

Playback speed is controlled by `playSpeed = [entry parachute powered]`, which gives simulated seconds per real second. To export the animation, set `saveVideo = true` for an MP4 file (`mars_landing.mp4`) or `saveGif = true` for the GIF used in this README.

Requires MATLAB R2019b or newer (`tiledlayout`).

---

## 8. Repository Structure

```text
Mars-Spacecraft-Soft-Landing/
│
├── README.md
│
├── MATLAB/
│   └── Main MATLAB scripts and supporting functions
│
├── Simulink/
│   └── simulink_calc.slx
│
├── graphs/
│   ├── density_profile.png
│   ├── h_t.png
│   ├── phase3_drag.png
│   ├── phase3_thrust.png
│   ├── phase3_v.png
│   ├── phase3_V_h.png
│   ├── phase3mass.png
│   ├── simscape_pdf.png
│   ├── simulink_pdf.png
│   ├── T&P.png
│   ├── v_h.png
│   └── v_t.png
│
├── animation/
│   └── landing_animation.gif
│
├── report/
│   └── report.pdf
│
└── .gitignore
```

---

## 9. Software and Tools

- MATLAB R2026a
- Simulink
- Simscape
- MATLAB `ode45` numerical solver and `fzero` root finder
- PID controller with filtered derivative
- Numerical interpolation (PCHIP)

---

## 10. Limitations and Future Improvements

The current model considers one-dimensional vertical motion with simplified aerodynamic and propulsion models. It uses constant drag coefficients within each phase and does not model parachute opening shock, thruster dynamics, sensor noise or heating. The results demonstrate the modelling and control approach and do not establish flight readiness.

Possible future improvements include:

- Three-dimensional trajectory modelling.
- Mach-dependent drag and more detailed atmospheric models.
- Thruster dynamics and attitude control.
- Sensor modelling and navigation.
- Robust PID tuning and gain scheduling.
- Propellant-optimal landing guidance.
- Monte Carlo analysis under uncertain atmospheric conditions.

---

## 11. Technical Report

The complete technical report, including derivations, model diagrams, simulation plots and detailed discussion, is available in the [`report`](report/) directory.

---

## Author

**Satyam Kumar**  
B.Tech Mechanical Engineering  
Indian Institute of Technology Mandi

**Project Focus:** Aerospace Modelling, Dynamics, MATLAB Simulation and Control Systems.
