# **PropArt: 100 N HTP/RP-1 Bipropellant Thruster**
 
This repository contains the preliminary design and blowdown simulation of a 100 N bipropellant thruster burning RP-1 with 87.5% hydrogen peroxide (HTP). It was developed as the team project of the **Space Propulsion** course at Politecnico di Milano (A.Y. 2021-22).
 
**Team:** eight students. I was the Lead System Engineer, responsible for coordinating the team and verifying the technical results of each subsystem analysis.
 
## Design brief
 
| Item | Value |
|---|---|
| Thrust | 100 N in vacuum |
| Propellants | RP-1 / H2O2 87.5% (HTP) |
| Feed system | Helium blowdown, no pressure regulator (open/close valve and check valve per line) |
| Nominal chamber pressure | 20 bar |
| Nozzle expansion ratio | 80 |
| Firing time | 100 s |
| Thrust decay limit | No more than 50% of the initial thrust over the firing |
| Manufacturing | Chamber and injector plate in Inconel 718 (additive manufacturing); pipes and tanks in AISI 316 |
 
## Approach
 
1. **Nozzle and chamber sizing.** Ideal rocket relations at the nominal point, with combustion properties from NASA CEA. The bell nozzle has the same length as a 15° cone, and its divergence loss is included through the λ factor. The chamber uses a characteristic length of 1.63 m, longer than tabulated values because propellant vaporisation is not modelled.
2. **Feed system.** Each line accounts for distributed losses (Colebrook friction factor), concentrated losses, the injector pressure drop, and catalogue pressure-drop curves for the valves. The oxidizer line also includes the regenerative cooling jacket. The initial tank pressures are the values that deliver 20 bar in the chamber.
3. **Blowdown simulation.** The helium ullage expands adiabatically. At each 0.1 s step, `fsolve` finds the chamber pressure and both propellant mass flows from the c* relation and the pressure balance of each line. c* is then updated from CEA tables interpolated at the new chamber pressure and mixture ratio. The initial mixture ratio (7.5) is set above stoichiometric (7.07), because the mixture ratio drifts downwards during the blowdown.
4. **Injector design.** The injector is a 1-on-1 unlike impinging doublet with short-tube orifices and a conical entrance. It is sized for a pressure drop of 20% of the chamber pressure, and the impingement angles come from a momentum balance.
5. **Manufacturing uncertainty.** A Monte Carlo analysis propagates the tolerance on the additively manufactured orifice diameters (σ = 60 µm) to the thrust at ignition.
 
## Key results
 
**Design point**
 
| Parameter | Value |
|---|---|
| Throat / exit diameter | 5.55 mm / 49.6 mm |
| Chamber diameter / length | 16.2 mm / 190 mm |
| Engine length (chamber and nozzle) | 281 mm |
| Propellant mass flow | 30.0 g/s (RP-1 3.5 g/s, HTP 26.5 g/s) |
| Vacuum specific impulse | 341 s |
| Characteristic velocity | 1612 m/s |
| Initial tank pressure | 27.0 bar (RP-1), 28.0 bar (HTP) |
| Injector orifice diameter | 0.50 mm (RP-1), 1.20 mm (HTP) |
 
**Blowdown over 100 s**
 
| Quantity | Start | End |
|---|---|---|
| Chamber pressure | 20.0 bar | 14.4 bar |
| Thrust | 100.3 N | 59.9 N (40% decay, within the 50% limit) |
| Specific impulse | 341 s | 264 s |
| Mixture ratio | 7.5 | 4.1 |
 
The engine consumes 0.42 kg of RP-1 and 2.19 kg of HTP over the firing.
 
![Thrust and specific impulse during the firing](results/thrust_and_isp.png)
 
| Chamber pressure | Mixture ratio |
|---|---|
| ![Chamber pressure](results/chamber_pressure.png) | ![Mixture ratio](results/mixture_ratio.png) |
 
**Monte Carlo on injector tolerances (10,000 cases):** the mean thrust converges to 99.9 N, with a standard deviation of 2.5 N.
 
| Mean thrust | Standard deviation |
|---|---|
| ![Monte Carlo mean thrust](results/monte_carlo_mean_thrust.png) | ![Monte Carlo standard deviation](results/monte_carlo_thrust_std.png) |
 
## Repository structure
 
```
propart-100N-bipropellant-engine/
├── main.m                      sizing, blowdown simulation and injector design
├── monte_carlo_injectors.m     Monte Carlo analysis of orifice tolerances
├── src/
│   ├── feed_line_losses.m      pressure losses from tank to chamber
│   ├── cooling_channel_losses.m  pressure loss in the regenerative cooling jacket
│   ├── cea_properties.m        interpolation of the CEA tables
│   └── moody.m                 Colebrook friction factor
├── data/cea/                   CEA tables (Tc, c*, cp, molar mass vs Pc and OF)
└── results/                    figures shown in this README
```
 
## How to run
 
The code was written in MATLAB R2021a–R2022b. It needs the Optimization Toolbox, and the Monte Carlo script also needs the Statistics and Machine Learning Toolbox.
 
1. Open the repository folder in MATLAB.
2. Run `main.m`. It prints the design-point values and a blowdown summary, and it opens the time histories.
3. Run `monte_carlo_injectors.m` for the tolerance analysis (a few minutes, 10,000 nonlinear solves).
 
## Assumptions and limitations
 
- The CEA tables cover mixture ratios from 6 to 7.7 and chamber pressures from 10 to 20 bar. The mixture ratio falls below 6 after about 24 s, so for the rest of the firing the combustion properties are linearly extrapolated.
- Inside the time loop, the exhaust velocity uses the nominal molar mass, while c* uses the interpolated one. Using the interpolated molar mass in both places raises the end-of-burn thrust by about 6%, so the thrust curve above is conservative.
- Both tanks hold the same helium mass, but the oxidizer line expels about three times the propellant volume of the fuel line. Its tank pressure therefore decays faster, which causes the mixture ratio drift. Sizing each ullage in proportion to its propellant volume would reduce the drift, at the cost of a larger oxidizer tank.
- Concentrated losses are assumed equal to 10% of the tank pressure. The Monte Carlo analysis uses frozen gas properties at ignition.
 
## Notes on this version
 
The original code was written as MATLAB Live Scripts. For this repository it was converted to plain scripts and functions, and two coding errors were corrected after submission:
 
- In the cooling-jacket loss, the cosine of the half-angles is now evaluated in degrees (previously in radians).
- Distributed pipe losses are now converted from head to pressure.
 
Both corrections change the end-of-burn thrust by less than 0.1 N. The figures in `results/` come from the submitted version.
 
## Credits
 
- `src/moody.m` is adapted from G. Recktenwald, *Numerical Methods with MATLAB*.
- The combustion properties were computed with NASA CEA (Chemical Equilibrium with Applications).
