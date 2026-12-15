
# AE 370 - Group Project 2

## Aircraft Wake Turbulence Modeling

University of Illinois Urbana-Champaign  
Aerospace Numerical Methods | Fall 2026  
Dr. Andres Goza

### Group Members
- Pablo Hernandez
- Liam Riebensahm
- Nathan Vattana
- Ryan Veleker

## Project Overview

This project investigates the effects of atmospheric diffusivity and initial vortex conditions on aircraft wake turbulence persistence. The radial vorticity diffusion equation is solved using second-order finite differences and Crank-Nicolson time integration.

## Repository Contents

- `AE370_Project2.ipynb`: Numerical solver, analytical validation, spatial and temporal convergence studies, domain sensitivity study, and simulation parameter verification.

## Dependencies

- Python 3
- NumPy
- SciPy
- Matplotlib

## Running the Code

1. Open the notebook in Google Colab.
2. Select Runtime > Run all.
3. The numerical results and figures will be generated automatically.

## Numerical Verification

| Test | Result |
|---|---|
| Relative analytical validation error | 0.09588% |
| Spatial convergence order | 1.9748 |
| Temporal convergence order | 1.9988 |

## Recommended Simulation Parameters

- Radial grid spacing: 0.125 m
- Time step: 0.05 s
- Outer radial boundary: 300 m
- Simulation duration: 300 s
