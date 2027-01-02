# Atmosphere & Energy Balance Explorer

An interactive scientific computing project for exploring fundamental
atmospheric physics and planetary energy balances through mathematical
models, numerical simulations, and visualizations.

The project is part of a broader meteorology learning path. Its emphasis
is on understanding physical mechanisms, validating numerical methods
against analytical solutions, and exploring the limitations of idealized
models rather than producing operational weather forecasts.

## Application Preview

### Hydrostatic Atmosphere

Explore vertical temperature, pressure and density profiles
with configurable atmospheric parameters.

![Hydrostatic atmosphere explorer](docs/images/hydrostatic-profiles.png)

### Numerical Solver Comparison

Compare analytical solutions, numerical quadrature and ODE
integration, including their numerical deviations.

![Numerical solver comparison](docs/images/solver-comparison.png)

## Project Status

**Current milestone:** M1 – Hydrostatic Atmosphere completed.

**Automated tests:** 178 passing tests at the completion of M1.

| Module | Focus | Status |
| --- | --- | --- |
| M0 – Project Setup | Package structure, development environment and Streamlit | Complete |
| M1 – Hydrostatic Atmosphere | Vertical temperature, pressure and density profiles | Complete |
| M2 – Moist Atmosphere | Specific humidity and virtual temperature | Planned |
| M3 – Radiation & Planetary Energy Balance | Thermal radiation, absorption, radiative equilibrium and feedbacks | Planned |
| M4 – Greenhouse Effect & Multilayer Atmosphere | Radiative transfer between idealized layers and temperature dynamics | Planned |

## Implemented Features

### M1 – Hydrostatic Atmosphere

Explore the vertical structure of a dry atmosphere in hydrostatic
equilibrium using configurable temperature profiles and different
mathematical solution methods.

#### Temperature Profiles

- Isothermal temperature profile
- Linear temperature profile with configurable lapse rate
- Piecewise linear two-layer temperature profile
- Support for temperature inversions and isothermal layers
- Validation of physical and mathematical input constraints

#### Analytical and Numerical Methods

- Analytical barometric solutions for isothermal and linear profiles
- Numerical quadrature of the hydrostatic integral
- Numerical solution of the hydrostatic ordinary differential equation
- Root finding for the half-pressure height
- Numerical integration of atmospheric density

#### Physical Diagnostics

- Vertical pressure and density profiles
- Local pressure scale height
- Pressure and density gradients
- Half-pressure height
- Cumulative atmospheric column mass
- Hydrostatic consistency checks using pressure differences and
  independent density integration

#### Interactive Visualization

- Configurable atmospheric parameters through Streamlit
- Interactive vertical profiles using Plotly
- Comparison of analytical and numerical pressure solutions
- Visualization of absolute and relative solver deviations through
  summary metrics and relative deviation profiles

#### Scientific Experiments

The explorer allows users to investigate questions such as:

- How does temperature affect the vertical pressure distribution?
- Under which conditions does atmospheric density increase with altitude?
- How do temperature inversions affect pressure and density profiles?
- How does a change in temperature gradient influence the regularity
  of atmospheric profiles?
- How accurately do numerical solvers reproduce analytical solutions?

## Technology Stack

- Python 3.11+
- NumPy
- SciPy
- Streamlit
- Plotly
- pytest
- setuptools

## Software Architecture

The scientific model library is independent of the user interface.

The architecture follows a primarily functional approach, using
dataclasses for structured model results where appropriate.

Key principles:

- Separation of physical models and visualization
- Reusable mathematical profile functions
- Consistent use of SI units within the model layer
- Explicit input validation
- Reproducible numerical experiments
- Automated testing against analytical reference solutions

## Getting Started

From the repository root, create and activate a virtual environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
```

Install the project and its development dependencies:

```bash
python -m pip install -e ".[app,dev]"
```

Launch the Streamlit application:

```bash
python -m streamlit run app/main.py
```

## Testing

Run the complete test suite:

```bash
python -m pytest
```

The tests cover:

- Physical constants
- Mathematical profile functions
- Input validation and boundary conditions
- Analytical reference solutions
- Numerical solver agreement
- Physical consistency relations
- Structured model results

## Project Structure

```text
atmosphere-energy-balance-explorer/
├── app/
│   ├── main.py
│   └── pages/
│       └── hydrostatics.py
├── src/
│   └── atmosphere/
│       ├── constants.py
│       ├── profiles.py
│       ├── validation.py
│       └── models/
│           ├── hydrostatics.py
│           └── hydrostatic_results.py
├── tests/
├── docs/
├── pyproject.toml
└── README.md
```

## Development Approach

Each module is developed incrementally:

1. Mathematical formulation
2. Physical model implementation
3. Numerical methods
4. Automated validation
5. Interactive visualization
6. Scientific experiments

Analytical reference solutions, conservation laws, limiting cases
and numerical consistency checks form the basis of model validation.

## Scope and Limitations

This project is under active development.

The implemented models deliberately simplify atmospheric physics
to make fundamental physical and mathematical relationships accessible.

The explorer is intended for educational and scientific exploration,
not operational weather forecasting or quantitative climate prediction.