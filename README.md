# Atmosphere & Energy Balance Explorer

An interactive scientific computing project for exploring fundamental atmospheric physics and planetary energy balances through mathematical models, numerical simulations, and visualizations.

The project is part of a broader meteorology learning path. Its emphasis is on understanding physical mechanisms, validating numerical methods against analytical solutions, and exploring the limitations of idealized models rather than producing operational weather forecasts.

## Modules

| Module | Focus | Status |
| --- | --- | --- |
| M0 – Project Setup | Python package, development environment, Streamlit entry point | Complete |
| M1 – Hydrostatic Atmosphere | Vertical temperature, pressure, and density profiles | In progress |
| M2 – Moist Atmosphere | Specific humidity and virtual temperature | Planned |
| M3 – Radiation & Planetary Energy Balance | Thermal radiation, absorption, radiative equilibrium and feedbacks | Planned |
| M4 – Greenhouse Effect & Multilayer Atmosphere | Radiative transfer between idealized layers and temperature dynamics | Planned |

**Current milestone:** M1.1 completed — reusable constant, linear, and piecewise linear profile functions, including input validation and automated tests.

## Technology Stack

- Python 3.12+
- NumPy and SciPy for scientific computing
- Streamlit and Plotly for interactive visualization
- pytest for automated testing

The scientific model library is independent of the user interface. Physical relations are represented primarily by pure functions, with typed data structures used where appropriate. Internal model calculations use SI units.

## Getting Started

From the repository root, create and activate a virtual environment:

```bash
python3.12 -m venv .venv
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

Run the automated tests:

```bash
python -m pytest
```

## Project Structure

```text
src/atmosphere/  # Scientific model library
app/             # Streamlit application
tests/           # Automated tests
docs/            # Mathematical specification and software architecture
```

## Development Approach

Each module is developed incrementally: mathematical formulation, implementation, automated validation, interactive visualization, and scientific experiments. Planned models will be validated against analytical reference solutions, physical conservation laws, and limiting cases.

This project is under active development. The models are idealized and intended for educational and scientific exploration.
