import numpy as np
import streamlit as st
import plotly.graph_objects as go

from plotly.subplots import make_subplots

from atmosphere.profiles import (
    constant_profile,
    linear_profile,
)

from atmosphere.models import hydrostatics
from atmosphere.models.hydrostatic_results import (
    build_hydrostatic_result,
)

st.set_page_config(
    page_title="Hydrostatic Atmosphere",
    page_icon="🌍",
    layout="wide"
)

st.title("Hydrostatic Atmosphere")

st.caption(
    "Explore vertical pressure, temperature and density "
    "profiles in a dry hydrostatic atmosphere."
)

with st.sidebar:
    st.header("Model parameters")

    profile_type = st.selectbox(
        "Temperature profile",
        ["Isothermal", "Linear"]
    )

    surface_temperature = st.number_input(
        "Surface temperature (K)",
        min_value=200.0,
        max_value=350.0,
        value=288.15
    )

    surface_pressure_hpa = st.number_input(
        "Surface pressure (hPa)",
        min_value=800.0,
        max_value=1200.0,
        value=1013.25
    )

    if profile_type == "Linear":
        lapse_rate_km = st.slider(
            "Lapse rate (K/km)",
            min_value=-10.0,
            max_value=50.0,
            value=6.5,
            step=0.5
        )
    else:
        lapse_rate_km = 0.0

    max_altitude_km = st.slider(
        "Maximum altitude (km)",
        min_value=1,
        max_value=20,
        value=10
    )

    solver_type = st.selectbox(
        "Pressure solver",
        ["Analytical", "Quadrature", "ODE"]
    )

# Convert UI parameters to SI units.
surface_pressure = surface_pressure_hpa * 100
lapse_rate = lapse_rate_km / 1000
max_altitude = max_altitude_km * 1000

altitude = np.linspace(0, max_altitude, 201)

# Construct temperature profile and its derivative.
if profile_type == "Isothermal":
    temperature_profile = constant_profile(
        surface_temperature
    )
else:
    temperature_profile = linear_profile(
        surface_temperature,
        -lapse_rate
    )

temperature_gradient_profile = constant_profile(
    -lapse_rate
)

if solver_type == "Analytical":

    if profile_type == "Isothermal":
        def pressure_profile(z):
            return hydrostatics.isothermal_pressure(
                z, surface_pressure, surface_temperature
            )

    else:
        def pressure_profile(z):
            return hydrostatics.linear_temperature_pressure(
                z,
                surface_pressure,
                surface_temperature,
                lapse_rate
            )

elif solver_type == "Quadrature":

    def pressure_profile(z):
        return hydrostatics.hydrostatic_pressure_quadrature(
            z, surface_pressure, temperature_profile
        )

else:

    def pressure_profile(z):
        return hydrostatics.hydrostatic_pressure_ode(
            z, surface_pressure, temperature_profile
        )
        
try:
    result = build_hydrostatic_result(
        altitude,
        surface_pressure,
        temperature_profile,
        pressure_profile,
        temperature_gradient_profile=temperature_gradient_profile
    )

except (ValueError, RuntimeError) as error:
    st.error(str(error))
    st.stop()
    
col1, col2, col3, col4 = st.columns(4)

col1.metric(
    "Surface density",
    f"{result.density[0]:.3f} kg/m³"
)

col2.metric(
    "Surface scale height",
    f"{result.pressure_scale_height[0] / 1000:.2f} km"
)

half_height = result.half_pressure_height

col3.metric(
    "Half-pressure height",
    f"{half_height / 1000:.2f} km"
    if half_height is not None
    else "Not reached"
)

col4.metric(
    "Column mass",
    f"{result.column_mass[-1]:.0f} kg/m²"
)

st.divider()

altitude_km = result.altitude / 1000

fig = make_subplots(
    rows=1,
    cols=3,
    shared_yaxes=True,
    subplot_titles=[
        "Temperature",
        "Pressure",
        "Density"
    ]
)

fig.add_trace(
    go.Scatter(
        x=result.temperature,
        y=altitude_km,
        mode="lines",
        line=dict(color="#D97706", width=3)
    ),
    row=1, col=1
)

fig.add_trace(
    go.Scatter(
        x=result.pressure / 100,
        y=altitude_km,
        mode="lines",
        line=dict(color="#0284C7", width=3)
    ),
    row=1, col=2
)

fig.add_trace(
    go.Scatter(
        x=result.density,
        y=altitude_km,
        mode="lines",
        line=dict(color="#0D9488", width=3)
    ),
    row=1, col=3
)

fig.update_xaxes(title_text="Temperature (K)", row=1, col=1)
fig.update_xaxes(title_text="Pressure (hPa)", row=1, col=2)
fig.update_xaxes(title_text="Density (kg/m³)", row=1, col=3)

fig.update_yaxes(title_text="Altitude (km)", row=1, col=1)

fig.update_layout(
    height=500,
    showlegend=False
)

st.plotly_chart(fig)

st.header("Hydrostatic consistency")

mass_pressure = result.column_mass[-1]
mass_density = result.integrated_column_mass

absolute_error = abs(mass_pressure - mass_density)
relative_error = absolute_error / mass_pressure

col1, col2, col3 = st.columns(3)

col1.metric(
    "Mass from pressure",
    f"{mass_pressure:.4f} kg/m²"
)

col2.metric(
    "Mass from density",
    f"{mass_density:.4f} kg/m²"
)

col3.metric(
    "Relative deviation",
    f"{relative_error:.3e}"
)

st.latex(
    r"\int_0^{z_{\max}}\rho(z)\,dz"
    r"=\frac{p_0-p(z_{\max})}{g}"
)