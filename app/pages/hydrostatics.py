import numpy as np
import streamlit as st
import plotly.graph_objects as go

from plotly.subplots import make_subplots

from atmosphere.profiles import (
    constant_profile,
    linear_profile,
    two_layer_temperature_gradient_profile,
    two_layer_temperature_profile,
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
        ["Isothermal", "Linear", "Piecewise linear"]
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

    max_altitude_km = st.slider(
        "Maximum altitude (km)",
        min_value=1,
        max_value=20,
        value=10
    )

    # Convert common parameters to SI units.
    surface_pressure = surface_pressure_hpa * 100
    max_altitude = max_altitude_km * 1000

    # Construct profile-specific callables.
    try:
        if profile_type == "Isothermal":
            temperature_profile = constant_profile(
                surface_temperature
            )

            temperature_gradient_profile = constant_profile(0.0)

            analytical_pressure_profile = lambda z: (
                hydrostatics.isothermal_pressure(
                    z,
                    surface_pressure,
                    surface_temperature
                )
            )

        elif profile_type == "Linear":
            lapse_rate_km = st.number_input(
                "Lapse rate (K/km)",
                value=6.5
            )

            lapse_rate = lapse_rate_km / 1000

            temperature_profile = linear_profile(
                surface_temperature,
                -lapse_rate
            )

            temperature_gradient_profile = constant_profile(
                -lapse_rate
            )

            if temperature_profile(max_altitude) <= 0:
                raise ValueError(
                    "Temperature must be positive at all altitudes."
                )

            analytical_pressure_profile = lambda z: (
                hydrostatics.linear_temperature_pressure(
                    z,
                    surface_pressure,
                    surface_temperature,
                    lapse_rate
                )
            )

        elif profile_type == "Piecewise linear":
            transition_altitude_km = st.number_input(
                "Transition altitude (km)",
                value=5.0
            )

            lower_lapse_rate_km = st.number_input(
                "Lower layer lapse rate (K/km)",
                value=6.5
            )

            upper_lapse_rate_km = st.number_input(
                "Upper layer lapse rate (K/km)",
                value=0.0
            )

            transition_altitude = transition_altitude_km * 1000
            lower_lapse_rate = lower_lapse_rate_km / 1000
            upper_lapse_rate = upper_lapse_rate_km / 1000

            temperature_profile = two_layer_temperature_profile(
                surface_temperature,
                transition_altitude,
                max_altitude,
                lower_lapse_rate,
                upper_lapse_rate
            )

            temperature_gradient_profile = (
                two_layer_temperature_gradient_profile(
                    transition_altitude,
                    lower_lapse_rate,
                    upper_lapse_rate
                )
            )

            analytical_pressure_profile = None

    except ValueError as error:
        st.error(str(error))
        st.stop()

altitude = np.linspace(0, max_altitude, 201)

pressure_solvers = {
    "Quadrature": lambda z: (
        hydrostatics.hydrostatic_pressure_quadrature(
            z,
            surface_pressure,
            temperature_profile
        )
    ),
    "ODE": lambda z: (
        hydrostatics.hydrostatic_pressure_ode(
            z,
            surface_pressure,
            temperature_profile
        )
    )
}

if analytical_pressure_profile is not None:
    pressure_solvers = {
        "Analytical": analytical_pressure_profile,
        **pressure_solvers
    }

solver_type = st.sidebar.selectbox(
    "Pressure solver",
    list(pressure_solvers.keys())
)

pressure_profile = pressure_solvers[solver_type]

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

st.header("Diagnostic profiles")

diagnostic_fig = make_subplots(
    rows=1,
    cols=4,
    shared_yaxes=True,
    subplot_titles=[
        "Pressure scale height",
        "Pressure gradient",
        "Density gradient",
        "Column mass"
    ]
)

diagnostic_profiles = [
    (
        result.pressure_scale_height / 1000,
        "Scale height (km)",
        "#8B5CF6"
    ),
    (
        result.pressure_gradient,
        "Pressure gradient (Pa/m)",
        "#0284C7"
    ),
    (
        result.density_gradient,
        "Density gradient (kg/m⁴)",
        "#0D9488"
    ),
    (
        result.column_mass,
        "Column mass (kg/m²)",
        "#D97706"
    )
]

for col, (values, axis_title, color) in enumerate(
    diagnostic_profiles,
    start=1
):
    if values is not None:
        diagnostic_fig.add_trace(
            go.Scatter(
                x=values,
                y=altitude_km,
                mode="lines",
                line=dict(color=color, width=3)
            ),
            row=1,
            col=col
        )

    diagnostic_fig.update_xaxes(
        title_text=axis_title,
        row=1,
        col=col
    )

diagnostic_fig.update_yaxes(
    title_text="Altitude (km)",
    row=1,
    col=1
)

# Zero reference line for the density gradient.
diagnostic_fig.add_vline(
    x=0,
    row=1,
    col=3,
    line_dash="dash",
    line_color="gray"
)

diagnostic_fig.update_xaxes(
    tickformat=".1e",
    row=1,
    col=3
)

diagnostic_fig.update_layout(
    height=500,
    showlegend=False
)

st.plotly_chart(diagnostic_fig)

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

st.header("Solver comparison")

if st.checkbox("Compare pressure solvers", value=False):

    pressure_results = {
        name: (
            result.pressure
            if name == solver_type
            else solver(result.altitude)
        )
        for name, solver in pressure_solvers.items()
    }

    reference_name = (
        "Analytical"
        if "Analytical" in pressure_results
        else "Quadrature"
    )

    reference_pressure = pressure_results[reference_name]
    
    comparison_fig = make_subplots(
        rows=1,
        cols=2,
        shared_yaxes=True,
        subplot_titles=[
            "Pressure profiles",
            "Relative deviation"
        ]
    )

    solver_colors = {
        "Analytical": "#0284C7",
        "Quadrature": "#D97706",
        "ODE": "#0D9488"
    }

    comparison_metrics = []
    print("Profile:", profile_type)
    print("Selected solver:", solver_type)
    print("Reference solver:", reference_name)
    print("Altitude shape:", np.shape(altitude_km))

    for name, pressure in pressure_results.items():
        print(
            name,
            type(pressure),
            np.shape(pressure)
        )
    for name, pressure in pressure_results.items():

        color = solver_colors[name]

        comparison_fig.add_trace(
            go.Scatter(
                x=pressure / 100,
                y=altitude_km,
                mode="lines",
                name=name,
                legendgroup=name,
                line=dict(color=color, width=2)
            ),
            row=1,
            col=1
        )

        if name == reference_name:
            continue

        absolute_error = np.abs(
            pressure - reference_pressure
        )

        relative_error = (
            absolute_error / reference_pressure
        )

        comparison_fig.add_trace(
            go.Scatter(
                x=relative_error,
                y=altitude_km,
                mode="markers",
                name=name,
                legendgroup=name,
                showlegend=False,
                marker=dict(
                    color=color,
                    size=4
                )
            ),
            row=1,
            col=2
        )

        comparison_metrics.append({
            "Solver": name,
            "Max. absolute deviation (Pa)": (
                f"{np.max(absolute_error):.3e}"
            ),
            "Max. relative deviation": (
                f"{np.max(relative_error):.3e}"
            )
        })

    comparison_fig.update_xaxes(
        title_text="Pressure (hPa)",
        row=1,
        col=1
    )

    comparison_fig.update_xaxes(
        title_text="Relative deviation",
        tickformat=".1e",
        row=1,
        col=2
    )

    comparison_fig.update_yaxes(
        title_text="Altitude (km)",
        row=1,
        col=1
    )

    comparison_fig.update_layout(height=500)

    st.plotly_chart(comparison_fig)

    st.caption(f"Reference solution: {reference_name}")

    st.dataframe(
        comparison_metrics,
        hide_index=True
    )
    