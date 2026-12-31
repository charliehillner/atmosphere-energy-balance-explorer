import streamlit as st

st.set_page_config(
    page_title="Atmosphere & Energy Balance Explorer",
    page_icon="🌍",
    layout="wide",
)

st.title("Atmosphere & Energy Balance Explorer")

st.markdown("""
An interactive scientific application for exploring
fundamental atmospheric processes and planetary energy balances.
""")

st.divider()

st.header("Modules")
st.subheader("Modules")

st.page_link(
    "pages/hydrostatics.py",
    label="M1 – Hydrostatic Atmosphere",
    icon="🌍"
)

col1, col2 = st.columns(2)

with col1:
    st.subheader("M1 – Hydrostatic Atmosphere")
    st.write("Explore vertical pressure, temperature and density profiles.")

    st.subheader("M2 – Moist Atmosphere")
    st.write("Investigate the influence of water vapor on atmospheric properties.")

with col2:
    st.subheader("M3 – Radiation & Planetary Energy Balance")
    st.write("Explore thermal radiation, absorption and energy balances.")

    st.subheader("M4 – Greenhouse Effect & Multilayer Atmosphere")
    st.write("Investigate atmospheric radiative equilibrium and temperature dynamics.")

st.divider()
st.caption("Idealized physical models for educational and scientific exploration.")