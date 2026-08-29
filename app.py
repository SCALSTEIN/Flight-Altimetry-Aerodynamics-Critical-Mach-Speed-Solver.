"""
Flight Operations Altimetry, Aerodynamics & Critical Mach Speed Solver
Author: Pascal Ambogo Mudimba (@scalstein)
Flight Operations Engineering & Navigation Physics Systems Suite
"""

import math
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

st.set_page_config(
    page_title="Altimetry, Aerodynamics & Mach Speed Solver | Flight Ops",
    layout="wide",
    page_icon="📐"
)

# ---------------------------------------------------------
# 1. STANDARD ATMOSPHERE & ALTIMETRY PHYSICS
# ---------------------------------------------------------

STD_SEA_LEVEL_PRESS_HPA = 1013.25
STD_SEA_LEVEL_TEMP_K = 288.15      # 15.0 °C
LAPSE_RATE_K_PER_FT = 0.0019812    # 1.98 °C / 1000 ft
GAMMA_AIR = 1.4                    # Ratio of specific heats for dry air
GAS_CONSTANT_R = 287.05287         # J/(kg·K)
ALTIMETRY_LAPSE_FT_PER_HPA = 27.0  # Constant standard of 27 ft / 1 hPa

def compute_isa_temperature_c(indicated_alt_ft: float) -> float:
    """Computes ISA standard temperature at elevation in Celsius."""
    return 15.0 - (1.98 * (indicated_alt_ft / 1000.0))

def compute_pressure_altitude_ft(indicated_alt_ft: float, qnh_hpa: float) -> float:
    """
    Computes Pressure Altitude (Hp) using standard constant of 27 ft per 1 hPa.
    Formula: Hp = Indicated_Alt + (1013.25 - QNH) * 27
    """
    return indicated_alt_ft + ((STD_SEA_LEVEL_PRESS_HPA - qnh_hpa) * ALTIMETRY_LAPSE_FT_PER_HPA)

def compute_density_altitude_ft(pressure_alt_ft: float, oat_c: float, indicated_alt_ft: float) -> float:
    """
    Computes Density Altitude (Hd) with exact ISA temperature deviation offset.
    Formula: Hd = Hp + 120 * (OAT - ISA_temp)
    """
    isa_temp = compute_isa_temperature_c(indicated_alt_ft)
    isa_dev = oat_c - isa_temp
    return pressure_alt_ft + (120.0 * isa_dev)

def compute_true_altitude_ft(indicated_alt_ft: float, oat_c: float, qnh_hpa: float) -> float:
    """
    Computes True Altitude (geometric height above MSL) corrected for non-standard temperature.
    Formula: True_Alt = Indicated_Alt + 4 * (Indicated_Alt / 1000) * (OAT - ISA_temp)
    """
    isa_temp = compute_isa_temperature_c(indicated_alt_ft)
    isa_dev = oat_c - isa_temp
    return indicated_alt_ft + (4.0 * (indicated_alt_ft / 1000.0) * isa_dev)

# ---------------------------------------------------------
# 2. AERODYNAMIC AIRSPEED & MACH NUMBER COMPUTATIONS
# ---------------------------------------------------------

def compute_speed_of_sound_kts(oat_c: float) -> float:
    """
    Computes the local speed of sound (a) in knots.
    Formula: a = sqrt(gamma * R * T_kelvin) * (3600 / 1852) ~ 38.967 * sqrt(T_kelvin)
    """
    temp_k = oat_c + 273.15
    a_mps = math.sqrt(GAMMA_AIR * GAS_CONSTANT_R * temp_k)
    a_kts = a_mps * 1.94384449
    return a_kts

def compute_tas_from_eas_and_mach(cas_kts: float, pressure_alt_ft: float, oat_c: float) -> dict:
    """
    Converts Calibrated Airspeed (CAS/IAS) to True Airspeed (TAS) and Mach Number (M).
    Uses compressible Bernoulli flow relation for subsonic compressible regimes.
    """
    temp_k = oat_c + 273.15
    p_hpa = STD_SEA_LEVEL_PRESS_HPA * ((1.0 - (LAPSE_RATE_K_PER_FT * pressure_alt_ft) / STD_SEA_LEVEL_TEMP_K) ** 5.25588)
    p_hpa = max(100.0, p_hpa)
    
    # Impact pressure q_c from CAS
    qc_sea = STD_SEA_LEVEL_PRESS_HPA * (((1.0 + 0.2 * ((cas_kts / 661.4786) ** 2)) ** 3.5) - 1.0)
    
    # Mach number from impact pressure and ambient static pressure
    mach_val = math.sqrt(5.0 * (((qc_sea / p_hpa + 1.0) ** (2.0 / 7.0)) - 1.0))
    
    # Speed of sound at current temperature
    speed_of_sound = compute_speed_of_sound_kts(oat_c)
    tas_kts = mach_val * speed_of_sound
    
    # Equivalent Airspeed (EAS)
    rho_ambient = (p_hpa * 100.0) / (GAS_CONSTANT_R * temp_k)
    rho_0 = 1.225
    sigma = rho_ambient / rho_0
    eas_kts = tas_kts * math.sqrt(max(0.01, sigma))
    
    return {
        "mach_number": round(mach_val, 3),
        "tas_kts": round(tas_kts, 1),
        "eas_kts": round(eas_kts, 1),
        "speed_of_sound_kts": round(speed_of_sound, 1),
        "density_ratio_sigma": round(sigma, 4),
        "static_pressure_hpa": round(p_hpa, 1)
    }

def compute_critical_mach_and_drag_divergence(aspect_ratio: float, sweep_angle_deg: float, airfoil_t_c: float) -> dict:
    """
    Estimates Airfoil Critical Mach (M_crit) and Drag Divergence Mach (M_dd)
    using Korn/Shevell aerodynamic transonic flow approximations.
    """
    sweep_rad = math.radians(sweep_angle_deg)
    cl_design = 0.45
    kappa_airfoil = 0.87
    
    m_dd = (kappa_airfoil / math.cos(sweep_rad)) - (airfoil_t_c / (math.cos(sweep_rad) ** 2)) - (cl_design / 10.0)
    m_crit = m_dd - 0.08
    k_induced = 1.0 / (math.pi * aspect_ratio * 0.82)
    
    return {
        "critical_mach_mcrit": round(max(0.60, min(0.92, m_crit)), 3),
        "drag_divergence_mach_mdd": round(max(0.68, min(0.96, m_dd)), 3),
        "induced_drag_factor_k": round(k_induced, 4)
    }

# ---------------------------------------------------------
# 3. STREAMLIT USER INTERFACE
# ---------------------------------------------------------

st.title("📐 Flight Operations Altimetry & Aerodynamic Mach Solver")
st.caption("Flight Operations Engineering Suite | Altimetry Calibrations (Strict 27 ft/hPa Standard), Compressible Airspeeds & Transonic Mach Physics")

# Sidebar Configuration
st.sidebar.header("🛫 Altimetry & Barometric Telemetry")
alt_input = st.sidebar.number_input("Indicated Altitude / Aerodrome Elevation (ft)", min_value=0, max_value=45000, value=5330, step=100)
qnh_input = st.sidebar.slider("Barometric Setting (QNH hPa)", min_value=950.0, max_value=1050.0, value=1018.0, step=0.5)
oat_input = st.sidebar.slider("Outside Air Temperature (OAT °C)", min_value=-60.0, max_value=50.0, value=22.0, step=1.0)

st.sidebar.subheader("✈️ Aerodynamic Speed & Flow Inputs")
cas_input = st.sidebar.slider("Calibrated Airspeed (CAS / IAS kts)", min_value=120, max_value=380, value=280, step=5)

st.sidebar.subheader("🪽 Wing Geometry & Transonic Parameters")
aspect_ratio = st.sidebar.slider("Wing Aspect Ratio (AR)", min_value=5.0, max_value=14.0, value=9.4, step=0.2)
sweep_deg = st.sidebar.slider("Wing Leading Edge Sweep Angle (°)", min_value=0.0, max_value=40.0, value=25.0, step=1.0)
t_c_ratio = st.sidebar.slider("Airfoil Thickness-to-Chord Ratio (t/c)", min_value=0.08, max_value=0.18, value=0.12, step=0.01)

# Execute Core Mathematical Solvers
p_alt = compute_pressure_altitude_ft(alt_input, qnh_input)
d_alt = compute_density_altitude_ft(p_alt, oat_input, alt_input)
true_alt = compute_true_altitude_ft(alt_input, oat_input, qnh_input)
isa_temp = compute_isa_temperature_c(alt_input)
isa_dev = oat_input - isa_temp

speed_results = compute_tas_from_eas_and_mach(cas_input, p_alt, oat_input)
aero_results = compute_critical_mach_and_drag_divergence(aspect_ratio, sweep_deg, t_c_ratio)

# Top KPI Metric Cards
k1, k2, k3, k4 = st.columns(4)
with k1:
    st.metric(
        "Pressure Altitude (Hp)",
        f"{p_alt:,.0f} ft",
        delta="27 ft/hPa standard rule"
    )
with k2:
    st.metric(
        "Density Altitude (Hd)",
        f"{d_alt:,.0f} ft",
        delta=f"ISA Dev: {'+' if isa_dev>=0 else ''}{isa_dev:.1f} °C",
        delta_color="inverse" if d_alt > alt_input else "normal"
    )
with k3:
    st.metric(
        "True Airspeed (TAS)",
        f"{speed_results['tas_kts']} kts",
        delta=f"Mach {speed_results['mach_number']:.3f}"
    )
with k4:
    is_transonic_drag_rise = speed_results['mach_number'] >= aero_results['critical_mach_mcrit']
    st.metric(
        "Critical Mach (M_crit)",
        f"M {aero_results['critical_mach_mcrit']:.3f}",
        delta="DRAG RISE REGIME" if is_transonic_drag_rise else "SUB-CRITICAL FLOW",
        delta_color="inverse" if is_transonic_drag_rise else "normal"
    )

st.divider()

# Tabbed Layout
t1, t2, t3, t4 = st.tabs([
    "🏔️ Altimetry Layer Decomposition",
    "⚡ Compressible Airspeed Vectors",
    "🌊 Transonic Drag Rise & Shock Polars",
    "📋 Dispatch Reference Summary"
])

with t1:
    st.subheader("Barometric Altimetry & Atmospheric Column Comparison")
    
    df_alt = pd.DataFrame({
        "Altimetric Layer": [
            "Indicated Altitude (Field Elevation)",
            "Pressure Altitude (Hp - QNE 1013.25)",
            "True Altitude (Geometric Height MSL)",
            "Density Altitude (Hd - Engine/Aero Reference)"
        ],
        "Altitude (ft)": [alt_input, p_alt, true_alt, d_alt],
        "Offset vs Indicated (ft)": [0, p_alt - alt_input, true_alt - alt_input, d_alt - alt_input],
        "Underlying Physical Mechanism": [
            f"Altimeter subscale dialed to QNH {qnh_input} hPa",
            "Derived using strict constant of 27 ft per 1 hPa deviation from 1013.25 hPa",
            f"Corrected for ambient non-standard temperature deviation ({'+' if isa_dev>=0 else ''}{isa_dev:.1f} °C)",
            "Equivalent air density level governing wing lift generation and engine thrust output"
        ]
    })
    
    col_al1, col_al2 = st.columns([1.2, 1])
    with col_al1:
        st.dataframe(df_alt.style.format({"Altitude (ft)": "{:,.0f}", "Offset vs Indicated (ft)": "{:+,.0f}"}), use_container_width=True)
    
    with col_al2:
        fig_alt = go.Figure(go.Bar(
            x=["Indicated", "Pressure (Hp)", "True (MSL)", "Density (Hd)"],
            y=[alt_input, p_alt, true_alt, d_alt],
            marker_color=["#64748B", "#1E3A8A", "#10B981", "#DC2626"]
        ))
        fig_alt.update_layout(
            title="Altimetry Columns (Feet MSL)",
            yaxis_title="Altitude (ft)",
            height=320,
            margin=dict(l=0, r=0, t=30, b=0)
        )
        st.plotly_chart(fig_alt, use_container_width=True)

with t2:
    st.subheader("Subsonic Compressible Airspeed Relationships (CAS ➔ EAS ➔ TAS ➔ Mach)")
    
    col_s1, col_s2 = st.columns(2)
    with col_s1:
        st.markdown(f"""
        ```text
        ================================================================================
        AIRSPEED & COMPRESSIBILITY SOLVER TELEMETRY
        INDICATED / CALIBRATED AIRSPEED (CAS):   {cas_input:>5.1f} KTS
        EQUIVALENT AIRSPEED (EAS):               {speed_results['eas_kts']:>5.1f} KTS
        TRUE AIRSPEED (TAS):                     {speed_results['tas_kts']:>5.1f} KTS
        LOCAL SPEED OF SOUND (a):                {speed_results['speed_of_sound_kts']:>5.1f} KTS
        OPERATING CRUISE MACH NUMBER (M):        {speed_results['mach_number']:>5.3f}
        --------------------------------------------------------------------------------
        AMBIENT STATIC PRESSURE:                 {speed_results['static_pressure_hpa']:>5.1f} hPa
        DENSITY RATIO (sigma = rho / rho_0):     {speed_results['density_ratio_sigma']:>5.4f}
        ================================================================================
        ```
        """)
    
    with col_s2:
        fig_speed = go.Figure(go.Bar(
            x=["CAS / IAS", "Equivalent (EAS)", "True Airspeed (TAS)", "Speed of Sound (a)"],
            y=[cas_input, speed_results['eas_kts'], speed_results['tas_kts'], speed_results['speed_of_sound_kts']],
            marker_color=["#94A3B8", "#3B82F6", "#1E3A8A", "#F59E0B"]
        ))
        fig_speed.update_layout(
            title="Airspeed Vector Magnitudes (Knots)",
            yaxis_title="Airspeed (kts)",
            height=320,
            margin=dict(l=0, r=0, t=30, b=0)
        )
        st.plotly_chart(fig_speed, use_container_width=True)

with t3:
    st.subheader("Transonic Shock Formation & Compressibility Drag Rise")
    
    mach_range = np.linspace(0.40, 0.92, 50)
    cd_list = []
    cd0 = 0.018
    
    for m in mach_range:
        if m <= aero_results['critical_mach_mcrit']:
            cd_wave = 0.0
        else:
            cd_wave = 20.0 * ((m - aero_results['critical_mach_mcrit']) ** 3.5)
        cd_total = cd0 + aero_results['induced_drag_factor_k'] * (0.45 ** 2) + cd_wave
        cd_list.append(cd_total)
        
    fig_mach = go.Figure()
    
    fig_mach.add_trace(go.Scatter(
        x=mach_range,
        y=cd_list,
        mode='lines',
        line=dict(color="#1E3A8A", width=3),
        name="Total Drag Coefficient (C_D)"
    ))
    
    fig_mach.add_vline(x=speed_results['mach_number'], line_width=2, line_dash="dash", line_color="#DC2626", annotation_text=f"Current M {speed_results['mach_number']:.3f}", annotation_position="top left")
    fig_mach.add_vline(x=aero_results['critical_mach_mcrit'], line_width=1.5, line_dash="dot", line_color="#F59E0B", annotation_text=f"M_crit {aero_results['critical_mach_mcrit']:.3f}", annotation_position="bottom right")
    
    fig_mach.update_layout(
        title="Airfoil Drag Polar vs Mach Number (Transonic Shock Rise)",
        xaxis_title="Mach Number (M)",
        yaxis_title="Total Drag Coefficient (C_D)",
        height=380,
        margin=dict(l=0, r=0, t=30, b=0)
    )
    st.plotly_chart(fig_mach, use_container_width=True)

with t4:
    st.subheader("Official Dispatch Altimetry & Aerodynamic Calculations Log")
    st.markdown(f"""
    ```text
    ================================================================================
    FLIGHT OPERATIONS ENGINEERING DISPATCH WORKSHEET
    SECTOR ELEVATION / ALTITUDE:     {int(alt_input):>6,d} FT MSL
    QNH BAROMETRIC SETTING:          {qnh_input:>6.1f} HPA (OFFSET FROM 1013.25: {STD_SEA_LEVEL_PRESS_HPA - qnh_input:>+5.1f} HPA)
    OUTSIDE AIR TEMPERATURE (OAT):   {oat_input:>6.1f} °C  (STANDARD ISA: {isa_temp:>5.1f} °C, DEV: {isa_dev:>+5.1f} °C)
    --------------------------------------------------------------------------------
    ALTIMETRY SUMMARY (STANDARD 27 FT/HPA CONVERSION):
      - PRESSURE ALTITUDE (Hp):      {int(round(p_alt)):>6,d} FT
      - DENSITY ALTITUDE (Hd):       {int(round(d_alt)):>6,d} FT
      - TRUE ALTITUDE (GEOMETRIC):   {int(round(true_alt)):>6,d} FT
    --------------------------------------------------------------------------------
    AERODYNAMICS & SPEED COMPRESSIBILITY:
      - CALIBRATED AIRSPEED (CAS):   {cas_input:>6.1f} KTS
      - TRUE AIRSPEED (TAS):         {speed_results['tas_kts']:>6.1f} KTS
      - MACH NUMBER:                 M {speed_results['mach_number']:>5.3f}
      - CRITICAL MACH (M_crit):      M {aero_results['critical_mach_mcrit']:>5.3f}
      - DRAG DIVERGENCE (M_dd):      M {aero_results['drag_divergence_mach_mdd']:>5.3f}
    ================================================================================
    ```
    """)
