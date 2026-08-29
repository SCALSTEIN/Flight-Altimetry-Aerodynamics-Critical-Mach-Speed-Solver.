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
