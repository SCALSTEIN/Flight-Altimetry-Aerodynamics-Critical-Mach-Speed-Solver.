"""
Automated unit tests for altimetry, 27 ft/hPa lapse rate, and transonic Mach speed calculations.
"""
from app import (
    compute_isa_temperature_c,
    compute_pressure_altitude_ft,
    compute_density_altitude_ft,
    compute_true_altitude_ft,
    compute_speed_of_sound_kts,
    compute_tas_from_eas_and_mach,
    compute_critical_mach_and_drag_divergence
)

def test_altimetry_standard_rule():
    hp = compute_pressure_altitude_ft(5330.0, 1018.25)
    assert abs(hp - 5195.0) < 0.01

def test_density_altitude_offset():
    hp = 5195.0
    hd = compute_density_altitude_ft(hp, 24.45, 5330.0)
    assert abs((hd - hp) - 2400.0) < 10.0

def test_speed_of_sound_and_tas():
    a = compute_speed_of_sound_kts(15.0)
    assert 655.0 < a < 665.0
    
    res = compute_tas_from_eas_and_mach(cas_kts=250.0, pressure_alt_ft=30000.0, oat_c=-45.0)
    assert res["tas_kts"] > 250.0
    assert 0.65 < res["mach_number"] < 0.85

def test_critical_mach_solver():
    res = compute_critical_mach_and_drag_divergence(aspect_ratio=9.4, sweep_angle_deg=25.0, airfoil_t_c=0.12)
    assert 0.70 < res["critical_mach_mcrit"] < 0.85
    assert res["drag_divergence_mach_mdd"] > res["critical_mach_mcrit"]

if __name__ == "__main__":
    test_altimetry_standard_rule()
    test_density_altitude_offset()
    test_speed_of_sound_and_tas()
    test_critical_mach_solver()
    print("All Altimetry & Aerodynamic Mach solver tests passed successfully!")
