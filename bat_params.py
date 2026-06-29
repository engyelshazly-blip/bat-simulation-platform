# ============================================================
# BAT Dynamic Simulation Parameters
# Vermillion et al. (2014) — IEEE TCST Vol. 22, No. 2
# Altaeros Buoyant Airborne Turbine — Prototype values
# ============================================================

bat_params = {

    # ── Shroud inertia & mass (Eq. 1–2) ──────────────────────
    "shroud": {
        "m":       150.0,    # Total mass [kg]
        "Ixx":     850.0,    # Roll inertia  [kg·m²]
        "Iyy":     650.0,    # Pitch inertia [kg·m²]
        "Izz":     850.0,    # Yaw inertia   [kg·m²]
        "Fb":     2200.0,    # Total buoyant force [N]
        "d_ref":    4.5,     # Shroud diameter — reference length [m]
        "A_ref":   15.9,     # Shroud throat area — reference area [m²]
        "delta_x":  0.0,     # CoM–CoB x offset (+ve = CoM fwd of CoB) [m]
        "delta_z":  0.0,     # CoM–CoB z offset [m]
        "rho":      1.225,   # Air density [kg/m³]
        # Tether attachment geometry (Eq. 10)
        "a_tether": 2.0,     # x-dist CoM → fwd tether attach [m]
        "b_tether": 2.0,     # x-dist CoM → aft tether attach [m]
        "c_tether": 1.5,     # z-dist CoM → all tether attach [m]
    },

    # ── Aerodynamic coefficients (Eq. 3–6) CFD-identified ────
    "aerodynamics": {
        # Force polynomial coefficients (Eq. 4)
        # Cd = a0 + a1*alpha^2 + a2*beta^2 + a3*ht^2
        # Cs = c0 + c1*beta
        # Cl = b0 + b1*alpha
        "force_coeffs": {
            "a0":  0.08,    # Zero-incidence drag [-]
            "a1":  0.02,    # AoA² drag sensitivity [rad⁻²]
            "a2":  0.02,    # Sideslip² drag sensitivity [rad⁻²]
            "a3":  0.001,   # Turbine momentum drag [-]
            "b0":  0.0,     # Zero-AoA lift [-]
            "b1":  1.8,     # Lift slope [rad⁻¹]
            "c0":  0.0,     # Zero-sideslip side force [-]
            "c1":  0.8,     # Side force slope [rad⁻¹]
        },
        # Moment polynomial coefficients (Eq. 6)
        # Cmx = d0*beta + d1*ht^2
        # Cmy = e0 + e1*alpha - e2*(q*d_ref/v_app)
        # Cmz = f0*beta - f1*(r*d_ref/v_app)   [Config. 1: stable]
        "moment_coeffs": {
            "d0":  0.0,     # Roll-from-sideslip [-]
            "d1":  0.001,   # Roll-from-turbine momentum [-]
            "e0":  0.05,    # Pitching moment (zero AoA) [-]
            "e1":  0.5,     # Pitch moment slope [rad⁻¹]
            "e2":  2.0,     # Pitch damping (always +ve) [-]
            "f0":  0.6,     # Yaw moment from sideslip (Config.1) [-]
            "f1":  5.0,     # Yaw damping (always +ve) [-]
        },
    },

    # ── Tether dynamics (Eq. 7) ───────────────────────────────
    "tethers": {
        "k_tether":   800.0,   # Stiffness [N/m]  (Dyneema rope ~800 N/m)
        "b_tether":   200.0,   # Damping   [N·s/m]
        "mu":           0.08,  # Mass per unit length [kg/m]
        "T_min":       50.0,   # Min allowable tension (anti-windup) [N]
        "l0":    [105.0, 105.0, 105.0, 105.0],  # Initial lengths [m]  (≈equil)
        "long_sep":    4.5,    # Longitudinal tether separation (Config.1) [m]
        "lat_sep":     7.0,    # Lateral tether separation (Config.1) [m]
        # Tether attachment points on base station [x, y] from centre
        # Order: [fwd-port, fwd-stbd, aft-port, aft-stbd]
    },

    # ── Base station dynamics (Eq. 8) ────────────────────────
    "base_station": {
        "I_bs":     3000.0,  # Rotational inertia [kg·m²]
        "M_friction": 200.0, # Friction retarding moment [N·m]
        "kP_bs":     500.0,  # Slew drive P-gain [N·m/rad]
        "kD_bs":     200.0,  # Slew drive D-gain [N·m·s/rad]
        "u_bs_high": 300.0,  # High deadband threshold [N·m]
        "u_bs_low":  100.0,  # Low deadband threshold [N·m]
    },

    # ── Winch dynamics (Eq. 9) ────────────────────────────────
    "winches": {
        "tau":           0.5,   # Actuator time constant [s]
        "omega_ss":      0.3,   # Steady-state release rate [m/s]
        "r_winch":       0.15,  # Effective radius [m]
        "eta":           0.85,  # Efficiency [-]
        "u_high_thresh": 0.6,   # High hysteresis threshold [-]
        "u_low_thresh":  0.2,   # Low hysteresis threshold [-]
    },

    # ── Initial conditions ─────────────────────────────────────
    "initial_conditions": {
        "pos":       [0.0,  0.0, 100.0],  # [xg, yg, zg] [m]
        "vel_body":  [0.0,  0.0,   0.0],  # [u, v, w] [m/s]
        "euler_deg": [0.0, 10.0,   0.0],  # [phi, theta, psi] [deg]
        "ang_rates": [0.0,  0.0,   0.0],  # [p, q, r] [rad/s]
    },

    # ── Simulation ─────────────────────────────────────────────
    "simulation": {
        "T_sim": 600.0,   # Duration [s]
        "dt":      0.05,  # Time step [s]
    },

    # ── Wind profile (Dryden MIL-F-8785C) ────────────────────
    "wind": {
        "V_inf":       10.0,   # Base wind speed [m/s]
        "psi_wind_deg": 0.0,   # Wind heading [deg]
        "dryden": {
            "sigma_u":  1.5,   # Longitudinal turbulence intensity [m/s]
            "sigma_v":  1.5,   # Lateral turbulence intensity [m/s]
            "sigma_w":  1.0,   # Vertical turbulence intensity [m/s]
            "L":      533.0,   # Turbulence scale length [m]
        },
    },

    # ── Control gains (Section IV) ────────────────────────────
    "control": {
        "z_des":          100.0,  # Desired altitude [m]
        "theta_des_deg":   10.0,  # Desired pitch [deg]
        "gains": {
            "kz":      0.05,   # Altitude error gain
            "k_theta": 0.10,   # Pitch error gain
            "k_phi":   0.08,   # Roll error gain
            "k_psi":   0.06,   # Yaw error gain
            "kw":      0.20,   # Heave rate gain
            "k_omega": 0.50,   # Angular rate gain (p,q,r)
        },
        "k_tension": 0.002,   # Tension anti-windup gain (Eq. 14)
    },

    # ── Flying envelope limits (Fig. 10, Eq. 11–12) ──────────
    "envelope": {
        "z_max":        150.0,  # Max altitude [m]
        "z_min":         30.0,  # Min altitude [m]
        "theta_max_deg": 20.0,  # Max pitch (stall limit) [deg]
        "theta_min_deg":  2.0,  # Min pitch (lift limit) [deg]
        "T_max":       5000.0,  # Max tether tension [N]
    },
}
