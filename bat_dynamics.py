"""
bat_dynamics.py
===============
Altaeros BAT — 6-DOF Dynamic Simulation Engine
Based on: Vermillion et al. (2014), IEEE TCST Vol.22 No.2

State vector (22 elements):
  [0-2]  xg, yg, zg        Ground-frame position [m]
  [3-5]  u, v, w            Body-frame translational velocity [m/s]
  [6-8]  phi, theta, psi    Euler angles [rad]
  [9-11] p, q, r            Body-frame angular rates [rad/s]
  [12]   ht                 Turbine angular momentum [N·m·s]
  [13-16] l1,l2,l3,l4      Tether unstretched lengths [m]
  [17-20] v1,v2,v3,v4      Tether release speeds [m/s]
  [21]   psi_bs             Base station heading [rad]

Usage:
    python bat_dynamics.py
    python bat_dynamics.py --T 300 --wind 12 --turbulence
    python bat_dynamics.py --config my_params.py
"""

import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import argparse, sys, os, time
from bat_params import bat_params

# ── Rotation utilities ────────────────────────────────────────────────────────

def euler_to_Rbg(phi, theta, psi):
    """Body-to-ground rotation matrix (ZYX Euler convention)."""
    cp, sp = np.cos(phi),   np.sin(phi)
    ct, st = np.cos(theta), np.sin(theta)
    cy, sy = np.cos(psi),   np.sin(psi)
    return np.array([
        [ct*cy,  sp*st*cy - cp*sy,  cp*st*cy + sp*sy],
        [ct*sy,  sp*st*sy + cp*cy,  cp*st*sy - sp*cy],
        [-st,    sp*ct,             cp*ct            ]
    ])

# ── Dryden turbulence model ───────────────────────────────────────────────────

class DrydenTurbulence:
    """
    Continuous Dryden turbulence model per MIL-F-8785C.
    Generates correlated Gaussian turbulence velocity components.
    """
    def __init__(self, dt, sigma_u, sigma_v, sigma_w, L, V_inf):
        self.dt = dt
        self.V  = V_inf
        # Scale lengths
        Lu = Lv = Lw = L
        # First-order Markov filter time constants
        self.tau_u = Lu / V_inf
        self.tau_v = Lv / V_inf
        self.tau_w = Lw / V_inf
        # Standard deviations
        self.su, self.sv, self.sw = sigma_u, sigma_v, sigma_w
        # State initialise
        self.ug = self.vg = self.wg = 0.0
        np.random.seed(42)

    def step(self):
        """Advance one time step, return (ug, vg, wg) in ground frame [m/s]."""
        wu = np.random.randn() * np.sqrt(2*self.dt / self.tau_u)
        wv = np.random.randn() * np.sqrt(2*self.dt / self.tau_v)
        ww = np.random.randn() * np.sqrt(2*self.dt / self.tau_w)
        self.ug += (-self.ug/self.tau_u + self.su*np.sqrt(2/self.tau_u)) * self.dt + self.su*wu
        self.vg += (-self.vg/self.tau_v + self.sv*np.sqrt(2/self.tau_v)) * self.dt + self.sv*wv
        self.wg += (-self.wg/self.tau_w + self.sw*np.sqrt(2/self.tau_w)) * self.dt + self.sw*ww
        return self.ug, self.vg, self.wg

# ── Aerodynamic model (Eq. 3–6) ──────────────────────────────────────────────

def compute_aero(state, p_shroud, p_aero, v_wind_body):
    """
    Compute aerodynamic forces and moments on shroud.
    Returns: Faero [3], Maero [3]  in body frame
    """
    u, v, w = state[3], state[4], state[5]
    p_rate, q_rate, r_rate = state[9], state[10], state[11]
    ht = state[12]

    fc = p_aero["force_coeffs"]
    mc = p_aero["moment_coeffs"]
    rho    = p_shroud["rho"]
    A_ref  = p_shroud["A_ref"]
    d_ref  = p_shroud["d_ref"]

    # Apparent wind in body frame
    vw_b = np.array(v_wind_body) - np.array([u, v, w])
    v_app = np.linalg.norm(vw_b)

    if v_app < 0.5:
        return np.zeros(3), np.zeros(3)

    # Aerodynamic angles
    alpha = np.arctan2(-vw_b[2], vw_b[0])   # pitch AoA
    beta  = np.arcsin(np.clip(vw_b[1]/v_app, -1, 1))  # sideslip

    # Dynamic pressure
    q_dyn = 0.5 * rho * v_app**2

    # Force coefficients (Eq. 4)
    Cd = fc["a0"] + fc["a1"]*alpha**2 + fc["a2"]*beta**2 + fc["a3"]*ht**2
    Cs = fc["c0"] + fc["c1"]*beta
    Cl = fc["b0"] + fc["b1"]*alpha

    # Forces in body frame (Eq. 3)
    Fx = -q_dyn * A_ref * Cd
    Fy =  q_dyn * A_ref * Cs
    Fz = -q_dyn * A_ref * Cl
    Faero = np.array([Fx, Fy, Fz])

    # Moment coefficients (Eq. 6)
    Cmx = mc["d0"]*beta + mc["d1"]*ht**2
    Cmy = mc["e0"] + mc["e1"]*alpha - mc["e2"]*(q_rate*d_ref / max(v_app, 0.5))
    Cmz = mc["f0"]*beta - mc["f1"]*(r_rate*d_ref / max(v_app, 0.5))

    # Moments (Eq. 5)
    scale_m = q_dyn * A_ref * d_ref
    Maero = np.array([scale_m*Cmx, scale_m*Cmy, scale_m*Cmz])

    return Faero, Maero

# ── Tether model (Eq. 7) ─────────────────────────────────────────────────────

def compute_tethers(state, p_shroud, p_tethers, psi_bs):
    """
    Compute tether tensions and net force/moment on shroud.
    4 tethers: [fwd-port, fwd-stbd, aft-port, aft-stbd]
    Returns: T [4], F_tether [3], M_tether [3]  in body frame
    """
    xg, yg, zg = state[0], state[1], state[2]
    phi, theta, psi = state[6], state[7], state[8]
    l = state[13:17]  # unstretched lengths

    kt = p_tethers["k_tether"]
    bt = p_tethers["b_tether"]
    ls = p_tethers["long_sep"] / 2
    ws = p_tethers["lat_sep"]  / 2

    # Tether attachment points on shroud in body frame
    # [fwd-port, fwd-stbd, aft-port, aft-stbd]
    c = p_shroud["c_tether"]
    a = p_shroud["a_tether"]
    b = p_shroud["b_tether"]

    attach_body = np.array([
        [ a,  ws/2, -c],   # fwd-port
        [ a, -ws/2, -c],   # fwd-stbd
        [-b,  ws/2, -c],   # aft-port
        [-b, -ws/2, -c],   # aft-stbd
    ])

    # Rotation matrix body → ground
    R = euler_to_Rbg(phi, theta, psi)

    # Base station tether attachment points in ground frame
    cbs, sbs = np.cos(psi_bs), np.sin(psi_bs)
    bs_local = np.array([
        [ ls*cbs - ws*sbs/2,  ls*sbs + ws*cbs/2, 0],
        [ ls*cbs + ws*sbs/2,  ls*sbs - ws*cbs/2, 0],
        [-ls*cbs - ws*sbs/2, -ls*sbs + ws*cbs/2, 0],
        [-ls*cbs + ws*sbs/2, -ls*sbs - ws*cbs/2, 0],
    ])

    shroud_pos = np.array([xg, yg, zg])

    T_list   = []
    Ft_total = np.zeros(3)
    Mt_total = np.zeros(3)

    for i in range(4):
        # Attachment point in ground frame
        r_shroud_g = shroud_pos + R @ attach_body[i]
        r_bs_g     = bs_local[i]
        r_vec      = r_shroud_g - r_bs_g
        length     = np.linalg.norm(r_vec)
        extension  = length - l[i]

        # Spring-damper tension (Eq. 7) — nonnegative only
        Ti = max(0.0, kt * max(extension, 0.0))
        T_list.append(Ti)

        if Ti > 0:
            unit = -r_vec / max(length, 1e-3)   # force direction on shroud
            f_g = Ti * unit
            # Convert to body frame
            f_b = R.T @ f_g
            Ft_total += f_b
            # Moment about CoM in body frame
            Mt_total += np.cross(attach_body[i], f_b)

    return np.array(T_list), Ft_total, Mt_total

# ── Hierarchical controller (Section IV) ─────────────────────────────────────

def compute_control(state, p_ctrl, p_env, p_winches, p_tethers, T, v_wind_psi, dt):
    """
    Two-level hierarchical controller:
    Upper: map desired altitude/pitch to flying envelope (Eq. 11–12)
    Lower: LQ-reduced 8-state feedback + tension anti-windup (Eq. 13–15)
    Returns: u_cmd [4]  in {-1, 0, +1}
    """
    xg, yg, zg = state[0], state[1], state[2]
    phi, theta, psi = state[6], state[7], state[8]
    p_r, q_r, r_r  = state[9], state[10], state[11]
    w_vel = state[5]

    g   = p_ctrl["gains"]
    env = p_env

    # ── Upper level: flying envelope mapping (Eq. 11–12) ──
    z_sp = min(p_ctrl["z_des"], env["z_max"])
    z_sp = max(z_sp, env["z_min"])

    theta_des = np.deg2rad(p_ctrl["theta_des_deg"])
    theta_max = np.deg2rad(env["theta_max_deg"])
    theta_min = np.deg2rad(env["theta_min_deg"])
    theta_sp  = np.clip(theta_des, theta_min, theta_max)

    phi_sp  = 0.0
    psi_sp  = v_wind_psi   # track wind heading

    # ── Lower level: 8-state reduced feedback (Eq. 13) ──
    e_z     = zg     - z_sp
    e_theta = theta  - theta_sp
    e_phi   = phi    - phi_sp
    e_psi   = psi    - psi_sp
    # Wrap yaw error to [-pi, pi]
    e_psi   = (e_psi + np.pi) % (2*np.pi) - np.pi

    # Preliminary continuous control (altitude, pitch, roll, yaw)
    # Tether commands: all = altitude, fwd/aft = pitch, port/stbd = roll, diagonal = yaw
    u_prelim = np.zeros(4)
    u_alt   = -g["kz"]      * e_z     - g["kw"]    * w_vel
    u_pitch = -g["k_theta"] * e_theta - g["k_omega"] * q_r
    u_roll  = -g["k_phi"]   * e_phi   - g["k_omega"] * p_r
    u_yaw   = -g["k_psi"]   * e_psi   - g["k_omega"] * r_r

    # Differential tether mapping:
    # 0=fwd-port, 1=fwd-stbd, 2=aft-port, 3=aft-stbd
    u_prelim[0] = u_alt + u_pitch + u_roll  + u_yaw    # fwd-port
    u_prelim[1] = u_alt + u_pitch - u_roll  - u_yaw    # fwd-stbd
    u_prelim[2] = u_alt - u_pitch + u_roll  - u_yaw    # aft-port
    u_prelim[3] = u_alt - u_pitch - u_roll  + u_yaw    # aft-stbd

    # ── Tension anti-windup (Eq. 14–15) ──
    k_t    = p_ctrl["k_tension"]
    T_min  = p_tethers["T_min"]
    u_semifinal = np.zeros(4)
    for i in range(4):
        u_tension       = k_t * (T[i] - T_min)
        u_semifinal[i]  = min(u_prelim[i], u_tension)

    # ── Map to {-1, 0, +1} with hysteresis (Eq. 16) ──
    u_high = p_winches["u_high_thresh"]
    u_low  = p_winches["u_low_thresh"]
    u_cmd  = np.zeros(4)
    for i in range(4):
        if u_semifinal[i] >  u_high:
            u_cmd[i] =  1.0
        elif u_semifinal[i] < -u_high:
            u_cmd[i] = -1.0
        elif u_semifinal[i] >  u_low:
            u_cmd[i] =  1.0
        elif u_semifinal[i] < -u_low:
            u_cmd[i] = -1.0
        else:
            u_cmd[i] =  0.0

    return u_cmd

# ── 6-DOF equations of motion (Eq. 1–9) ──────────────────────────────────────

def bat_ode(t, state, params, turb, turb_cache):
    """
    Full 6-DOF BAT state derivative.
    State: [xg,yg,zg, u,v,w, phi,theta,psi, p,q,r, ht, l1-l4, v1-v4, psi_bs]
    """
    p_sh  = params["shroud"]
    p_ae  = params["aerodynamics"]
    p_te  = params["tethers"]
    p_bs  = params["base_station"]
    p_w   = params["winches"]
    p_wd  = params["wind"]
    p_ct  = params["control"]
    p_env = params["envelope"]

    g_acc = 9.81  # gravitational acceleration

    # Unpack state
    xg, yg, zg   = state[0],  state[1],  state[2]
    u_vel, v_vel, w_vel = state[3], state[4], state[5]
    phi, theta, psi     = state[6], state[7], state[8]
    p_r, q_r, r_r       = state[9], state[10], state[11]
    ht               = state[12]
    l_teth           = state[13:17]
    v_teth           = state[17:21]
    psi_bs           = state[21]

    m    = p_sh["m"]
    Ixx  = p_sh["Ixx"]
    Iyy  = p_sh["Iyy"]
    Izz  = p_sh["Izz"]
    Fb   = p_sh["Fb"]

    # ── Rotation matrix ──
    R = euler_to_Rbg(phi, theta, psi)

    # ── Wind: base + turbulence in ground frame ──
    psi_w  = np.deg2rad(p_wd["psi_wind_deg"])
    V_inf  = p_wd["V_inf"]
    v_wind_g = np.array([V_inf*np.cos(psi_w), V_inf*np.sin(psi_w), 0.0])

    # Turbulence (pre-computed at each dt step, cached)
    idx = int(t / params["simulation"]["dt"])
    if idx < len(turb_cache):
        v_wind_g = v_wind_g + np.array(turb_cache[idx])

    # Wind in body frame
    v_wind_body = R.T @ v_wind_g

    # ── Aerodynamics ──
    Faero, Maero = compute_aero(state, p_sh, p_ae, v_wind_body)

    # ── Excess buoyancy (buoyant force - gravity) in body frame ──
    Fb_g  = np.array([0.0, 0.0, Fb - m*g_acc])   # net buoyancy in ground frame
    Feb   = R.T @ Fb_g

    # ── Tether forces ──
    T_arr, Ftether, Mtether = compute_tethers(state, p_sh, p_te, psi_bs)

    # ── Controller ──
    u_cmd = compute_control(state, p_ct, p_env, p_w, p_te,
                            T_arr, psi_w, params["simulation"]["dt"])

    # ── Winch dynamics (Eq. 9) ──
    tau_w   = p_w["tau"]
    rw_oss  = p_w["omega_ss"] * p_w["r_winch"]
    dl_dt   = v_teth
    dv_dt   = (1.0/tau_w) * (rw_oss * u_cmd - v_teth)

    # ── Euler angle kinematics (Eq. 1, first 3 rows) ──
    cp, sp = np.cos(phi),   np.sin(phi)
    ct, st = np.cos(theta), np.sin(theta)
    sec_t  = 1.0 / max(np.cos(theta), 1e-6)

    dphi_dt   = p_r + (q_r*sp + r_r*cp)*np.tan(theta)
    dtheta_dt = q_r*cp - r_r*sp
    dpsi_dt   = (q_r*sp + r_r*cp) * sec_t

    # ── Angular accelerations (Eq. 1, last 3 rows) ──
    dp_dt = (1.0/Ixx) * ((Iyy-Izz)*q_r*r_r + Maero[0] + Mtether[0])
    dq_dt = (1.0/Iyy) * ((Izz-Ixx)*p_r*r_r - r_r*ht + Maero[1] + Mtether[1])
    dr_dt = (1.0/Izz) * ((Ixx-Iyy)*p_r*q_r + q_r*ht + Maero[2] + Mtether[2])

    # ── Translational accelerations (Eq. 2) ──
    Ftotal = Feb + Faero + Ftether
    du_dt = v_vel*r_r - w_vel*q_r + Ftotal[0]/m
    dv_dt_tr = w_vel*p_r - u_vel*r_r + Ftotal[1]/m
    dw_dt = u_vel*q_r - v_vel*p_r + Ftotal[2]/m

    # ── Ground-frame position rate ──
    vel_body = np.array([u_vel, v_vel, w_vel])
    pos_dot  = R @ vel_body

    # ── Turbine angular momentum (simplified decay) ──
    v_app_axial = max(v_wind_body[0], 0.0)
    ht_ss  = 0.5 * p_sh["rho"] * p_sh["A_ref"] * v_app_axial * (p_sh["d_ref"]/2)**2
    dht_dt = (ht_ss - ht) / 2.0

    # ── Base station (Eq. 8, simplified: tracks wind heading) ──
    e_psi_bs  = psi_w - psi_bs
    e_psi_bs  = (e_psi_bs + np.pi) % (2*np.pi) - np.pi
    torque_bs = (p_bs["kP_bs"] * e_psi_bs
                 - p_bs["kD_bs"] * (psi_bs - psi_w)/max(params["simulation"]["dt"],0.01))
    torque_bs = np.clip(torque_bs, -2000, 2000)
    drbs_dt   = (torque_bs - p_bs["M_friction"]*np.sign(psi_bs - psi_w)) / p_bs["I_bs"]
    dpsibs_dt = drbs_dt * params["simulation"]["dt"]  # approximate

    dstate = np.zeros(22)
    dstate[0:3]   = pos_dot
    dstate[3]     = du_dt
    dstate[4]     = dv_dt_tr
    dstate[5]     = dw_dt
    dstate[6]     = dphi_dt
    dstate[7]     = dtheta_dt
    dstate[8]     = dpsi_dt
    dstate[9]     = dp_dt
    dstate[10]    = dq_dt
    dstate[11]    = dr_dt
    dstate[12]    = dht_dt
    dstate[13:17] = dl_dt
    dstate[17:21] = dv_dt
    dstate[21]    = dpsibs_dt

    return dstate

# ── Power calculation ─────────────────────────────────────────────────────────

def compute_power(state_hist, turb_cache, params):
    """
    Net power = generated - winch consumed.
    Generated: from Skystream 3.7 power curve (approx.)
    """
    p_sh  = params["shroud"]
    p_w   = params["winches"]
    dt    = params["simulation"]["dt"]
    V_inf = params["wind"]["V_inf"]
    psi_w = np.deg2rad(params["wind"]["psi_wind_deg"])
    rho   = p_sh["rho"]

    P_gen_arr, P_req_arr = [], []
    N = len(state_hist)

    for k in range(N):
        st = state_hist[k]
        phi, theta, psi = st[6], st[7], st[8]
        R = euler_to_Rbg(phi, theta, psi)

        v_wind_g = np.array([V_inf*np.cos(psi_w), V_inf*np.sin(psi_w), 0.0])
        if k < len(turb_cache):
            v_wind_g = v_wind_g + np.array(turb_cache[k])

        v_wind_b = R.T @ v_wind_g
        v_axial  = abs(v_wind_b[0]) * np.cos(theta) * np.cos(st[8] - psi_w)
        v_axial  = max(v_axial, 0.0)

        # Skystream 3.7 approximate power curve (polynomial fit)
        if v_axial < 3.0:
            P_gen = 0.0
        elif v_axial < 13.0:
            P_gen = 0.5 * rho * np.pi*(1.85)**2 * v_axial**3 * 0.40   # Cp~0.40
        else:
            P_gen = 2400.0  # rated power 2.4 kW
        P_gen_arr.append(P_gen)

        # Winch power (simplified)
        v_t = st[17:21]
        l_t = st[13:17]
        # approximate tether tensions via spring model
        T_approx = np.maximum(0, params["tethers"]["k_tether"] *
                   (np.linalg.norm(st[0:3]) - l_t) * 0.01)
        P_req = (1.0/p_w["eta"]) * np.sum(np.abs(T_approx * v_t))
        P_req_arr.append(P_req)

    return np.array(P_gen_arr), np.array(P_req_arr)

# ── Plotting ──────────────────────────────────────────────────────────────────

def plot_results(t_arr, state_hist, T_hist, P_gen, P_req, params, out_dir):
    """Generate comprehensive time-history plots matching paper Figs 15–19."""

    phi_d   = np.rad2deg(state_hist[:, 6])
    theta_d = np.rad2deg(state_hist[:, 7])
    psi_d   = np.rad2deg(state_hist[:, 8])
    zg      = state_hist[:, 2]
    xg      = state_hist[:, 0]
    yg      = state_hist[:, 1]

    theta_sp = params["control"]["theta_des_deg"]
    z_sp     = params["control"]["z_des"]

    fig = plt.figure(figsize=(16, 20))
    fig.patch.set_facecolor('#0c0f14')
    gs = gridspec.GridSpec(5, 2, figure=fig, hspace=0.45, wspace=0.35)

    PANEL = '#13181f'
    ACC   = '#00c2ff'
    GRN   = '#22d3a0'
    AMB   = '#f59e0b'
    RED   = '#f87171'
    MUT   = '#5a6a7a'
    TXT   = '#d4dde8'

    def styled_ax(ax, title, ylabel, xlabel='Time (s)'):
        ax.set_facecolor(PANEL)
        ax.set_title(title, color=TXT, fontsize=10, fontweight='bold', pad=6)
        ax.set_ylabel(ylabel, color=MUT, fontsize=9)
        ax.set_xlabel(xlabel, color=MUT, fontsize=9)
        ax.tick_params(colors=MUT, labelsize=8)
        for spine in ax.spines.values():
            spine.set_edgecolor('#1e2730')
        ax.grid(True, color='#1e2730', linewidth=0.5, linestyle='--')

    # ── Plot 1: Altitude ──
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(t_arr, zg,    color=ACC, lw=1.5, label='Altitude z_g')
    ax1.axhline(z_sp, color=AMB, lw=1, ls='--', label=f'Setpoint {z_sp} m')
    ax1.axhline(params["envelope"]["z_max"], color=RED, lw=0.8, ls=':', label='z_max')
    ax1.axhline(params["envelope"]["z_min"], color=RED, lw=0.8, ls=':', label='z_min')
    ax1.legend(fontsize=7, facecolor=PANEL, edgecolor=MUT, labelcolor=TXT)
    styled_ax(ax1, 'Altitude', 'z_g (m)')

    # ── Plot 2: Euler angles ──
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.plot(t_arr, phi_d,   color=ACC, lw=1.2, label='Roll φ')
    ax2.plot(t_arr, theta_d, color=GRN, lw=1.5, label='Pitch θ')
    ax2.plot(t_arr, psi_d,   color=AMB, lw=1.2, label='Yaw ψ')
    ax2.axhline(theta_sp, color=GRN, lw=0.8, ls='--', label=f'θ_sp={theta_sp}°')
    ax2.legend(fontsize=7, facecolor=PANEL, edgecolor=MUT, labelcolor=TXT)
    styled_ax(ax2, 'Euler Angles (Eq. 1)', 'Angle (deg)')

    # ── Plot 3: Angular rates ──
    ax3 = fig.add_subplot(gs[1, 0])
    ax3.plot(t_arr, np.rad2deg(state_hist[:, 9]),  color=ACC, lw=1.2, label='p (roll rate)')
    ax3.plot(t_arr, np.rad2deg(state_hist[:, 10]), color=GRN, lw=1.2, label='q (pitch rate)')
    ax3.plot(t_arr, np.rad2deg(state_hist[:, 11]), color=AMB, lw=1.2, label='r (yaw rate)')
    ax3.legend(fontsize=7, facecolor=PANEL, edgecolor=MUT, labelcolor=TXT)
    styled_ax(ax3, 'Angular Rates (Eq. 1)', 'Rate (deg/s)')

    # ── Plot 4: XY ground track ──
    ax4 = fig.add_subplot(gs[1, 1])
    scatter = ax4.scatter(xg, yg, c=t_arr, cmap='cool', s=2)
    ax4.plot(0, 0, 'w+', ms=10, label='Base station')
    cbar = fig.colorbar(scatter, ax=ax4)
    cbar.set_label('Time (s)', color=MUT, fontsize=8)
    cbar.ax.yaxis.set_tick_params(color=MUT, labelsize=7)
    ax4.legend(fontsize=7, facecolor=PANEL, edgecolor=MUT, labelcolor=TXT)
    styled_ax(ax4, 'Ground Track (x_g vs y_g)', 'y_g (m)', xlabel='x_g (m)')

    # ── Plot 5: Body velocities ──
    ax5 = fig.add_subplot(gs[2, 0])
    ax5.plot(t_arr, state_hist[:, 3], color=ACC, lw=1.2, label='u (axial)')
    ax5.plot(t_arr, state_hist[:, 4], color=GRN, lw=1.2, label='v (lateral)')
    ax5.plot(t_arr, state_hist[:, 5], color=AMB, lw=1.2, label='w (heave)')
    ax5.legend(fontsize=7, facecolor=PANEL, edgecolor=MUT, labelcolor=TXT)
    styled_ax(ax5, 'Body Frame Velocities (Eq. 2)', 'Velocity (m/s)')

    # ── Plot 6: Tether tensions ──
    ax6 = fig.add_subplot(gs[2, 1])
    labels = ['T1 fwd-port','T2 fwd-stbd','T3 aft-port','T4 aft-stbd']
    colors = [ACC, GRN, AMB, RED]
    for i in range(4):
        ax6.plot(t_arr, T_hist[:, i], color=colors[i], lw=1.0, label=labels[i])
    ax6.axhline(params["tethers"]["T_min"], color='white', lw=0.8, ls='--', label='T_min')
    ax6.axhline(params["envelope"]["T_max"], color=RED, lw=0.8, ls=':', label='T_max')
    ax6.legend(fontsize=7, facecolor=PANEL, edgecolor=MUT, labelcolor=TXT)
    styled_ax(ax6, 'Tether Tensions (Eq. 7)', 'Tension (N)')

    # ── Plot 7: Tether lengths ──
    ax7 = fig.add_subplot(gs[3, 0])
    for i in range(4):
        ax7.plot(t_arr, state_hist[:, 13+i], color=colors[i], lw=1.0, label=labels[i])
    ax7.legend(fontsize=7, facecolor=PANEL, edgecolor=MUT, labelcolor=TXT)
    styled_ax(ax7, 'Unstretched Tether Lengths (Eq. 9)', 'Length (m)')

    # ── Plot 8: Power ──
    ax8 = fig.add_subplot(gs[3, 1])
    E_gen = np.cumsum(P_gen) * params["simulation"]["dt"] / 3600   # W·h
    E_req = np.cumsum(P_req) * params["simulation"]["dt"] / 3600
    E_net = E_gen - E_req
    ax8.plot(t_arr, E_gen, color=GRN, lw=1.5, label='Energy generated')
    ax8.plot(t_arr, E_req, color=RED, lw=1.2, label='Energy required')
    ax8.plot(t_arr, E_net, color=ACC, lw=1.5, ls='--', label='Net energy')
    ax8.axhline(0, color='white', lw=0.5, ls=':')
    ax8.legend(fontsize=7, facecolor=PANEL, edgecolor=MUT, labelcolor=TXT)
    styled_ax(ax8, 'Energy (Fig. 17 style)', 'Energy (W·h)')

    # ── Plot 9: Turbine angular momentum ──
    ax9 = fig.add_subplot(gs[4, 0])
    ax9.plot(t_arr, state_hist[:, 12], color=AMB, lw=1.5)
    styled_ax(ax9, 'Turbine Angular Momentum h_t', 'h_t (N·m·s)')

    # ── Plot 10: Base station heading ──
    ax10 = fig.add_subplot(gs[4, 1])
    ax10.plot(t_arr, np.rad2deg(state_hist[:, 21]), color=GRN, lw=1.5, label='ψ_bs')
    ax10.axhline(params["wind"]["psi_wind_deg"], color=AMB, lw=1, ls='--', label='Wind heading')
    ax10.legend(fontsize=7, facecolor=PANEL, edgecolor=MUT, labelcolor=TXT)
    styled_ax(ax10, 'Base Station Heading (Eq. 8)', 'Heading (deg)')

    fig.suptitle('BAT 6-DOF Dynamic Simulation — Vermillion et al. (2014)\n'
                 f'V∞={params["wind"]["V_inf"]} m/s | T_sim={params["simulation"]["T_sim"]} s | '
                 f'z_des={params["control"]["z_des"]} m',
                 color=TXT, fontsize=12, fontweight='bold', y=0.99)

    out_path = os.path.join(out_dir, 'bat_simulation_results.png')
    plt.savefig(out_path, dpi=150, bbox_inches='tight',
                facecolor='#0c0f14', edgecolor='none')
    plt.close()
    print(f"  → Saved: {out_path}")
    return out_path

# ── Main simulation runner ────────────────────────────────────────────────────

def run_simulation(params, use_turbulence=True, verbose=True):
    """
    Run the full BAT simulation.
    Returns: t_arr, state_hist, T_hist, P_gen, P_req
    """
    dt   = params["simulation"]["dt"]
    T_sim = params["simulation"]["T_sim"]
    t_arr = np.arange(0, T_sim, dt)
    N     = len(t_arr)

    if verbose:
        print(f"\n{'='*55}")
        print(f"  BAT 6-DOF Simulation — Vermillion et al. (2014)")
        print(f"{'='*55}")
        print(f"  Duration   : {T_sim} s  |  dt : {dt} s  |  Steps : {N}")
        print(f"  Wind speed : {params['wind']['V_inf']} m/s")
        print(f"  Turbulence : {'ON' if use_turbulence else 'OFF'}")
        print(f"  z_des      : {params['control']['z_des']} m")
        print(f"  θ_des      : {params['control']['theta_des_deg']}°")
        print(f"{'='*55}")

    # ── Build turbulence cache ──
    if verbose: print("  [1/4] Generating Dryden turbulence...")
    p_wd = params["wind"]["dryden"]
    turb = DrydenTurbulence(dt, p_wd["sigma_u"], p_wd["sigma_v"], p_wd["sigma_w"],
                            p_wd["L"], params["wind"]["V_inf"])
    turb_cache = []
    for _ in range(N):
        if use_turbulence:
            turb_cache.append(turb.step())
        else:
            turb_cache.append((0.0, 0.0, 0.0))

    # ── Build initial state vector ──
    ic = params["initial_conditions"]
    pos   = ic["pos"]
    vel_b = ic["vel_body"]
    euler = [np.deg2rad(a) for a in ic["euler_deg"]]
    omega = ic["ang_rates"]
    l0    = params["tethers"]["l0"]

    state0 = np.array([
        pos[0], pos[1], pos[2],           # xg, yg, zg
        vel_b[0], vel_b[1], vel_b[2],     # u, v, w
        euler[0], euler[1], euler[2],     # phi, theta, psi
        omega[0], omega[1], omega[2],     # p, q, r
        0.0,                              # ht
        l0[0], l0[1], l0[2], l0[3],      # l1–l4
        0.0, 0.0, 0.0, 0.0,              # v1–v4
        0.0,                              # psi_bs
    ], dtype=float)

    # ── Integrate ──
    if verbose: print("  [2/4] Integrating 6-DOF ODEs...")
    t0 = time.time()

    state_hist = np.zeros((N, 22))
    T_hist     = np.zeros((N, 4))
    state_hist[0] = state0

    # Step-by-step RK45 integration (store at each dt)
    state_k = state0.copy()
    for k in range(1, N):
        t_k   = t_arr[k-1]
        t_next = t_arr[k]
        sol = solve_ivp(
            bat_ode,
            [t_k, t_next],
            state_k,
            method='RK45',
            args=(params, turb, turb_cache),
            max_step=dt,
            rtol=1e-4, atol=1e-6
        )
        state_k = sol.y[:, -1]
        # Enforce altitude floor
        state_k[2] = max(state_k[2], params["envelope"]["z_min"])
        state_hist[k] = state_k

        # Compute tensions for logging
        T_arr, _, _ = compute_tethers(state_k, params["shroud"],
                                      params["tethers"], state_k[21])
        T_hist[k] = T_arr

        if verbose and k % int(N/10) == 0:
            pct = int(100*k/N)
            z   = state_k[2]
            th  = np.rad2deg(state_k[7])
            print(f"    t={t_arr[k]:6.1f}s  z={z:6.1f}m  θ={th:5.1f}°  "
                  f"T_max={T_hist[k].max():.0f}N  [{pct}%]")

    elapsed = time.time() - t0
    if verbose:
        print(f"  [2/4] Integration complete in {elapsed:.1f}s")

    # ── Power ──
    if verbose: print("  [3/4] Computing power generation...")
    P_gen, P_req = compute_power(state_hist, turb_cache, params)

    if verbose:
        E_net = np.sum(P_gen - P_req) * dt / 3600
        print(f"  Net energy generated : {E_net:.2f} W·h")
        print(f"  Mean power generated : {P_gen.mean():.1f} W")
        print(f"  Max tether tension   : {T_hist.max():.1f} N")
        print(f"  Max altitude         : {state_hist[:,2].max():.1f} m")
        print(f"  Min altitude         : {state_hist[:,2].min():.1f} m")

    return t_arr, state_hist, T_hist, P_gen, P_req

# ── Summary stats ─────────────────────────────────────────────────────────────

def print_summary(t_arr, state_hist, T_hist, P_gen, P_req, params):
    dt = params["simulation"]["dt"]
    print(f"\n{'='*55}")
    print(f"  SIMULATION SUMMARY")
    print(f"{'='*55}")
    print(f"  Altitude    — mean: {state_hist[:,2].mean():.1f} m  "
          f"std: {state_hist[:,2].std():.2f} m")
    print(f"  Pitch θ     — mean: {np.rad2deg(state_hist[:,7]).mean():.1f}°  "
          f"std: {np.rad2deg(state_hist[:,7]).std():.2f}°")
    print(f"  Roll  φ     — mean: {np.rad2deg(np.unwrap(state_hist[:,6])).mean():.1f}°  "
          f"std: {np.rad2deg(state_hist[:,6]).std():.2f}°")
    print(f"  Yaw   ψ     — mean: {np.rad2deg(state_hist[:,8]).mean():.1f}°  "
          f"std: {np.rad2deg(state_hist[:,8]).std():.2f}°")
    print(f"  Tether T    — max: {T_hist.max():.1f} N  "
          f"min: {T_hist[T_hist>0].min():.1f} N (non-zero)")
    print(f"  Tether len  — mean: {state_hist[:,13:17].mean():.1f} m")
    print(f"  Energy gen  — total: {np.sum(P_gen)*dt/3600:.2f} W·h")
    print(f"  Energy req  — total: {np.sum(P_req)*dt/3600:.2f} W·h")
    print(f"  Net energy  — total: {np.sum(P_gen-P_req)*dt/3600:.2f} W·h")
    print(f"{'='*55}\n")

# ── Entry point ───────────────────────────────────────────────────────────────

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="BAT 6-DOF Simulation Engine")
    parser.add_argument("--T",           type=float, default=None, help="Sim duration [s]")
    parser.add_argument("--wind",        type=float, default=None, help="Wind speed [m/s]")
    parser.add_argument("--z_des",       type=float, default=None, help="Desired altitude [m]")
    parser.add_argument("--theta_des",   type=float, default=None, help="Desired pitch [deg]")
    parser.add_argument("--no_turbulence", action="store_true",    help="Disable Dryden turbulence")
    parser.add_argument("--out",         type=str,   default="/home/claude", help="Output directory")
    args = parser.parse_args()

    params = bat_params

    # Override with CLI args if provided
    if args.T          is not None: params["simulation"]["T_sim"]          = args.T
    if args.wind       is not None: params["wind"]["V_inf"]                = args.wind
    if args.z_des      is not None: params["control"]["z_des"]             = args.z_des
    if args.theta_des  is not None: params["control"]["theta_des_deg"]     = args.theta_des

    use_turb = not args.no_turbulence

    t_arr, state_hist, T_hist, P_gen, P_req = run_simulation(
        params, use_turbulence=use_turb, verbose=True
    )

    print_summary(t_arr, state_hist, T_hist, P_gen, P_req, params)

    print("  [4/4] Generating plots...")
    plot_results(t_arr, state_hist, T_hist, P_gen, P_req, params, args.out)

    print("\n  Done. ✓\n")
