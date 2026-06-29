# BAT Simulation Platform

**Altaeros Buoyant Airborne Turbine — 6-DOF Dynamic Simulation**

| | |
|---|---|
| **Paper** | Elshazly, Ye, Chaer & Elbaz (2025). *Results in Engineering*, 25, 104365 |
| **Control ref** | Vermillion et al. (2014). *IEEE TCST*, 22(2), 531–542 |
| **Application** | New Al Minya, Egypt wind resource |
| **Institution** | The British University in Egypt (BUE) / London South Bank University (LSBU) |
| **Thesis** | Aerodynamic Investigation, Control Assessment and Airborne Wind Energy Viability Study in Egypt |

---

## 🌐 Live browser simulator

Open **`index.html`** in any browser — no installation, no server needed.

**Or via GitHub Pages:**
```
https://YOUR-USERNAME.github.io/bat-simulation-platform/
```

### Features
- ✅ Three shroud configurations: **NACA 9430**, **Eppler 863**, **Ellipse 40%**
- ✅ Full **6-DOF dynamics** (Eq. 1–9, Vermillion 2014)
- ✅ Correct **4-tether BAT geometry** with named attachment points
- ✅ **RK4 integration** (h = 0.02 s internal step — numerically stable)
- ✅ **Hierarchical controller** (LQ state feedback + tension anti-windup + {−1,0,+1} quantiser)
- ✅ **Dryden turbulence** model (MIL-F-8785C)
- ✅ **Wind shear** for Egyptian desert terrain (power law, α = 0.20)
- ✅ **Power augmentation** from shroud geometry (Elshazly et al. 2025)
- ✅ Live 6-chart results dashboard + 8 summary statistics
- ✅ Automatic warnings for tether slack and tension limit violations

---

## 🗂 Repository structure

```
bat-simulation-platform/
│
├── index.html                  ← Main simulator (open in browser to run)
├── bat_parameters_app.html     ← Parameter input app + architecture diagram
├── README.md                   ← This file
├── LICENSE                     ← MIT License
├── requirements.txt            ← Python dependencies
│
├── bat_dynamics.py             ← Full 6-DOF Python simulation engine
├── bat_params.py               ← Default parameter dictionary
│
└── results/
    └── bat_simulation_results.png   ← Sample simulation output (10-panel plot)
```

---

## 🐍 Python simulation engine

### Install dependencies
```bash
pip install -r requirements.txt
```

### Run with default parameters
```bash
python bat_dynamics.py
```

### Run with custom parameters
```bash
python bat_dynamics.py --T 600 --wind 12 --z_des 120 --theta_des 12
python bat_dynamics.py --T 300 --wind 8  --no_turbulence
```

### Available arguments
| Argument | Description | Default |
|---|---|---|
| `--T` | Simulation duration (s) | 600 |
| `--wind` | Wind speed (m/s) | 10 |
| `--z_des` | Desired altitude (m) | 100 |
| `--theta_des` | Desired pitch angle (°) | 10 |
| `--no_turbulence` | Disable Dryden turbulence | Off |
| `--out` | Output directory for plots | /home/claude |

### Output
Running `bat_dynamics.py` produces a 10-panel PNG plot showing:
- Altitude, Euler angles (φ, θ, ψ), angular rates (p, q, r)
- All 4 tether tensions (T₁–T₄), tether lengths
- Net power and cumulative energy (W·h)
- Ground track, base station heading

---

## 🔬 Shroud configurations (Elshazly et al. 2025)

| Parameter | NACA 9430 | Eppler 863 | Ellipse 40% |
|---|---|---|---|
| Throat diameter D_t | 3.0 m | 3.0 m | 3.0 m |
| Inlet diameter D_in | 3.9 m | 4.1 m | 4.5 m |
| Exit diameter D_ex | 3.6 m | 3.8 m | 4.0 m |
| Shroud length L | 4.2 m | 4.5 m | 4.8 m |
| Power augmentation Cp_aug | 1.35× | 1.42× | 1.48× |

The **Ellipse 40%** configuration is the optimal design from the published paper,
achieving the highest power augmentation for New Al Minya wind conditions.

---

## 🏗 Control architecture (Vermillion 2014)

```
Operator inputs (z_des, θ_des)
         │
         ▼
┌─────────────────────────┐
│   UPPER LEVEL           │  Flying envelope supervisor
│   Eq. 11–12             │  Clips setpoints to feasible range
│   z_sp, θ_sp, ψ_sp      │
└────────────┬────────────┘
             │
             ▼
┌─────────────────────────┐
│   LOWER LEVEL           │  LQ-reduced 8-state feedback
│   Eq. 13–16             │  + Tension anti-windup (Eq. 14–15)
│   ū_prelim → {-1,0,+1}  │  + Hysteresis quantiser (Eq. 16)
└────────────┬────────────┘
             │
             ▼
     4 Winches → BAT Shroud (6-DOF) ← Dryden turbulence
             │
             ▼
     Sensor suite → feedback loop
```

---

## 📋 Planned extensions (thesis contributions)

- [ ] `pinn_train.py` — PINN-based surrogate controller (Eq. 1–6 as residual loss)
- [ ] `nmpc_controller.py` — Nonlinear MPC replacing static flying envelope
- [ ] `rl_altitude_policy.py` — PPO/DDPG agent for optimal altitude selection
- [ ] `gp_wind_estimator.py` — Gaussian process aerodynamic model correction
- [ ] Safety envelope checker (Hamilton–Jacobi reachability)
- [ ] Relay vs continuous winch comparison study

---

## 📖 Citation

If you use this platform in academic work, please cite:

```bibtex
@article{elshazly2025,
  author    = {Elshazly, Engy and Ye, Xin and Chaer, Issa and Elbaz, Ahmed},
  title     = {Aerodynamic investigation and optimal elliptical shroud design
               for a buoyant airborne turbine system with Egyptian wind
               resource viability assessment for New Al Minya},
  journal   = {Results in Engineering},
  volume    = {25},
  pages     = {104365},
  year      = {2025},
  doi       = {10.1016/j.rineng.2025.104365}
}

@article{vermillion2014,
  author    = {Vermillion, Chris and Grunnagle, Trey and Lim, Ronny and Kolmanovsky, Ilya},
  title     = {Model-based plant design and hierarchical control of a prototype
               lighter-than-air wind energy system, with experimental flight test results},
  journal   = {IEEE Transactions on Control Systems Technology},
  volume    = {22},
  number    = {2},
  pages     = {531--542},
  year      = {2014},
  doi       = {10.1109/TCST.2013.2263505}
}
```

---

## 📄 License

MIT License — see [LICENSE](LICENSE) for full text.

© 2026 Engy Elshazly · BUE / LSBU · PRIMA/STDF Project ID 47055
