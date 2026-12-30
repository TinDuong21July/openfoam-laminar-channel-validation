# OpenFOAM Laminar Channel Flow Validation (2D Planar Poiseuille)

A clean, reproducible, beginner-friendly CFD validation project comparing **OpenFOAM** steady laminar 2D channel flow simulations against the exact analytical **planar Poiseuille flow** solution across three low-Reynolds-number inlet velocities and two mesh resolutions.

## Software & Solver Specification

- **OpenFOAM Distribution & Version**: **OpenFOAM v2412 (ESI/OpenCFD)** (tested on **WSL2 Ubuntu 24.04**)
- **Standard Solver**: **`simpleFoam`** (steady-state, incompressible, laminar — standard solver only, no custom C++ solver)
- **Mesh Generator**: **`blockMesh`** (`case_template/system/blockMeshDict`)
- **Post-Processing**: OpenFOAM `postProcess -func sampleDict -latestTime` + Python (`numpy`, `matplotlib`)

> **Scope note**: This repository focuses strictly on single-phase, isothermal, steady laminar incompressible flow. It intentionally includes **no multiphase flow, no chemical reactions, no Docker, and no machine learning**.

---

## Project Structure

```text
openfoam-laminar-channel-validation/
├── case_template/                  # Reusable OpenFOAM case template
│   ├── 0/                          # Initial & boundary conditions (U, p)
│   ├── constant/                   # Transport properties & laminar turbulenceProperties
│   └── system/                     # blockMeshDict, controlDict, fvSchemes, fvSolution, sampleDict
├── scripts/
│   ├── run_all.sh                  # Generates & runs all 6 cases in Linux/WSL2
│   ├── clean_all.sh                # Removes generated cases/ without touching template or results/
│   └── run_wsl.ps1                 # Windows PowerShell wrapper for WSL2 execution
├── analysis/
│   ├── requirements.txt            # Python dependencies (numpy, matplotlib)
│   └── validate_channel.py         # Extracts data, converts kinematic pressure, computes errors & plots
├── results/
│   ├── validation_summary.csv      # Tabular validation metrics for all 6 cases
│   ├── validation_summary.json     # Machine-readable validation metrics
│   └── figures/
│       ├── pressure_drop_validation.png
│       ├── centerline_velocity.png
│       └── velocity_profile_developed.png
├── .gitignore                      # Excludes cases/, logs, large time folders; keeps results/
├── LICENSE                         # MIT License
└── README.md
```

---

## Governing Physics & Assumptions

### Geometry & Fluid Properties
- **Geometry**: 2D planar channel between two parallel plates
  - Channel length: $L = 0.50\text{ m}$ ($x \in [0, 0.50]\text{ m}$)
  - Channel height: $H = 0.01\text{ m}$ ($y \in [0, 0.01]\text{ m}$)
  - Out-of-plane thickness: $W = 0.01\text{ m}$ (1 cell thick, `frontAndBack` set to `empty`)
- **Fluid (constant Newtonian properties)**:
  - Density: $\rho = 1000.0\text{ kg/m}^3$
  - Kinematic viscosity: $\nu = 1.0 \times 10^{-5}\text{ m}^2/\text{s}$
  - Dynamic viscosity: $\mu = \rho \nu = 0.01\text{ Pa}\cdot\text{s}$

### Boundary Conditions & Case Matrix
- **Inlet** ($x = 0$): uniform velocity $\mathbf{U} = (U_{\text{mean}}, 0, 0)$, `zeroGradient` for $p$
- **Outlet** ($x = L$): `zeroGradient` for $\mathbf{U}$, `fixedValue` $p = 0$
- **Walls** ($y = 0, H$): `noSlip` for $\mathbf{U}$, `zeroGradient` for $p$
- **6 Cases Run** (`cases/<mesh>_<vel>/`):
  - **Velocities**:
    - `U002`: $U_{\text{mean}} = 0.02\text{ m/s}$ ($Re_H = U_{\text{mean}} H / \nu = 20$)
    - `U005`: $U_{\text{mean}} = 0.05\text{ m/s}$ ($Re_H = 50$)
    - `U010`: $U_{\text{mean}} = 0.10\text{ m/s}$ ($Re_H = 100$)
  - **Meshes**:
    - `coarse`: $100 \times 20 \times 1$ (2,000 cells)
    - `fine`: $200 \times 40 \times 1$ (8,000 cells)

### Key Assumptions
- Steady-state ($\partial / \partial t = 0$), incompressible ($\nabla \cdot \mathbf{U} = 0$), laminar flow ($Re_H \le 100 \ll Re_{\text{crit}}$).
- Constant Newtonian fluid properties, isothermal, negligible gravity/body forces.
- **Fully developed validation window**: Linear pressure gradient $-\mathrm{d}P/\mathrm{d}x$ is fitted along the centerline over $x \in [0.25, 0.45]\text{ m}$, and the transverse velocity profile $u(y)$ is sampled at $x = 0.40\text{ m}$ to avoid inlet hydrodynamic development effects and outlet boundary proximity.

### Analytical Solution (Planar Poiseuille Flow)
In the fully developed region of a 2D parallel-plate channel:

$$\frac{\Delta P}{L} = -\frac{\mathrm{d}P}{\mathrm{d}x} = \frac{12\,\mu\,U_{\text{mean}}}{H^2}$$

$$U_{\max} = \frac{3}{2}\,U_{\text{mean}} = 1.5\,U_{\text{mean}}$$

$$u(y) = 6\,U_{\text{mean}}\left(\frac{y}{H}\right)\left(1 - \frac{y}{H}\right)$$

---

## Important: Kinematic Pressure Conversion in OpenFOAM

Incompressible OpenFOAM solvers such as **`simpleFoam`** do **not** solve for static pressure $P$ in Pascals ($\text{Pa}$). Instead, the pressure field `p` written by OpenFOAM is **kinematic pressure**:

$$p_k = \frac{P}{\rho} \qquad \left[\text{m}^2/\text{s}^2\right]$$

Therefore, before comparing the simulated pressure gradient against the analytical Poiseuille law $\Delta P / L = 12 \mu U_{\text{mean}} / H^2$ ($\text{Pa/m}$), you **must** multiply OpenFOAM's `p` field by the fluid density $\rho$:

$$P = \rho \, p_k \qquad [\text{Pa}]$$

$$\left(\frac{\Delta P}{L}\right)_{\text{sim}} = -\rho\,\frac{\mathrm{d}p_k}{\mathrm{d}x} \qquad [\text{Pa/m}]$$

Omitting this factor of $\rho = 1000\text{ kg/m}^3$ is one of the most common beginner mistakes in OpenFOAM validation and makes the simulated pressure drop appear off by three orders of magnitude. `analysis/validate_channel.py` performs this conversion explicitly.

---

## Setup & Run Instructions

### Prerequisites
1. **OpenFOAM v2412 (ESI/OpenCFD)** installed on Linux or **WSL2 Ubuntu 24.04** (expected at `/usr/lib/openfoam/openfoam2412/etc/bashrc`).
2. **Python 3.9+** with `numpy` and `matplotlib`:
   ```bash
   pip install -r analysis/requirements.txt
   ```

### 1. Run All 6 OpenFOAM Simulations

**Option A — Linux or inside WSL2 Ubuntu 24.04:**
```bash
bash scripts/run_all.sh
```

**Option B — From Windows PowerShell (uses WSL2 wrapper):**
```powershell
.\scripts\run_wsl.ps1
```

`scripts/run_all.sh` automatically sources OpenFOAM v2412, generates all 6 case folders under `cases/`, updates `blockMeshDict` cell counts and `0/U` inlet velocities, and runs `blockMesh`, `checkMesh`, `simpleFoam`, and `postProcess -func sampleDict -latestTime`.

### 2. Run Python Validation & Generate Plots
From the repository root:
```bash
python analysis/validate_channel.py
```

This reads `cases/*/postProcessing/sampleDict/<latestTime>/`, applies the kinematic-to-static pressure conversion $P = \rho p_k$, compares against the analytical Poiseuille formulas, and writes:
- `results/validation_summary.csv`
- `results/validation_summary.json`
- `results/figures/pressure_drop_validation.png`
- `results/figures/centerline_velocity.png`
- `results/figures/velocity_profile_developed.png`

### 3. Clean Generated Simulation Cases
To remove the large generated `cases/` directory while keeping `case_template/`, `scripts/`, `analysis/`, and `results/` intact:

**Linux / WSL2:**
```bash
bash scripts/clean_all.sh
```

**Windows PowerShell:**
```powershell
.\scripts\run_wsl.ps1 -Action clean
```

---

## Validation Results

All 6 cases were executed with **OpenFOAM v2412 (`simpleFoam`)** on WSL2 Ubuntu 24.04, converged to initial residuals $< 10^{-7}$, passed `checkMesh` (`Mesh OK.`), and were post-processed with `python analysis/validate_channel.py`. Exact machine-readable metrics are stored in [`results/validation_summary.json`](results/validation_summary.json) and [`results/validation_summary.csv`](results/validation_summary.csv).

| Case | Mesh | $U_{\text{mean}}$ (m/s) | $Re_H$ | $\Delta P / L$ Sim (Pa/m) | $\Delta P / L$ Ana (Pa/m) | $\Delta P / L$ Error (%) | $U_c$ Sim at $x=0.40\text{ m}$ (m/s) | $U_{\max}$ Ana (m/s) | $U_{\max}$ Error (%) | Profile $L_2$ Error (%) | Latest Time (iters) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `coarse_U002` | `100x20` | 0.02 | 20 | 23.881 | 24.000 | -0.498% | 0.02985 | 0.0300 | -0.498% | 0.712% | 112 |
| `coarse_U005` | `100x20` | 0.05 | 50 | 59.701 | 60.000 | -0.498% | 0.07463 | 0.0750 | -0.498% | 0.712% | 112 |
| `coarse_U010` | `100x20` | 0.10 | 100 | 119.403 | 120.000 | -0.498% | 0.14925 | 0.1500 | -0.498% | 0.712% | 116 |
| `fine_U002` | `200x40` | 0.02 | 20 | 23.970 | 24.000 | -0.125% | 0.02996 | 0.0300 | -0.125% | 0.179% | 226 |
| `fine_U005` | `200x40` | 0.05 | 50 | 59.925 | 60.000 | -0.125% | 0.07491 | 0.0750 | -0.125% | 0.179% | 237 |
| `fine_U010` | `200x40` | 0.10 | 100 | 119.851 | 120.000 | -0.125% | 0.14981 | 0.1500 | -0.125% | 0.179% | 253 |

### Key Observations
- **Second-order spatial convergence**: Halving the grid spacing from `coarse` (`100x20`) to `fine` (`200x40`) reduces every error metric by an exact $4.0\times$ factor ($\Delta P / L$ and $U_{\max}$ errors drop from `-0.498%` to `-0.125%`; transverse profile $L_2$ error drops from `0.712%` to `0.179%`).
- **Fully developed regime**: Across all three Reynolds numbers ($Re_H = 20, 50, 100$), hydrodynamic development completes well upstream of $x = 0.25\text{ m}$, yielding a clean linear pressure drop over $x \in [0.25, 0.45]\text{ m}$ and a parabolic velocity profile at $x = 0.40\text{ m}$.

### Pressure Drop Validation
![Pressure Drop Validation](results/figures/pressure_drop_validation.png)

### Centerline Velocity Development
![Centerline Velocity Development](results/figures/centerline_velocity.png)

### Developed Transverse Velocity Profile ($x = 0.40\text{ m}$)
![Developed Velocity Profile](results/figures/velocity_profile_developed.png)

---

## Limitations

- **2D laminar regime only**: Valid only for steady, incompressible, laminar flow between infinite parallel plates ($Re_H \le 100$); no turbulence modeling or transitional effects are included.
- **No entrance-loss correlation**: The uniform inlet profile develops hydrodynamically over an entrance region; validation focuses strictly on the fully developed linear pressure-gradient region ($x \in [0.25, 0.45]\text{ m}$) and does not validate total inlet-to-outlet entrance pressure loss.
- **Uniform inlet profile**: A plug-flow inlet velocity is imposed at $x = 0$, which requires sufficient channel length before fully developed Poiseuille flow is reached.
- **Steady-state assumption**: Transient startup behavior is not modeled (`simpleFoam` iterates to steady state).

---

## Beginner Verification Checklist

Use this quick checklist after running the scripts to verify that everything succeeded:

- [ ] **`blockMesh` & `checkMesh`**: Each `cases/<case>/log.checkMesh` ends with `Mesh OK.` and reports `2000` cells (`coarse`) or `8000` cells (`fine`).
- [ ] **`simpleFoam` convergence**: Each `cases/<case>/log.simpleFoam` reaches steady convergence (`SIMPLE solution converged`) with final residuals below `1e-6`.
- [ ] **Post-processing outputs**: Each `cases/<case>/postProcessing/sampleDict/<latestTime>/` contains the sampled centerline (`p`, `U`) and profile (`U`) `.xy` files.
- [ ] **Python validation**: Running `python analysis/validate_channel.py` completes with exit code `0`, updates `results/validation_summary.csv` & `.json`, and generates all three PNG plots in `results/figures/`.
- [ ] **Accuracy check**: Pressure gradient (`Delta P / L`) and centerline velocity (`U_max`) relative errors decrease from `coarse` to `fine` mesh and agree closely with the analytical Poiseuille solution.
