#!/usr/bin/env python3
"""Validate 2D laminar planar channel (Poiseuille) OpenFOAM results.

Compares steady incompressible laminar `simpleFoam` simulations against the
analytical planar Poiseuille solution across three inlet velocities and two
mesh resolutions (`coarse` 100x20, `fine` 200x40).

Usage (from repository root):
    python analysis/validate_channel.py
"""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")  # Non-interactive backend for headless/CLI execution
import matplotlib.pyplot as plt
import numpy as np


# ---------------------------------------------------------------------------
# Physical & geometric parameters (must match case_template/ and scripts/)
# ---------------------------------------------------------------------------
L = 0.50          # Channel length [m]
H = 0.01          # Channel height [m]
RHO = 1000.0      # Fluid density [kg/m^3] (water-like)
NU = 1.0e-5       # Kinematic viscosity [m^2/s]
MU = RHO * NU     # Dynamic viscosity [Pa.s] = 0.01 Pa.s

# Fully developed axial window used to fit the linear pressure gradient dP/dx
X_FIT_MIN = 0.25  # [m]
X_FIT_MAX = 0.45  # [m]
X_PROFILE = 0.40  # [m] location of developed velocity profile & U_max

MESHES: List[Tuple[str, str]] = [
    ("coarse", "100x20"),
    ("fine", "200x40"),
]

VELOCITIES: List[Tuple[str, float]] = [
    ("U002", 0.02),
    ("U005", 0.05),
    ("U010", 0.10),
]


@dataclass
class CaseMetrics:
    """Validation metrics for a single OpenFOAM case."""

    case: str
    mesh: str
    mesh_cells: str
    U_mean_m_s: float
    Re_H: float
    latest_time: str
    dp_dL_sim_Pa_m: float
    dp_dL_ana_Pa_m: float
    dp_dL_rel_error_pct: float
    U_centerline_sim_m_s: float
    U_max_ana_m_s: float
    U_max_rel_error_pct: float
    profile_l2_rel_error_pct: float


# ---------------------------------------------------------------------------
# Analytical Poiseuille formulas
# ---------------------------------------------------------------------------
def analytical_dp_dL(u_mean: float) -> float:
    """Analytical pressure drop per unit length: dP/L = 12 * mu * U_mean / H^2."""
    return 12.0 * MU * u_mean / (H ** 2)


def analytical_u_max(u_mean: float) -> float:
    """Analytical centerline velocity: U_max = 1.5 * U_mean."""
    return 1.5 * u_mean


def analytical_profile_normalized(y_over_h: np.ndarray) -> np.ndarray:
    """Analytical normalized parabolic profile: u(y)/U_mean = 6*(y/H)*(1 - y/H)."""
    return 6.0 * y_over_h * (1.0 - y_over_h)


# ---------------------------------------------------------------------------
# Resilient OpenFOAM v2412 raw sampleDict parser
# ---------------------------------------------------------------------------
def find_latest_time_dir(sample_dir: Path) -> Path:
    """Return the numerically largest time directory under postProcessing/sampleDict."""
    if not sample_dir.is_dir():
        raise FileNotFoundError(f"sampleDict directory not found: {sample_dir}")

    candidates: List[Tuple[float, Path]] = []
    for entry in sample_dir.iterdir():
        if not entry.is_dir():
            continue
        try:
            t_val = float(entry.name)
            candidates.append((t_val, entry))
        except ValueError:
            continue

    if not candidates:
        raise FileNotFoundError(f"No numeric time directories found in: {sample_dir}")

    candidates.sort(key=lambda item: item[0])
    return candidates[-1][1]


def load_raw_xy(path: Path) -> Tuple[List[str], np.ndarray]:
    """Load an OpenFOAM `setFormat raw` .xy file and extract header column names."""
    header_cols: List[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith("#"):
                tokens = stripped.lstrip("#").strip().split()
                if tokens:
                    header_cols = tokens
            else:
                break

    data = np.loadtxt(path, comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return header_cols, data


def _extract_coord(data: np.ndarray, header_cols: List[str], axis: str) -> np.ndarray:
    """Extract coordinate column ('x' or 'y') from raw sampleDict data."""
    lower_cols = [c.lower() for c in header_cols]
    if axis in lower_cols and lower_cols.index(axis) < data.shape[1]:
        return data[:, lower_cols.index(axis)]

    # Fallback based on standard OpenFOAM raw column layouts:
    # - axis xyz: x y z <field(s)>
    # - axis x / y / distance: coord <field(s)>
    if axis == "x":
        return data[:, 0]
    if axis == "y":
        # If 3 coordinate columns precede U (6 cols) or p (4 cols), y is col 1.
        # Otherwise (single coordinate column, e.g. 4 cols for y Ux Uy Uz), y is col 0.
        if data.shape[1] >= 6:
            return data[:, 1]
        if len(lower_cols) >= 3 and lower_cols[:3] == ["x", "y", "z"]:
            return data[:, 1]
        return data[:, 0]
    raise ValueError(f"Unsupported axis: {axis}")


def parse_centerline_data(time_dir: Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Parse centerline x [m], kinematic pressure p_k [m^2/s^2], and Ux [m/s].

    Supports both split OpenFOAM v2412 raw files (`centerline_p.xy` +
    `centerline_U.xy`) and combined files (`centerline_p_U.xy` or
    `centerline_U_p.xy`).
    """
    p_file = time_dir / "centerline_p.xy"
    u_file = time_dir / "centerline_U.xy"
    combined_candidates = [
        time_dir / "centerline_p_U.xy",
        time_dir / "centerline_U_p.xy",
    ]

    if p_file.is_file() and u_file.is_file():
        p_hdr, p_data = load_raw_xy(p_file)
        u_hdr, u_data = load_raw_xy(u_file)

        x_p = _extract_coord(p_data, p_hdr, "x")
        p_k = p_data[:, -1]  # scalar p is always the last column

        x_u = _extract_coord(u_data, u_hdr, "x")
        # Vector U occupies the last 3 columns: Ux, Uy, Uz
        ux = u_data[:, -3]

        if x_p.shape != x_u.shape or not np.allclose(x_p, x_u, atol=1e-9):
            ux = np.interp(x_p, x_u, ux)
        return x_p, p_k, ux

    for comb in combined_candidates:
        if comb.is_file():
            hdr, data = load_raw_xy(comb)
            x = _extract_coord(data, hdr, "x")
            # Combined file has 4 field columns (p, Ux, Uy, Uz) at the end
            if comb.name == "centerline_p_U.xy":
                p_k = data[:, -4]
                ux = data[:, -3]
            else:
                ux = data[:, -4]
                p_k = data[:, -1]
            return x, p_k, ux

    available = sorted(p.name for p in time_dir.iterdir())
    raise FileNotFoundError(
        f"Could not find centerline sample files in {time_dir}. "
        f"Found: {available}"
    )


def parse_profile_data(time_dir: Path) -> Tuple[np.ndarray, np.ndarray]:
    """Parse transverse velocity profile y [m] and Ux [m/s] at x = 0.40 m."""
    candidates = [
        time_dir / "profile_x040_U.xy",
        time_dir / "profile_x040_p_U.xy",
        time_dir / "profile_x040.xy",
    ]
    for path in candidates:
        if path.is_file():
            hdr, data = load_raw_xy(path)
            y = _extract_coord(data, hdr, "y")
            ux = data[:, -3]  # Ux is the first of the trailing (Ux, Uy, Uz)
            return y, ux

    available = sorted(p.name for p in time_dir.iterdir())
    raise FileNotFoundError(
        f"Could not find profile_x040 sample file in {time_dir}. "
        f"Found: {available}"
    )


# ---------------------------------------------------------------------------
# Analysis & plotting
# ---------------------------------------------------------------------------
def analyze_cases(
    cases_dir: Path,
) -> Tuple[List[CaseMetrics], Dict[str, dict]]:
    """Load and validate all 6 OpenFOAM cases."""
    metrics_list: List[CaseMetrics] = []
    raw_curves: Dict[str, dict] = {}

    for mesh_name, mesh_cells in MESHES:
        for vel_tag, u_mean in VELOCITIES:
            case_name = f"{mesh_name}_{vel_tag}"
            sample_dir = cases_dir / case_name / "postProcessing" / "sampleDict"
            time_dir = find_latest_time_dir(sample_dir)

            x, p_k, ux_center = parse_centerline_data(time_dir)
            y, ux_prof = parse_profile_data(time_dir)

            # Sort by coordinate to guarantee monotonic arrays for interpolation/plotting
            order_x = np.argsort(x)
            x, p_k, ux_center = x[order_x], p_k[order_x], ux_center[order_x]

            order_y = np.argsort(y)
            y, ux_prof = y[order_y], ux_prof[order_y]

            # Convert OpenFOAM kinematic pressure p_k = P / rho to static pressure P [Pa]
            p_static = RHO * p_k

            # Linear regression of P(x) in the fully developed region [0.25, 0.45] m
            dev_mask = (x >= X_FIT_MIN) & (x <= X_FIT_MAX)
            if np.count_nonzero(dev_mask) < 3:
                raise ValueError(
                    f"Insufficient centerline points in [{X_FIT_MIN}, {X_FIT_MAX}] m "
                    f"for case {case_name}"
                )
            slope_dp_dx, _ = np.polyfit(x[dev_mask], p_static[dev_mask], 1)
            dp_dL_sim = float(-slope_dp_dx)
            dp_dL_ana = analytical_dp_dL(u_mean)
            dp_dL_err = (dp_dL_sim - dp_dL_ana) / dp_dL_ana * 100.0

            # Centerline velocity at x = 0.40 m
            u_center_sim = float(np.interp(X_PROFILE, x, ux_center))
            u_max_ana = analytical_u_max(u_mean)
            u_max_err = (u_center_sim - u_max_ana) / u_max_ana * 100.0

            # Transverse profile L2 relative error at x = 0.40 m
            y_norm = y / H
            u_prof_norm = ux_prof / u_mean
            u_ana_norm = analytical_profile_normalized(y_norm)
            prof_l2_err = float(
                np.linalg.norm(u_prof_norm - u_ana_norm)
                / np.linalg.norm(u_ana_norm)
                * 100.0
            )

            re_h = u_mean * H / NU

            metrics_list.append(
                CaseMetrics(
                    case=case_name,
                    mesh=mesh_name,
                    mesh_cells=mesh_cells,
                    U_mean_m_s=u_mean,
                    Re_H=re_h,
                    latest_time=time_dir.name,
                    dp_dL_sim_Pa_m=dp_dL_sim,
                    dp_dL_ana_Pa_m=dp_dL_ana,
                    dp_dL_rel_error_pct=dp_dL_err,
                    U_centerline_sim_m_s=u_center_sim,
                    U_max_ana_m_s=u_max_ana,
                    U_max_rel_error_pct=u_max_err,
                    profile_l2_rel_error_pct=prof_l2_err,
                )
            )

            raw_curves[case_name] = {
                "x": x,
                "p_static": p_static,
                "ux_center": ux_center,
                "y_norm": y_norm,
                "u_prof_norm": u_prof_norm,
                "U_mean": u_mean,
                "mesh": mesh_name,
            }

    return metrics_list, raw_curves


def configure_plot_style() -> None:
    """Apply clean, publication-ready matplotlib defaults."""
    plt.rcParams.update(
        {
            "font.size": 10.5,
            "axes.titlesize": 12,
            "axes.titleweight": "bold",
            "axes.labelsize": 11,
            "legend.fontsize": 9.5,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
            "axes.grid": True,
            "grid.alpha": 0.3,
            "grid.linestyle": "--",
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
        }
    )


def plot_pressure_drop(metrics: List[CaseMetrics], out_path: Path) -> None:
    """Plot simulated dP/L vs analytical Poiseuille line + % relative error."""
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(7.5, 6.4), sharex=True, gridspec_kw={"height_ratios": [2.2, 1.1]}
    )

    u_line = np.linspace(0.0, 0.11, 100)
    dp_line = analytical_dp_dL(u_line)

    coarse = [m for m in metrics if m.mesh == "coarse"]
    fine = [m for m in metrics if m.mesh == "fine"]

    # Top panel: dP/L vs U_mean
    ax1.plot(
        u_line,
        dp_line,
        color="#1f2937",
        linestyle="--",
        linewidth=1.8,
        label=r"Analytical Poiseuille: $\Delta P / L = 12 \mu U_{\mathrm{mean}} / H^2$",
    )
    ax1.scatter(
        [m.U_mean_m_s for m in coarse],
        [m.dp_dL_sim_Pa_m for m in coarse],
        s=75,
        marker="s",
        facecolors="none",
        edgecolors="#d97706",
        linewidths=2.0,
        zorder=4,
        label="OpenFOAM coarse (100×20)",
    )
    ax1.scatter(
        [m.U_mean_m_s for m in fine],
        [m.dp_dL_sim_Pa_m for m in fine],
        s=65,
        marker="o",
        color="#2563eb",
        zorder=5,
        label="OpenFOAM fine (200×40)",
    )

    ax1.set_ylabel(r"Pressure gradient $\Delta P / L$ [Pa/m]")
    ax1.set_title("2D Laminar Channel: Pressure Drop Validation (x ∈ [0.25, 0.45] m)")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.95)
    ax1.set_xlim(0.0, 0.112)
    ax1.set_ylim(0.0, analytical_dp_dL(0.112))

    # Bottom panel: signed relative error (%)
    u_vals = np.array([m.U_mean_m_s for m in coarse])
    err_coarse = np.array([m.dp_dL_rel_error_pct for m in coarse])
    err_fine = np.array([m.dp_dL_rel_error_pct for m in fine])

    ax2.axhline(0.0, color="#1f2937", linestyle="--", linewidth=1.2)
    ax2.plot(
        u_vals,
        err_coarse,
        marker="s",
        color="#d97706",
        linewidth=1.5,
        markersize=6.5,
        label="Coarse (100×20)",
    )
    ax2.plot(
        u_vals,
        err_fine,
        marker="o",
        color="#2563eb",
        linewidth=1.5,
        markersize=6.5,
        label="Fine (200×40)",
    )

    for u, ec, ef in zip(u_vals, err_coarse, err_fine):
        ax2.annotate(
            f"{ec:+.2f}%",
            (u, ec),
            textcoords="offset points",
            xytext=(0, -15),
            ha="center",
            fontsize=8.5,
            color="#b45309",
        )
        ax2.annotate(
            f"{ef:+.2f}%",
            (u, ef),
            textcoords="offset points",
            xytext=(0, 8),
            ha="center",
            fontsize=8.5,
            color="#1d4ed8",
        )

    max_abs_err = max(np.max(np.abs(err_coarse)), np.max(np.abs(err_fine)), 0.5)
    ax2.set_ylim(-max_abs_err * 1.75, max_abs_err * 1.5)
    ax2.set_xlabel(r"Mean inlet velocity $U_{\mathrm{mean}}$ [m/s]")
    ax2.set_ylabel("Relative error [%]")
    ax2.legend(loc="best", frameon=True, framealpha=0.95)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def plot_centerline_velocity(raw_curves: Dict[str, dict], out_path: Path) -> None:
    """Plot centerline Ux(x) along the channel vs analytical 1.5 * U_mean."""
    fig, ax = plt.subplots(figsize=(7.8, 5.0))

    colors = {
        "U002": "#059669",
        "U005": "#2563eb",
        "U010": "#dc2626",
    }

    for vel_tag, u_mean in VELOCITIES:
        color = colors[vel_tag]
        re_h = int(round(u_mean * H / NU))
        u_max = analytical_u_max(u_mean)

        fine_data = raw_curves[f"fine_{vel_tag}"]
        coarse_data = raw_curves[f"coarse_{vel_tag}"]

        # Fine mesh continuous curve
        ax.plot(
            fine_data["x"],
            fine_data["ux_center"],
            color=color,
            linewidth=2.0,
            label=f"Fine (200×40), $U_{{mean}}={u_mean:.2f}$ m/s ($Re_H={re_h}$)",
        )

        # Coarse mesh markers (subsampled for readability)
        step = max(1, len(coarse_data["x"]) // 20)
        ax.plot(
            coarse_data["x"][::step],
            coarse_data["ux_center"][::step],
            linestyle="none",
            marker="o",
            markersize=4.5,
            markerfacecolor="none",
            markeredgecolor=color,
            markeredgewidth=1.2,
            label=f"Coarse (100×20), $U_{{mean}}={u_mean:.2f}$ m/s",
        )

        # Analytical fully developed centerline velocity
        ax.axhline(
            u_max,
            color=color,
            linestyle="--",
            linewidth=1.1,
            alpha=0.75,
        )
        ax.text(
            0.495,
            u_max + 0.0025,
            f"$1.5\\,U_{{mean}} = {u_max:.3f}$ m/s",
            color=color,
            fontsize=8.5,
            ha="right",
            va="bottom",
        )

    # Highlight the pressure-fit fully developed region
    ax.axvspan(
        X_FIT_MIN,
        X_FIT_MAX,
        color="#9ca3af",
        alpha=0.14,
        label=f"Fully developed fit window [{X_FIT_MIN:.2f}, {X_FIT_MAX:.2f}] m",
    )

    ax.set_xlim(0.0, L)
    ax.set_ylim(0.0, 0.215)
    ax.set_xlabel("Axial coordinate $x$ [m]")
    ax.set_ylabel("Centerline velocity $U_x(x, y=H/2)$ [m/s]")
    ax.set_title("Centerline Velocity Development Along the 2D Channel")
    ax.legend(loc="upper center", ncol=2, fontsize=8.0, frameon=True, framealpha=0.95)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def plot_velocity_profile(raw_curves: Dict[str, dict], out_path: Path) -> None:
    """Plot normalized transverse velocity profile u(y)/U_mean vs y/H at x=0.40 m."""
    fig, ax = plt.subplots(figsize=(7.2, 5.2))

    y_ana = np.linspace(0.0, 1.0, 201)
    u_ana = analytical_profile_normalized(y_ana)

    ax.plot(
        u_ana,
        y_ana,
        color="#111827",
        linewidth=2.4,
        label=r"Analytical: $u(y)/U_{\mathrm{mean}} = 6\,(y/H)(1 - y/H)$",
        zorder=2,
    )

    colors = {"U002": "#059669", "U005": "#2563eb", "U010": "#dc2626"}
    markers_coarse = {"U002": "s", "U005": "^", "U010": "D"}

    for vel_tag, u_mean in VELOCITIES:
        color = colors[vel_tag]
        re_h = int(round(u_mean * H / NU))

        # Fine mesh (subsampled markers to keep parabolic overlay crisp)
        fine_data = raw_curves[f"fine_{vel_tag}"]
        step_f = max(1, len(fine_data["y_norm"]) // 25)
        ax.plot(
            fine_data["u_prof_norm"][::step_f],
            fine_data["y_norm"][::step_f],
            linestyle="none",
            marker="o",
            markersize=5.0,
            color=color,
            alpha=0.9,
            zorder=4,
            label=f"Fine (200×40), $Re_H={re_h}$",
        )

        # Coarse mesh (open markers)
        coarse_data = raw_curves[f"coarse_{vel_tag}"]
        step_c = max(1, len(coarse_data["y_norm"]) // 20)
        ax.plot(
            coarse_data["u_prof_norm"][::step_c],
            coarse_data["y_norm"][::step_c],
            linestyle="none",
            marker=markers_coarse[vel_tag],
            markersize=5.5,
            markerfacecolor="none",
            markeredgecolor=color,
            markeredgewidth=1.2,
            alpha=0.85,
            zorder=3,
            label=f"Coarse (100×20), $Re_H={re_h}$",
        )

    ax.set_xlim(0.0, 1.62)
    ax.set_ylim(0.0, 1.0)
    ax.set_xlabel(r"Normalized streamwise velocity $u(y) / U_{\mathrm{mean}}$ [-]")
    ax.set_ylabel(r"Normalized channel height $y / H$ [-]")
    ax.set_title(f"Fully Developed Velocity Profile at $x = {X_PROFILE:.2f}$ m")
    ax.legend(loc="center left", bbox_to_anchor=(0.02, 0.5), fontsize=8.5, frameon=True, framealpha=0.95)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Summary writers
# ---------------------------------------------------------------------------
def write_summaries(metrics: List[CaseMetrics], results_dir: Path) -> None:
    """Write validation_summary.csv and validation_summary.json."""
    csv_path = results_dir / "validation_summary.csv"
    json_path = results_dir / "validation_summary.json"

    rows = [asdict(m) for m in metrics]
    fieldnames = list(rows[0].keys())

    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)

    payload = {
        "parameters": {
            "L_m": L,
            "H_m": H,
            "rho_kg_m3": RHO,
            "nu_m2_s": NU,
            "mu_Pa_s": MU,
            "pressure_fit_window_m": [X_FIT_MIN, X_FIT_MAX],
            "profile_x_m": X_PROFILE,
        },
        "cases": rows,
    }
    with json_path.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
        fh.write("\n")


def print_summary_table(metrics: List[CaseMetrics]) -> None:
    """Print a compact markdown-friendly validation summary table to stdout."""
    header = (
        f"{'Case':<13} | {'Mesh':<6} | {'U_mean':>6} | {'Re_H':>5} | "
        f"{'dP/L sim':>9} | {'dP/L ana':>9} | {'dP err%':>8} | "
        f"{'U_c sim':>8} | {'U_max':>7} | {'U err%':>8} | {'Time':>6}"
    )
    print(header)
    print("-" * len(header))
    for m in metrics:
        print(
            f"{m.case:<13} | {m.mesh:<6} | {m.U_mean_m_s:>6.2f} | {m.Re_H:>5.0f} | "
            f"{m.dp_dL_sim_Pa_m:>9.3f} | {m.dp_dL_ana_Pa_m:>9.3f} | {m.dp_dL_rel_error_pct:>+7.3f}% | "
            f"{m.U_centerline_sim_m_s:>8.5f} | {m.U_max_ana_m_s:>7.4f} | {m.U_max_rel_error_pct:>+7.3f}% | "
            f"{m.latest_time:>6}"
        )


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent

    parser = argparse.ArgumentParser(
        description="Validate 2D laminar channel OpenFOAM simulations against Poiseuille law."
    )
    parser.add_argument(
        "--cases-dir",
        type=Path,
        default=repo_root / "cases",
        help="Path to the OpenFOAM cases directory (default: <repo>/cases).",
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=repo_root / "results",
        help="Path to output results directory (default: <repo>/results).",
    )
    args = parser.parse_args()

    figures_dir = args.results_dir / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)

    metrics, raw_curves = analyze_cases(args.cases_dir)
    write_summaries(metrics, args.results_dir)

    configure_plot_style()
    plot_pressure_drop(metrics, figures_dir / "pressure_drop_validation.png")
    plot_centerline_velocity(raw_curves, figures_dir / "centerline_velocity.png")
    plot_velocity_profile(raw_curves, figures_dir / "velocity_profile_developed.png")

    print_summary_table(metrics)
    print(f"\nSaved summaries to: {args.results_dir}")
    print(f"Saved figures to:   {figures_dir}")


if __name__ == "__main__":
    main()
