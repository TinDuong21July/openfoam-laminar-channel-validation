#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
TEMPLATE_DIR="${REPO_ROOT}/case_template"
CASES_DIR="${REPO_ROOT}/cases"

# Source OpenFOAM environment if not already loaded
if [ -z "${WM_PROJECT_DIR:-}" ]; then
    OPENFOAM_RC=""
    for candidate in \
        /usr/lib/openfoam/openfoam2412/etc/bashrc \
        /usr/lib/openfoam/openfoam*/etc/bashrc \
        /opt/openfoam*/etc/bashrc; do
        if [ -f "${candidate}" ]; then
            OPENFOAM_RC="${candidate}"
            break
        fi
    done

    if [ -z "${OPENFOAM_RC}" ]; then
        echo "ERROR: Could not locate OpenFOAM etc/bashrc. Please source OpenFOAM first." >&2
        exit 1
    fi

    set +eu
    # shellcheck disable=SC1090
    source "${OPENFOAM_RC}"
    set -eu
fi

echo "Using OpenFOAM: ${WM_PROJECT_DIR} (${WM_PROJECT_VERSION:-unknown})"

if [ ! -d "${TEMPLATE_DIR}" ]; then
    echo "ERROR: case_template directory not found at ${TEMPLATE_DIR}" >&2
    exit 1
fi

mkdir -p "${CASES_DIR}"

# Mesh configurations: "name nx ny"
MESHES=(
    "coarse 100 20"
    "fine 200 40"
)

# Velocity configurations: "tag U_mean"
VELOCITIES=(
    "U002 0.02"
    "U005 0.05"
    "U010 0.10"
)

for mesh_spec in "${MESHES[@]}"; do
    read -r mesh_name nx ny <<< "${mesh_spec}"

    for vel_spec in "${VELOCITIES[@]}"; do
        read -r vel_tag u_mean <<< "${vel_spec}"

        case_name="${mesh_name}_${vel_tag}"
        case_dir="${CASES_DIR}/${case_name}"

        echo "=== Running ${case_name} (mesh=${nx}x${ny}x1, U_mean=${u_mean} m/s) ==="

        rm -rf "${case_dir}"
        cp -r "${TEMPLATE_DIR}" "${case_dir}"

        # Update mesh resolution in system/blockMeshDict
        sed -i -E "s/^nx[[:space:]]+[0-9]+;/nx      ${nx};/" "${case_dir}/system/blockMeshDict"
        sed -i -E "s/^ny[[:space:]]+[0-9]+;/ny      ${ny};/" "${case_dir}/system/blockMeshDict"

        # Update inlet and initial velocity in 0/U
        sed -i -E "s/uniform \([0-9.eE+-]+ 0 0\);/uniform (${u_mean} 0 0);/g" "${case_dir}/0/U"

        (
            cd "${case_dir}"
            blockMesh > log.blockMesh 2>&1
            checkMesh > log.checkMesh 2>&1
            simpleFoam > log.simpleFoam 2>&1
            postProcess -func sampleDict -latestTime > log.postProcess 2>&1
        )

        mesh_ok="$(grep -E "Mesh OK\.|Failed [0-9]+ mesh checks" "${case_dir}/log.checkMesh" | tail -n 1 || echo "unknown")"
        conv_line="$(grep -E "SIMPLE solution converged in" "${case_dir}/log.simpleFoam" | tail -n 1 || echo "Reached endTime")"
        echo "  checkMesh: ${mesh_ok}"
        echo "  solver   : ${conv_line}"
    done
done

echo "All 6 cases completed successfully."
