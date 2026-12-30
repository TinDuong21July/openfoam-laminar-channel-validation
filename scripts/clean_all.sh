#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

if [ -d "${REPO_ROOT}/cases" ]; then
    rm -rf "${REPO_ROOT}/cases"
    echo "Removed ${REPO_ROOT}/cases"
else
    echo "No cases/ directory to remove."
fi

# Clean optional Python bytecode caches without touching analysis/, results/, case_template/, or scripts/
find "${REPO_ROOT}" -maxdepth 3 -type d -name "__pycache__" -exec rm -rf {} + 2>/dev/null || true

echo "Clean complete. Preserved case_template/, scripts/, analysis/, and results/."
