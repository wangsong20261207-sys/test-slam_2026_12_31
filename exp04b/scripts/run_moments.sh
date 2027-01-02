#!/usr/bin/env bash
set -euo pipefail

# Complete reproducible runner for exp04b moments.py (check8 and full cache).
# Required env vars:
#   WORK_DIR      Path to unpacked exp04b workspace containing moments.py and SHA256SUMS
#   VENV_PY       Path to Python interpreter with NumPy (assertions enabled via -B)
#   SNAPSHOT_BIN  Absolute path to verified exp04a first_lin_snapshots.bin
# Optional env vars:
#   CHECK8_OUT    Output dir for 8-frame check (default: $WORK_DIR/check8)
#   FULL_OUT      Output dir for full 2473-frame run (default: $WORK_DIR/full)
#   LOG_DIR       Log directory (default: $WORK_DIR/work_logs)

: "${WORK_DIR:?Set WORK_DIR}"
: "${VENV_PY:?Set VENV_PY}"
: "${SNAPSHOT_BIN:?Set SNAPSHOT_BIN}"

CHECK8_OUT="${CHECK8_OUT:-${WORK_DIR}/check8}"
FULL_OUT="${FULL_OUT:-${WORK_DIR}/full}"
LOG_DIR="${LOG_DIR:-${WORK_DIR}/work_logs}"

EXPECTED_BYTES="470999064"
EXPECTED_SHA256="401bec729e7b451f2ccddfc33e82d27131a1dcb20a5a8d6eae195f91eb29d68d"

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

mkdir -p "${LOG_DIR}"
env -C "${WORK_DIR}" sha256sum -c --quiet SHA256SUMS

test -f "${SNAPSHOT_BIN}"
ACTUAL_BYTES="$(stat -c '%s' "${SNAPSHOT_BIN}")"
ACTUAL_SHA256="$(sha256sum "${SNAPSHOT_BIN}" | awk '{print $1}')"
test "${ACTUAL_BYTES}" = "${EXPECTED_BYTES}"
test "${ACTUAL_SHA256}" = "${EXPECTED_SHA256}"

echo "SNAPSHOT_CACHE_OK bytes=${ACTUAL_BYTES} sha256=${ACTUAL_SHA256}" | tee "${LOG_DIR}/snapshot_cache_verify.log"

env -C "${WORK_DIR}" "${VENV_PY}" -B "${WORK_DIR}/moments.py" --out "${CHECK8_OUT}" \
  2>&1 | tee "${LOG_DIR}/check8_run.log"

env -C "${WORK_DIR}" "${VENV_PY}" -B "${WORK_DIR}/moments.py" --bin "${SNAPSHOT_BIN}" --out "${FULL_OUT}" \
  2>&1 | tee "${LOG_DIR}/full_run.log"
