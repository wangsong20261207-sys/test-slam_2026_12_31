#!/usr/bin/env bash
set -euo pipefail

# Complete reproducible runner for exp05b (prepare, verify, unit test, refit, recheck).
# Required env vars:
#   WORK_DIR      Path to unpacked exp05b workspace
#   VENV_PY       Path to Python interpreter with NumPy & SciPy (assertions enabled via -B)
#   SNAPSHOT_BIN  Absolute path to verified exp05a first_lin_snapshots.bin (with .lineage sidecar)
# Optional env vars:
#   EXP05A_PROBE  Path to exp05a traced/probe_inputs.zip (used by prepare05b.py)
#   EXP05A_REPO   Path to repository checkout containing exp05a (used by prepare05b.py)
#   RESULTS_DIR   Output dir for refit05b.py main run (default: $WORK_DIR/results)
#   RECHECK_DIR   Output dir for evaluate recheck (default: $WORK_DIR/recheck)
#   LOG_DIR       Log directory (default: $WORK_DIR/work_logs)

: "${WORK_DIR:?Set WORK_DIR}"
: "${VENV_PY:?Set VENV_PY}"
: "${SNAPSHOT_BIN:?Set SNAPSHOT_BIN}"

RESULTS_DIR="${RESULTS_DIR:-${WORK_DIR}/results}"
RECHECK_DIR="${RECHECK_DIR:-${WORK_DIR}/recheck}"
LOG_DIR="${LOG_DIR:-${WORK_DIR}/work_logs}"

EXPECTED_SNAP_BYTES="470999064"
EXPECTED_SNAP_SHA256="401bec729e7b451f2ccddfc33e82d27131a1dcb20a5a8d6eae195f91eb29d68d"
EXPECTED_LIN_BYTES="332314204"
EXPECTED_LIN_SHA256="30cab8a5fc1cf2ec7a017d2d6ee8f958b19673a9f3e54231ba2082ec1e3d02f5"

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

mkdir -p "${LOG_DIR}"
env -C "${WORK_DIR}" sha256sum -c SHA256SUMS 2>&1 | tee "${LOG_DIR}/bundle_sha256_check.log"
env -C "${WORK_DIR}" "${VENV_PY}" -B prepare05b.py 2>&1 | tee "${LOG_DIR}/prepare05b.log"
env -C "${WORK_DIR}" sha256sum -c PROBE_SHA256SUMS 2>&1 | tee "${LOG_DIR}/probe_sha256_check.log"
env -C "${WORK_DIR}" "${VENV_PY}" -B test05b.py 2>&1 | tee "${LOG_DIR}/test05b.log"

test -f "${SNAPSHOT_BIN}"
test -f "${SNAPSHOT_BIN}.lineage"
S_BYTES="$(stat -c '%s' "${SNAPSHOT_BIN}")"
L_BYTES="$(stat -c '%s' "${SNAPSHOT_BIN}.lineage")"
S_SHA="$(sha256sum "${SNAPSHOT_BIN}" | awk '{print $1}')"
L_SHA="$(sha256sum "${SNAPSHOT_BIN}.lineage" | awk '{print $1}')"
test "${S_BYTES}" = "${EXPECTED_SNAP_BYTES}"
test "${S_SHA}" = "${EXPECTED_SNAP_SHA256}"
test "${L_BYTES}" = "${EXPECTED_LIN_BYTES}"
test "${L_SHA}" = "${EXPECTED_LIN_SHA256}"
printf 'CACHE_OK snap_bytes=%s snap_sha256=%s\nCACHE_OK lineage_bytes=%s lineage_sha256=%s\n' \
  "${S_BYTES}" "${S_SHA}" "${L_BYTES}" "${L_SHA}" | tee "${LOG_DIR}/snapshot_lineage_verify.log"

env -C "${WORK_DIR}" "${VENV_PY}" -B refit05b.py --bin "${SNAPSHOT_BIN}" --out "${RESULTS_DIR}" \
  2>&1 | tee "${LOG_DIR}/run.log"
env -C "${WORK_DIR}" "${VENV_PY}" -B refit05b.py --evaluate "${RESULTS_DIR}/statistics.npz" --out "${RECHECK_DIR}" \
  2>&1 | tee "${LOG_DIR}/recheck.log"
cmp "${RESULTS_DIR}/fits.csv" "${RECHECK_DIR}/fits.csv"
cmp "${RESULTS_DIR}/weighted_contrasts.csv" "${RECHECK_DIR}/weighted_contrasts.csv"
echo "RECHECK_BYTE_IDENTICAL_OK" | tee -a "${LOG_DIR}/recheck.log"
