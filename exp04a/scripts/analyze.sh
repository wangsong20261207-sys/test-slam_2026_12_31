#!/usr/bin/env bash
set -euo pipefail

# Complete reproducible analysis script for exp04a.
# Required env vars:
#   WORK_DIR   Path to unpacked exp04a workspace
#   VENV_PY    Path to Python interpreter with NumPy, SciPy, Matplotlib (assertions enabled via -B)
# Optional env vars:
#   RUN_DIR    Completed replay directory (default: $WORK_DIR/runs/v050_full)
#   REF_DIR    Archived reference directory (default: $WORK_DIR/reference)
#   EVAL_DIR   Evaluation output directory (default: $WORK_DIR/work_eval)
#   FIG_DIR    Figure output directory (default: $WORK_DIR/figures)
#   SAMPLE_NPZ Sample snapshot output path (default: $WORK_DIR/samples/sample_snapshots.npz)
#   LOG_DIR    Log output directory (default: $WORK_DIR/work_logs)

: "${WORK_DIR:?Set WORK_DIR}"
: "${VENV_PY:?Set VENV_PY to Python with numpy/scipy/matplotlib}"

RUN_DIR="${RUN_DIR:-${WORK_DIR}/runs/v050_full}"
REF_DIR="${REF_DIR:-${WORK_DIR}/reference}"
EVAL_DIR="${EVAL_DIR:-${WORK_DIR}/work_eval}"
FIG_DIR="${FIG_DIR:-${WORK_DIR}/figures}"
SAMPLE_NPZ="${SAMPLE_NPZ:-${WORK_DIR}/samples/sample_snapshots.npz}"
LOG_DIR="${LOG_DIR:-${WORK_DIR}/work_logs}"

mkdir -p "${EVAL_DIR}" "${FIG_DIR}" "$(dirname "${SAMPLE_NPZ}")" "${LOG_DIR}"

"${VENV_PY}" -B "${WORK_DIR}/analyze_exp04a.py" \
  --run-dir "${RUN_DIR}" \
  --ref-dir "${REF_DIR}" \
  --out-dir "${EVAL_DIR}" \
  --sample-out "${SAMPLE_NPZ}" \
  2>&1 | tee "${LOG_DIR}/analyze_exp04a.log"

"${VENV_PY}" -B "${WORK_DIR}/verify_sample_snapshots.py" \
  --sample "${SAMPLE_NPZ}" \
  --core-dir "${WORK_DIR}" \
  2>&1 | tee "${LOG_DIR}/verify_sample_snapshots.log"

"${VENV_PY}" -B "${WORK_DIR}/plot_exp04a.py" \
  --eval-dir "${EVAL_DIR}" \
  --fig-dir "${FIG_DIR}" \
  2>&1 | tee "${LOG_DIR}/plot_exp04a.log"
