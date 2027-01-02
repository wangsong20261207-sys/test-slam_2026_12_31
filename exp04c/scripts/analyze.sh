#!/usr/bin/env bash
set -euo pipefail

# Complete reproducible analysis and plotting script for exp04c.
# Required env vars:
#   WORK_DIR          Path to unpacked exp04c workspace
#   VENV_PY           Path to Python interpreter with NumPy, SciPy, Matplotlib (assertions enabled via -B)
# Optional env vars:
#   CHECK8_DIR        Output dir from check8 split_prior.py run (default: $WORK_DIR/check8)
#   CHECK8_EXTRA_DIR  Output dir from check8_extra split_prior.py run (default: $WORK_DIR/check8_extra)
#   FULL_DIR          Output dir from full split_prior.py run (default: $WORK_DIR/full)
#   EVAL_DIR          Evaluation output directory (default: $WORK_DIR/work_eval)
#   FIG_DIR           Figure output directory (default: $WORK_DIR/figures)
#   LOG_DIR           Log output directory (default: $WORK_DIR/work_logs)

: "${WORK_DIR:?Set WORK_DIR}"
: "${VENV_PY:?Set VENV_PY}"

CHECK8_DIR="${CHECK8_DIR:-${WORK_DIR}/check8}"
CHECK8_EXTRA_DIR="${CHECK8_EXTRA_DIR:-${WORK_DIR}/check8_extra}"
FULL_DIR="${FULL_DIR:-${WORK_DIR}/full}"
EVAL_DIR="${EVAL_DIR:-${WORK_DIR}/work_eval}"
FIG_DIR="${FIG_DIR:-${WORK_DIR}/figures}"
LOG_DIR="${LOG_DIR:-${WORK_DIR}/work_logs}"

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

mkdir -p "${EVAL_DIR}" "${FIG_DIR}" "${LOG_DIR}"

env -C "${WORK_DIR}" "${VENV_PY}" -B "${WORK_DIR}/analyze_exp04c.py" \
  --work-dir "${WORK_DIR}" \
  --check8-dir "${CHECK8_DIR}" \
  --check8-extra-dir "${CHECK8_EXTRA_DIR}" \
  --full-dir "${FULL_DIR}" \
  --out-dir "${EVAL_DIR}" \
  2>&1 | tee "${LOG_DIR}/analyze_exp04c.log"

env -C "${WORK_DIR}" "${VENV_PY}" -B "${WORK_DIR}/plot_exp04c.py" \
  --eval-dir "${EVAL_DIR}" \
  --fig-dir "${FIG_DIR}" \
  2>&1 | tee "${LOG_DIR}/plot_exp04c.log"
