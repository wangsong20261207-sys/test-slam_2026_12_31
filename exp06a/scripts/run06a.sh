#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="${PY:-python3}"
mkdir -p work_logs
sha256sum -c SHA256SUMS | tee work_logs/hashes.log
"$PY" -B score06a.py --check | tee work_logs/check.log
"$PY" -B score06a.py --out results | tee work_logs/run.log
