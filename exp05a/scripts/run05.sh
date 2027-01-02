#!/usr/bin/env bash
# Run from the unpacked task folder. BAG_PATH points to an existing validated derived bag.
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$(pwd -P)"
: "${BAG_PATH:?Set the absolute path to the exp04a IMU + LiDAR bag}"
: "${WORK_DIR:?Set an unused absolute work directory outside the repository}"
export WORK_DIR BAG_PATH
test ! -e "$WORK_DIR"
[[ "$BAG_PATH" = /* && "$WORK_DIR" = /* ]]
PY="${VENV_PY:-python3}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export DOCKER_IMAGE="${DOCKER_IMAGE:-slam-exp02a:local}"
export MAX_IN_FLIGHT=3
unset CONTAINER_NAME REPLAY_LOG INSPECT_LOG PATCH_PATH POST_PATCH_SUMS BUILD_LOG LDD_LOG BUILD_INFO_JSON
sha256sum -c SHA256SUMS
printf '%s  %s\n' 08f45f2f3945d3ae800df99a80c101ea12f889c735af8e6b300cbfa1057d3cf8 "$BAG_PATH" | sha256sum -c -
docker image inspect "$DOCKER_IMAGE" --format '{{.Id}}'
"$PY" -B test05.py
"$PY" -B setup_05a.py "$WORK_DIR"
export CONFIG_PATH="$WORK_DIR/prepared/v050.yaml"
printf '%s  %s\n' 041a654cc979838f5eeffe839e9fec0a6c6ab041b30d096bfaeabf3d49fad97f "$CONFIG_PATH" | sha256sum -c -
bash "$WORK_DIR/build.sh"
mkdir "$WORK_DIR/smoke"
docker run --rm --network none -u "$(id -u):$(id -g)" -e HOME=/tmp \
  -v "$BAG_PATH:/data.bag:ro" -v "$WORK_DIR:/work:rw" "$DOCKER_IMAGE" \
  bash -lc 'set -eo pipefail; source /opt/ros/noetic/setup.bash; python3 -B /work/make_smoke_bag.py --in-bag /data.bag --out-bag /work/smoke/input.bag --max-scans 150 --imu-tail-s 0.25'
for run in off on; do
    sn=""
    if [[ "$run" = on ]]; then sn=first_lin_snapshots.bin; fi
    BAG_PATH="$WORK_DIR/smoke/input.bag" RUN_ID="test_${run}_$$" OUT_DIR="$WORK_DIR/smoke/$run" \
        SNAPSHOT_NAME="$sn" bash "$WORK_DIR/replay.sh"
done
for a in traj.SQUARE belief_odom.csv; do cmp "$WORK_DIR/smoke/off/$a" "$WORK_DIR/smoke/on/$a"; done
"$PY" -B trace05.py "$WORK_DIR/smoke/on/first_lin_snapshots.bin" "$WORK_DIR/smoke/trace" --mode smoke
RUN_ID="v050_$$" OUT_DIR="$WORK_DIR/full" SNAPSHOT_NAME=first_lin_snapshots.bin bash "$WORK_DIR/replay.sh"
"$PY" -B - <<'PY'
import os,json,hashlib
from pathlib import Path
r=Path(os.environ["WORK_DIR"])/"full"
m=json.loads((r/"replay_meta.json").read_bytes())
assert (m["imu_sent"],m["scans_sent"],m["ack_count"],m["last_ack_seq"])==(124651,3123,3123,3122)
assert m["fastlio_exit_code"]==m["bag_to_square_rc"]==0
assert m["square_rows"]==m["belief_odom_csv_rows"]==m["belief_count"]==3120
ref=json.loads(Path('inputs/main_chain_diff.json').read_bytes())
for k,name in [('square','traj.SQUARE'),('belief_odom','belief_odom.csv')]:
    h=hashlib.sha256((r/name).read_bytes()).hexdigest()
    print(name,h)
    assert h==m[k+('_csv' if k=='belief_odom' else '')+'_sha256']==ref[k+'_sha256_ref']
print('FULL_CHAIN_OK')
PY
"$PY" -B trace05.py "$WORK_DIR/full/first_lin_snapshots.bin" "$WORK_DIR/traced" --mode full
"$PY" -B probe05.py "$WORK_DIR/traced/probe_inputs.zip" "$WORK_DIR/probe"
