#!/usr/bin/env bash
set -euo pipefail

# Complete isolated replay script for exp04a (single clean empty-map restart).
# Required env vars:
#   WORK_DIR        Path to unpacked exp04a workspace
#   BAG_PATH        Path to input ROS 1 bag (.bag)
#   CONFIG_PATH     Path to YAML config (e.g. $WORK_DIR/prepared/v050.yaml)
#   OUT_DIR         Output directory on host (created if missing)
#   RUN_ID          Identifier passed to replay_fastlio.py
# Optional env vars:
#   SNAPSHOT_NAME   Filename inside OUT_DIR for binary snapshots; empty disables capture
#   DOCKER_IMAGE    Container image tag (default: slam-exp02a:local)
#   MAX_IN_FLIGHT   ACK flow control window (default: 3)
#   CONTAINER_NAME  Docker container name (default: exp04a_${RUN_ID})
#   REPLAY_LOG      Host path for stdout/stderr log (default: $OUT_DIR/replay.log)
#   INSPECT_LOG     Host path for docker inspect status (default: $OUT_DIR/docker_inspect.txt)

: "${WORK_DIR:?Set WORK_DIR}"
: "${BAG_PATH:?Set BAG_PATH}"
: "${CONFIG_PATH:?Set CONFIG_PATH}"
: "${OUT_DIR:?Set OUT_DIR}"
: "${RUN_ID:?Set RUN_ID}"

SNAPSHOT_NAME="${SNAPSHOT_NAME:-}"
DOCKER_IMAGE="${DOCKER_IMAGE:-slam-exp02a:local}"
MAX_IN_FLIGHT="${MAX_IN_FLIGHT:-3}"
CONTAINER_NAME="${CONTAINER_NAME:-exp05a_${RUN_ID}}"
REPLAY_LOG="${REPLAY_LOG:-${OUT_DIR}/replay.log}"
INSPECT_LOG="${INSPECT_LOG:-${OUT_DIR}/docker_inspect.txt}"

WS_DIR="${WORK_DIR}/prepared/catkin_ws"
TOOLS_DIR="${WORK_DIR}/tools"
BAG_DIR="$(dirname "${BAG_PATH}")"
BAG_BASE="$(basename "${BAG_PATH}")"
CFG_DIR="$(dirname "${CONFIG_PATH}")"
CFG_BASE="$(basename "${CONFIG_PATH}")"

test -f "${BAG_PATH}"
test -f "${CONFIG_PATH}"
test -x "${WS_DIR}/devel/lib/fast_lio/fastlio_mapping"
test -f "${TOOLS_DIR}/replay_fastlio.py"

mkdir -p "${OUT_DIR}" "$(dirname "${REPLAY_LOG}")" "$(dirname "${INSPECT_LOG}")"
if docker container inspect "${CONTAINER_NAME}" > /dev/null 2>&1; then echo "Use a new RUN_ID"; exit 2; fi

SNAP_ENV_VAL=""
if [[ -n "${SNAPSHOT_NAME}" ]]; then
  SNAP_ENV_VAL="/out/${SNAPSHOT_NAME}"
fi

UID_NUM="$(id -u)"
GID_NUM="$(id -g)"

set +e
docker run \
  --name "${CONTAINER_NAME}" \
  --network none \
  -u "${UID_NUM}:${GID_NUM}" \
  -e HOME=/tmp \
  -e ROS_HOME=/tmp/.ros \
  -e ROS_LOG_DIR=/tmp/ros_log \
  -e ROS_IP=127.0.0.1 \
  -e ROS_HOSTNAME=localhost \
  -e EXP04A_SNAPSHOT_PATH="${SNAP_ENV_VAL}" \
  -v "${WS_DIR}:/ws:rw" \
  -v "${BAG_DIR}:/data:ro" \
  -v "${CFG_DIR}:/cfg:ro" \
  -v "${TOOLS_DIR}:/tools:ro" \
  -v "${OUT_DIR}:/out:rw" \
  "${DOCKER_IMAGE}" \
  bash -lc "set -eo pipefail; source /opt/ros/noetic/setup.bash; source /ws/devel/setup.bash; python3 -B /tools/replay_fastlio.py --bag '/data/${BAG_BASE}' --config '/cfg/${CFG_BASE}' --binary /ws/devel/lib/fast_lio/fastlio_mapping --bag-to-square /ws/smfeval/exporters/fast_lio2/bag_to_square.py --out-dir /out --run-id '${RUN_ID}' --max-in-flight '${MAX_IN_FLIGHT}'" \
  2>&1 | tee "${REPLAY_LOG}"
DOCKER_RC=$?
set -e

INSPECT_LINE="$(docker inspect "${CONTAINER_NAME}" --format '{{.State.ExitCode}} {{.State.OOMKilled}} {{.State.StartedAt}} {{.State.FinishedAt}}')"
echo "docker_rc=${DOCKER_RC} inspect=${INSPECT_LINE}" | tee "${INSPECT_LOG}"
docker rm "${CONTAINER_NAME}" >/dev/null

if [[ "${DOCKER_RC}" -ne 0 ]]; then
  exit "${DOCKER_RC}"
fi
EXIT_CODE="$(awk '{print $1}' <<< "${INSPECT_LINE}")"
OOM_KILLED="$(awk '{print $2}' <<< "${INSPECT_LINE}")"
test "${EXIT_CODE}" = "0"
test "${OOM_KILLED}" = "false"
