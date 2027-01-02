#!/usr/bin/env bash
set -euo pipefail

# Complete reproducible build script for exp04a (read-only first-linearization snapshot).
# Required env vars (with sensible defaults relative to WORK_DIR):
#   WORK_DIR        Path to unpacked exp04a workspace containing prepared/catkin_ws
# Optional env vars:
#   DOCKER_IMAGE    Container image tag (default: slam-exp02a:local)
#   BUILD_JOBS      Parallel make jobs (default: 2)
#   BUILD_LOG       Output path for catkin_make log (default: $WORK_DIR/work_logs/catkin_build.log)
#   LDD_LOG         Output path for ldd check (default: $WORK_DIR/work_diag/ldd_fastlio_mapping.txt)
#   BUILD_INFO_JSON Output path for build metadata JSON (default: $WORK_DIR/work_diag/build_info.json)
#   PATCH_PATH      Relative unified diff path (default: $WORK_DIR/work_diag/exp04a_first_lin_snapshot.patch)
#   POST_PATCH_SUMS Post-patch SHA-256 manifest (default: $WORK_DIR/work_diag/exp04a_post_patch.sha256)

: "${WORK_DIR:?Set WORK_DIR to the unpacked exp04a working directory}"
DOCKER_IMAGE="${DOCKER_IMAGE:-slam-exp02a:local}"
BUILD_JOBS="${BUILD_JOBS:-2}"
BUILD_LOG="${BUILD_LOG:-${WORK_DIR}/work_logs/catkin_build.log}"
LDD_LOG="${LDD_LOG:-${WORK_DIR}/work_diag/ldd_fastlio_mapping.txt}"
BUILD_INFO_JSON="${BUILD_INFO_JSON:-${WORK_DIR}/work_diag/build_info.json}"
PATCH_PATH="${PATCH_PATH:-${WORK_DIR}/work_diag/exp04a_first_lin_snapshot.patch}"
POST_PATCH_SUMS="${POST_PATCH_SUMS:-${WORK_DIR}/work_diag/exp04a_post_patch.sha256}"

WS_DIR="${WORK_DIR}/prepared/catkin_ws"
test -d "${WS_DIR}/src/FAST_LIO"
mkdir -p "$(dirname "${BUILD_LOG}")" "$(dirname "${LDD_LOG}")" "$(dirname "${BUILD_INFO_JSON}")"

UID_NUM="$(id -u)"
GID_NUM="$(id -g)"
IMG_ID="$(docker image inspect "${DOCKER_IMAGE}" --format '{{.Id}}')"

docker run --rm --network none \
  -u "${UID_NUM}:${GID_NUM}" \
  -w /ws \
  -e HOME=/tmp \
  -e ROS_HOME=/tmp/.ros \
  -v "${WS_DIR}:/ws:rw" \
  "${DOCKER_IMAGE}" \
  bash -lc "set -eo pipefail; source /opt/ros/noetic/setup.bash; catkin_make -j${BUILD_JOBS}" \
  2>&1 | tee "${BUILD_LOG}"

BIN_PATH="${WS_DIR}/devel/lib/fast_lio/fastlio_mapping"
test -x "${BIN_PATH}"

docker run --rm --network none \
  -u "${UID_NUM}:${GID_NUM}" \
  -v "${WS_DIR}:/ws:ro" \
  "${DOCKER_IMAGE}" \
  bash -lc 'set -eo pipefail; source /opt/ros/noetic/setup.bash; ldd /ws/devel/lib/fast_lio/fastlio_mapping' \
  > "${LDD_LOG}"

WORK_DIR="${WORK_DIR}" DOCKER_IMAGE="${DOCKER_IMAGE}" IMG_ID="${IMG_ID}" BUILD_JOBS="${BUILD_JOBS}" \
LDD_LOG="${LDD_LOG}" BUILD_INFO_JSON="${BUILD_INFO_JSON}" PATCH_PATH="${PATCH_PATH}" \
POST_PATCH_SUMS="${POST_PATCH_SUMS}" BUILD_LOG="${BUILD_LOG}" \
python3 -B - <<'PY'
import hashlib, json, os
from pathlib import Path

work = Path(os.environ["WORK_DIR"])
ws = work / "prepared/catkin_ws"
bin_p = ws / "devel/lib/fast_lio/fastlio_mapping"
patch_p = Path(os.environ["PATCH_PATH"])
sums_p = Path(os.environ["POST_PATCH_SUMS"])
ldd_lines = Path(os.environ["LDD_LOG"]).read_text(encoding="utf-8").splitlines()
missing = [ln for ln in ldd_lines if "not found" in ln]
build_log = Path(os.environ["BUILD_LOG"]).read_text(encoding="utf-8", errors="replace").splitlines()
notes = [ln for ln in build_log if any(k in ln for k in ("Current CPU", "Processer number", "core for MP", "Built target fastlio_mapping"))]

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()

post_map = {}
for ln in sums_p.read_text(encoding="utf-8").splitlines():
    if ln.strip():
        digest, rel = ln.split(None, 1)
        post_map[rel.strip()] = digest

info = {
    "build_command": f"docker run --rm --network none -u <uid>:<gid> -w /ws -e HOME=/tmp -e ROS_HOME=/tmp/.ros -v <WORK_DIR>/prepared/catkin_ws:/ws:rw {os.environ['DOCKER_IMAGE']} bash -lc 'set -eo pipefail; source /opt/ros/noetic/setup.bash; catkin_make -j{os.environ['BUILD_JOBS']}'",
    "container_workspace_mount": "/ws",
    "docker_image": os.environ["DOCKER_IMAGE"],
    "docker_image_id": os.environ["IMG_ID"],
    "network_mode": "none",
    "cmake_build_notes": notes,
    "cxx_flags_from_cmakelists": "-std=c++14 -O3 -pthread -fexceptions + OpenMP (CMAKE_BUILD_TYPE Debug overridden by hardcoded CMAKE_CXX_FLAGS)",
    "binary_path_rel": "prepared/catkin_ws/devel/lib/fast_lio/fastlio_mapping",
    "binary_bytes": bin_p.stat().st_size,
    "binary_sha256": sha256_file(bin_p),
    "belief_patch_sha256": sha256_file(ws / "smfeval/exporters/fast_lio2/belief-publisher.patch"),
    "hesai_telemetry_patch_sha256": sha256_file(work / "inputs/exp02b1_hesai_and_telemetry.patch"),
    "exp04a_snapshot_patch_sha256": sha256_file(patch_p),
    "post_patch_sha256": post_map,
    "ldd_lines": len(ldd_lines),
    "ldd_missing_count": len(missing),
}
Path(os.environ["BUILD_INFO_JSON"]).write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
if missing:
    raise SystemExit(f"Missing shared libraries in ldd: {missing}")
print(f"BUILD_OK binary_bytes={info['binary_bytes']} binary_sha256={info['binary_sha256']} ldd_missing=0")
PY
