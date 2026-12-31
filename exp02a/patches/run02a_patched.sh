#!/usr/bin/env bash
# Starter for a Docker-enabled Ubuntu host. No source bind mounts and no robot access.
set -eo pipefail
umask 077
cd -- "$(dirname -- "$0")"
case "$1" in
  probe|smoke) action="$1" ;;
  *) echo 'Use bash run02a.sh probe or bash run02a.sh smoke'; exit 2 ;;
esac
sha256sum --check --quiet SHA256SUMS
mkdir -p results_docker
out="$(mktemp -d "$PWD/results_docker/${action}.XXXXXX")"
echo "Results: $out"
exec > >(tee "$out/host.log") 2>&1
command -v docker >/dev/null || { echo 'NO_DOCKER_CLI'; exit 20; }
docker version --format 'server={{.Server.Version}}'
image="${EXP02_IMAGE:-osrf/ros:noetic-desktop-full-focal}"
if ! docker image inspect "$image" >/dev/null 2>&1; then
  docker pull "$image"
fi
docker image inspect --format '{{.Id}} {{json .RepoDigests}} {{.Os}}/{{.Architecture}}' "$image" | tee "$out/image.txt"
image_id="$(docker image inspect --format '{{.Id}}' "$image")"
# Stage a clean copy with only the checksummed files.
stage="$out/input"
mkdir "$stage"
cp SHA256SUMS "$stage/"
while read -r hash file; do
  [[ "$file" != /* && "$file" != *..* && -f "$file" && ! -L "$file" ]] || exit 3
  mkdir -p "$stage/$(dirname -- "$file")"
  cp -- "$file" "$stage/$file"
done <SHA256SUMS
(cd "$stage" && sha256sum --check --quiet SHA256SUMS)
# Apply minimal 1-line MasterProxy.getPid() fix ONLY inside the staged copy.
patch_rs="$PWD/patches/ros_static.py.patch"
test -f "$patch_rs"
old_rs_hash="$(sha256sum "$stage/06_experiments/ros_static.py" | awk '{print $1}')"
(
  cd "$stage"
  git apply --check "$patch_rs"
  git apply "$patch_rs"
)
new_rs_hash="$(sha256sum "$stage/06_experiments/ros_static.py" | awk '{print $1}')"
echo "STAGED_PATCH_APPLIED 06_experiments/ros_static.py old=$old_rs_hash new=$new_rs_hash"
sed -i "s|^${old_rs_hash}  06_experiments/ros_static.py$|${new_rs_hash}  06_experiments/ros_static.py|" "$stage/SHA256SUMS"
(cd "$stage" && sha256sum --check --quiet SHA256SUMS)
# A Docker daemon may be on a different filesystem; docker cp works in that case too.
cid="$(docker create --network none --workdir /exp02 --entrypoint /bin/bash "$image_id" -ec '
  mkdir -p 07_results
  bash run02.sh probe
  /usr/bin/python3 -B check_basis.py
  if [[ "$1" == smoke ]]; then bash run02.sh smoke; fi
' -- "$action")"
[[ "$cid" =~ ^[a-f0-9]{64}$ ]] || exit 4
echo "Container: $cid"
docker cp "$stage/." "$cid:/exp02"
docker start "$cid" >/dev/null
rc="$(docker wait "$cid")"
docker logs "$cid" 2>&1 | tee "$out/container.log"
docker inspect --format 'ExitCode={{.State.ExitCode}} OOMKilled={{.State.OOMKilled}}' "$cid" | tee "$out/status.txt"
docker cp "$cid:/exp02/07_results/." "$out/"
# Only remove this run's stopped, disposable container after evidence is copied.
docker rm "$cid" >/dev/null
if [[ "$rc" != 0 ]]; then echo "CONTAINER_FAILED $rc"; exit "$rc"; fi
grep -q ROS_PROBE_OK "$out/container.log"
grep -q BASIS_CHECK_OK "$out/container.log"
test -s "$out/basis_check.json"
if [[ "$action" == smoke ]]; then
  grep -q 02_SYNTHETIC_SMOKE_OK "$out/container.log"
  test -s "$out/static/s301_stride4_common0.csv"
  test -s "$out/static/s301_stride4_common0.json"
fi
echo "EXP02A_OK $action"
