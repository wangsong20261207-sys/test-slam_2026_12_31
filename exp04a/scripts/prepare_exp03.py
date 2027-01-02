"""Run once from an extracted exp03 input bundle. No ROS needed, no build."""
import hashlib
from pathlib import Path
import io
import json
import subprocess
import zipfile

ROOT = Path(__file__).resolve().parent
IN = ROOT / "inputs"
OUT = ROOT / "prepared"


def check(content):
    return hashlib.sha256(content).hexdigest()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        assert check((ROOT / line[66:]).read_bytes()) == line[:64], line
    frozen = (IN / "Gemini_Ubuntu_02A_fixed.zip").read_bytes()
    assert check(frozen) == "dbbcbc2fb548ab3b5ca1ff63a7561801800b8d520c389ea60baa8251304e15cf"
    if OUT.exists():
        raise SystemExit("Use a fresh directory. prepared/ already exists.")
    ws = OUT / "catkin_ws"
    with zipfile.ZipFile(io.BytesIO(frozen)) as z:
        for n in z.namelist():
            if n.startswith("upstream/"):
                out = ws / n[len("upstream/"):]
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_bytes(z.read(n))
    fl = ws / "src/FAST_LIO"
    for name in ("Log","PCD"):
        (fl / name).mkdir(exist_ok=True)
    # Patch an isolated directory. Run before placing any files in a git checkout.
    for p in [ws/"smfeval/exporters/fast_lio2/belief-publisher.patch", IN/"exp02b1_hesai_and_telemetry.patch"]:
        for args in (["--check"], [], ["--reverse","--check"]):
            subprocess.run(["git","-c","core.autocrlf=false","apply",*args,str(p)], cwd=fl,check=True)
    for row in (IN / "post_patch.sha256").read_text().splitlines():
        assert check((fl/row[66:]).read_bytes()) == row[:64], row
    template = (IN/"baseline.yaml").read_bytes()
    needle = b"filter_size_surf: 0.5 "
    assert template.count(needle) == 1
    info = {}
    for label, value in [("v050","0.5"), ("v025","0.25"), ("v100","1.0")]:
        cfg = template.replace(needle, ("filter_size_surf: "+value+" ").encode())
        (OUT / (label+".yaml")).write_bytes(cfg)
        info[label] = dict(filter_size_surf=float(value), sha256=check(cfg))
    report = dict(configs=info,patch=check((IN/"exp02b1_hesai_and_telemetry.patch").read_bytes()),
                  archive_build_record="52f55631f2ec79d609b922cbfac31bc1c2c27f306752352e6e9050ea737894fb",
                  caveat="The old recorded patch digest differs. Use one fresh build and rerun v050.")
    (OUT/"prepared.json").write_text(json.dumps(report,indent=2)+"\n")
    print("SOURCE_AND_CONFIG_CHECK_OK. No build, data replay or density claim.")
