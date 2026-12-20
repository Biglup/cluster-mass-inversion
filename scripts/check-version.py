"""Check the versions inside both archives and reject prereleases on stable release tags."""
import json
import os
from pathlib import Path
import re
import sys
import tarfile
import zipfile

root = Path(sys.argv[1])
version = Path("VERSION").read_text().strip()
if not re.fullmatch(r"(0|[1-9]\d*)\.(0|[1-9]\d*)\.(0|[1-9]\d*)", version):
    raise SystemExit("Invalid VERSION")
wheel, = (root / "wheels").glob("*.whl")
npm, = (root / "npm").glob("*.tgz")
source, = (root / "python").glob("*.tar.gz")
with zipfile.ZipFile(wheel) as archive:
    metadata, = (n for n in archive.namelist() if n.endswith(".dist-info/METADATA"))
    py = re.search(r"^Version: (\S+)", archive.read(metadata).decode(), re.M)[1]
    for notice in ("LICENSE", "NOTICE", "BSD-3-Clause.txt"):
        if not any(n.endswith("/" + notice) for n in archive.namelist()):
            raise SystemExit(f"Missing {notice} in wheel")
with tarfile.open(source) as archive:
    info, = (n for n in archive.getnames() if n.count("/") == 1 and n.endswith("/PKG-INFO"))
    if f"Version: {py}" not in archive.extractfile(info).read().decode().splitlines():
        raise SystemExit("Wheel and source versions disagree")
with tarfile.open(npm) as archive:
    manifest = json.load(archive.extractfile("package/package.json"))
    js = manifest["version"]
    for name in ("index.js", "index.d.ts", "LICENSE", "NOTICE", "BSD-3-Clause.txt"):
        archive.getmember("package/dist/" + name)
if js != py.replace(".dev", "-dev.") or not re.fullmatch(re.escape(version) + r"(\.dev\d+)?", py):
    raise SystemExit(f"Version mismatch across VERSION {version}, npm {js} and Python {py}")
if os.getenv("GITHUB_REF_TYPE") == "tag" and (py != version or os.environ["GITHUB_REF_NAME"] != "v" + version):
    raise SystemExit("Release tags must match VERSION and both stable package versions")
print(f"Verified npm {js} and Python {py}")
