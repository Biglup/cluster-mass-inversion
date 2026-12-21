# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Check versions, licenses and distribution notices in the release archives."""
from email.parser import BytesHeaderParser
import json
import os
from pathlib import Path
import re
import sys
import tarfile
import zipfile

NOTICES = ('LICENSE', 'NOTICE')


def check_notice(name, content, package):
    """Require the complete notice from the repository in each package."""
    if content != Path(name).read_bytes():
        raise SystemExit(f"Incorrect {name} in {package}")


def python_version(content):
    """Read a Python package version and verify the declared license."""
    metadata = BytesHeaderParser().parsebytes(content)
    if metadata["Name"] != "cluster-mass-inversion":
        raise SystemExit("Unexpected Python package name")
    license = metadata.get("License-Expression", metadata.get("License"))
    if license != "Apache-2.0":
        raise SystemExit(f"Unexpected Python package license {license}")
    return metadata["Version"]


def wheel_version(wheel):
    """Verify the metadata and notices in one distribution wheel."""
    with zipfile.ZipFile(wheel) as archive:
        metadata, = (n for n in archive.namelist() if n.endswith(".dist-info/METADATA"))
        py = python_version(archive.read(metadata))
        for name in NOTICES:
            path, = (n for n in archive.namelist()
                     if n.startswith(metadata.rsplit("/", 1)[0] + "/") and n.endswith("/" + name))
            check_notice(name, archive.read(path), "wheel")
    return py


root = Path(sys.argv[1])
version = Path("VERSION").read_text().strip()
if not re.fullmatch(r"(0|[1-9]\d*)\.(0|[1-9]\d*)\.(0|[1-9]\d*)", version):
    raise SystemExit("Invalid VERSION")
npm, = (root / "npm").glob("*.tgz")
source, = (root / "python").glob("*.tar.gz")
if sys.argv[2:] == ["--release"]:
    wheels = list((root / "python").glob("*.whl"))
else:
    wheel, = (root / "wheels").glob("*.whl")
    wheels = [wheel]
if {wheel_version(wheel) for wheel in wheels} != {version}:
    raise SystemExit("Wheel versions must match VERSION")
with tarfile.open(source) as archive:
    info, = (n for n in archive.getnames() if n.count("/") == 1 and n.endswith("/PKG-INFO"))
    py = python_version(archive.extractfile(info).read())
    for name in NOTICES:
        path = info.split("/")[0] + "/vendor/" + name
        check_notice(name, archive.extractfile(path).read(), "source archive")
with tarfile.open(npm) as archive:
    manifest = json.load(archive.extractfile("package/package.json"))
    if manifest["name"] != "@biglup/cluster-mass-inversion":
        raise SystemExit("Unexpected npm package name")
    js = manifest["version"]
    if manifest["license"] != "Apache-2.0":
        raise SystemExit("Unexpected npm package license")
    for name in ("index.js", "index.d.ts"):
        archive.getmember("package/dist/" + name)
    for name in NOTICES:
        check_notice(name, archive.extractfile("package/dist/" + name).read(), "npm archive")
if js != version or py != version:
    raise SystemExit(f"Version mismatch across VERSION {version}, npm {js} and Python {py}")
if os.getenv("GITHUB_REF_TYPE") == "tag" and os.getenv("GITHUB_REF_NAME") != "v" + version:
    raise SystemExit("Release tags must match VERSION and both stable package versions")
print(f"Verified npm {js} and Python {py}")
