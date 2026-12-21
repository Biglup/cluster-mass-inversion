# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Send only project inputs to the Mac. Never upload .git, local secrets, or build outputs."""
from pathlib import Path
import sys, subprocess as sp, hashlib, tarfile, io, secrets

root = Path(__file__).resolve().parents[1]
docker = ['docker', '--context', 'mac']
if 'orbstack aarch64' not in sp.check_output(
        docker + ['info', '--format', '{{.OperatingSystem}} {{.Architecture}}'], text=True).lower():
    raise SystemExit('Expected the mac context to point at arm64 OrbStack')
tracked = set(sp.check_output(['git', 'ls-files', '-z'], cwd=root, text=True).split('\0'))
files = {}
for pattern in [
        'CMakeLists.txt', 'VERSION', 'README.md', 'README.zh-TW.md', 'MISRA.md', 'LICENSE', 'NOTICE',
        'docs/*.md', 'docs/validation.json', 'docs/figures/profile.svg', 'assets/misra_c.png', '.github/workflows/*.yml',
        'bindings/README.md', 'bindings/rust/README.md', 'bindings/julia/README.md',
        'bindings/rust/examples/*.rs', 'bindings/rust/tests/halo.rs', 'bindings/julia/test/runtests.jl', 'bindings/julia/LICENSE', 'bindings/julia/NOTICE',
        'scripts/tools.Dockerfile', 'scripts/misra/*.py',
        '.clang-format', 'lib/**/*.h', 'lib/**/*.c', 'lib/**/CMakeLists.txt',
        'lib/tests/fixture.py', 'bindings/python/*.py', 'bindings/python/pyproject.toml',
        'bindings/python/MANIFEST.in', 'bindings/python/README.md', 'bindings/python/src/cmi/*.py',
        'bindings/python/tests/*.py', 'bindings/python/examples/*.py',
        'bindings/typescript/examples/*.mjs', 'bindings/typescript/examples/*.ts',
        'bindings/typescript/bridge.c', 'bindings/typescript/bridge.h',
        'bindings/typescript/README.md', 'bindings/typescript/build-wasm.sh',
        'bindings/typescript/tsconfig.json', 'bindings/typescript/package.json',
        'bindings/typescript/src/index.ts', 'bindings/typescript/src/diagnostics.ts',
        'bindings/typescript/tests/*.mjs', 'scripts/*.sh',
        'scripts/misra/*.sh', 'Doxyfile', 'scripts/*.py', 'proofs/cbmc/*.c', 'fuzz/*.c',
        'examples/*.py', 'examples/*.c', 'examples/CMakeLists.txt', 'testdata/manifest.json',
        'testdata/truth.json', 'testdata/weak.json', 'testdata/full.json', 'testdata/weak.fits',
        'testdata/full.fits', 'testdata/weak-truth.json', 'testdata/README.md'
]:
    for path in root.glob(pattern):
        name = str(path.relative_to(root))
        if name in tracked and path.is_file() and not path.is_symlink():
            files[name] = path.read_bytes()
files['Dockerfile'] = b'FROM agent-cmi-tools\nCOPY . /source/\n'
buf = io.BytesIO()
with tarfile.open(fileobj=buf, mode='w') as tar:
    for k, v in files.items():
        item = tarfile.TarInfo(k)
        item.size = len(v)
        item.mode = 0o644
        tar.addfile(item, io.BytesIO(v))
tag = 'agent-cmi-check-' + hashlib.sha256(buf.getvalue()).hexdigest()[:12]
sp.run(docker + ['build', '-q', '-t', tag, '-'], input=buf.getvalue(), check=True)
sp.run(docker + [
    'run', '--rm', '--name', 'agent-cmi-check-' + secrets.token_hex(4), '--cpus', '4', '--memory',
    '8g', '--network', 'none', '--read-only', '--user', '65534:65534', '--cap-drop=ALL',
    '--security-opt=no-new-privileges', '--tmpfs', '/tmp:exec,size=2g', tag, 'sh', '-ec',
    'cp -r /source /tmp/src && cd /tmp/src && ' +
    (sys.argv[1] if len(sys.argv) > 1 else 'sh scripts/check.sh')
],
       check=True)
