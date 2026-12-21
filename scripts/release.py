# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Combine separately checked runner outputs without merging artifact directories."""
from email.parser import BytesHeaderParser
from hashlib import sha256
from pathlib import Path
import re
import shutil
import sys
import zipfile

PLATFORMS = {
    'ubuntu-24.04': r'manylinux(?:_2_\d+|1|2010|2014)_x86_64',
    'macos-15': r'macosx_\d+_\d+_arm64',
}
PYTHONS = ('3.11', '3.12', '3.13')


def checksums(directory, files):
    """Generate a complete manifest from file names selected by the verifier."""
    return ''.join(f'{sha256(path.read_bytes()).hexdigest()}  {path.relative_to(directory)}\n'
                   for path in sorted(files))


def check_wheel(path, version, runner, python):
    """Match both the filename and the embedded wheel tags to the build runner."""
    abi = 'cp' + python.replace('.', '')
    prefix = f'cluster_mass_inversion-{version}-{abi}-{abi}-'
    if not path.name.startswith(prefix):
        raise SystemExit(f'Unexpected wheel for {runner} Python {python}: {path.name}')
    platforms = path.stem[len(prefix):].split('.')
    if not all(re.fullmatch(PLATFORMS[runner], name) for name in platforms):
        raise SystemExit(f'Unexpected platform in {path.name}')
    with zipfile.ZipFile(path) as archive:
        data = archive.read(f'cluster_mass_inversion-{version}.dist-info/WHEEL')
        tags = BytesHeaderParser().parsebytes(data).get_all('Tag', [])
    if set(tags) != {f'{abi}-{abi}-{name}' for name in platforms}:
        raise SystemExit(f'Inconsistent wheel tags in {path.name}')


def verified_files(directory, version, runner, python):
    """Require one wheel per job and both source archives from the Linux 3.12 job."""
    files = list(directory.iterdir())
    if any(path.is_symlink() or not path.is_file() for path in files):
        raise SystemExit(f'Expected regular files in {directory}')
    manifest = directory / 'SHA256SUMS'
    wheels = list(directory.glob('*.whl'))
    if manifest not in files or len(wheels) != 1:
        raise SystemExit(f'Expected one checked wheel in {directory}')
    files.remove(manifest)
    if manifest.read_text() != checksums(directory, files):
        raise SystemExit(f'Checksum mismatch in {directory}')
    extras = set(files) - set(wheels)
    if (runner, python) == ('ubuntu-24.04', '3.12'):
        npm = directory / f'biglup-cluster-mass-inversion-{version}.tgz'
        sources = {directory / f'{name}-{version}.tar.gz'
                   for name in ('cluster-mass-inversion', 'cluster_mass_inversion')}
        if npm not in extras or len(extras) != 2 or not extras.intersection(sources):
            raise SystemExit('Expected the checked Python and npm source archives')
    elif extras:
        raise SystemExit(f'Unexpected files in {directory}')
    check_wheel(wheels[0], version, runner, python)
    return files


def collect(root, destination, version):
    """Verify all six builds before copying the eight archives to a fresh directory."""
    expected = {f'dist-{runner}-{python}': (runner, python)
                for runner in PLATFORMS for python in PYTHONS}
    if set(root.iterdir()) != {root / name for name in expected}:
        raise SystemExit('Missing or unexpected runner artifacts')
    files = []
    for name, (runner, python) in expected.items():
        directory = root / name
        if directory.is_symlink() or not directory.is_dir():
            raise SystemExit(f'Invalid artifact directory {directory}')
        files.extend(verified_files(directory, version, runner, python))
    destination.mkdir()
    for package in ('npm', 'python'):
        (destination / package).mkdir()
    outputs = []
    for path in files:
        package = 'npm' if path.suffix == '.tgz' else 'python'
        outputs.append(shutil.copyfile(path, destination / package / path.name))
    (destination / 'SHA256SUMS').write_text(checksums(destination, outputs))


if __name__ == '__main__':
    collect(Path(sys.argv[1]), Path(sys.argv[2]), Path('VERSION').read_text().strip())
