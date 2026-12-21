# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Exercise the release checks offline with synthetic runner artifacts."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, main
import subprocess
import zipfile

from release import checksums, collect

VERSION = Path('VERSION').read_text().strip()


def write_manifest(directory):
    """Write the same SHA-256 manifest produced by each build job."""
    files = [path for path in directory.iterdir() if path.name != 'SHA256SUMS']
    (directory / 'SHA256SUMS').write_text(checksums(directory, files))


def write_wheel(directory, minor, platform):
    """Create a wheel with matching filename and metadata tags."""
    abi = f'cp3{minor}-cp3{minor}'
    wheel = directory / f'cluster_mass_inversion-{VERSION}-{abi}-{platform}.whl'
    with zipfile.ZipFile(wheel, 'w') as archive:
        tags = ''.join(f'Tag: {abi}-{name}\n' for name in platform.split('.'))
        archive.writestr(f'cluster_mass_inversion-{VERSION}.dist-info/WHEEL', tags)


class ReleaseTests(TestCase):
    """Validate the expected CPython and platform matrix independently of the host."""

    def setUp(self):
        """Prepare six small wheel headers and the two source archives."""
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name) / 'incoming'
        self.destination = Path(work.name) / 'packages'
        self.linux = self.root / 'dist-ubuntu-24.04-3.12'
        self.mac = self.root / 'dist-macos-15-3.13'
        for runner, platform in [('ubuntu-24.04', 'manylinux_2_17_x86_64.manylinux2014_x86_64'),
                                 ('macos-15', 'macosx_11_0_arm64')]:
            for minor in (11, 12, 13):
                directory = self.root / f'dist-{runner}-3.{minor}'
                directory.mkdir(parents=True)
                write_wheel(directory, minor, platform)
                if directory == self.linux:
                    (directory / f'biglup-cluster-mass-inversion-{VERSION}.tgz').write_bytes(b'npm')
                    (directory / f'cluster_mass_inversion-{VERSION}.tar.gz').write_bytes(b'python')
                write_manifest(directory)

    def verify(self):
        """Collect the runner outputs as in the final packaging job."""
        collect(self.root, self.destination, VERSION)

    def test_complete_release(self):
        """Verify the complete manifest independently with the publishing command."""
        self.verify()
        self.assertEqual(len(list(self.destination.glob('python/*.whl'))), 6)
        source = self.destination / 'python' / f'cluster_mass_inversion-{VERSION}.tar.gz'
        self.assertEqual(source.read_bytes(), b'python')
        manifest = (self.destination / 'SHA256SUMS').read_text()
        self.assertEqual(len(manifest.splitlines()), 8)
        subprocess.run(['sha256sum', '--check', 'SHA256SUMS'], cwd=self.destination, check=True)

    def test_hyphenated_sdist(self):
        """Reject a non-normalized Python archive name even with a valid checksum."""
        source, = self.linux.glob('*.tar.gz')
        source.rename(self.linux / f'cluster-mass-inversion-{VERSION}.tar.gz')
        write_manifest(self.linux)
        with self.assertRaisesRegex(SystemExit, 'Python and npm source archives'):
            self.verify()
        self.assertFalse(self.destination.exists())

    def test_missing_runner(self):
        """Reject an omitted build even if the others verify."""
        self.mac.rename(self.mac.parent / 'dist-macos-15-3.14')
        with self.assertRaisesRegex(SystemExit, 'runner artifacts'):
            self.verify()

    def test_bad_checksum(self):
        """Reject changes to a checked archive before copying anything."""
        next(self.linux.glob('*.tgz')).write_bytes(b'changed')
        with self.assertRaisesRegex(SystemExit, 'Checksum mismatch'):
            self.verify()
        self.assertFalse(self.destination.exists())

    def test_incomplete_manifest(self):
        """Require every archive to have a digest."""
        (self.mac / 'SHA256SUMS').write_text('')
        with self.assertRaisesRegex(SystemExit, 'Checksum mismatch'):
            self.verify()

    def test_extra_wheel(self):
        """Reject a second Linux 3.12 wheel even if it is checksummed."""
        (self.linux / 'duplicate.whl').touch()
        write_manifest(self.linux)
        with self.assertRaisesRegex(SystemExit, 'one checked wheel'):
            self.verify()

    def test_wrong_platform(self):
        """Reject a wheel from a different machine."""
        wheel, = self.mac.glob('*.whl')
        wheel.rename(wheel.with_name(wheel.name.replace('arm64', 'x86_64')))
        write_manifest(self.mac)
        with self.assertRaisesRegex(SystemExit, 'Unexpected platform'):
            self.verify()

    def test_universal_wheel(self):
        """Reject universal2 even when the filename and embedded tags agree."""
        directory = self.root / 'dist-macos-15-3.11'
        wheel, = directory.glob('*.whl')
        wheel.unlink()
        write_wheel(directory, 11, 'macosx_11_0_universal2')
        write_manifest(directory)
        with self.assertRaisesRegex(SystemExit, 'Unexpected platform'):
            self.verify()

    def test_wrong_python(self):
        """Reject another CPython version in a valid platform directory."""
        wheel, = self.mac.glob('*.whl')
        wheel.rename(wheel.with_name(wheel.name.replace('cp313', 'cp312')))
        write_manifest(self.mac)
        with self.assertRaisesRegex(SystemExit, 'Unexpected wheel'):
            self.verify()

    def test_wrong_tag(self):
        """Reject a renamed wheel whose internal metadata still has the old tag."""
        wheel, = self.mac.glob('*.whl')
        wheel.rename(wheel.with_name(wheel.name.replace('11_0', '12_0')))
        write_manifest(self.mac)
        with self.assertRaisesRegex(SystemExit, 'Inconsistent wheel tags'):
            self.verify()


if __name__ == '__main__':
    main()
