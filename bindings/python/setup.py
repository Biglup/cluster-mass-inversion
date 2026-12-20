# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Package the C library with its Python bindings and distribution notices."""
from pathlib import Path
import shutil
import sys
from setuptools import setup
from setuptools.command.sdist import sdist

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_extension import ROOT

LICENSE_FILES = ['vendor/LICENSE', 'vendor/NOTICE']


def prepare_notices():
    """Make the repository notices available to direct wheel and source builds."""
    vendor = Path('vendor')
    if ROOT == vendor.resolve():
        return
    vendor.mkdir(exist_ok=True)
    for name in LICENSE_FILES:
        shutil.copyfile(ROOT / Path(name).name, name)


class SourceDistribution(sdist):
    """Include the native source files needed for standalone builds."""

    def make_release_tree(self, base_dir, files):
        """Copy public headers and library sources into the source archive."""
        super().make_release_tree(base_dir, files)
        sources = ['VERSION']
        for pattern in ('lib/include/cmi/**/*.h', 'lib/src/*.h', 'lib/src/*.c'):
            sources.extend(path.relative_to(ROOT) for path in sorted(ROOT.glob(pattern)))
        for rel in sources:
            target = Path(base_dir) / 'vendor' / rel
            target.parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(ROOT / rel, target)


prepare_notices()
setup(name='cluster-mass-inversion',
      version=(ROOT / 'VERSION').read_text().strip() + '.dev2',
      description='Radial cluster mass inversion using lensing and escape velocities',
      author='Biglup Labs',
      url='https://github.com/Biglup/cluster-mass-inversion',
      long_description=Path('README.md').read_text(encoding='utf-8'),
      long_description_content_type='text/markdown',
      license='Apache-2.0',
      license_files=LICENSE_FILES,
      packages=['cmi'],
      package_dir={'': 'src'},
      python_requires='>=3.9',
      install_requires=['cffi>=1.14', 'numpy>=1.21', 'scipy>=1.8'],
      extras_require={'fits': ['astropy>=5']},
      cffi_modules=['build_extension.py:builder'],
      cmdclass={'sdist': SourceDistribution})
