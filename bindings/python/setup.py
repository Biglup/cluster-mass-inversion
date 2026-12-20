from pathlib import Path
import shutil
import sys
from setuptools import setup
from setuptools.command.sdist import sdist

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_extension import ROOT


class SourceDistribution(sdist):

    def make_release_tree(self, base_dir, files):
        super().make_release_tree(base_dir, files)
        for rel in [
                'LICENSE', 'NOTICE', 'LICENSES/BSD-3-Clause.txt', 'VERSION', 'lib/src/layout.h',
                'lib/src/sampling.h', 'lib/src/internal.h', 'lib/src/solver.c',
                'lib/src/response.c', 'lib/include/cmi/simple/simple.h'
        ]:
            target = Path(base_dir) / 'vendor' / rel
            target.parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(ROOT / rel, target)


setup(name='cluster-mass-inversion', version=(ROOT / 'VERSION').read_text().strip() + '.dev2',
      license_files=['vendor/LICENSE', 'vendor/NOTICE',
                     'vendor/LICENSES/BSD-3-Clause.txt'], packages=['cmi'], package_dir={'': 'src'},
      python_requires='>=3.9', install_requires=['cffi>=1.14', 'numpy>=1.21', 'scipy>=1.8'],
      extras_require={'fits': ['astropy>=5']}, cffi_modules=['build_extension.py:builder'],
      cmdclass={'sdist': SourceDistribution})
