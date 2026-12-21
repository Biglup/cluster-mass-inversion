# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Read the exported declarations from the same C header native callers use."""
from pathlib import Path
import os
import shlex
import subprocess
import sysconfig
from tempfile import TemporaryDirectory
from cffi import FFI

HERE = Path(__file__).resolve().parent
ROOT = HERE / 'vendor' if (HERE / 'vendor/VERSION').exists() else HERE.parents[1]
LIB = ROOT / 'lib'


def declarations():
    """Preprocess the public API using CFFI's built-in fixed-width integer types."""
    compiler = os.environ.get('CC') or sysconfig.get_config_var('CC') or 'cc'
    with TemporaryDirectory() as include:
        Path(include, 'stdint.h').touch()
        return subprocess.check_output(shlex.split(compiler) + [
            '-std=c11', '-E', '-P', '-x', 'c', '-nostdinc', '-I', include,
            '-I', LIB / 'include', LIB / 'include/cmi/cmi.h'
        ], text=True)


builder = FFI()
builder.cdef(declarations())
builder.set_source('cmi._native',
                   '#include <cmi/cmi.h>',
                   include_dirs=[str(LIB / 'include')],
                   sources=[
                       os.path.relpath(LIB / 'src' / name, HERE)
                       for name in ['prepare.c', 'model.c', 'sample.c', 'cosmology.c',
                                    'nfw.c', 'covariance.c', 'fit.c', 'posterior.c', 'scatter.c']
                   ],
                   libraries=['m'],
                   extra_compile_args=['-std=c11', '-ffp-contract=off'])
