"""Read the exported declarations from the same C header native callers use."""
from pathlib import Path
import os
from cffi import FFI

HERE = Path(__file__).resolve().parent
ROOT = HERE / 'vendor' if (HERE / 'vendor/VERSION').exists() else HERE.parents[1]
LIB = ROOT / 'lib'
builder = FFI()
header = (LIB / 'include/cmi/simple/simple.h').read_text()
builder.cdef(header.split('/* BEGIN ABI */')[1].split('/* END ABI */')[0])
builder.set_source(
    'cmi._native', '#include <cmi/simple/simple.h>', include_dirs=[str(LIB / 'include')],
    sources=[os.path.relpath(LIB / 'src' / name, HERE) for name in ['response.c', 'solver.c']],
    libraries=['m'], extra_compile_args=['-std=c11', '-ffp-contract=off'])
