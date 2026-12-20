# Python binding

From the library root use `python3 -m pip install "./bindings/python[fits]"`.
The source distribution stages the C sources in vendor at packaging time.
It uses CFFI to call the same interface as WebAssembly. Run
`python3 bindings/python/tests/conformance.py` after installation.
