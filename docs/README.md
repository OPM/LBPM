# Building the LBPM documentation

The documentation combines reStructuredText guides with a C/C++ API reference.
Doxygen extracts the API into XML, and Breathe incorporates that XML into Sphinx.
MathJax renders equations in the browser; a local LaTeX or `dvipng` installation
is not required for this HTML build.

## Dependencies

Install Python 3 with `venv` and `pip`, CMake, Doxygen, and a C++ compiler.
The `ONLY_BUILD_DOCS` option avoids configuring MPI and the simulator's other
external libraries. The documentation target does not compile simulator executables.

From the repository root, create a Python environment and install the
documentation packages:

```bash
python3 -m venv .venv-docs
source .venv-docs/bin/activate
python -m pip install -r docs/requirements.txt
```

For subsequent builds, activate the existing environment instead of recreating it.

## Generate the API reference and HTML

Run these commands from the repository root:

```bash
source .venv-docs/bin/activate
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DONLY_BUILD_DOCS=ON -DUSE_DOXYGEN=ON
cmake --build build --target doc
python -m sphinx -E -a -W --keep-going -b html docs/source docs/_build/html
```

The current Sphinx configuration expects the Doxygen XML at `build/doc/xml`.
Use a fresh `build` directory for a documentation-only configuration. If you
already use `build` for simulator development, keep its usual CMake options
and enable `USE_DOXYGEN` without changing `ONLY_BUILD_DOCS`.
Check that `build/doc/xml/index.xml` exists before running Sphinx. If your CMake
configuration uses a different documentation output directory, adjust
`breathe_projects` in `source/conf.py` to match it.

The `-E -a` options force a complete Sphinx rebuild. `-W --keep-going` reports
all warnings and returns a failure status if any occur. Doxygen must be run
again when the documented headers or their comments change.

Open `docs/_build/html/index.html` in a browser. On Linux:

```bash
xdg-open docs/_build/html/index.html
```

Alternatively, after generating the XML, build HTML using the Makefile:

```bash
make -C docs html SPHINXOPTS="-E -a -W --keep-going"
```

The Makefile defaults to `docs/_build`. Generated HTML is not tracked by Git.

## Troubleshooting

- `Unknown directive type "doxygenfile"`: verify that Breathe is installed in
  the active Python environment and enabled in `source/conf.py`.
- Missing project or XML: check `breathe_projects` and generate the XML before
  running Sphinx.
- Multiple matches for a header: Doxygen must exclude the CMake build directory
  so that copies under `build/include` do not duplicate the original headers.
  This exclusion is configured in `doxygen/Doxyfile.in`.
