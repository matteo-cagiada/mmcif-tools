<!-- Generated from README.md by tools/make_docs.py: edit README.md and run python tools/make_docs.py. -->

# Installation

```bash
python -m pip install mmcif-tools
```

There are no runtime dependencies. For tab completion of the `mmcif_*` commands, open a new terminal after
installing (or run `rehash` in an open zsh terminal). `mmcif-tools` then lists the tools, with one line each, and
`mmcif_<name> --help` prints a tool's usage and examples.

The extra tools below are in the repository, not in the package. To install from the repository instead,
`python tools/smoke_test.py` then checks the installation: every command runs, and a few pipelines give the
expected results.

```bash
git clone https://github.com/matteo-cagiada/mmcif-tools.git
cd mmcif-tools
python -m pip install .
python tools/smoke_test.py
```

## Running the tests

The unit tests are in `tests/` and, like the tools, need only the standard library. They check the exact output
of each tool on small files written for specific cases (`tests/data/`), the error messages and the exit status, and
they test the code of the clone they are in, installed or not. From the root of the repository:

```bash
python -m unittest discover -s tests
```

Two sets of tests are skipped unless you add what they need. The tests on 12 real entries (about 10 MB, from the
RCSB and the AlphaFold DB; see `tests/real_set.txt`) need the entries, which `tests/fetch_real.py` downloads into
`tests/real/`. The comparison with pdb-tools needs pdb-tools (`python -m pip install pdb-tools`): it converts each
structure (the small files, and the real entries once downloaded) to the PDB format, runs each ported tool on both
formats with the same command line, and compares the atoms.

```bash
python tests/fetch_real.py
python -m pip install pdb-tools
python -m unittest discover -s tests
```

## Extra tools

`tools/` holds scripts that are not part of mmcif-tools and are not installed with it.

- **`tools/check_with_gemmi.py`** checks CIF files with [gemmi](https://github.com/project-gemmi/gemmi), an
  independent CIF reader: the syntax, and optionally a dictionary such as the PDBx/mmCIF one (`--dict`). It runs the
  gemmi program, which you install yourself (e.g. `pip install gemmi-program`); give its path with `--gemmi` if it
  is not on the PATH:

  ```bash
  python tools/check_with_gemmi.py --gemmi /path/to/gemmi out.cif
  mmcif_selchain -A 1abc.cif | python tools/check_with_gemmi.py --dict mmcif_pdbx_v50.dic -
  ```

- **`tools/make_docs.py`** writes the [tool reference](tools.md) and
  the other pages of the [documentation](index.md).
- **`tools/smoke_test.py`** checks an installation (see
  [Installation](installation.md)).
