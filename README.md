# mmcif-tools

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23966235.svg)](https://doi.org/10.5281/zenodo.23966235)

### [matteo-cagiada.github.io/mmcif-tools](https://matteo-cagiada.github.io/mmcif-tools/)

Run the tools [in your browser](https://matteo-cagiada.github.io/mmcif-tools/app/), with nothing to install, or read
the [documentation](https://matteo-cagiada.github.io/mmcif-tools/docs/).

mmcif-tools is an independent project whose style and much of its tool set are inspired by
[pdb-tools](https://www.bonvinlab.org/pdb-tools/) (Rodrigues JPGLM, Teixeira JMC, Trellet M and Bonvin AMJJ,
*F1000Research* 2018, 7:1961). mmcif-tools ports and expands the pdb-tools functionality to the mmCIF (PDBx/mmCIF)
format.

As pdb-tools, it is a set of small, single-purpose command-line tools that read and write mmCIF files and chain
together with Unix pipes: select, delete, edit, convert and inspect structures without leaving the shell. The
package needs only the Python standard library (Python 3.9 or newer).

```bash
mmcif_fetch 1brs | mmcif_selchain -A,D | mmcif_delentity -non-polymer,water | mmcif_reres -1 > clean.cif
```

**CURRENT VERSION: Version 0.4.1, pre-release: 54 available tools**


## Tools

mmcif-tools reads the mmCIF text format, as written by the PDB (wwPDB, RCSB, PDBe), the AlphaFold DB (ModelCIF),
structure prediction and modelling programs and viewers, plain or gzip-compressed. BinaryCIF is currently not
supported.

The full `--help` text of every tool is in the [tool reference](https://matteo-cagiada.github.io/mmcif-tools/docs/tools/).

| Group | Tool | What it does |
|---|---|---|
| Fetch / convert | `mmcif_fetch` | Download an entry from the RCSB (or `-biounit`), or an AlphaFold DB model (`AF-P69905-F1`) |
| | `mmcif_topdb` / `mmcif_frompdb` | Convert to / from the PDB format (`mmcif_frompdb` assigns label identifiers) |
| Select / delete | `mmcif_selchain` / `mmcif_delchain` | Keep / remove chains (`-A,B`) |
| | `mmcif_selres` / `mmcif_delres` | Keep / remove residues by number (`-1:10,20:30`, `-::5`) |
| | `mmcif_selresname` / `mmcif_delresname` | Keep / remove residues by name (`-HOH`) |
| | `mmcif_selatom` | Keep atoms by name (`-CA,C,N,O`) |
| | `mmcif_selelem` / `mmcif_delelem` | Keep / remove atoms by element (`-C,N`, `-H`) |
| | `mmcif_selentity` / `mmcif_delentity` | Keep / remove entities by number or type (`-polymer`, `-non-polymer,water`) |
| | `mmcif_selhetatm` / `mmcif_delhetatm` | Keep / remove HETATM records (ligands, ions, waters, and modified residues) |
| | `mmcif_selaltloc` | Keep one alternate location (highest occupancy, or `-A`) |
| | `mmcif_selmodel` | Keep models (`-1,3`) |
| | `mmcif_head` | Keep the first N atoms (`-100`) |
| | `mmcif_delmeta` | Delete the metadata that prediction and simulation programs do not read; keep the rest (entry, method, entities, chains, ...) in step with the atoms (`-all`: atoms only) |
| | `mmcif_keepcoord` | Keep only the coordinates (`_atom_site`, `_struct_conn`), as `pdb_keepcoord` |
| | `mmcif_intersect` | Keep the atoms of the first file found in all the others |
| Edit | `mmcif_chain` / `mmcif_rplchain` | Set all chains (`-C`) / rename one chain (`-A:B`) |
| | `mmcif_reres` / `mmcif_shiftres` | Renumber residues from a number / shift them by a number |
| | `mmcif_fixinsert` (`mmcif_delinsertion`) | Remove insertion codes, shifting the numbering |
| | `mmcif_reatom` | Renumber atom ids |
| | `mmcif_rplresname` | Rename a residue type (`-HIP:HIS`) |
| | `mmcif_uniqname` | Rename ligand atoms C1, C2, O1, … |
| | `mmcif_element` | Assign elements from atom names (`-all` to redo all) |
| | `mmcif_b` / `mmcif_occ` | Set B-factors / occupancies |
| Identifiers | `mmcif_label2auth` | Copy label chains and residue numbers onto the author ones (`-chain`, `-res`) |
| | `mmcif_auth2label` | Copy author chains onto the label chains of polymers |
| Models, files, assemblies | `mmcif_splitchain` / `mmcif_splitmodel` | Write one file per chain / model |
| | `mmcif_mkensemble` / `mmcif_chkensemble` | Build a multi-model file / check its models match |
| | `mmcif_merge` | Merge the atoms of several files into one |
| | `mmcif_assembly` | Build a biological assembly from the file's symmetry operations (`-1`) |
| Categories / blocks | `mmcif_cat` | Print one category as a table (TSV): `-_atom_site.id,Cartn_x` |
| | `mmcif_delcat` / `mmcif_keepcat` | Remove / keep whole categories (`-_struct_conf`, `'-_pdbx_validate*'`) |
| | `mmcif_rebuildmeta` | Add the core tables a file lacks (entities, chains, sequences, residue types), built from the atoms |
| | `mmcif_blocks` | List the data blocks, or extract some (`-ATP`) |
| Inspect / format | `mmcif_info` | Title, method, resolution, organisms, entities, assemblies |
| | `mmcif_wc` | Counts: models, chains, residues, atoms, … |
| | `mmcif_tofasta` | Sequence in FASTA format; one record per chain with `-multi,seqres` |
| | `mmcif_gap` | Report chain breaks |
| | `mmcif_sort` | Sort atoms by chain and residue |
| | `mmcif_tidy` | Rewrite in a uniform, aligned layout |
| | `mmcif_validate` | Check syntax, coordinates and consistency |

## Usage examples and tips

### Command examples

```bash
# A clean protein for docking or simulations: one conformer, no ligands or waters, an aligned layout
mmcif_fetch 4hhb | mmcif_selaltloc | mmcif_delentity -non-polymer,water | mmcif_tidy > 4hhb_protein.cif

# Chain A with its heme, numbered from 1, as a PDB file for programs that need one
mmcif_fetch 4hhb | mmcif_selchain -A | mmcif_delentity -water | mmcif_reres -1 | mmcif_topdb > 4hhb_A.pdb

# The biological assembly, built from the symmetry operations in the file (chains A, A-2, A-3, A-4)
mmcif_fetch 1stp | mmcif_assembly > 1stp_tetramer.cif

# What an entry holds: method, resolution, organisms, entities, assemblies (and the pLDDT of AlphaFold models)
mmcif_fetch 4hhb | mmcif_info
mmcif_fetch AF-P69905-F1 | mmcif_info

# The sequences, one FASTA record per chain (the deposited sequences: no ligands or waters)
mmcif_tofasta -multi,seqres 4hhb.cif > 4hhb.fasta

# A model written by another program (atoms only): add its entities, chains, sequences and residue types
mmcif_rebuildmeta model.cif > model_described.cif

# A table of atoms for awk, R or pandas (tab-separated, one header line)
mmcif_cat -_atom_site.auth_asym_id,auth_seq_id,label_comp_id,B_iso_or_equiv 4hhb.cif > atoms.tsv

# Residues numbered along the deposited sequence, and one author chain per molecule
mmcif_label2auth 4hhb.cif > 4hhb_by_sequence.cif

# Delete only some categories: here the PDB's validation reports and secondary structure
mmcif_delcat '-_pdbx_validate*,_struct_conf,_struct_sheet_range' 4hhb.cif > 4hhb_lean.cif
```

### Tips

- Each tool takes at most one option (starting with `-`) and one file, and reads stdin when no file is given, so
  tools chain with pipes. Negative numbers need a double dash (`mmcif_shiftres --5`).
- `--help` prints a tool's usage (not `-h`, which is a real option of some tools, e.g. `mmcif_wc -h`).
- Errors go to stderr as `ERROR!! ...`. The exit status is 0 on success; 1 when the input cannot be processed (a CIF
  error, or a refusal such as `mmcif_topdb` on a structure the PDB format cannot hold) or a check fails
  (`mmcif_validate`, `mmcif_chkensemble`); and 2 for a mistake on the command line (an invalid option, a missing
  file), followed by the usage.
- **Reports as JSON.** With `--json`, `mmcif_info`, `mmcif_wc`, `mmcif_validate`, `mmcif_gap`, `mmcif_chkensemble`
  and `mmcif_blocks` print their report as one JSON object, for scripts and programs (the keys are in each tool's
  `--help`): `mmcif_info --json 4hhb.cif`.
- Rows a tool does not change are written back byte-for-byte. In changed rows, only the edited values are
  rewritten, and the other columns keep their alignment.
- To remove ligands and waters, select by entity (`mmcif_delentity -non-polymer,water`) rather than by HETATM
  record: `mmcif_delhetatm` also removes modified residues inside chains (selenomethionine, modified nucleotides).
- **For one FASTA record per chain, use `mmcif_tofasta -multi,seqres`.** By default `mmcif_tofasta` writes, as
  `pdb_tofasta`, a single record for the whole file, read from the atoms with ligands and waters as `X`
  (`>4HHB|ABCD`). `-multi` alone starts a record each time the chain changes in the file, so the ligands and waters
  listed after the polymers give records of their own (12 for 4HHB). `-seqres` reads the deposited sequences of the
  polymers instead, with the residues that have no atoms. For the residues with atoms only:
  `mmcif_selentity -polymer 4hhb.cif | mmcif_tofasta -multi`.
- Quote options that contain `*`, so that the shell does not expand them: `'-_pdbx_validate*'`.
- Input files can be gzip-compressed (`.cif.gz`); outputs are plain text, so pipe them to `gzip` to compress.
- After editing, `mmcif_validate` checks the syntax, the coordinates and the links between tables, and warns
  when the file does not describe its molecules (entities, chains, sequences, residue types), as files written by
  other programs often do; `mmcif_rebuildmeta` adds those tables, built from the atoms.

#### Files for prediction and MD programs

- **AlphaFold 3** templates must hold a single protein chain: select it with `mmcif_selchain` (ligands may stay).
- **Boltz-2 and OpenFold3** name template chains by their label id (`_struct_asym.id`), not the author chain. To
  see which is which: `mmcif_cat -_atom_site.label_asym_id,auth_asym_id file.cif | sort -u`.
- **Renumber the author numbers only** (the default of `mmcif_reres` and `mmcif_shiftres`). These programs place
  residues on the sequence by `label_seq_id`, which `--label` renumbering changes.
- **Residues deleted inside a chain are still in the sequence**: prediction programs treat them as unresolved, and
  PDBFixer rebuilds them as missing residues. `mmcif_delmeta -all` drops the sequences as well.
- **OpenMM takes `_cell` as the periodic box.** Cryo-EM and NMR entries often carry a placeholder cell of 1 Å;
  remove it with `mmcif_delcat -_cell,_symmetry`, or set the box when solvating.

## Using mmcif-tools from Python

The tools also run from Python, in the same process, and give the same results as on the command line, byte for
byte:

```python
import mmciftools

# One tool, with the arguments of its command line: the output comes back as text
text = mmciftools.run('selchain', '-A', '4hhb.cif')
text = mmciftools.run('delentity', '-non-polymer,water', input=text)

# Several tools in a row, the last writing to a file
mmciftools.pipeline('selaltloc', 'delentity -non-polymer,water', 'reres -1',
                    path='4hhb.cif', output='clean.cif')

# Reports as dictionaries (the --json output of the tool)
info = mmciftools.report('info', '4hhb.cif')
print(info['blocks'][0]['resolution'])  # 1.74
check = mmciftools.report('validate', 'clean.cif')
print(check['valid'], check['warnings'])
```

- `run(tool, *args, input=None, output=None, cwd=None)` returns the output as text, or writes it to `output`. The
  tool reads the file named in `args`, or else `input`: text, or bytes (gzip-compressed or not). Tools are named
  with or without `mmcif_`.
- `pipeline(*steps, path=None, input=None, output=None)` runs steps such as `'selchain -A'` (or
  `['selchain', '-A']`) one after the other, each reading the output of the one before.
- `report(tool, *args, input=None)` runs `mmcif_info`, `mmcif_wc`, `mmcif_validate`, `mmcif_gap`,
  `mmcif_chkensemble` or `mmcif_blocks` with `--json` and returns the report as a dictionary.
- `call(...)` takes the arguments of `run()` and returns a `Result` (`status`, `stdout`, `stderr`) whatever the
  exit status; `tools()` lists the tools.
- A failure raises `mmciftools.ToolError`, with the tool's `message` and exit `status`. What a tool prints as a
  warning comes as a `mmciftools.ToolWarning` (see Python's `warnings` module). The split tools write their files
  in `cwd`, the current directory by default.
- The calls redirect the standard streams of the process, so they run one at a time (a lock keeps threads from
  overlapping). To run tools in parallel, run the commands in subprocesses.

## Coming from pdb-tools

Most tools have the pdb-tools name with `mmcif_` for `pdb_` and the same options. The differences:

- `pdb_tocif` / `pdb_fromcif` are `mmcif_frompdb` / `mmcif_topdb`.
- The segment tools (`pdb_seg`, `pdb_selseg`, `pdb_splitseg`) have no counterpart: mmCIF has no segment identifier,
  and `label_asym_id` names each molecule (`mmcif_selchain --label`, `mmcif_splitchain --label`).
- `pdb_chainbows`, `pdb_chainxseg` and `pdb_segxchain` have no counterpart: mmCIF has no TER records. `mmcif_frompdb`
  uses the TER records of a PDB file to separate molecules and names blank chains, and `mmcif_label2auth -chain`
  gives each molecule its own author chain.
- Where pdb-tools behaves differently (or has a bug), the tool's `--help` says so.

## Things to know about mmCIF

mmCIF (PDBx/mmCIF) is the format of the PDB archive: the wwPDB made it the standard in 2014, and structures too
large for the PDB format (more than 99,999 atoms or 62 chains) exist only as mmCIF. Two of its differences from PDB
files surprise most people: every atom has two sets of chain and residue identifiers, and the atoms are one table
among dozens. The examples below use 4HHB (`mmcif_fetch 4hhb > 4hhb.cif`).

### mmCIF and PDB files

The first atom of 4HHB in a PDB file, where each value has fixed columns:

```text
ATOM      1  N   VAL A   1      19.323  29.727  42.781  1.00 49.05           N
```

And in the mmCIF file, where the values are separated by spaces and named by the header lines above the rows:

```text
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM   1    N  N   . VAL A 1 1   ? 19.323  29.727  42.781 1.00 49.05 ? 1   VAL A N   1
```

The *n*-th value of a row belongs to the *n*-th header line: `VAL` is the `label_comp_id`, the `A` after it the
`label_asym_id` (the chain), then `1` the `label_entity_id` and `1` the `label_seq_id` (the residue number). `.`
means "does not apply" and `?` "unknown". Files can have other columns, in another order, so programs (and these
tools) find a column by its name, never by its position.

The atoms are one table (a *category*) among many: 4HHB has 72, from `_entry` and `_cell` to the entities, the
sequences, the secondary structure and the validation reports. A table with a single row is written as name–value
pairs (`_entry.id 4HHB`) instead of a `loop_`.

### Two sets of identifiers: auth and label

Every atom names its chain and residue twice:

- **author identifiers** (`auth_asym_id`, `auth_seq_id`, near the end of the row) are the chains and numbers chosen
  by the authors. Papers, PDB files and most viewers (PyMOL and ChimeraX by default) use them.
- **label identifiers** (`label_asym_id`, `label_seq_id`, near the start of the row) are the PDB's own: one chain
  per molecule, and residues numbered 1, 2, 3, ... along the sequence. Ligands and waters have no sequence, so
  their `label_seq_id` is `.`. Structure prediction programs (AlphaFold, Boltz, ...) use the label numbers to place
  residues on the sequence.

The heme of the first chain of 4HHB is in chain `E`, with no residue number, by its label identifiers, and residue
142 of chain `A` by its author identifiers (as in the PDB file, `HEM A 142`):

```text
HETATM 4385 C  CHA . HEM E 3 .   ? 18.675  18.641  20.464 1.00 16.31 ? 142 HEM A CHA 1
```

`mmcif_cat` prints columns by name, so it shows both chains of every molecule:

```bash
mmcif_cat -_atom_site.label_asym_id,auth_asym_id,label_entity_id 4hhb.cif | uniq
```

```text
label_asym_id	auth_asym_id	label_entity_id
A	A	1
B	B	2
C	C	1
D	D	2
E	A	3
F	B	4
G	B	3
H	C	3
I	D	4
J	D	3
K	A	5
L	B	5
M	C	5
N	D	5
```

14 label chains, one per molecule (four proteins, four hemes, two phosphates and the waters of each chain), in 4
author chains, `A` to `D`, each holding a protein with its ligands and waters.

The tools use the author identifiers by default. Pass `--label` to use the label ones, or set
`MMCIFTOOLS_SCHEME=label` for every tool. **An edit changes one set only.** Residue and atom names are the same in
both, so `mmcif_rplresname` and `mmcif_uniqname` change both name columns.

### After renumbering: what changed

`mmcif_reres -101` numbers the residues from 101. The first atom of chain A, before and after:

```text
ATOM   1    N  N   . VAL A 1 1   ? 19.323  29.727  42.781 1.00 49.05 ? 1   VAL A N   1
ATOM   1    N  N   . VAL A 1 1   ? 19.323  29.727  42.781 1.00 49.05 ? 101 VAL A N   1
```

The `1` near the start of the row is the `label_seq_id`, and it stays 1: the new number is the `auth_seq_id`, near
the end. That is what you want: viewers show residue 101, and prediction programs still find it at position 1 of
the sequence. To see both numbers side by side:

```bash
mmcif_selchain -A 4hhb.cif | mmcif_reres -101 | mmcif_cat -_atom_site.label_seq_id,auth_seq_id,label_comp_id | uniq | head -5
```

```text
label_seq_id	auth_seq_id	label_comp_id
1	101	VAL
2	102	LEU
3	103	SER
4	104	PRO
```

The other tables follow (see [Metadata follows the edits](#metadata-follows-the-edits)): the bond between the
heme's iron and its histidine in `_struct_conn` now names `HIS 187` and `HEM 242` in its author columns.
`mmcif_reres -101 --label` would renumber the `label_seq_id` instead, and warns that this breaks the link between
the atoms and the sequence.

### Reading your output

- **Find a column by its header line:** the *n*-th `_atom_site.` line names the *n*-th value of each atom row.
- **Print the columns you need** with `mmcif_cat`, as a table with one header line (for `less`, awk, R or pandas):
  `mmcif_cat -_atom_site.auth_asym_id,auth_seq_id,label_comp_id,label_atom_id out.cif`.
- **Summaries:** `mmcif_wc` counts models, chains, residues and atoms; `mmcif_info` shows the entry's metadata;
  `mmcif_validate` checks the syntax, the coordinates and the links between tables.
- **Compare with the input:** the tools write the rows they do not change byte-for-byte, and in changed rows only
  the edited values, so `diff 4hhb.cif out.cif` shows exactly what changed.
- **Look at it:** PyMOL, ChimeraX and Mol* open mmCIF files directly.

### Metadata follows the edits

Besides the atoms, a PDB entry has dozens of tables that name chains, residues or atoms: the sequence schemes, the
secondary structure, the binding sites, the validation reports, the assemblies, and more. Every tool keeps them in
step with its edits. After `mmcif_reres -101`, the table that places each residue on the sequence has the new
numbers:

```bash
mmcif_selchain -A 4hhb.cif | mmcif_reres -101 | mmcif_cat -_pdbx_poly_seq_scheme.seq_id,mon_id,pdb_seq_num,auth_seq_num | head -3
```

```text
seq_id	mon_id	pdb_seq_num	auth_seq_num
1	VAL	101	101
2	LEU	102	102
```

- **Renaming** a chain, a residue number, a residue or an atom renames it in every table, and a renamed residue
  keeps its definition (`_chem_comp`) under the new name. After `mmcif_reres`, residues without atoms (unobserved
  ones) get `?`: their old number may now be another residue's.
- **Removing** atoms removes the rows that name them. A residue, a chain or a molecule goes from every table when
  none of its atoms is left, the sequences included; a helix or strand that loses its ends is shortened (after
  `mmcif_delres -1:5`, the first helix of 4HHB starts at residue 6); the lists of chains (assemblies, the chains of
  each molecule) and the counts follow. Rows of removed models (`mmcif_selmodel`) and conformers
  (`mmcif_selaltloc`) go too. Residues that had no atoms in the first place stay.
- **Checking:** `mmcif_validate` warns about rows out of step with the atoms, e.g. in a file edited by another
  program, and about atoms that the core tables (`_entity`, `_struct_asym`, `_entity_poly_seq`,
  `_pdbx_poly_seq_scheme`, `_chem_comp`) do not describe, or those tables missing; `mmcif_rebuildmeta` adds the
  missing ones from the atoms.

`mmcif_assembly`, `mmcif_merge` and `mmcif_mkensemble` make new chains; the metadata keeps describing the chains of
the first file. In a file with several data blocks, only the first block's tables follow (the rows of
`_atom_site_anisotrop` follow their atoms in every block). Prediction and simulation programs read few of these tables:
[`mmcif_delmeta`](https://matteo-cagiada.github.io/mmcif-tools/docs/tools/#mmcif_delmeta) deletes the others.

### Entities

Every molecule belongs to an entity: polymer, non-polymer, branched (glycans) or water.

```bash
mmcif_cat -_entity.id,type,pdbx_description 4hhb.cif
```

```text
id	type	pdbx_description
1	polymer	Hemoglobin subunit alpha
2	polymer	Hemoglobin subunit beta
3	non-polymer	PROTOPORPHYRIN IX CONTAINING FE
4	non-polymer	PHOSPHATE ION
5	water	water
```

`mmcif_selentity` / `mmcif_delentity` select by entity, which keeps modified residues (HETATM records inside a
chain, such as MSE or the modified nucleotides of a tRNA) with their chain; `mmcif_delhetatm` removes them.

### No fixed columns

Chain identifiers can be longer than one character, and there are no limits on atom or residue numbers.
`mmcif_topdb` refuses structures that do not fit the PDB format.

## Installation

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

### Running the tests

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

- **`tools/make_docs.py`** writes the [tool reference](https://matteo-cagiada.github.io/mmcif-tools/docs/tools/) and
  the other pages of the [documentation](https://matteo-cagiada.github.io/mmcif-tools/docs/).
- **`tools/smoke_test.py`** checks an installation (see
  [Installation](https://matteo-cagiada.github.io/mmcif-tools/docs/installation/)).

## Using mmcif-tools with AI agents

AI coding agents (Claude Code, Codex, Cursor and others) run mmcif-tools like any other command-line program. Three
things help them find and use the right tool:

- **`mmcif-tools`** lists the 54 tools with one line each, `mmcif-tools reference` prints every help text, and
  `mmcif_<name> --help` prints one tool's usage and examples.
- **[llms.txt](https://matteo-cagiada.github.io/mmcif-tools/llms.txt)** and
  **[llms-full.txt](https://matteo-cagiada.github.io/mmcif-tools/llms-full.txt)** give the documentation as plain
  text, for agents that read the web.
- **An agent skill**, printed by `mmcif-tools skill` (also [in the repository](skills/mmcif-tools/SKILL.md)): when
  to use the tools, recipes for common tasks, the pitfalls of mmCIF, how to check a result, and how to credit
  mmcif-tools.

The skill is also a Claude Code plugin, in [`plugins/mmcif-tools`](plugins/mmcif-tools). To install it for all your
projects, run these two commands in Claude Code:

```text
/plugin marketplace add matteo-cagiada/mmcif-tools
/plugin install mmcif-tools@mmcif-tools
```

Claude then uses the skill whenever a task involves mmCIF files, and `/mmcif-tools:mmcif-tools` loads it by hand.
The plugin holds the skill of the latest release: to update it after a new release, run
`claude plugin update mmcif-tools@mmcif-tools` in a shell (or, in Claude Code, `/plugin`, then the Installed tab).
The plugin does not install the tools themselves, which still come from pip.

Without the plugin, write the skill of the version you installed to your Claude Code skills folder:

```bash
mkdir -p ~/.claude/skills/mmcif-tools
mmcif-tools skill > ~/.claude/skills/mmcif-tools/SKILL.md
```

For agents that read an `AGENTS.md` file in the project instead, add the skill's text to it:

```bash
mmcif-tools skill --body >> AGENTS.md
```

Run these commands again after upgrading mmcif-tools, so that the skill matches the version installed.

The skill asks the agent to tell you which mmcif-tools commands it ran. When the results go into a paper, a report or
a shared pipeline, it also asks the agent to suggest citing mmcif-tools, with the reference from `mmcif-tools cite`,
and to add it only if you agree. The tools themselves never print messages addressed to agents.

## Citation and changes

If you use mmcif-tools in your research, please cite the software with its Zenodo DOI,
[10.5281/zenodo.23966235](https://doi.org/10.5281/zenodo.23966235). That DOI covers all versions and leads to the
latest one; each version also has a DOI of its own, listed on the Zenodo record. Please cite the version you used
whenever possible: it helps support the development of the software. You can get a formatted citation from the
"Cite this repository" button on [GitHub](https://github.com/matteo-cagiada/mmcif-tools) (made from
[CITATION.cff](https://github.com/matteo-cagiada/mmcif-tools/blob/main/CITATION.cff)) or from the
[Zenodo record](https://doi.org/10.5281/zenodo.23966235).

In BibTeX, for version 0.4.1:

```bibtex
@software{cagiada2026mmciftools,
  author    = {Cagiada, Matteo},
  title     = {{mmcif-tools: command-line tools for mmCIF files}},
  version   = {0.4.1},
  publisher = {Zenodo},
  year      = {2026},
  doi       = {10.5281/zenodo.24749644},
  url       = {https://doi.org/10.5281/zenodo.24749644}
}
```

For another version, use its number and the DOI on its Zenodo page (`mmcif-tools --version` prints the version you
have installed, and `mmcif-tools cite` the reference with it).

The changes between versions are in the [changelog](https://matteo-cagiada.github.io/mmcif-tools/docs/changelog/).
[PLAN.md](https://github.com/matteo-cagiada/mmcif-tools/blob/main/PLAN.md) records the design decisions and the test
results.

## Acknowledgements

Most of the code of mmcif-tools has been written with [Claude Code](https://claude.com/claude-code),
Anthropic's AI coding assistant. The author designed the project, tools and tests to guarantee the quality of the tool.
We thank the Bonvin Lab for developing and releasing pdb-tools, a fundamental tool for the authors' academic work.

## License

Apache-2.0. See [LICENSE](https://github.com/matteo-cagiada/mmcif-tools/blob/main/LICENSE).

## Privacy

mmcif-tools collects no personal data and keeps no data. The tools run on your computer: they read the files you
give them and write their results to standard output or to new files. They contain no telemetry or analytics and
send nothing to the authors or to anyone else.

- **`mmcif_fetch`** is the only tool that uses the network. It downloads the entry you name from the RCSB PDB
  (files.rcsb.org) or the AlphaFold Protein Structure Database (alphafold.ebi.ac.uk), and sends them only the
  entry's identifier, as any download from these sites does. Their own privacy policies apply.
- **Installing** mmcif-tools with pip downloads it from PyPI, under PyPI's privacy policy.
- **The Claude plugin** ([`plugins/mmcif-tools`](plugins/mmcif-tools)) is a file of instructions: it contains no
  code and collects nothing. When Claude uses it, Claude runs the tools as described here, and your use of Claude
  is covered by Anthropic's privacy policy.
- **The website** is served by GitHub Pages, under GitHub's privacy statement. The in-browser app downloads Pyodide
  from the jsDelivr CDN and mmcif-tools from PyPI, then runs the tools inside your browser: the files you open
  there do not leave your computer.

For questions about privacy, open an issue at https://github.com/matteo-cagiada/mmcif-tools/issues.

## Terms of use

mmcif-tools, its documentation and its Claude plugin are free software under the
[Apache License 2.0](https://github.com/matteo-cagiada/mmcif-tools/blob/main/LICENSE). There is no service, account
or fee. The software is provided "as is", without warranties or conditions of any kind: check the results before
you rely on them. The license gives the full terms.
