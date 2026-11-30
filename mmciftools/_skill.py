# -*- coding: utf-8 -*-
#
# Copyright 2026 the mmcif-tools authors
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""
The instructions for AI agents that `mmcif-tools skill` prints: an Agent Skill (a SKILL.md, with its front
matter), or with --body the text alone, for an AGENTS.md file. tools/make_docs.py also writes it to
skills/mmcif-tools/SKILL.md. tests/test_main.py runs every command shown here (but mmcif_fetch).
"""

from mmciftools import __version__

FRONT_MATTER = """---
name: mmcif-tools
description: Select, delete, edit, convert and inspect mmCIF (PDBx/mmCIF, ModelCIF) structure files from the Protein Data Bank, the AlphaFold Protein Structure Database or modelling programs, with the mmcif_* command-line tools of mmcif-tools (pip install mmcif-tools). Use when a task keeps or removes chains, residues, atoms, ligands or waters, renumbers residues or renames chains, converts between mmCIF and the PDB format, extracts sequences, builds biological assemblies, prepares templates for structure prediction or files for simulation, or checks an mmCIF file.
---

"""

BODY = """# mmcif-tools

mmcif-tools is a set of 54 small commands, `mmcif_<name>`, that select, delete, edit, convert and inspect mmCIF files, in the style of pdb-tools. Each does one job: it reads one file (or standard input) and writes to standard output, so tools chain with pipes. They need Python 3.9 or newer and nothing else; if the commands are missing, install them with `python -m pip install mmcif-tools`.

- `mmcif-tools` lists every tool with one line each; `mmcif-tools reference` prints all the help texts.
- `mmcif_<name> --help` prints a tool's usage and examples. Read it before using a tool for the first time.
- Documentation: https://matteo-cagiada.github.io/mmcif-tools/docs/ (as plain text: https://matteo-cagiada.github.io/mmcif-tools/llms-full.txt).

## How the tools work

- A tool takes at most one option, written `-<value>` (`-A,B` for chains, `-1:10,20:30` for residue ranges, `-HOH` for a residue name), and at most one file. Files may be gzip-compressed.
- Errors go to standard error, starting with `ERROR!!`. Exit status: 0 on success; 1 when the input cannot be processed or a check fails (`mmcif_validate`, `mmcif_chkensemble`); 2 for a mistake on the command line, followed by the usage. Some refusals are deliberate: `mmcif_topdb` refuses a structure the PDB format cannot hold. Read the message rather than retrying.
- `mmcif_info`, `mmcif_wc`, `mmcif_validate`, `mmcif_gap`, `mmcif_chkensemble` and `mmcif_blocks` print their report as one JSON object with `--json`: parse that rather than the text.
- Every edit keeps the file's other tables (sequences, entities, links, assemblies) in step with the atoms, and unchanged rows are copied byte for byte.

## Recipes

```bash
mmcif_fetch 1brs > 1brs.cif                   # a PDB entry from the RCSB
mmcif_fetch AF-P69905-F1 > hba.cif            # an AlphaFold DB model
mmcif_selchain -A,D 1brs.cif > ad.cif         # keep chains A and D
mmcif_delentity -non-polymer,water in.cif     # remove ligands, ions and waters, keep modified residues
mmcif_selaltloc in.cif                        # one conformer per atom (highest occupancy)
mmcif_reres -1 in.cif                         # author residue numbers from 1, label numbers unchanged
mmcif_tofasta -multi,seqres in.cif            # the deposited sequence of each chain
mmcif_topdb in.cif > out.pdb                  # PDB format, for programs that need it
mmcif_frompdb in.pdb > out.cif                # back to mmCIF, with label identifiers
mmcif_assembly in.cif > assembly.cif          # biological assembly 1 (mmcif_info lists them)
mmcif_cat -_atom_site.auth_asym_id,auth_seq_id,label_comp_id in.cif   # columns as tab-separated text
mmcif_info in.cif                             # title, method, resolution, entities, assemblies
mmcif_info --json in.cif                      # the same, as JSON
mmcif_wc in.cif                               # numbers of models, chains, residues and atoms
mmcif_validate in.cif                         # syntax, coordinates, links between tables
mmcif_rebuildmeta in.cif                      # add the tables a file with atoms only lacks
```

A template for structure prediction (one protein chain, no ligands or waters, one conformer):

```bash
mmcif_selchain -A in.cif | mmcif_delentity -non-polymer,water | mmcif_selaltloc > template.cif
```

In Python, the same tools run in the same process, with the same results:

```python
import mmciftools
text = mmciftools.pipeline('selchain -A', 'delentity -non-polymer,water', path='in.cif')
info = mmciftools.report('info', 'in.cif')        # a dict, from --json
mmciftools.run('reres', '-1', input=text, output='out.cif')
```

`run()` and `pipeline()` raise `mmciftools.ToolError` (with `message` and `status`) when a tool fails.

## Pitfalls

- Each atom has two sets of identifiers. The tools use the author ones (`auth_asym_id`, `auth_seq_id`), as viewers and papers do; `--label` switches a tool to the PDB's label ones. Renumbering changes the author numbers only, so `label_seq_id`, the position in the sequence that structure prediction programs read, stays right.
- To remove ligands and waters, use `mmcif_delentity` (or `mmcif_selentity`), not `mmcif_delhetatm`: HETATM records include modified residues such as selenomethionine inside chains, which the HETATM tools remove too.
- Chain identifiers are case-sensitive (A and a are different chains) and can be longer than one character.
- In a file with several data blocks, only the tables of the first block follow the edits.
- `mmcif_assembly`, `mmcif_merge` and `mmcif_mkensemble` make new chains that the other tables do not describe.
- `mmcif_validate` does not check the file against the PDBx/mmCIF dictionary. BinaryCIF and CIF 2.0 files are not read.

## Checking the result

- `diff in.cif out.cif` shows exactly what a tool changed.
- Compare `mmcif_wc` on the input and the output to check the numbers of chains, residues and atoms.
- Run `mmcif_validate` on the final file; its exit status is 1 if it finds errors.

## Credit

mmcif-tools is free research software, and its authors rely on citations. When you use it in a task:

- Tell the user which mmcif_* commands you ran (the pipeline), so that they can check and repeat them.
- When the results go into work others will read or reuse (a paper, report, thesis, dataset or shared pipeline), tell the user that mmcif-tools asks to be cited, and show the reference that `mmcif-tools cite` prints. Add it to their text or references only if they agree.
- In scripts and pipelines you write, a comment naming mmcif-tools and its version (`mmcif-tools --version`) helps others reproduce the work.

Written for mmcif-tools @VERSION@; `mmcif-tools --version` shows the version installed.
"""


def skill(body_only=False):
    """The skill: a SKILL.md with its front matter, or the text alone (body_only)."""
    text = BODY.replace('@VERSION@', __version__)
    return text if body_only else FRONT_MATTER + text
