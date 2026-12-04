# mmcif-tools

Work with mmCIF structure files in Claude. This plugin adds one skill that teaches Claude to use
[mmcif-tools](https://github.com/matteo-cagiada/mmcif-tools), a set of 54 small command-line tools that select,
delete, edit, convert and inspect mmCIF (PDBx/mmCIF, ModelCIF) files from the Protein Data Bank, the AlphaFold
Protein Structure Database or modelling programs, in the style of pdb-tools.

With the skill, Claude picks the right tool for a task, such as keeping chains, removing ligands and waters,
renumbering residues, converting to and from the PDB format, extracting sequences or building biological
assemblies. It chains the tools with pipes, avoids the pitfalls of mmCIF (the two sets of residue and chain
identifiers, modified residues inside chains) and checks the result.

## Example requests

- "Keep chains A and D of 1brs.cif and remove the waters."
- "Convert model.cif to the PDB format for a program that needs it."
- "Renumber the residues of chain B from 1 and give me its sequence as FASTA."
- "Build the biological assembly of 4HHB and check the file."

## What the plugin contains and runs

The plugin is one file of instructions, `skills/mmcif-tools/SKILL.md`, with this README, the license and an icon.
It has no hooks, MCP servers, commands, agents or scripts: installing it runs nothing.

When Claude uses the skill, it runs these commands where it can run shell commands:

- **The `mmcif_*` tools**, on the files you give it. They write their results to standard output, or, for the
  tools that split a file, to new files in the working folder. They use only the Python standard library (Python
  3.9 or newer), and none of them uses the network except `mmcif_fetch`.
- **`python -m pip install mmcif-tools`**, only if the tools are not installed. This downloads the package from
  PyPI (https://pypi.org/project/mmcif-tools/).
- **`mmcif_fetch`**, only when a task asks for an entry by its identifier. It downloads that entry from the RCSB
  PDB (files.rcsb.org) or the AlphaFold Protein Structure Database (alphafold.ebi.ac.uk), and sends them only the
  identifier.

Neither the plugin nor the tools collect, keep or send any other data.

## Credit

The skill asks Claude to tell you which `mmcif_*` commands it ran, so that you can check and repeat them. When the
results go into work that others will read or reuse, such as a paper, a report or a shared pipeline, it also asks
Claude to tell you that mmcif-tools asks to be cited, to show you the reference that `mmcif-tools cite` prints, and
to add it to your work only if you agree.

## Links

- Documentation: https://matteo-cagiada.github.io/mmcif-tools/docs/
- Source code and issues: https://github.com/matteo-cagiada/mmcif-tools
- Citation: https://doi.org/10.5281/zenodo.23966235
- License: Apache License 2.0 (see `LICENSE`)

To install the plugin in Claude Code from the repository instead of the directory:

```text
/plugin marketplace add matteo-cagiada/mmcif-tools
/plugin install mmcif-tools@mmcif-tools
```
