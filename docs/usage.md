<!-- Generated from README.md by tools/make_docs.py: edit README.md and run python tools/make_docs.py. -->

# Usage examples and tips

## Command examples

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

## Tips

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

### Files for prediction and MD programs

- **AlphaFold 3** templates must hold a single protein chain: select it with `mmcif_selchain` (ligands may stay).
- **Boltz-2 and OpenFold3** name template chains by their label id (`_struct_asym.id`), not the author chain. To
  see which is which: `mmcif_cat -_atom_site.label_asym_id,auth_asym_id file.cif | sort -u`.
- **Renumber the author numbers only** (the default of `mmcif_reres` and `mmcif_shiftres`). These programs place
  residues on the sequence by `label_seq_id`, which `--label` renumbering changes.
- **Residues deleted inside a chain are still in the sequence**: prediction programs treat them as unresolved, and
  PDBFixer rebuilds them as missing residues. `mmcif_delmeta -all` drops the sequences as well.
- **OpenMM takes `_cell` as the periodic box.** Cryo-EM and NMR entries often carry a placeholder cell of 1 Å;
  remove it with `mmcif_delcat -_cell,_symmetry`, or set the box when solvating.
