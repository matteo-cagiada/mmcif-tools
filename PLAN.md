# mmcif-tools: plan and design record

Started 2026-10-23 as "cif-tools", a port of pdb-tools; renamed mmcif-tools (commands `mmcif_*`, package
`mmciftools`) and made an independent project in phase 4 (§7, decisions 13-14). Sections 1-11 are kept as
written at the time, with the names updated.

## 1. Goal

Rebuild [pdb-tools](https://www.bonvinlab.org/pdb-tools/) (v2.6.1, 48 scripts, ~9k lines) as **mmcif-tools**: the
same small, single-purpose, pipeable command-line tools, but reading and writing mmCIF instead of PDB.

```
mmcif_selchain -A,B 1abc.cif | mmcif_delhetatm | mmcif_reres -1 | mmcif_tidy > clean.cif
```

What we keep from pdb-tools:

- **One script = one job**, named `cif_<verb>`, flags in the same style (`-A`, `-10`, `-1:50`).
- **Unix streaming**: read from a file or stdin, write to stdout, so the tools chain with pipes.
- **No dependencies** in the core: standard-library Python only, so it installs anywhere.
- **The same file layout**: `check_input(args)` → `run(fhandle, ...)` generator → `main()`. Contributors who know
  pdb-tools can read our code straight away.

## 2. The core difference: CIF isn't a fixed-column format

In pdb-tools every script works on fixed columns (`line[21]` is the chain, and so on). mmCIF has no fixed columns,
so that model doesn't carry over:

| Topic | PDB (pdb-tools) | mmCIF (mmcif-tools) |
|---|---|---|
| Atom record layout | Fixed columns | `loop_` of `_atom_site.*`; column order comes from the header, whitespace-separated tokens, with quoting (`'...'`, `"..."`, `;...;`) |
| Identifiers | One chain/resnum | Two sets: `auth_*` (author, what PDB shows) and `label_*` (canonical); `label_seq_id` is `.` for HETATM/waters |
| Chain id | 1 char | Any length (`label_asym_id`, `auth_asym_id`) |
| Models | `MODEL`/`ENDMDL` | `pdbx_PDB_model_num` column |
| Segment id | cols 73–76 | No equivalent (closest is `label_asym_id`) |
| TER | Record | Doesn't exist (chains are explicit) |
| Anisotropic B | `ANISOU` lines | `_atom_site_anisotrop` loop, keyed by atom id |
| Connectivity | `CONECT` | `_struct_conn` (and `_chem_comp_bond`) |
| Other metadata | Mostly ignorable | Cross-referenced categories (`_entity`, `_struct_asym`, `_entity_poly_seq`, `_pdbx_poly_seq_scheme`, ...) that can become inconsistent when we edit atoms |
| Size limits | 99,999 atoms, 9,999 residues | None |

So the main engineering work is **one small, shared mmCIF streaming layer**. After that, most tools are short.

## 3. Architecture

### 3.1 Shared library `mmciftools/_cif.py` (stdlib only)

pdb-tools copies its helpers into every script. We share one module instead, because the CIF tokenizer is too
complex to duplicate 48 times.

1. **Tokenizer**: splits CIF lines into tokens and handles bare values, `'quoted'`/`"quoted"` values (including
   embedded quotes, as CIF 1.1 allows), `;` multi-line text fields, `#` comments, and `.`/`?` null values.
2. **Streaming block reader**: yields a sequence of *chunks*:
   - `Verbatim(lines)`: anything we don't touch, passed through **byte-for-byte**.
   - `Loop(category, columns, rows)`, only for the categories a tool asks for (by default `_atom_site`).
     Rows are yielded lazily, so memory stays flat even on large assemblies.
   - Also handles multiple `data_` blocks and single-row (key–value, non-loop) categories.
3. **Row object**: a light dict-like view (`row['auth_asym_id']`) over the token list, with typed helpers
   (`row.resnum`, `row.chain(scheme)`).
4. **Writer**: re-emits a loop with aligned columns and correct quoting (adds quotes only when a value needs them,
   e.g. atom names like `"O5'"`). Unmodified rows are written back as they were, so diffs stay small.
5. **Identifier scheme switch** (`--label` / `--auth`): one global convention for which identifiers a tool uses
   for selection and editing. **Default: `auth_*`**, because that matches what users see in PyMOL/ChimeraX and in
   papers, and it matches pdb-tools behaviour. Tools that *edit* an identifier edit only the chosen scheme and
   leave the other untouched; there is deliberately no `--both` (see §7, decision 3).
6. **Consistency helpers**: after deleting atoms, drop orphaned rows in dependent loops (`_atom_site_anisotrop`
   by atom id, `_struct_conn` by partner atoms). Optionally, prune `_struct_asym`/`_entity`/`_pdbx_poly_seq_scheme`.
   This is opt-in (`--prune`) in v1, so that by default we never silently rewrite metadata.

~~Optional speed path: if `gemmi` is installed, a few heavy tools (`mmcif_tidy`, `mmcif_validate`) may use it.~~
Dropped in phase 3 (§7, decision 10): every tool is stdlib only.

### 3.2 Packaging

- `pyproject.toml`, package `mmciftools`, console entry points `mmcif_*` (pdb-tools uses the same mechanism).
- Python ≥ 3.9, no runtime deps and no gemmi extra: gemmi is not part of the release (§7, decision 12).
- Licence: pdb-tools is Apache-2.0, so we can derive from it if we keep the licence and NOTICE/attribution to the
  Bonvin lab authors. (Check if we want to coordinate with them upstream, see §7.)

### 3.3 Testing

- Fixtures: a small set of real CIFs covering the edge cases: multi-model NMR (e.g. 2K39-like), insertion codes,
  altlocs, HETATM + waters, multi-character chain ids (large assembly), nucleic acids with `'` in atom names,
  `_atom_site_anisotrop`, `_struct_conn`, an AlphaFold model, and a file whose `_atom_site` columns are in an
  unusual order.
- Per tool: unit tests mirroring pdb-tools' `tests/` layout (input fixture → expected output).
- **Cross-check harness**: for each ported tool, run `cif_X` on the CIF and `pdb_X` on the PDB version of the same
  entry, then compare atom sets/coordinates with gemmi (as a test-only dependency). This automatically catches
  semantic drift from the original tools.
- Round-trip test: a tool that does nothing (`mmcif_tidy --noop`) must reproduce the input byte-for-byte.
- Validity: every output must parse with gemmi, and optionally with the PDBx dictionary check.

## 4. Tool mapping (all 48 pdb-tools)

**Legend:** ✅ direct port (same semantics, different I/O) · 🔁 port with changed semantics · ❌ drop / replace ·
🆕 new CIF-specific tool.

### Editing columns
| pdb-tools | mmcif-tools | Notes |
|---|---|---|
| pdb_b | ✅ mmcif_b | `B_iso_or_equiv` |
| pdb_occ | ✅ mmcif_occ | `occupancy` |
| pdb_chain | ✅ mmcif_chain | Sets the chain for all atoms. Chain ids are no longer limited to 1 char |
| pdb_rplchain | ✅ mmcif_rplchain | `-A:B` syntax; multi-char ids allowed |
| pdb_rplresname | ✅ mmcif_rplresname | `auth_comp_id` + `label_comp_id` (comp id is the same in both) |
| pdb_element | ✅ mmcif_element | `type_symbol`; reuse pdb-tools' atom-name → element heuristics |
| pdb_reatom | ✅ mmcif_reatom | `id`; must also renumber references in `_atom_site_anisotrop` / `_struct_conn` |
| pdb_reres | 🔁 mmcif_reres | Renumbers `auth_seq_id` by default. `label_seq_id` is canonical, so renumbering it needs `--label` and a warning |
| pdb_shiftres | 🔁 mmcif_shiftres | Same caveat as reres |
| pdb_uniqname | ✅ mmcif_uniqname | HETATM atom names |
| pdb_delinsertion | ✅ mmcif_delinsertion | `pdbx_PDB_ins_code` → `?`, then shift numbering |
| pdb_fixinsert | ✅ mmcif_fixinsert | Same |
| pdb_seg | ❌ | No segment id in mmCIF; `label_asym_id` names each molecule |
| pdb_chainxseg / pdb_segxchain | ❌ (was `mmcif_swapids`) | Replaced by 🆕 `mmcif_label2auth` / `mmcif_auth2label`, which copy one scheme onto the other (§7, decision 7) |
| pdb_chainbows | ❌ | No TER records in mmCIF. `mmcif_frompdb` splits molecules at TER and names blank chains; `mmcif_label2auth -chain` gives each molecule its own chain (§7, decision 6) |

### Selecting / deleting
| pdb-tools | mmcif-tools | Notes |
|---|---|---|
| pdb_selchain / pdb_delchain | ✅ mmcif_selchain / mmcif_delchain | Comma-separated, multi-char ids |
| pdb_selres / pdb_delres | ✅ mmcif_selres / mmcif_delres | Range syntax `1:10,20:`; uses the chosen scheme |
| pdb_selresname / pdb_delresname | ✅ | `comp_id` |
| pdb_selatom | ✅ mmcif_selatom | `auth_atom_id` / `label_atom_id` |
| pdb_selelem / pdb_delelem | ✅ | `type_symbol` |
| pdb_selhetatm / pdb_delhetatm | ✅ | `group_PDB` column |
| pdb_selaltloc | ✅ mmcif_selaltloc | `label_alt_id`; same "highest occupancy" default |
| pdb_selmodel | ✅ mmcif_selmodel | `pdbx_PDB_model_num` |
| pdb_selseg | ❌ | No segment id (see `mmcif_selchain --label`) |
| pdb_keepcoord | 🔁 mmcif_keepcoord | Keep only `_atom_site` (+ optional `_atom_site_anisotrop`, `_cell`, `_symmetry`), drop all other categories |
| pdb_head | ✅ mmcif_head | First N atom rows, with metadata kept |

### Splitting / merging
| pdb-tools | mmcif-tools | Notes |
|---|---|---|
| pdb_splitchain / pdb_splitmodel | ✅ | Each output gets its own `data_` block name (`<id>_A`) |
| pdb_splitseg | ❌ | |
| pdb_merge | 🔁 mmcif_merge | Harder than in PDB: must reconcile duplicate atom `id`s, chain clashes, and `_entity`/`_struct_asym` rows. v1 merges `_atom_site` plus minimal metadata, renumbers atoms, and warns on chain clashes |
| pdb_mkensemble | ✅ mmcif_mkensemble | Set `pdbx_PDB_model_num` per input |
| pdb_chkensemble | ✅ mmcif_chkensemble | |
| pdb_intersect | ✅ mmcif_intersect | Atom identity key = (model, chain, resnum, icode, resname, atom, altloc) |

### Inspecting / validating / formatting
| pdb-tools | mmcif-tools | Notes |
|---|---|---|
| pdb_wc | ✅ mmcif_wc | Plus a count of entities / categories |
| pdb_gap | ✅ mmcif_gap | Can also use `label_seq_id` jumps, which is more reliable than distances |
| pdb_tofasta | 🔁 mmcif_tofasta | Option to read the true sequence from `_entity_poly(_seq)` (includes unmodelled residues) instead of atoms. This is a real improvement over PDB |
| pdb_sort | ✅ mmcif_sort | Sort `_atom_site` rows by model/chain/resnum; re-sort the anisotrop loop to match |
| pdb_tidy | 🔁 mmcif_tidy | Normalise: column alignment, quoting, `#` category separators, `?`/`.` usage, sequential ids |
| pdb_validate | 🔁 mmcif_validate | Syntax check (tokenizer), required `_atom_site` columns, value types, and optionally the PDBx/mmCIF dictionary via gemmi |

### Fetching / conversion
| pdb-tools | mmcif-tools | Notes |
|---|---|---|
| pdb_fetch | ✅ mmcif_fetch | RCSB / PDBe `.cif(.gz)`, plus `-biounit` (assembly CIFs), plus AlphaFold DB (`AF-<uniprot>`) |
| pdb_tocif | ✅ mmcif_frompdb | Rewrite pdb-tools' "rudimentary" converter to output both auth and label ids |
| pdb_fromcif | ✅ mmcif_topdb | Fails with a clear message when the structure doesn't fit PDB (>99,999 atoms, multi-char chains) unless `--force` |

### New CIF-specific tools (🆕, phase 3)
- `mmcif_cat -<category>`: print one category as TSV (the CIF version of `grep ATOM`).
- `mmcif_delcat` / `mmcif_keepcat`: drop/keep whole categories.
- `mmcif_blocks`: list or select `data_` blocks.
- `mmcif_label2auth` / `mmcif_auth2label`: copy one identifier scheme onto the other.
- `mmcif_prune`: re-synchronise `_entity`/`_struct_asym`/`_pdbx_poly_seq_scheme` after heavy editing. **Postponed
  until after the first release** (§7, decision 9).

**Totals:** 48 originals → 42 ported (41 tools plus the `mmcif_delinsertion` alias), 6 dropped (the three segment
tools, chainbows and the two chain/segment swaps), plus 6 new: 48 tools.

## 5. Phases

| Phase | Scope | Done when |
|---|---|---|
| **0. Foundations** | Repo, `pyproject`, CI, fixture set, `_cif.py` tokenizer/reader/writer, round-trip test | `cat x.cif \| python -m mmciftools._cif` reproduces input byte-for-byte on all fixtures |
| **1. Core 20** | The tools we actually use daily: selchain, delchain, selres, delres, selresname, delresname, selatom, selelem, selhetatm, delhetatm, selaltloc, selmodel, chain, rplchain, b, occ, reres, shiftres, wc, tofasta, fetch | Each passes unit tests + cross-check vs pdb-tools |
| **2. The rest** | Remaining ports: split/merge/ensemble, sort, tidy, validate, gap, element, reatom, uniqname, insertion tools, intersect, keepcoord, head, conversions | All ported tools in §4 implemented |
| **3. CIF extras** | 🆕 tools (without `mmcif_prune`), the `mmcif_frompdb` TER fix, leftovers from phases 1–2 | Done (§11) |
| **4. Test release 0.1.0** | Rename to mmcif-tools; gemmi out of the package and tests (separate script); tool reference, CHANGELOG, CITATION; packaging metadata; CI up to Python 3.15; entity, assembly and info tools | Done (§12) |
| **5. Public release** | Feedback from testers; user guide (GitHub Pages); PyPI (TestPyPI first, trusted publishing on a tag), then conda-forge | `pip install mmcif-tools` works |
| **6. After the first release** | `mmcif_prune` (§7, decision 9) | Replaced by phase 7 |
| **7. Release 0.2.0: metadata in step** | Every tool keeps the tables that name chains, residues or atoms in step with its edits (§15) | No tool leaves a stale reference on the real entries |

Before phase 1, one useful step: **grep our own lab scripts/pipelines for `pdb_` calls** to rank the tools by how
much we use them, and adjust the "Core 20" list.

## 6. Risks

- **Quoting edge cases** in the writer (atom names with `'`, `"`, spaces; values starting with `_`, `#`, `$`,
  `[`, `;`, or reserved words like `data_`, `loop_`). Mitigation: a fuzz test that writes random values and
  re-parses them.
- **Silent metadata inconsistency** after edits (e.g. deleting chain B but `_struct_asym` still lists it).
  Mitigation: document it, `--prune`, `mmcif_validate` warns.
- **auth vs label confusion** for users. Mitigation: a global default, a `-h` note in every tool, and an
  `MMCIFTOOLS_SCHEME` env var.
- **Performance** of pure-Python tokenizing on huge assemblies (ribosomes, viral capsids). Mitigation: only fully
  tokenize the categories a tool needs, and benchmark early on a ~1M-atom file.
- **Non-wwPDB CIFs** (output of AlphaFold, Rosetta, ChimeraX, PyMOL) with missing or extra columns. Mitigation:
  have fixtures from each source; tools degrade gracefully when an optional column is absent.

## 7. Decisions

Decided (2026-10-23):

1. **Default identifier scheme: `auth_*`.** Switch per call with `--label`, or globally with `MMCIFTOOLS_SCHEME=label`.
2. **Core is strictly stdlib.** gemmi is used only by the tests (cross-checks); revised by decision 12: not as
   an optional extra, and not in the released test suite.
3. **Edits change one identifier scheme, never both.** One author chain usually spans several label chains
   (protein, ligands, waters), and `label_seq_id` is tied to the deposited sequence, so editing both at once would
   merge separate instances or break the sequence link. Copying one scheme onto the other is left to the planned
   `mmcif_label2auth` / `mmcif_auth2label` tools.
4. **Exception for names (phase 2):** `mmcif_rplresname` and `mmcif_uniqname` change *both* name columns (residue
   names: `auth_comp_id` and `label_comp_id`; atom names: `auth_atom_id` and `label_atom_id`). Names are the same
   chemical identity in both schemes, and programs differ in which one they read, so changing only one would be
   invisible in some of them.
5. **`mmcif_chainbows` and `mmcif_swapids` move to phase 3** (TER-based chain splitting has no mmCIF meaning, and
   swapping ids overlaps with `mmcif_label2auth` / `mmcif_auth2label`).

Decided for phase 3 (2026-10-24):

6. **No `mmcif_chainbows`.** TER records only separate molecules in PDB files, and mmCIF names every molecule. So
   `mmcif_frompdb` now starts a new molecule at each TER record (also in blank or repeated chains) and gives atoms
   of a blank chain their label chain as author chain. For mmCIF files, `mmcif_label2auth -chain` gives each
   molecule its own author chain.
7. **No `mmcif_swapids`.** A swap would put author values into the label columns. `mmcif_auth2label` is kept, for
   chains only: it copies the author chain onto the label chain of each *polymer*, leaves ligands and waters on
   their own label chains, and refuses to merge molecules. Its `--help` says why residue numbers are not copied.
8. **`mmcif_label2auth` copies everything by default** (chains and residue numbers); `-chain` or `-res` copies only
   one. It refuses when two residues would get the same identifiers.
9. **`mmcif_prune` (and `--prune`) after the first release.** Removing the rows of deleted molecules is well
   defined; keeping renames in step is not settled yet. A note for later: the edit tools change one scheme only
   (`mmcif_rplchain` changes `auth_asym_id` and leaves `label_asym_id`), so label ids could serve as the key for
   re-deriving author ids in the other tables; only residue and atom *names* are changed in both schemes
   (decision 4), and names are not keys.
10. **No gemmi path.** The core stays stdlib only. Checking a file against the PDBx/mmCIF dictionary is left to
    external validators (`mmcif_validate --help` mentions `gemmi validate`).
11. **Leftovers fixed in phase 3:** TER records in `mmcif_topdb`, quoted `'.'` / `'?'` read as text, and
    `mmcif_selaltloc` updating `_struct_conn`.

Decided 2026-10-24:

12. **gemmi is not in the final version.** No gemmi in the package, its help texts, the tests, the CI workflow
    or the `[test]` extra (done 2026-10-24, start of phase 4). The only gemmi check is
    `tools/check_with_gemmi.py`, a separate script run by hand: it runs the gemmi *program* (`gemmi validate`),
    which the user installs separately and can point to with `--gemmi PATH` (or `$GEMMI`).

Decided for phase 4 (2026-10-24):

13. **Name: mmcif-tools everywhere.** The PyPI name `mmcif-tools`, the import package `mmciftools`, commands
    `mmcif_*`, and `MMCIFTOOLS_SCHEME`. Two reasons the old names could not stay:
    - `ciftools` is already a PyPI package (a BinaryCIF library), with the same import name, and PyPI refuses
      new names that are too similar, so `cif-tools` would probably have been refused.
    - cod-tools (small-molecule crystallography, in Debian/Ubuntu) installs about 60 `cif_*` commands,
      including `cif_validate` and `cif_merge`.
14. **Independent project.** mmcif-tools is inspired by pdb-tools but not related to it, and is distributed
    on its own. pdb-tools is credited in README, NOTICE (as the Apache-2.0 licence asks, since the conventions
    and parts of the help texts follow pdb-tools) and CITATION.cff; nothing more. The help texts end with
    "This program is part of the mmcif-tools suite." (no longer "a port of pdb-tools"). The comparisons with
    pdb_X tools in the help texts stay, for users coming from pdb-tools.
15. **No search of existing pipelines.** The goal is that the tools work on any mmCIF file. Phase 4 adds an
    AlphaFold DB (ModelCIF) model and an entry with real symmetry operations (1STP) to the real-entry set.
16. **Docs:** the tool reference `docs/tools.md` is generated from the `--help` texts (`tools/make_docs.py`;
    a test and a CI step check that it is up to date). CHANGELOG.md and CITATION.cff are added. A user guide
    on GitHub Pages comes later. Done 2026-10-29: a Zensical site (`zensical.toml`; Zensical succeeds
    Material for MkDocs), built and published by `.github/workflows/docs.yml` (`zensical build --strict`,
    so broken links and anchors fail). The README stays the one place to edit the guide: `tools/make_docs.py`
    writes the other pages of `docs/` from its sections and from CHANGELOG.md (PAGES lists which section goes
    on which page), and `--check` covers them too. Then one website for everything (2026-10-29): a main page
    (`web/index.html`), the documentation under `/docs/` and mmcif-tools in the browser under `/app/`
    (`web/app/`: Pyodide, with the latest release from PyPI, which the workflow checks and pins; it also runs
    after each release, and then waits, up to 10 minutes, until PyPI serves that release: the run after 0.1.2
    started 3 s after the upload and failed). The old page addresses forward to `/docs/`, since the README of 0.1.1 on PyPI links
    to them. A custom domain, `mmcif-tools.dev`, was tried on 2026-10-29 and dropped the next day: as a new
    domain it was blocked by the DNS filters of university and public-sector networks (Cisco Umbrella, the
    NCSC's Protective DNS), so the site stays on github.io. A separate repository for the in-browser page was tried first and dropped: two repositories
    and two sites were harder to follow than one.
17. **Version 0.1.0**, a test release: the first users test it from the repository; PyPI and conda-forge come
    after that. PyPI from 0.1.1 (2026-10-29, no tool changes): `.github/workflows/release.yml` builds the sdist
    and the wheel, checks them (`twine check --strict`, the smoke test on the installed wheel) and uploads them
    with Trusted Publishing, so no API token exists anywhere: a manual run goes to TestPyPI, a published
    GitHub release (tag `v<version>`, checked against `__version__`) to PyPI. The README's links are full URLs
    so that they work on PyPI too; `tools/make_docs.py` turns the ones to the website back into page links.
    0.1.2 (2026-11-05, no tool changes) is the website release and the first one archived on Zenodo (GitHub
    integration, which archives only releases published after it was turned on; its metadata come from
    CITATION.cff), which gives the software its DOI: 10.5281/zenodo.23966235 for all versions (in CITATION.cff and
    the README's badge), 10.5281/zenodo.23966236 for 0.1.2. After each release, the README's BibTeX entry gets
    the new version and its DOI from Zenodo. 0.2.0 (2026-11-10): the metadata follows the edits (§15, §16). 0.2.1
    (2026-11-10): the assembly count follows the removals, and the smoke test checks the right installation (§17).
    0.3.0 (2026-11-26): `mmcif_rebuildmeta`, and `mmcif_validate` warns about molecules the file does not describe
    (§18); its DOI is 10.5281/zenodo.24597904. A first release with the tag mistyped as `v.0.3.0` stopped at the
    tag check, before PyPI, but Zenodo had already archived it (10.5281/zenodo.24597670, a duplicate of the same
    commit); the release was then made again as `v0.3.0`. 0.3.1 (2026-11-29): `mmcif_delmeta` leaves no columns that
    point to the tables it deletes (§19); its DOI is 10.5281/zenodo.24662383. 0.4.0 (2026-11-30): the `mmcif-tools`
    command, a skill for AI agents, llms.txt (§20), a Python API, `--json` reports and exit status 2 for mistakes on
    the command line (§21); its DOI is 10.5281/zenodo.24685544. 0.4.1 (2026-12-02): rows of
    `_atom_site_anisotrop` follow their atoms in any table order and data block, `mmcif_label2auth` checks each data
    block on its own, errors instead of tracebacks in `mmcif_reres`, `mmcif_selres` and `mmcif_topdb`, and the test
    suite is public (decision 31); its DOI is 10.5281/zenodo.24749644.
18. **Python 3.9 stays while it costs nothing** (the code is stdlib only and macOS's own python3 is 3.9); CI
    also covers the newest versions, up to 3.15.
19. **Four more mmCIF tools:** `mmcif_selentity` / `mmcif_delentity`, `mmcif_assembly`, `mmcif_info`.
20. **pdb-tools stays a test-only cross-check** (the `[test]` extra); it is not shipped.
21. **The test suite is not public** (2026-10-27, before the repository goes public for the pre-release;
    until 2026-12-02, see decision 31).
    `tests/` stays in the developers' working copy (git-ignored) and in the history up to commit 36e75f3;
    the `[test]` extra is gone. CI runs `tools/smoke_test.py` (every command, a few pipelines) and the
    tool-reference check on Python 3.9-3.15, Linux, macOS and Windows.
22. **`mmcif_delmeta`** (2026-10-27): a command of its own for "drop the metadata that edits make stale",
    instead of an option of `mmcif_keepcoord` (which stays the counterpart of `pdb_keepcoord`). It keeps
    `_atom_site`, `_atom_site_anisotrop`, `_struct_conn`, `_entry`, `_cell`, `_symmetry`, `_exptl`,
    `_refine`, `_reflns`, `_em_3d_reconstruction`, `_pdbx_audit_revision_history`, `_entity`,
    `_entity_poly`, `_entity_poly_seq`, `_struct_asym`, `_chem_comp` and `_atom_type`; `-all` keeps the
    atoms, anisotropic B-factors and links only. 53 tools.
    - **AlphaFold/ColabFold templates** (same day, after a user report): ColabFold requires `_chem_comp.id`/`type`,
      `_struct_asym.id`/`entity_id` and `_entity_poly_seq.mon_id`; AlphaFold's parser also reads the method,
      resolution and release date, and fails (KeyError) on a `_struct_asym` chain of a protein entity with no
      atoms in model 1. So the kept set includes these categories, and `_struct_asym`, `_entity`,
      `_entity_poly` and `_entity_poly_seq` rows of chains and entities without atoms are removed;
      `_entity.pdbx_number_of_molecules` and `_entity_poly.pdbx_strand_id` are recomputed (unless unknown).
      `_chem_comp` is not pruned: AlphaFold needs the type of every residue of the sequence, resolved or not.
      It is therefore the *last* step of a pipeline. Checked by re-implementing those requirements (AlphaFold's
      own code was not run) on the stress-test entries.
    - **Other predictors and MD programs** (same day; their code read as text, not run): Boltz, Chai-1 and
      Protenix need nothing more. OpenFold3 requires `_pdbx_poly_seq_scheme` (asym_id -> entity_id), so it is
      rebuilt as AlphaFold 3 rebuilds a missing one: one row per `_entity_poly_seq` row and chain, with the author
      number of the first-model residue at that label_seq_id (the label one without author columns), or `.`
      (and `?` author columns) without atoms. A file without sequences or label ids keeps its table as it is.
      On the 300 stress entries, unedited, the rebuilt table equals the PDB's for residues with atoms, except
      where the PDB's records author names or numbers that `_atom_site` does not have (7NRF, 108D, 7Y7A).
      BioEmu2 needs `_pdbx_entity_nonpoly` for ligands (pruned by entity). OpenMM >= 8.3 and MDTraj >= 1.11 read
      `_chem_comp_bond` for ligand bonds (192 of 200 RCSB entries have it, with `_chem_comp_atom`); both are kept,
      minus the components whose heavy-atom names in `_atom_site` are not all in their definition (after
      `mmcif_uniqname`; hydrogens are left out, as NMR entries name terminal ones outside the CCD). PDBFixer and
      BioEmu2 read `_pdbx_struct_mod_residue`: rows are found by label ids and get the current author ids, or
      are matched on the shared ids, and removed when their residue is gone.
31. **The test suite is public** (2026-12-02; replaces decision 21), so that readers and reviewers of the article
    can run the checks behind its claims. The real entries stay out of the repository (`tests/real/` is
    git-ignored; `tests/fetch_real.py` downloads them). The test files of phases 2-4 are named by topic:
    `test_tools_edits.py` (phase 2), `test_tools_categories.py` (phase 3) and `test_tools_metadata.py` (phase 4);
    the sections below keep the old names. CI runs the unit tests on the small files with every Python version on
    Linux and macOS (not yet on Windows), and the whole suite, with the real entries and pdb-tools 2.7.1, in one
    Linux job.

## 8. Phase 0 status (2026-10-23): done

**What exists:**
- `mmciftools/_cif.py`: the shared streaming layer, stdlib only.
  - **Events:** `DataBlock`, `Verbatim`, `Loop`, `Row`, `LoopEnd`.
  - **Functions:** `parse()`, `write()`/`Writer`, `quote()`, `get_scheme()`/`column()` (auth by default), and
    `open_input()` (handles gzip and CRLF).
  - **CLI:** `python -m mmciftools._cif` round-trips a file.
- `tests/test_cif.py`: 47 tests, all passing; the 2 gemmi tests are skipped when gemmi is missing.
- `tests/data/`: 11 hand-written fixtures, one edge case each.
- `tests/bench_cif.py`: the benchmark.

**How the writer behaves.**
- Unmodified rows are written from their raw text.
- In modified rows only the changed values are spliced in. The spaces after a value absorb any change in length,
  and tabs, comments and line breaks are kept.
- Editing one item of a key–value category (`_cell.length_a 53.6`) changes only that line.
- A loop that a tool empties is dropped. A loop that was already empty in the input is kept.

**Tested:**
- Every fixture is byte-exact in both modes (only `_atom_site` parsed, or every category parsed), with CRLF line
  endings, without a final newline, gzipped, and through the CLI's stdin/stdout.
- Tokenizer edge cases.
- A 5k-string fuzz of `quote()`.
- Edits: alignment, quoting, new rows, rows mapped from another loop, deleting rows that share a line, text fields.
- A stress test that edits *every* value of every row of every fixture, then parses the result back. When gemmi is
  installed, it also checks that gemmi reads the same values as we do from every fixture and from the edited
  output.

**One-off check on real files** (local, not part of the suite; 1,827 files including two 450 MB CCD dumps):
- All files round-trip byte-exact except one with an empty `_atom_site` loop.
- That case is now fixed and covered by `empty_atom_site.cif`.

**Benchmark** (synthetic 1M atoms, 100 MB, MacBook):

| Operation | Time |
|---|---|
| Copy round-trip | 1.4 s |
| Edit 1 column in every row | 5.6 s |
| Edit 3 columns in every row | 7.1 s |
| Peak memory (100k or 1M atoms) | ~0.01 MB, so streaming works |

- For comparison, pdb-tools' `pdb_b` takes 0.36 s on a 1M-atom PDB, because it only slices fixed columns.
- Editing is about 4 µs per row above copying, mostly the `re.split` in `_splice_bare`. If phase-1 tools feel slow
  on large assemblies, that is the first thing to optimise.

**Known unsupported layouts.** These raise a `CIFError` with a line number; they are legal CIF, but none was seen
in the real-file check:
- tags on the same line as `loop_` in a parsed category;
- a tag after values on the same line;
- more content after a closing `;` inside a key–value category.

**Not done:** the CI workflow (`.github/workflows/tests.yml`) has not run yet, because there is no GitHub remote.

## 9. Phase 1 status (2026-10-23): done

**The 21 core tools:**

| Group | Tools |
|---|---|
| Select / delete | `mmcif_selchain`, `mmcif_delchain`, `mmcif_selres`, `mmcif_delres`, `mmcif_selresname`, `mmcif_delresname`, `mmcif_selatom`, `mmcif_selelem`, `mmcif_selhetatm`, `mmcif_delhetatm`, `mmcif_selaltloc`, `mmcif_selmodel` |
| Edit | `mmcif_chain`, `mmcif_rplchain`, `mmcif_b`, `mmcif_occ`, `mmcif_reres`, `mmcif_shiftres` |
| Inspect | `mmcif_wc`, `mmcif_tofasta` |
| Fetch | `mmcif_fetch` |

All 21 are registered as console scripts in `pyproject.toml`. Each tool has pdb-tools' layout: the docstring is
its `--help` text, then `check_input`, `run` and `main`.

**Shared modules:**
- `mmciftools/_cli.py`: pdb-tools-style argument handling. It reads `[-option] [file]` or stdin, takes
  `--auth`/`--label` and `--help`, writes `ERROR!! ...` plus the usage with exit code 1, and exits quietly on a
  closed pipe.
- `mmciftools/_atoms.py`:
  - `Fields`, the identifier columns for the chosen scheme;
  - `filter_atoms()`, for the select/delete tools;
  - `rename()`, for chain and residue edits;
  - `Source`, which lets a tool read its input twice. stdin is copied to a temporary file, kept in memory up to
    32 MB.

**Phase-0 problems addressed:**
1. **Speed.**
   - Edits splice a value in using `str.split(None, i)`, and `quote()` has a shortcut for plain values. On the
     synthetic 1M-atom benchmark, a one-column edit went from 5.6 to 4.1 s, and three columns from 7.1 to 6.1 s.
     A copy stays at about 1.5 s, and peak memory stays at about 0.01 MB.
   - Rows holding quoted values without spaces (e.g. `"O5'"` in every nucleic acid) now take the fast path. That
     made `mmcif_delhetatm` on the 80S ribosome (4V6X, 237k atoms) go from 2.5 to 1.3 s.
2. **Related tables.** Select/delete tools remove `_atom_site_anisotrop` rows (matched by atom id) and
   `_struct_conn` links whose partner atom was removed. A link counts as dangling only if its partner existed in
   the input. Chain and residue edits update the same two tables.
3. **The API trap.** A row read from a file holds its values as a tuple, so `row.values[i] = x` raises an error
   instead of being silently lost.
4. **Real files in the tests.** See below.

Still open:
- the CI workflow, which is waiting for a push;
- adding or removing columns (phase 2);
- the three unsupported layouts;
- a quoted `'.'` being read the same as a null.

**Real-entry tests** (`tests/test_real.py`; the set is listed in `tests/real_set.txt` and fetched with
`tests/fetch_real.py`):
- **The set:** 1EJG, 4HHB, 1D3Z, 1PPB, 1EHZ, 1KX5, 2RH1, 6VXX, 1JJ2 and 4V6X. Together they cover a tiny
  high-resolution structure with alternate locations and anisotropic B, a tetramer with hemes, an NMR ensemble,
  insertion codes, tRNA, a protein–DNA complex, a membrane protein, a cryo-EM glycoprotein, and two ribosomes. One
  ribosome is mmCIF-only.
- **The layer:** a byte-exact round trip; gemmi reading identical values in every category; editing every value
  of every row.
- **Every tool on every entry:**
  - the output re-reads identically, and gemmi reads it the same way (entries under 30k atoms);
  - select X + delete X give back every atom;
  - edit tools keep the atom count;
  - no tool creates an anisotropic row or link that does not match an atom.
- **Bugs this found and fixed:**
  - In the first pass, the keep-test was only run on link partners, which broke `mmcif_delres -::N`, a tool that
    counts residues (dangling links on 4V6X and 6VXX).
  - `mmcif_reres` mismatched the anisotropic rows of residues modelled as two residue types (1EJG PRO/SER and
    LEU/ILE).
  - Quoted atom names were slow.

**Cross-check against pdb-tools** (`tests/test_vs_pdbtools.py`): each structure is converted to PDB format, the
same command line goes to `pdb_X` and `cif_X`, and the atoms (or the text, for wc/tofasta) are compared.

Over 14 structures (5 fixtures + 9 real entries; 4V6X does not fit the PDB format), 29 command lines each:

| Outcome | Count | Cases |
|---|---|---|
| Identical | 395 of 406 | Atoms, order, occupancies, B and coordinates; `wc` and `tofasta` text |
| Documented deviations | 8 | `selaltloc` on the fixture, 1EJG and 1PPB; `tofasta` on 1KX5 (DNA) |
| Not comparable | 3 | `reres` / `shiftres` on 1JJ2, where pdb-tools stops at residue 9999 |

The cross-check also showed that `mmcif_selmodel` should return a single-model file whole, as `pdb_selmodel`
does. That is fixed.

**Deliberate deviations from pdb-tools** (each is noted in the tool's `--help`):
- **Chain identifiers.** They are case-sensitive and may be longer than one character (`pdb_delchain` upper-cases
  them). mmCIF has no blank chain, so `mmcif_chain` needs an identifier.
- **`mmcif_selaltloc`.** It chooses one location per residue, keeps atoms without an altloc, and keeps the atom
  order.
  - `pdb_selaltloc` compares residue numbers as text and ignores insertion codes. On 1PPB it loses
    insertion-code residues; on 1EJG it drops backbone atoms with `-A`.
- **`mmcif_selhetatm`.** It keeps the metadata categories; `pdb_selhetatm` drops every non-HETATM record.
- **`mmcif_selelem`.** It matches elements ignoring case.
- **`mmcif_delres`.** It accepts a one-residue range (`-5:5`).
- **`mmcif_tofasta`.** It maps DNA (DA, DC, DG, DT) to bases, where `pdb_tofasta` gives X. It reads the first model
  only, never writes empty records, and adds `-seqres`.
- **`mmcif_wc`.** The `-a` / `-h` lists show atom names and HETATM residue names. (`pdb_wc -h` lists the first 3
  characters of atom names.)
- **`mmcif_fetch`.**
  - It exits 1 on a failed download, where `pdb_fetch` exits 0.
  - It accepts extended PDB ids and AlphaFold DB ids, and `-biounit` uses `<id>-assembly1.cif.gz`.
- **Residue numbers.** There are no limits (pdb-tools stops at 9999). `--label` renumbering warns that it breaks
  the link to `_entity_poly_seq`.
- **Help.** It is `--help` only, because `-h` is a real option (`mmcif_wc -h`, chain `h`).

**Known limitations:**
- These categories are not updated by any tool: `_struct_conf`, `_struct_sheet_range`, `_pdbx_poly_seq_scheme`,
  `_pdbx_struct_assembly_gen`, `_struct_site_gen`, `_pdbx_struct_conn_angle`, ...
- `mmcif_selaltloc` leaves `_struct_conn.pdbx_ptnr*_label_alt_id` as it was.
- Anisotropic rows placed *before* `_atom_site` are not pruned. No real file has been seen with that order.
- `mmcif_fetch` was checked live on one RCSB entry (byte-identical to the copy fetched earlier). The AlphaFold DB
  path is tested with a fake network only.
- With the real entries fetched and gemmi + pdb-tools installed, the full suite (93 tests) takes about 6.5 minutes.
  Most of that is the edit-every-value and gemmi checks on the two ribosomes and the pdb-tools cross-check.
  Without the real entries, it takes about 1 second.

## 10. Phase 2 status (2026-10-23): done

**The 21 remaining ports** (42 tools in total; `mmcif_chainbows` and `mmcif_swapids` moved to phase 3, decision 5):

| Group | Tools |
|---|---|
| Single file | `mmcif_delelem`, `mmcif_keepcoord`, `mmcif_head`, `mmcif_element`, `mmcif_rplresname`, `mmcif_fixinsert` (+ alias `mmcif_delinsertion`), `mmcif_reatom`, `mmcif_uniqname`, `mmcif_gap`, `mmcif_sort` |
| Models / several files | `mmcif_splitchain`, `mmcif_splitmodel`, `mmcif_mkensemble`, `mmcif_chkensemble`, `mmcif_merge`, `mmcif_intersect` |
| Format | `mmcif_tidy`, `mmcif_validate`, `mmcif_topdb`, `mmcif_frompdb` |

**Library additions:**
- **Adding columns.** `Loop.new()` / `Loop.with_columns()` and `Row.moved()`: rows can be put into a loop with
  more columns. When the columns are only appended, each row keeps its original text and the new values are added
  at the end of the line.
- **Several inputs and file output.** `_cli.parse_files()` (several input files) and `_cli.write_file()` (the
  split tools).
- **In `_atoms`:**
  - `guess_element()`: element rules for mmCIF names, which have no PDB column alignment;
  - `replace_values()`;
  - `reference_problems()`: anisotropic rows and links that match no atom;
  - `base_name()`, `atom_columns()`, `rename_block()`.

**Tested:**
- `tests/test_tools_phase2.py`: 26 unit and command-line tests.
- **Real entries** (`tests/test_real.py`):
  - every new single-file tool runs on every entry, with the phase-1 consistency checks;
  - `mmcif_element -all` gives back the deposited `type_symbol` for **all 403,053 atoms** of the 10 entries (hemes,
    ions, glycans, lipids, nucleic acids);
  - `mmcif_topdb` → `mmcif_frompdb` gives back every author identifier on the 9 entries that fit PDB. It also gives
    back every label identifier on the 5 entries without missing residues;
  - 1D3Z split into its 10 models and rebuilt with `mmcif_mkensemble` passes `mmcif_chkensemble`;
  - `mmcif_validate` finds no errors in any entry;
  - `mmcif_tidy` keeps every value and is stable (running it twice changes nothing).
- **Cross-check against pdb-tools** (40 command lines × 14 structures = 630 comparisons): 606 identical, 15
  documented deviations, 9 not comparable. The 9 are `pdb_sort` refusing multi-model files, and the 9999-residue
  limit on 1JJ2.

**Deliberate deviations** (each in the tool's `--help`):
- **`mmcif_element`**:
  - It fills only missing elements by default (`-all` re-assigns), because deposited elements are authoritative.
  - mmCIF names have no column alignment, so it uses its own rules (ion = residue name; SE in MSE; two-letter
    elements in ligands; else the first letter).
- **`mmcif_fixinsert`.** The shift restarts at each chain instance (`label_asym_id`, the TER equivalent) and in each
  model. It accepts multi-character chains and negative numbers.
- **`mmcif_reatom`.** Ids continue across models (mmCIF ids are unique); ANISOU ids follow.
- **`mmcif_uniqname`.** It also updates the atom names in `_atom_site_anisotrop` and `_struct_conn`.
- **`mmcif_gap`.** `52 → 52A` is not a gap, and alternate-location Cα atoms are not compared.
- **`mmcif_sort`.** Multi-model files are sorted model by model, nothing is removed, and anisotropic rows follow
  their atoms.
- **Split tools.** Each output is a complete mmCIF file (metadata kept, block renamed). `mmcif_splitmodel` writes a
  single-model file too.
- **`mmcif_mkensemble` / `mmcif_merge`.**
  - The `_atom_site` loop has the union of the columns, and atom ids are renumbered to stay unique.
  - `mmcif_merge` merges into one data block and warns on chain clashes; `pdb_merge` concatenates.
- **`mmcif_chkensemble`.** The atom id is not part of an atom's identity, otherwise every ensemble would differ.
- **`mmcif_intersect`.** It keeps every model, and the first file's metadata.
- **`mmcif_head` / `mmcif_keepcoord`.** They keep a complete mmCIF file.
- **`mmcif_topdb`.** It writes the PDB format as specified: right-justified names and elements, MODEL columns
  11–14, charges as `1-`. It refuses structures that do not fit PDB, with no partial output.
- **`mmcif_frompdb`.** It assigns real label identifiers, plus `_entry`, `_cell` and `_symmetry` from CRYST1.
- **`mmcif_tidy` / `mmcif_validate`.** Both are mmCIF-specific: `pdb_tidy` and `pdb_validate` fix and check PDB
  columns, which mmCIF does not have.

**Known limitations:**
- **`mmcif_frompdb`:**
  - `label_seq_id` counts only the residues present in the file, because SEQRES is not used. It differs from the
    PDB entry after missing residues (1JJ2, 1KX5, 6VXX).
  - PDB entries order ligand instances and group glycans (branched entities) by their own conventions (2RH1,
    6VXX).
- **`mmcif_merge`.** It does not reconcile `_entity` / `_struct_asym`, and it drops the anisotropic and link rows of
  the files after the first.
- **`mmcif_topdb`.** It writes no TER, CONECT or header records.
- **`mmcif_validate`.** It does not check the file against the PDBx/mmCIF dictionary.
- **`mmcif_sort`.** It holds the atom rows in memory, as raw text.
- **Run time.** With the real entries fetched and gemmi + pdb-tools installed, the full suite (130 tests) takes
  about 7.5 minutes. Without the real entries, it takes a few seconds.

## 11. Phase 3 status (2026-10-24): done

**The 6 new tools** (48 in total):

| Group | Tools |
|---|---|
| Identifiers | `mmcif_label2auth` (`-chain`, `-res`), `mmcif_auth2label` |
| Categories / blocks | `mmcif_cat`, `mmcif_delcat`, `mmcif_keepcat`, `mmcif_blocks` |

- **`mmcif_label2auth`.** Copies `label_asym_id` → `auth_asym_id` and, for polymer residues, `label_seq_id` →
  `auth_seq_id` (insertion codes removed); ligands and waters keep their numbers. Links and anisotropic rows
  follow. It refuses when two residues would end up with the same chain and number.
- **`mmcif_auth2label`.** Copies author chains onto the label chains of polymers only. It refuses when an author
  chain holds two polymers, or when the new name is already the label chain of a ligand or water.
- **`mmcif_cat -_atom_site[.col,col]`.** One category as TSV: a header line, then one line per row; nulls as in the
  file; tabs, newlines and backslashes escaped. With several blocks, the header is repeated only when the
  columns change.
- **`mmcif_delcat` / `mmcif_keepcat`.** Comma-separated names, case-insensitive; a trailing `*` matches a prefix
  (`'-_pdbx_validate*'`). `mmcif_keepcat -_atom_site,_struct_conn` gives the same output as `mmcif_keepcoord`.
- **`mmcif_blocks`.** Lists the block names, or writes the named blocks; it stops reading once they are written
  (quick for one component of the whole CCD).

**Fixes:**
- **`mmcif_frompdb` and TER records** (found while planning). In a PDB file with blank chains whose numbering
  restarts after each TER (typical MD output), two molecules got the same label ids. Now each TER record ends a
  molecule, a blank chain gets its label chain as author chain (or the next free name), and later models without
  TER records are matched by chain and residue number.
- **`mmcif_topdb`** writes a TER record after the last residue of each polymer, with a serial number.
- **Quoted `'.'` and `'?'`.** The reader returns them as `_cif.Text`, a str that is not equal to the null, so
  `value in ('.', '?')` tests only match real nulls, and `quote()` writes them back in quotes (`mmcif_tidy`, rows
  formatted afresh).
- **`mmcif_selaltloc`** removes links (`_struct_conn`) to a removed conformer, and sets `pdbx_ptnr*_label_alt_id`
  to `.` on links to the kept one. None of the 10 real entries has such links, so this is tested on a fixture.
- **`parse()`** accepts category prefixes (`'_pdbx_*'`).

**Tested:**
- `tests/test_tools_phase3.py`: 31 unit and command-line tests; they also pass on Python 3.9.
- Real entries:
  - the new tools run on every entry with the phase-1 consistency checks;
  - `mmcif_label2auth` gives author ids equal to the label ids;
  - when `mmcif_auth2label` succeeds, it never merges two label chains;
  - `mmcif_cat` prints one line per atom, `mmcif_blocks` lists the entry, and `mmcif_keepcat` matches `mmcif_keepcoord`;
  - the PDB round trip still gives back the label ids, now through TER records.
- What the identifier tools do on the unedited entries:

  | Entry | `mmcif_auth2label` | `mmcif_label2auth -res` |
  |---|---|---|
  | 1D3Z, 1EHZ, 1EJG, 4HHB | no change | no change |
  | 1JJ2, 1KX5, 4V6X | changes the label chains | renumbers |
  | 1PPB | changes the label chains | refuses: `H 16` would become `H 1`, the number of the inhibitor 0G6 |
  | 2RH1 | no change | refuses: `A 267` would become `A 402`, the number of a sulfate |
  | 6VXX | no change | renumbers |

  Without `-res`, `mmcif_label2auth` (chains and numbers) works on all 10, because ligands then move to chains of
  their own.
- **Full suite:** 163 tests pass, in about 8.5 minutes, with the real entries, gemmi and pdb-tools installed. The
  pdb-tools cross-check is unchanged by the new TER records.

**Known limitations:**
- `mmcif_label2auth` and `mmcif_auth2label` leave the other categories that name chains or residues
  (`_struct_asym`, `_pdbx_poly_seq_scheme`, `_struct_conf`, ...) as they were; `mmcif_prune` is postponed.
- `mmcif_delcat` / `mmcif_keepcat` check nothing: removing `_atom_site` leaves `_atom_site_anisotrop` without atoms.
- `mmcif_cat` prints a quoted `'.'` and a null `.` the same way.

## 12. Phase 4 status (2026-10-24): test release 0.1.0

**Renamed to mmcif-tools** (§7, decisions 13-14): package `mmciftools`, 52 commands `mmcif_*`,
`MMCIFTOOLS_SCHEME`, NOTICE and help texts as an independent project inspired by pdb-tools. Files were moved
with `git mv`, so their history follows.

**gemmi out of the package** (§7, decision 12):
- gemmi is not imported or mentioned anywhere in the package, its help texts, the tests, the CI workflow or the
  `[test]` extra.
- The gemmi checks in the tests were replaced by standard-library ones:
  - every tool's output re-reads to the same text and has no syntax error for `mmcif_validate`;
  - a new test checks that the package imports only the Python standard library.
- `tools/check_with_gemmi.py` runs the gemmi program, which the user installs separately. It runs
  `gemmi validate` on each file, with options `--gemmi PATH`, `--dict`, `--parents` and `-` for stdin. It is not
  installed and not in the source distribution.

**Four new tools** (§7, decision 19):
- **`mmcif_selentity` / `mmcif_delentity`.** Select by entity number or type (polymer, non-polymer, branched,
  macrolide, water), with a fallback for files without `_entity`. On 1EHZ, `mmcif_delentity -non-polymer,water`
  keeps the whole tRNA (1652 atoms); `mmcif_delhetatm` cuts 323 atoms of modified nucleotides out of it.
- **`mmcif_assembly`.** Applies `_pdbx_struct_oper_list` to the chains of `_pdbx_struct_assembly_gen`,
  including products such as `(1-60)(61-88)` (applied right to left, as the dictionary defines). The naming
  follows the RCSB's assembly files: the identity copy keeps its names, the others become `A-2`, or `A-1x61` for
  a product.
  - Checked against the RCSB's own assembly files: 1STP (4 copies, 4004 atoms) and 2BUK (60 copies, 95,280
    atoms) have the same atoms, names and coordinates (largest difference 0.000 Å). Only the order differs: the
    RCSB lists ions copy by copy.
  - For 1M4X, `(1-60)(61-88)` gives 1680 operations. With our order, the 60 icosahedral copies made with each
    of the 28 other operations lie on one sphere (radius spread 3e-6 Å); the reverse order spreads them over
    229 Å.
  - gemmi 0.7.5 expands this expression to only 60 operations, so it could not serve as the reference.
- **`mmcif_info`.** Title, keywords, method, resolution, R-factors, dates, organisms, model quality (ModelCIF),
  entities and assemblies, as `Item:<tab>value` lines.

**Real-entry set: 12 entries.** 1STP (symmetry operations) and AF-P69905-F1 (an AlphaFold DB model, ModelCIF)
were added. `tests/fetch_real.py` fetches AlphaFold DB models through the AlphaFold DB API.

**Docs:**
- `docs/tools.md` is generated from the help texts by `tools/make_docs.py`. `tests/test_docs.py` and a CI step
  check that it is up to date and that the README lists every tool.
- README rewritten for users; CHANGELOG.md and CITATION.cff added (pdb-tools cited as a reference).

**Packaging:**
- **Metadata.** Version 0.1.0 (single source: `mmciftools.__version__`), SPDX licence `Apache-2.0` with
  LICENSE and NOTICE as licence files, authors, URLs, classifiers for Python 3.9 to 3.15. MANIFEST.in puts the
  fixtures, the docs, the changelog and the citation in the sdist.
- **Wheel.** Holds only `mmciftools`. Installed in clean virtual environments for Python 3.13 and macOS's 3.9
  (no network), all 52 commands answer `--help`, and a pipeline (`mmcif_assembly | mmcif_delentity -water |
  mmcif_wc`) works.
- **sdist.** Its own tests pass from the unpacked sdist: 177 tests, 18 skipped (no real entries, no `tools/`).
- **CI.** Python 3.9 (ubuntu-24.04), 3.10 to 3.15 (ubuntu-latest), and 3.15 on macOS and Windows. The package
  is installed with the test extras and tested again.

**Tests:** 177 tests pass in about 8 minutes, with the 12 real entries and the pdb-tools cross-check.

**Dictionary check with gemmi** (gemmi 0.7.5 program; a one-off run outside the repo, through
`tools/check_with_gemmi.py`):
- **What was checked:** every tool invocation of `tests/test_real.py`, plus `mmcif_assembly`,
  `mmcif_label2auth -res`, `mmcif_auth2label`, `mmcif_tidy`, `mmcif_keepcat`, `mmcif_merge` and the
  `mmcif_topdb | mmcif_frompdb` round trip, on the 12 entries: 42 outputs per entry.
- **Dictionaries:** the PDBx/mmCIF dictionary (v5.417) for PDB entries, and the ModelCIF dictionary
  (`mmcif_ma.dic`) for the AlphaFold model.
- **Result:** no output has a dictionary error that its input does not have (item types, allowed values,
  mandatory items, unique keys). The 11 PDB entries and all their outputs pass. The AlphaFold DB file has one
  violation of its own (`_pdbx_audit_revision_details.type` `Release`), which its outputs keep.
- **Refusals,** as expected: `mmcif_label2auth -res` on 1PPB and 2RH1 (a ligand already has one of the new
  numbers), and `mmcif_assembly` on the AlphaFold model (no assemblies).
- **Parent check (`--parents`):** compared with each input, it lists the categories that newly refer to
  something missing. These are the categories no tool keeps in step, and so the input list for `mmcif_prune`
  (phase 6):
  - **after removing atoms:** `_pdbx_validate_*`, `_struct_conf`, `_struct_sheet_range`,
    `_pdbx_struct_sheet_hbond`, `_struct_mon_prot_cis`, `_struct_site_gen`, `_pdbx_nonpoly_scheme`,
    `_pdbx_branch_scheme`, `_pdbx_nonpoly_atom_coordination*`, `_pdbx_modification_feature`,
    `_pdbx_struct_mod_residue`, `_pdbx_unobs_or_zero_occ_*`, `_pdbx_entity_instance_feature`,
    `_ndb_struct_na_base_pair(_step)`, and `_ma_qa_metric_local` (ModelCIF);
  - **after renaming:** the same categories, and `_atom_site` itself, whose ids no longer match
    `_pdbx_poly_seq_scheme` and `_struct_asym`;
  - **after `mmcif_keepcoord` / `mmcif_keepcat`:** `_atom_site` refers to the categories that were removed,
    as intended.

## 13. Stress test on 200 systems (2026-10-25)

The test lives outside the repository, in `../mmcif-tools-stress/`: the selection script, the runner, the downloaded
files (343 MB) and the reports (`reports/summary.md`, `systems.csv`, `all_runs.csv`, `tools.csv`, one CSV per
system).

**The systems.**
- **Selection:** 190 PDB entries drawn with a fixed seed from 44 RCSB Search API queries, plus 5 AlphaFold DB
  models and the PDBe "updated" files of 5 entries.
- **Methods:** X-ray (tiny, ultra-high resolution, typical, low resolution, large), cryo-EM (single particle,
  helical, subtomogram, 0.6-2.5M atoms), solution and solid-state NMR (up to 50+ models), neutron, electron
  crystallography, fiber, powder, solution scattering, EPR/theoretical models, multi-method entries.
- **Contents:** DNA, RNA, protein-DNA and protein-RNA complexes, DNA/RNA hybrids, PNA, D-amino acids, glycans,
  oligosaccharides only, peptides, membrane proteins, antibodies, FeS clusters, heme, selenomethionine, many
  ligands, UNK/UNL, BIRD molecules, more than 100 chains, icosahedral assemblies, chains of more than 3000
  residues, entries from before 1985 and from 2026, an integrative (IHM) model.
- **Size:** from 34 to 2,499,256 atoms.

**The runs.**
- **What ran:** every tool on every system, about 60 command lines each, through the installed wheel's
  commands.
- **Checks on each output:**
  - the exit status;
  - it re-reads to the same text;
  - no new unmatched anisotropic or link rows;
  - atom counts (tools that keep every atom, select/delete pairs, head, intersect, merge, assembly size, split +
    rebuild, PDB round trip);
  - no new gemmi dictionary error (PDBx, or ModelCIF for AlphaFold models; outputs up to 40 MB).
- `mmcif_fetch` downloaded every PDB entry and AlphaFold model.

**Found and fixed** (before the final run):
- **`mmcif_splitchain`:**
  - Chains whose ids differ only in case (`A`/`a`, `sA`/`sa`; 17 systems) overwrote each other's files on
    macOS's case-insensitive file system. File names are now unique ignoring case (`x_a~2.cif`), with a note.
  - It read the input once per chain (hours for 7Y7A's 1792 chains). It now writes up to 100 files per
    reading, with byte-identical output: checked on all fixtures and real entries, both schemes.
- **Missing columns (9A1M, an integrative model without auth_seq_id / pdbx_PDB_ins_code):**
  - `mmcif_fixinsert` / `mmcif_delinsertion` stopped with an error; such a file is now written unchanged.
  - `mmcif_label2auth` adds the missing author columns.
- **`mmcif_tofasta -seqres`:**
  - It needed `_pdbx_poly_seq_scheme`; it now falls back to `_entity_poly_seq`, with the same output on the
    12 real entries.
  - It wrote both residue types of a microheterogeneity (1EJG came out 48 residues instead of 46).
  - For a file with no polymer (3IRI, sugars only), it now says so.

**Final run** (fixed build):
- **Outcomes:** 12,424 runs: 12,152 ok, 70 refused, 202 skipped (one model: no `mmcif_mkensemble`; no PDB file:
  no `mmcif_frompdb`), 0 errors.
- **Checks:** all passed: atom counts 9,730, re-read 9,556, references 9,556, dictionary 8,812.
- **Refusals:** all documented ones:
  - `mmcif_topdb`: structures that do not fit the PDB format (26);
  - `mmcif_auth2label`: the new label chain is already a ligand's or water's (25);
  - `mmcif_label2auth -res`: two residues would get the same number (10);
  - `mmcif_assembly`: no assemblies (6);
  - `mmcif_tofasta -seqres`: no polymer (3).
- **Speed:** most tools take 7-11 µs per atom on large files, including Python start-up and gzip; `mmcif_tidy`
  takes 23. 7Y7A (2.5M atoms) takes 15-25 s per tool, and its 1792-chain split 83 s.
- **Memory:** the highest peaks are `mmcif_assembly` (2.0 GB on 7Y7A: it holds the asymmetric unit),
  `mmcif_validate` (1.4 GB) and `mmcif_frompdb` (0.7 GB). The other tools stream, at 15-300 MB.

**For later:**
- `mmcif_auth2label` refuses on 12% of entries. In PDB entries, author chain names often coincide with the
  label chains of ligands (e.g. `H` for an antibody heavy chain), so an option to rename those ligand label
  chains too may be worth adding.
- The memory of `mmcif_assembly` and `mmcif_validate` on the largest files could be reduced.

## 14. Second stress test: 100 systems aimed at the weak spots (2026-10-27)

Round 1 found most of its problems in chain identifiers, in files from outside the standard PDB pipeline, in
microheterogeneity, and in very large files. Round 2 aimed at those. It lives in
`../mmcif-tools-stress/round2/`: the selection and download scripts, `make_variants.py`, the data (148 MB) and
the reports.

**The systems:**
- **A, other sources (30):**
  - 10 integrative (PDB-IHM) entries;
  - 8 ModelArchive ModelCIF models (`ma-bak-cepc-*`; other ModelArchive projects could not be found by id);
  - 7 PDBe "updated" files, compared with the RCSB copy of the same entry;
  - 3 chemical components, 1 BIRD file, and 10 chemical components in one file (no `_atom_site`).
- **B, PDB entries for one weak spot each (40),** found from RCSB metadata:
  - 12 with chain ids differing only in case (they are common: 217 of 500 entries with 12-400 chains);
  - 3 with 500 or more chains (up to 716k atoms);
  - 5 with 100 or more models;
  - 5 with microheterogeneity;
  - 5 with residue numbers down to -397;
  - 5 antibodies with 15 or more insertion codes;
  - 5 with assemblies from several operation lists (up to 60) or a product, `(1-60)(61-88)` in 1M4X.
  - Residue numbers of 10,000 or more were not found in 600 entries; the modified copies cover them.
- **C, modified copies (30)** of 2KJK, 1X6Z, 4NHC, 3DIO, 9CVO and 9V1K (round-1 entries: NMR, altlocs,
  insertion codes, RNA, ligands, case-only chain ids):
  - **layout only** (Windows line endings, tabs, every value quoted, one value per line, comments in the loop,
    shuffled columns, upper-case tags, uncompressed without a final newline, rewritten by `mmcif_tidy`): every
    command must give the same atoms and values as on the original;
  - **two data blocks:** each half must equal the original;
  - **rewritten by the gemmi program:** the same atom counts;
  - **changed values or columns** (residue numbers +20000 / -1000, no author columns, no label columns, no
    model number, no element, no occupancy and B-factor, no `group_PDB`): the usual checks.

**The new checks.**
- *compare*: each command runs on the original file too, and the results are compared exactly (layout
  copies), doubled (two blocks), by counts (gemmi), or on the shared columns (PDBe vs RCSB).
- gemmi dictionary messages are compared without block names and quoted values.

**Found and fixed:**
- **4PTJ** (an ensemble whose models hold different residues, each with anisotropic rows): after `mmcif_reres`
  and `mmcif_fixinsert`, 1842 anisotropic rows of later models had model 1's residue numbers. Anisotropic rows
  now follow their atom, by atom id.
- **Upper-case tags:** `Row.moved()` matched column names exactly, so `mmcif_merge` left 15,690 duplicate ids
  (`_ATOM_SITE.ID`). Now case-insensitive.
- **Missing scheme columns:**
  - edits silently fell back to the other scheme (`--label` on a file without label columns renumbered the
    author ids, and the references then disagreed);
  - by default, an integrative model without author columns had its `label_seq_id` renumbered.
  - Edits now stop with a message that names the missing column and the way out (`mmcif_label2auth`).
- **gemmi-written links without residue names:** `mmcif_fixinsert` did not renumber them; its fallback key never
  matched.
- **`mmcif_head`** counted each data block separately, against its help.
- **Smaller ones:**
  - `mmcif_selaltloc` without an altloc column writes the file unchanged;
  - `mmcif_b` / `mmcif_occ` add their column;
  - missing-column errors name the mmCIF column;
  - the first-data-block behaviour of `mmcif_merge`, `mmcif_mkensemble` and `mmcif_topdb` is documented.

**Final round 2** (fixed build):
- **Outcomes:** 6,181 runs: 5,916 ok, 108 refused, 157 skipped, 0 errors.
- **Checks:** all passed: atom counts 4,733, re-read 4,701, references 4,701, dictionary 4,368, compare 1,427.
- **Refusals:** clear messages, e.g. `mmcif_topdb` on 5-character residue names (`A1A0K`, the new CCD
  identifiers), on multi-character chains and on more than 99,999 atoms; missing columns on the modified
  copies; files without atoms.
- **Unit tests:** 189 pass.

**Round 1 again, on the round-2 build** (a regression check):
- **Outcomes:** 12,424 runs, 0 errors, 0 failed checks.
- **The only change from round 1:** 3 more refusals, as intended. On the integrative entry 9A1M, which has no
  `auth_seq_id`, `mmcif_reres` and `mmcif_shiftres` (both forms) now refuse instead of renumbering
  `label_seq_id`.

## 15. Phase 7 (2026-11-07): metadata in step with the edits

**The problem.** Users read the metadata after an edit and think nothing changed: after `mmcif_reres` the
secondary structure, the sites and the sequence schemes still give the old numbers. Today only
`_atom_site_anisotrop` and `_struct_conn` follow the edits (`_atoms.filter_atoms` and `_atoms.rename`), and
`mmcif_delmeta` brings a few tables it keeps back in step. The real entries carry 7 to 26 other tables that name
a chain, a residue or an atom (4V6X: 62,000 such rows for 238,000 atoms).

**Decisions (2026-11-07):**

23. **On by default**, with no option: stale metadata is never wanted, and `_struct_conn` already follows the
    edits by default.
24. **Removed residues leave the sequence tables.** When a tool removes residues (`mmcif_selchain`,
    `mmcif_delres`, ...), their rows go from `_pdbx_poly_seq_scheme`, and a position of `_entity_poly_seq` goes
    when no chain of the molecule keeps it. Residues the input already had no atoms for (unobserved) stay.
25. **What the browser page finishes with** (`mmcif_delmeta` ticked or not) is decided later. *Decided
    2026-11-10:* unticked, after trying the page with 0.2.0 (from PyPI) on three entries of the stress test,
    with and without `mmcif_delmeta`: `mmcif_selchain -2` on 5DGF (404,000 atoms), `mmcif_delchain -0` on 8TO0
    (674,000) and `mmcif_selchain -A1` on 7Y7A (2.5 million, the largest). The six outputs are byte-identical to
    the command line's, in 1.1 to 1.2 times its time (7Y7A: 31.8 s against 28.9 s); `mmcif_delmeta` adds 6.4 s
    on 8TO0. A link to a pipeline that ends with `mmcif_delmeta` still ticks it.

**How:**

- **A list of references** (`mmciftools/_refs.py`): for each table, the groups of columns that together name a
  chain, a residue or an atom, by role (label or author chain, number, name, atom; insertion code; alt id), and
  what a group is: a point, one end of a range, or a list of chains.
- **Matching.** A group names something through the columns it has. It is compared with the atoms on the roles
  both have (validation tables have author ids only, `_ma_qa_metric_local` label ids only); alt ids are not
  compared, and `.` / `?` are the same.
- **Renames** (`_atoms.rename`): the tool's chain and number mapping is applied to every listed table, as it is
  to `_struct_conn` today.
- **Removals** (`_atoms.filter_atoms`): a first look finds the residues and atoms the tool removes (present in
  the input, absent from the output). Rows naming one are removed; a range whose end was removed is trimmed to
  the residues left, or removed when none is left; lists of chains are pruned. Only what the tool removed
  counts: a reference to an unobserved residue stays as it is.
- **Totals** (`_entity.pdbx_number_of_molecules`, `_entity_poly.pdbx_strand_id`, rows of molecules and chains
  with no atoms left) follow, as `mmcif_delmeta` does them now.
- **Cost:** a per-residue map and the referenced atoms, not every atom. A first read of the atoms takes 0.5 s on
  4V6X (`mmcif_selchain`: 1.5 s in all).

**Out of scope for 0.2.0:** tools that make new chains (`mmcif_assembly`, `mmcif_merge`,
`mmcif_mkensemble`) and `--label` renumbering keep what they do now.

**Done (2026-11-07, on `dev`):**

- **`mmciftools/_refs.py`:** the list of 50 tables and their groups; the checker (`problems()`, also used by
  `mmcif_validate`, as warnings); `Removal` / `View`, the removals; and the helpers for renames and names.
  `_atoms.filter_atoms` and `_atoms.rename` use it, and so do `mmcif_splitchain` (one view per chain, the chains
  as owners of one first look), `mmcif_selaltloc`, `mmcif_label2auth`, `mmcif_fixinsert`, `mmcif_rplresname` and
  `mmcif_uniqname`.
- **Residues without atoms:** `mmcif_reres` gives them `?` (their old number may now be another residue's);
  `mmcif_shiftres` shifts them; `mmcif_label2auth` gives them their label ids. `mmcif_fixinsert` leaves them.
- **Checks on the 12 real entries** (every tool call of `tests/test_real.py`): before, every tool that edits
  chains, residues or atoms except `mmcif_sort` and `mmcif_selmodel` left rows out of step, from 1 to 4,600 per
  tool and entry; now none. The checker finds nothing in the unedited entries. The only rows it still flags
  are after `mmcif_label2auth`, and they are right: a chain is renamed to a name another chain had, so the
  before/after comparison mistakes a row for the old residue.
- **Bugs found on the way:** `_struct_ref_seq` names its chain once for both ends, so a chain was renamed twice;
  `_struct_ref_seq_dif` has only the label residue name, so a residue modelled as two types took the wrong
  number; `mmcif_label2auth` compared insertion codes `.` and `?` as different.
- **Tests:** `tests/test_refs.py` (13: the checker over every tool on the entries under 1 MB, renames, removals,
  trimming, sheets, sequences, validate); three older tests encoded the 0.1 behaviour and were updated. 218 pass.
- **Cost** (time, peak memory; 0.1.2 against now): 4HHB 0.06 to 0.13-0.15 s for the tools that remove atoms;
  6VXX 0.15 to 0.26-0.29 s; 1JJ2 0.75 to 1.3-1.5 s (+15 MB); 4V6X 1.6 to 2.3-3.2 s (up to +50 MB, 95 MB in all).
  Renames take 10-25% longer. The first look reads the tables (0.4 s on 4V6X) and the atoms (0.5 s) once more;
  0.1 read only `_struct_conn` there. Not measured on the 2.5-million-atom entries of the stress test, whose
  files are outside this folder.
- **Left as they were:** `mmcif_assembly`, `mmcif_merge`, `mmcif_mkensemble` (new chains) and `--label`
  renumbering. Positions of `_entity_poly_seq` are judged by number, so of a position modelled as two residue types
  (1EJG PRO/SER 22) both rows stay while one type has atoms.
- **Dictionary check (2026-11-07):** the PDBx/mmCIF dictionary 5.418 (`mmcif_pdbx_v50.dic`, downloaded into the
  scratch folder, not the repository) and `gemmi validate -d ... -p` on the input and the 36 outputs of each of
  the 12 entries; an output passes when it has no message its input does not have. It found what the checker
  could not see, now fixed:
  - `mmcif_selmodel` / `mmcif_splitmodel` left validation rows of the removed models (`PDB_model_num`): the
    model is now part of what a row names, and `mmcif_validate` reports a row of a model with no atoms.
  - `mmcif_selaltloc` left validation rows naming removed conformers: every table with alt ids now follows it as
    `_struct_conn` did (`_refs.AltIds`).
  - A molecule with no atoms left kept its `_struct_ref_seq` when the alignment's ends had no atoms, and
    `_struct_ref_seq_dif` rows outlived their alignment: new cascades (`_struct_ref` → `_struct_ref_seq` →
    `_struct_ref_seq_dif`), and a row naming a polymer residue of an author chain goes when the chain has no
    polymer left. Cascades now also apply while deciding the parents (parents come first in a file).
  - `_pdbx_nonpoly_atom_coordination_sphere_order` outlived its sphere: cascade added.
  - `_pdbx_entity_instance_feature` names a kind of residue without a chain (6VXX: NAG): it goes when no residue
    of that name is left.
  - `mmcif_rplresname` left `_chem_comp` with the old name, so the atoms' residue had no definition: it renames the
    definitions too, or removes the old one when the new name is already defined.
  - `mmcif_delmeta` deleted tables the kept ones point to: it keeps `_struct_conn_type`, `_pdbx_nonpoly_scheme`
    and the EM chain from `_em_image_processing` to `_em_experiment`.

  Left: when no polymer is left (`mmcif_selhetatm`, `mmcif_delentity -polymer`, ...), `_atom_site.label_seq_id` is
  all `.` and gemmi reports the absent `_entity_poly_seq` (no value points to it); and `mmcif_keepcoord` keeps only
  the coordinates, as `pdb_keepcoord` does. Tests: 8 more in `tests/test_refs.py` (21), each failing on the code
  before the fix.
- **Stress test again (2026-11-07):** both rounds of the October stress test (200 entries, then 100 entries and
  variants; folder `../mmcif-tools-stress`, outside the repository) on the code of f3e7b62 plus the fixes above,
  with two more checks per output: gemmi's parent check against the input's (`check_with_gemmi.py --dict ...
  --parents`), and `_refs.problems()` against the input's. No runner failure, no tool error. Each flagged entry
  was rerun on the fixed code until only expected messages were left. Found and fixed:
  - Tables nobody followed, found through the dictionary's item-linked groups: `_pdbx_distant_solvent_atoms`,
    `_pdbx_sifts_xref_db`, `_pdbx_sifts_unp_segments`, `_pdbx_sifts_xref_db_segments` (PDBe's updated files),
    `_refine_ls_restr_ncs`, `_struct_ncs_dom_lim`, `_pdbx_coordinate_model`, and of ModelCIF
    `_ma_template_details` (with its children by `template_id`) and `_ma_target_ref_db_details`: 50 tables now.
  - Model numbers are also read from `pdbx_PDB_model_num` (`_struct_mon_prot_cis`) and `model_number`
    (`_ndb_struct_na_base_pair*`).
  - 1R6Z `mmcif_selchain -P`: positions 501-502 of `_entity_poly_seq` went (no kept chain had atoms there) while
    chain P's unobserved rows of `_pdbx_poly_seq_scheme` stayed. A kept chain without atoms at a position now
    keeps it.
  - 2RH1 `mmcif_delres`: rows of `_pdbx_unobs_or_zero_occ_atoms` (atoms never in `_atom_site`) outlived their
    residue; they now follow it (`Table.absent`: rows flagged unobserved are looked up by residue only, which also
    saves the per-atom work: 8TO0 has 660,000 of them). The checker sees it too.
  - 9A0K (integrative models): `_struct_ref_seq` and `_struct_ref_seq_dif` without chain columns name positions
    of the molecule: they now follow `_entity_poly_seq` (CHAINLESS), through `_struct_ref.entity_id`.
  - 9A0K `mmcif_splitchain` (found by the final run): `_entity_poly.pdbx_strand_id` lists `V` but not `v`, the
    other copy of the molecule, so chain v's file lost its `_entity_poly` row while keeping `_entity_poly_seq`.
    A list of a kept molecule that would be emptied now lists the molecule's kept author chains.
  - 8PJO `mmcif_label2auth`: an unobserved residue whose author number was also a water's of the same author
    chain got the water's chain in `_pdbx_poly_seq_scheme`; an author match now counts only within the row's
    label chain.
  - 3DIO `mmcif_uniqname`: conformers of one atom get different names (as in `pdb_uniqname`); a row naming
    conformer A got B's. The new names are now looked up by alt id too.
  - 2C4S `mmcif_element -all`: new elements (from the name rules) were not in `_atom_type`: rows are added.
  - A child row is kept when another parent row with its key is kept (CHILDREN keys need not be unique).
  - `mmcif_validate` was quadratic on water-rich files (the waters of a chain share their label ids): 7OW7 20 s
    to 3 s.

  Expected, left: outputs with no polymer (gemmi reports the absent `_entity_poly_seq`); `mmcif_keepcoord`,
  `mmcif_keepcat`, `mmcif_frompdb`, `mmcif_mkensemble` (atoms only); `mmcif_merge`, `mmcif_assembly`,
  `mmcif_reres --label` (out of scope); residue-level rows (`_struct_mon_prot_cis`, `_pdbx_modification_feature`,
  `_pdbx_validate_torsion`) whose residue keeps only conformers A/B after `mmcif_selatom`, which gemmi's keys
  (with the alt id) do not match; variants whose input is out of step already (author numbers shifted in
  `_atom_site` only) or lacks the label or author columns; and files with two data blocks, where only the first
  block's tables follow (`mmcif_head` leaves the second block without atoms).

  Final run (both rounds again on the final code, 61 and 38 minutes with 5 workers): the unit suite passed (238
  tests); against the first run, 282 and 234 checks went from failing to passing and none the other way; what is
  left is the list above, plus the 9A0K strand list, fixed afterwards (the affected systems were rerun).

  Time (final run against October): the tools that remove atoms 1.48x in all in round 1 (median 1.44x per run)
  and 1.60x in round 2 (median 1.56x); the others 0.87x and 0.97x, so the machine was less loaded than in October
  (the first run, under more load, gave 1.69x and 1.00x). `mmcif_validate` 1.8-2.0x (more tables to check).
  7Y7A (2.5 million atoms) 1,006 s against 903 s for all its commands. 8TO0 430 s against 253 s, because of its
  660,000 rows of unobserved atoms (510 s before they were looked up by residue). Peak memory: 7Y7A 2.1 GB
  against 1.8 GB, both from `mmcif_assembly`, which varies by about 150 MB between runs (7EZX: 1.15, 0.91,
  1.05 GB); `mmcif_splitchain` on 7Y7A now peaks at 1.1 GB (October: 53 MB), the record of its 1,792 chains'
  rows.

## 16. Wrongly removed rows and chained tools (2026-11-09)

The checks of §15 see rows left out of step: `_refs.problems()` and gemmi's parent check flag a row naming
something with no atoms. They cannot see a row removed that should have stayed, and every tool was checked
alone. Before the 0.2.0 release, two more checks:

- **No row removed without a reason** (`tests/kept_rows.py`). Every row of the input's tables (first data block,
  all but `_atom_site`) gets a tag column; the tool runs on the tagged file (the tags do not change its output);
  a tag missing from the output is a removed row. The reasons a row should go are worked out from the atoms of
  the input and the output only, not from the engine: what it names had atoms and has none (by label or author
  ids), its chain, model, molecule, kind of residue or polymer is gone, the conformer it names is gone (at its
  atom), a range has no residue left, a list of chains none left, a position of the sequence no kept chain has,
  its parent row went (CHILDREN) or it has no child row left (EMPTIED); for `_atom_site_anisotrop`, its atom (by
  id). A removed row with no reason is reported, and so is a kept row with one. Planted errors on 4HHB are seen.
- **Tools one after another** (`tests/test_chains.py`): two removals in either order, a rename and a removal in
  either order, a selection narrowed twice and at once, a removal run twice, a rename and its inverse (same
  tables); realistic pipelines (no stale row against the input's own, no row removed without a reason, no new
  message from gemmi); and shell pipelines of the commands (gzip input, stdin to stdout), byte for byte against
  the same tools run in Python.

Run on the 12 real entries and on the 205 stress-test systems under 60,000 atoms (172 of round 1, 33 of round 2;
folder `../mmcif-tools-stress`): each tool that removes atoms (about 25 calls, with `mmcif_splitchain`,
`mmcif_splitmodel` and `mmcif_intersect`), and about 45 chained cases per entry, with gemmi on the pipelines.

**Found and fixed** (each with a test in `tests/test_refs.py` that fails on the code before):

- 1JJ2, 1KX5: a residue deleted from the construct (`_struct_ref_seq_dif`, no number, no name) named its chain
  and the chain's waters, whose label number is null too: `mmcif_delhetatm` removed it. It now names its chain
  only.
- 1D3Z: `mmcif_delres` with a step removes different residues in each model; validation rows of model 2 named a
  residue with atoms in model 1 only, and stayed. A row with a model number names the residue of that model.
- 1RRU, 1R6Z: a chain with no atoms at a position keeps it (unobserved), but an earlier edit may have cut the
  chain there: `mmcif_selres 6:21 | mmcif_delhetatm` kept five positions that `mmcif_delhetatm | mmcif_selres
  6:21` removed. A chain now keeps only the positions its `_pdbx_poly_seq_scheme` lists, and a position with no
  atoms in any chain goes with the chains that list it.
- 9A8A (integrative): an alignment with no chain (`_struct_ref_seq`) was trimmed to a position an earlier edit
  had removed; a position without atoms inside it is left only while `_entity_poly_seq` lists it.
- 4DV6 and other X-ray entries: `_pdbx_refine_tls_group` rows with `?` label ids were never matched, because
  a null label number counted as a ligand's. Their ends were never trimmed, and the checker flagged them in the
  unedited files: 644 ends in 19 of the 33 stress files with TLS groups (274 in 4DV6). A null label number now
  counts only beside a label chain, and a range named by author ids is trimmed through its residues' label
  numbers; 18 ends are left flagged, in 5 files, and they name residues that have no atoms (`A 0`).
- 1X6Z, 1GO6: `_pdbx_modification_feature` named whole residues, so a disulfide stayed after `mmcif_selatom` or
  `mmcif_selelem` removed its SG atoms. It now names the atom of each residue's bond
  (`comp_id_linking_atom`, `modified_residue_id_linking_atom`) when it has one.
- 3RUN, 4N01, 5O31 (found by the final run): the rewritten one-letter code was cut every 80 characters, also
  inside a code such as `(CCS)`; the next tool read the cut code with its line break, so one removal and the same
  removal in two steps broke the lines differently (the same sequence once the line breaks are dropped). Lines
  now break between residues, and a code's whitespace is dropped when it is read.

**The checker, not the tools:** 4PTJ (42 million flags) and 8YIX: `_atom_site_anisotrop` names its atom by id
(4PTJ's models hold different residues); the check now uses the id. The pipelines' stale count discounts the
input's own rows (7X4D's TLS groups name residue 0, which has no atoms). 9A0K has no author numbers.

**Expected, left:**
- `mmcif_selaltloc` chooses per residue among the atoms present: after `mmcif_selatom -CA` only MET 64's
  conformer B is left in 6U1A (NRQ, A, has no CA), so `selatom | selaltloc` keeps B and `selaltloc | selatom`
  keeps A. Also `selaltloc -A | selaltloc` against `selaltloc -A` (as in 0.1.0).
- `mmcif_rplchain -A:ZZ | mmcif_delchain -ZZ` against `mmcif_delchain -A`: `_pdbx_branch_scheme.auth_asym_id`
  (the depositor's chain) follows the rename.
- No polymer left (6CLI, 8YG2: `delres 1:11` removes the whole peptide): gemmi reports the absent
  `_entity_poly_seq`, as in §15.
- 6L9C: gemmi matches a `?` alt id only to atoms without one; after `mmcif_selatom -CA` LYS 242 keeps only its
  conformers A and B (§15).

**Final run** (the final code, 10 workers): no row removed without a reason on the 205 systems (58 minutes), the
11 other entries and 4V6X (14 minutes). Chained: on the 205 systems (22 minutes) and the 12 entries (4V6X 8
minutes), only the expected cases above: `mmcif_selaltloc` 20, `_pdbx_branch_scheme` 11, gemmi 3; the line
breaks of the one-letter code were fixed during the run, and the four entries rerun clean. Shell pipelines: 18 of
18 byte for byte (6 entries, 3 pipelines). Unit suite: 251 tests pass. Time: no change measured
(`mmcif_selchain` and `mmcif_delres` on 4V6X and 1JJ2 within the noise of the code before).

**Full stress test on the committed code** (f830b71, 2026-11-10): both rounds again, 5 workers, 78 and 45 minutes
(61 and 38 on Nov 7, with the machine busier: the tools whose code did not change took 1.18-1.20x as long). Against
Nov 7: no check went from passing to failing; 8 went from failing to passing (`_pdbx_modification_feature` after
`mmcif_selatom`/`mmcif_selelem` on 1X6Z, 1GO6 and four 1X6Z variants; 1X6Z_no_label `mmcif_shiftres`; 9A0K
`mmcif_splitchain`). But 8TO0's tools that remove atoms used about 110 MB more memory. Back to back, the new code
took 14.6 s against 13.6 s for `mmcif_delchain` on 8TO0 (7%), with 422 MB against 305 MB. The cause: with the model
number (1D3Z above), the rows of `_pdbx_unobs_or_zero_occ_atoms` and `_residues` (157,000 and 32,500 keys in 8TO0)
became a shape of their own instead of sharing `_pdbx_poly_seq_scheme`'s keys. Each such key kept the strings of
its row, and the first look at the atoms kept an equal key made from an atom's strings. **Fixed:** each key is now
kept once, with interned strings (`sys.intern`), and the first look uses that key.

| Command | Before f830b71 | f830b71 | Now |
|---|---|---|---|
| 8TO0 `mmcif_delchain` | 303 MB | 403 MB | 285 MB |
| 7Y7A `mmcif_selchain` | 563 MB | 581 MB | 550 MB |
| 4V6X `mmcif_selatom` | 103 MB | 124 MB | 99 MB |

The time is the same. On all 6,888 removal commands of both rounds, f830b71 and the fix give byte-identical
outputs. That is 6,595 commands in the same total time (5,477 s and 5,455 s), plus 293 runs of `mmcif_intersect`
against the input's first 100 atoms. Peak memory is at most 9 MB higher, and up to 200 MB lower (4TUC
`mmcif_delelem -H`: 333 to 132 MB). Unit suite: 251 tests pass; smoke test clean.

**Tests:** `tests/test_chains.py` (TestKeptRows, TestChains, TestPipes, on the entries under 500 kB) with its
checker `tests/kept_rows.py`, and 8 more in `tests/test_refs.py` (41), each failing on the code before its fix.
Like the rest of `tests/`, they stay out of the public repository; CI runs `tools/smoke_test.py`.

## 17. Manual tests after the release (2026-11-10)

Three tests for the machines mmcif-tools is installed on, run on a clean install of 0.2.0 from PyPI: a small file
written inline (`mmcif_validate`, `mmcif_selchain -A | mmcif_delhetatm | mmcif_tidy`, `mmcif_wc`, `mmcif_topdb`),
4HHB from the RCSB (`mmcif_info`, `mmcif_wc`, a pipeline, `mmcif_tofasta`, a gzipped input), and
`tools/smoke_test.py`. They found two things.

**The assembly count did not follow the removals.** After `mmcif_selchain -A` on 4HHB, `_pdbx_struct_assembly_gen`
listed chain A only, but `_pdbx_struct_assembly.oligomeric_count` was still 4 and `oligomeric_details`
`tetrameric`. In the 12 entries of `tests/real`, the count is the number of polymer chains the assembly's lists
name, times the copies each list's `oper_expression` makes; branched sugars, ligands and waters do not count (2RH1:
1 with its sugar, 6VXX: 3 with 15 glycan chains). Across the PDB (378,945 assemblies, from PDBj Mine), the details
are `monomeric` to `eicosameric` for 1 to 20 chains (11 to 20 also as `11-meric`, ..., less often), then
`21-meric`, `24-meric`, ...; a few are free text (`helical`).

- **Now:** when an assembly loses polymer chains, its count becomes the number its lists still name, if it was that
  number before (else it is left as it is). Its details become the word for the new count when they were the word
  (or `n-meric`) for the old one, whatever the case; free text stays. With no polymer left: 0 and `?`. An assembly
  whose lists name nothing left still goes (§15). `parse_expression` moved from `mmcif_assembly` to `_refs`.
- **Left as they were:** the areas and free energy of `_pdbx_struct_assembly_prop` (PISA, on the deposited
  assembly). Removing any atom, a heme included, changes them, and they cannot be recomputed; like the statistics
  of `_refine`, they describe the deposited entry.
- **Checked:** `TestAssemblies` in `tests/test_refs.py` (5 tests, 4 failing on the old code: operation products, a
  sugar, free-text details, a count that is not the number of polymer chains, no polymer left, split files) and
  4HHB in `TestRemovals`. On the 12 entries, 6 removal tools: 53 assemblies kept, 25 counts changed, each equal to
  the polymer chains its lists name after the edit. Unit suite: 256 tests pass; the smoke test is clean on a fresh
  install of the tree.

**The smoke test could check another installation.** It listed the commands next to the Python running it, but ran
the first ones on the PATH: with a venv's Python and miniconda's 0.1.0 first on the PATH, it ran 0.1.0's commands
and passed. It now runs the commands pip recorded for that Python's mmcif-tools (its RECORD), prints the version and
the folder of the commands, and fails when that Python has no mmcif-tools.

## 18. Molecules the file does not describe (2026-11-16)

Files written by other programs often hold only `_atom_site`, sometimes without label ids. Before this, nothing
reported it: `mmcif_validate` called a file valid with atoms alone (only `_atom_site` is required), and
`mmcif_keepcat -_atom_site` on 4HHB passed with no warning. No tool rebuilds the core tables either:
`mmcif_delmeta` re-adds `_pdbx_poly_seq_scheme` when the entity and sequence tables are there, `mmcif_element`
fills in elements, and `mmcif_topdb | mmcif_frompdb` assigns label ids (columns only, and only for structures that
fit the PDB format).

### 18.1 `mmcif_validate` reports it (done)

New warnings (the exit status does not change), checked in the same reading of the file, per data block with atoms:

- **A missing core table:** `_entity`, `_struct_asym`, `_chem_comp`, and when there are polymers (atoms with a
  `label_seq_id`, or an entity of type polymer) `_entity_poly`, `_entity_poly_seq` and `_pdbx_poly_seq_scheme`; or no
  `_atom_site.label_entity_id` column.
- **Atoms the tables do not describe:** an entity of the atoms not in `_entity`; a chain (`label_asym_id`) not in
  `_struct_asym`, or with another entity there, or listed there for several molecules; a residue of a polymer entity
  (entity, `label_seq_id`, residue type) not in `_entity_poly_seq`, or (chain, number, type) not in
  `_pdbx_poly_seq_scheme`; a residue type not in `_chem_comp`. Branched molecules and ligands are not looked for in
  the polymer tables.

**Checked:** the 12 entries of `tests/real` (X-ray, NMR, DNA, glycans, a ribosome, an AlphaFold DB model) have no
warning. Every tool call of the suite on the entries under 1 MB, with and without `--label`, gets the new warnings
only where the file is really incomplete: `mmcif_keepcoord` (atoms only), `mmcif_reres --label` and
`mmcif_shiftres --label` (residues no longer at their place in `_entity_poly_seq`; `mmcif_shiftres` already warns
when it runs), and `mmcif_chain --label` (one label chain for every molecule). 4V6X takes 4.63 s against 4.46 s.
`TestValidateMolecules` in `tests/test_refs.py` (5 tests on a small hand-written file) and 2 more on 4HHB in
`TestValidate`; 6 of them fail on the code before. Unit suite: 263 tests pass.

### 18.2 `mmcif_rebuildmeta` (written 2026-11-18)

**What it does:** adds, from the atoms, the core tables a file lacks, so that `mmcif_validate` finds the molecules
described. Tables already there are left as they are (see the decisions below). Then `mmcif_delmeta` and the other
tools work on the file as on a PDB entry.

**Input cases:**

1. Atoms with label ids, no core tables (`mmcif_keepcoord`, `mmcif_delmeta -all`, many writers).
2. Atoms without `label_entity_id`, or without label ids at all (author ids only).
3. Some tables present (e.g. `_entity` and `_struct_asym` but no sequences, or no `_pdbx_poly_seq_scheme`).

**What it writes,** in the order of PDB entries, each table only when missing:

| Table | From the atoms |
|---|---|
| `_atom_site` label ids | When missing: `label_asym_id`, `label_entity_id`, `label_seq_id` as `mmcif_frompdb` assigns them (one label chain per polymer, per ligand, and for the waters of each chain; polymers with the same sequence share an entity; `label_seq_id` 1, 2, ... along the residues with atoms); `label_comp_id` / `label_atom_id` copied from the author ones |
| `_entity` | `id`, `type` (polymer, non-polymer, branched, water), `pdbx_number_of_molecules`, `pdbx_description` `?` |
| `_entity_poly` | `type` (`polypeptide(L)`, `polydeoxyribonucleotide`, `polyribonucleotide`, or `other`), `nstd_monomer`, `pdbx_seq_one_letter_code(_can)` (lines of up to 80, `(MSE)` for non-standard residues), `pdbx_strand_id` |
| `_entity_poly_seq` | `entity_id`, `num`, `mon_id`, `hetero` (`y` where two residue types share a position) |
| `_struct_asym` | `id`, `entity_id`, `pdbx_blank_PDB_chainid_flag`, `pdbx_modified`, `details` `?` |
| `_pdbx_poly_seq_scheme` | as `mmcif_delmeta` rebuilds it (`_Present.rows`) |
| `_pdbx_entity_nonpoly`, `_pdbx_nonpoly_scheme` | the ligands and waters: entity, residue type, chain and numbers |
| `_chem_comp` | `id`, `type`, `mon_nstd_flag`, `name` / `formula` `?`; the type from a table of the standard residues (`L-peptide linking`, `peptide linking` for GLY, `RNA linking`, `DNA linking`), `non-polymer` for ligands, `HOH` as water |

**Reuse:** `mmcif_frompdb.assign_labels` (to generalize from PDB records to `_atom_site` rows: no TER records in
mmCIF, so a polymer runs from the first to the last ATOM record of a chain, as in PDB files without TER),
`mmcif_delmeta` (`_Present.rows`, `table`), `mmcif_tofasta.THREE_TO_ONE`, `mmcif_element` for missing
`type_symbol`; `_cif` for writing (new loops after the existing categories, in a fixed order).

**The main limit:** the sequences come from the residues with atoms. Residues missing from the model (gaps) cannot
be known, so `_entity_poly_seq` has only the observed residues, and a chain modelled in two pieces gets one
sequence without the gap. The help says so, and suggests `mmcif_gap` to see the breaks.

**Decisions (2026-11-18):**

26. **Only the missing tables are added.** Tables already in the file stay as they are; an option to rebuild them
    all from the atoms (`-all`) can come later if needed.
27. **Copies of a molecule share an entity** when their residue types agree at every position they share, so
    chains modelled over different ranges (A 1-141, C 3-141) are one entity, as in the PDB entry and as prediction
    programs expect. The positions are the `label_seq_id` in a file that has label ids (they are kept, 30), else the
    author numbers; the entity's sequence is the union of the copies' observed residues at those positions.
28. **Gaps stay gaps:** the sequences hold the observed residues only (no `UNK` for missing author numbers); the help
    says so and points to `mmcif_gap`.
29. **Non-standard residues** (MSE, SEP, ...) get their `_chem_comp.type` from the polymer they sit in
    (`L-peptide linking` in a protein, `RNA linking` / `DNA linking` in a nucleic acid), so no CCD is needed.
30. **Label ids are assigned only when `label_entity_id` is missing;** a file that has them keeps them.

**How to check it:** strip each entry of `tests/real` to its atoms (`mmcif_keepcat -_atom_site`) and rebuild: the
entities, chains, sequences (chains without missing residues), schemes and ligand tables should match the
originals, and the differences should be only those the limits explain. `mmcif_validate` gives none of the 18.1
warnings, a second run changes nothing, and pipes work. Also a file with author ids only (label columns removed),
an MD-style file (blank chains), and later the stress-test entries (their downloads are in the Trash).

**Written (2026-11-18),** in `mmciftools/mmcif_rebuildmeta.py`, as planned, with what the tests showed:

- **The order of the chain.** Placing a copy's residues by sorting author numbers put the T4 lysozyme of 2RH1
  (numbered 1002-1161 inside a receptor numbered 29-342) at the end of the sequence. A sequence now keeps the order
  of its first chain, and a residue of another copy that it lacks goes right after the residue before it in that
  copy.
- **Copies must overlap:** they share an entity when their residue types agree at every author number they share
  and they share at least half of the shorter one (two different chains both numbered from 1 disagree; chains
  numbered apart share nothing).
- **HETATM residues at the ends.** A polymer runs from the first to the last ATOM record of its chain, as in
  `mmcif_frompdb`, and also takes the HETATM residues bonded to its ends (C-N up to 1.75 A, O3'-P up to 1.8 A):
  an N-terminal MSE, ACE or PCA, a C-terminal NH2. A heme numbered right after the chain's last residue is not
  bonded to it and stays a ligand.
- **Chains without a name** (MD output): a new molecule starts where the author numbers start again, and the
  schemes give `?` as their author chain, as the atoms do (not the label chain).
- **A comment before `data_`** is not a data block (the first version counted it and wrote nothing).

**Checked:** the 12 entries of `tests/real` cut to their atoms (`mmcif_keepcat -_atom_site`) and rebuilt, with
their label ids, then also without them:

- With the label ids: `_entity`, `_struct_asym`, `_entity_poly` (type, chains, one-letter code where every residue
  has atoms, the modified nucleotides of 1EHZ included), `_entity_poly_seq` and `_pdbx_poly_seq_scheme` (the
  residues with atoms), `_pdbx_nonpoly_scheme` and the `_chem_comp` types are those of the entry, but for the
  glycans of 2RH1 and 6VXX (ligands here, `branched` in the PDB) and 1PPB's inhibitor 0G6 (`peptide-like` in the
  PDB's dictionary, `non-polymer` here).
- Without them: the assigned label chains and entities group the residues as the entry does (glycans aside, one
  label chain per sugar), copies agree on every position, and along every chain the numbers are in the entry's
  order. They are the entry's numbers where every residue has atoms (1D3Z, 1EHZ, 1EJG, 1PPB, 4HHB, the AlphaFold
  model), and shifted by the missing residues elsewhere. The three spike chains of 6VXX, modelled over different
  ranges, are one entity.
- Every output passes `mmcif_validate` with no warning, a second run changes nothing, and files from
  `mmcif_frompdb` (with or without author chains) too. 4V6X (23 MB of atoms) takes 1.4 s and 53 MB.
- `tests/test_rebuildmeta.py`: 8 tests on small hand-written files (copies over different ranges with a modified
  residue at a chain's start and a heme next to its end, an inserted domain, chains without a name, tables kept,
  label ids kept, a second run, no atoms, incomplete label ids) and 2 on real entries. Unit suite: 273 tests pass;
  the smoke test (54 commands) and `zensical build --strict` are clean.

**Stress test (2026-11-18),** after the commits `d93da1c` (validate) and `6fdd5bb` (the tool): 59 more entries,
one or two of the smallest of each category of the stress selections (`../mmcif-tools-stress/selection.csv` and
`round2/selection.csv`; X-ray from 0.94 to 4 A, NMR solution and solid, 100+ models, cryo-EM single particle,
helical, subtomogram, neutron, electron crystallography, fibre, powder, DNA, RNA, protein-DNA/RNA, a DNA/RNA hybrid,
PNA, D-amino acids, glycans, an oligosaccharide alone, peptides, membrane, antibodies, Fe-S, heme, SeMet,
UNK residues, BIRD peptides, icosahedral, long chains, microheterogeneity, insertion codes, chains differing only by
case, integrative entries, 2 AlphaFold DB and 2 ModelArchive models; 12 MB, kept in
`../mmcif-tools-stress/rebuild/data` with the scripts). With the 12 of `tests/real`, 71 entries, in three ways: cut
to their atoms with the label ids, without them, and through the PDB format (`mmcif_topdb | mmcif_frompdb`, with
and without label ids; 3 entries do not fit it). No crash in any; every output idempotent and without errors.
It found five faults, now fixed:

- **The order across copies** (8YH9, 9HLE). A residue that only a later copy has went after every residue added
  after the same neighbour by earlier copies: copy H added 75-76 after 55, then copy G's 56-57 went after them.
  The sequence is now a list where a new residue goes between its neighbours in the copy (after the residue before
  it, before the next one the sequence has; residues of other copies in that gap stay before it when their author
  number is lower).
- **Copies numbered from elsewhere** (7LQF: 64 fibril chains numbered 1-8, 101-108, 201-208, 301-308; 1RRU: PNA
  strands 1-8 and 9-16; 3J0O): without label ids they shared no author number, so they were 4, 2 and 2 entities. A
  copy that matches no entity by author number now matches one with the same sequence, residue for residue, its
  numbers moved (decision 27 extended). Matching half of the longer one was tried first: it merged two different
  RNA fragments of 3J0O (UCCCU and CCUAAG share CCU), and on the alternating sequence of 8A71 (CGCGCG) it moved
  the numbers by 4 instead of 6.
- **Polymers of HETATM records only** (8A71, an L-DNA hexamer of 0DC and 0DG): with no ATOM record, every residue
  was a ligand. In a chain without ATOM records, three or more residues bonded in a row are now a polymer (two stay
  ligands: a dipeptide inhibitor).
- **UNK** (5NUI, 8OVC: chains of unknown residues) gave the polymer type `other`; UNK now counts as an amino acid,
  so the chain is `polypeptide(L)`, `(UNK)` and `X` in the one-letter codes, `L-peptide linking`, as in the PDB.
- **No residue names** (`auth_comp_id` and `label_comp_id` both missing): `?` everywhere; now an error that says
  so.

**Then:** with the label ids, 52 of the 71 come back as the entry; the other 19 differ only by the limits above:
glycans (9 entries), residue types from the PDB's dictionary (D-amino acids, saccharides, PNA `peptide-like`,
L-DNA, 2'-fluoro nucleotides as `DNA linking`, deoxyinosine in a hybrid, caps ACE/NH2/NME as `non-polymer`,
peptide-like inhibitors), and 7NRF's `auth_seq_num` (2001 in the PDB, not in the atoms). Without the label ids,
chains and entities group the residues as the entry does but for the glycans and 8OVC's two chains of UNK only
(the same length, so one entity here); no order breaks; numbers are the entry's where every residue has atoms.
Through the PDB format, all 136 rebuilds pass `mmcif_validate` with no warning. 4V6X takes 1.5 s with label ids,
3.6 s without. 5 more tests in `tests/test_rebuildmeta.py`, which all fail on `6fdd5bb`. Unit suite: 278 tests pass; the smoke
test (on a fresh install) and `zensical build --strict` are clean.

## 19. Stress test of 0.3.0 (2026-11-28)

The first stress test (the 200 systems of `../mmcif-tools-stress/selection.csv`, `run_stress_030.py`) on 0.3.0 from
PyPI, with three more commands (`mmcif_delmeta`, `mmcif_delmeta -all`, `mmcif_rebuildmeta`): 13,024 runs, no error,
every atom count and re-read check passed. The failed checks are those of 0.2.0 but for one new fault:

- **`mmcif_delmeta` left columns that point to tables it deleted** (gemmi's parent check, 8 outputs): the model
  numbers and the chains of the 5 AlphaFold DB models point to `_ma_model_list` and `_ma_target_entity_instance`
  in the ModelCIF dictionary, `_atom_site.pdbx_tls_group_id` to `_pdbx_refine_tls` (7X4D, 9OTW) and
  `_reflns.pdbx_signal_software_id` to `_software` (8DHD). The dictionaries list 8 such links from the kept tables
  (6 in PDBx, 2 more in ModelCIF). It now keeps the four `_ma_` tables of the models (`_ma_target_entity_instance`
  by chain like `_struct_asym`, `_ma_target_entity` by entity like `_entity`) and deletes the other pointer columns
  (`POINTERS`). Setting them to `?` was tried first, but with every `_atom_site.pdbx_tls_group_id` at `?` gemmi
  still reported the absent `_pdbx_refine_tls`. The values left keep their place in the text of each row, so an
  aligned table stays aligned (rows with text fields are written again). The 8 outputs now pass the parent check
  with no new dictionary message. On the 200 inputs, against 0.3.0: 118 outputs are the same bytes, the other 82
  differ only by the four `_ma_` tables (5 models) and the pointer columns (mostly `_em_imaging.citation_id` and
  `_reflns.pdbx_signal_software_id`); the time is the same (110 s against 109 s in all). Tests: 2 in
  `tests/test_tools_phase4.py` and 1 in `tests/test_refs.py` (plus a line in another), which fail on 0.3.0.

Left: `mmcif_delmeta -all` keeps the atoms only, so 184 of the 200 outputs miss the tables the atoms point to
(`_entity`, `_chem_comp`, `_atom_type`, ...), as with `mmcif_keepcoord`.

## 20. AI agents (2026-11-30)

Coding agents run command-line tools well, but pick them only when they know they exist, and credit them only when
told to. So, in 0.4.0:

- **One entry point.** `mmcif-tools` (`mmciftools/__main__.py`, also `python -m mmciftools`): the tools by group with
  the first paragraph of their help, `--version`, `cite`, `reference` (every help text) and `skill`. An agent's first
  move is `<package> --help`, which failed before. The groups moved from `tools/make_docs.py` to
  `mmciftools/_catalog.py`, with the citation (concept DOI: a version's own DOI exists only after its release).
  The tool commands are unchanged; `mmcif-tools` is not a tool, so `console_scripts()` (`mmcif_*` only) skips it.
- **The documentation as plain text.** `web/llms.txt` (links to the Markdown pages in the repository) and
  `web/llms-full.txt` (the pages in full, links made absolute), written by `tools/make_docs.py` and copied to the
  root of the website by `docs.yml`.
- **A skill** (`mmciftools/_skill.py`; `mmcif-tools skill`; `skills/mmcif-tools/SKILL.md`, written by
  `make_docs.py`): when to use the tools, recipes, pitfalls (auth/label, `mmcif_delentity` rather than the HETATM
  tools, case-sensitive chains, first data block, new chains, no dictionary check), checking (`diff`, `mmcif_wc`,
  `mmcif_validate`) and credit. It ships in the package so that it matches the version installed.
  `tests/test_main.py` runs every recipe on 4HHB (but `mmcif_fetch`) and checks it names only real tools.
- **Credit through the skill, never through tool output.** The skill asks the agent to tell the user which commands
  it ran and, for work others will read or reuse, to suggest the citation from `mmcif-tools cite` and add it only if
  the user agrees. The tools print no messages addressed to agents: agents treat tool output as data, and an
  instruction there reads as prompt injection.
- **A Claude Code plugin** (2026-12-03, after 0.4.1). `.claude-plugin/marketplace.json` makes the repository a
  marketplace (`mmcif-tools`) with one plugin (`mmcif-tools`), in `plugins/mmcif-tools`: its manifest
  (`.claude-plugin/plugin.json`), the skill (`skills/mmcif-tools/SKILL.md`, a second copy written by
  `make_docs.py`), a README and the LICENSE. Users run `/plugin marketplace add matteo-cagiada/mmcif-tools` and
  `/plugin install mmcif-tools@mmcif-tools`. The plugin's `version` is the package's (`test_versions_agree`):
  Claude Code updates an installed plugin only when it changes, so users get a new skill at each release, not at
  each commit; third-party marketplaces do not update on their own (`claude plugin update
  mmcif-tools@mmcif-tools`). The plugin is the skill only: the tools still come from pip. Check with
  `claude plugin validate .` after changing these files.
- **Anthropic's plugin directory** (2026-12-04). Submitted from claude.ai/directory/manage, with the plugin path
  `plugins/mmcif-tools` on `main`. The plugin has a folder of its own, rather than the repository's root as first
  (2026-12-03), because the directory installs and scans only that folder and shows its README as the listing:
  the README says what the skill runs and what it downloads (PyPI; `mmcif_fetch`: files.rcsb.org,
  alphafold.ebi.ac.uk), as the directory's security scan asks. `test_claude_code_plugin` holds the folder to the
  directory's checks: exactly these files, each under 256 KiB (the icon under 2 MB), the LICENSE equal to the
  repository's, and a README of at least 40 words outside code blocks. The listing's icon is
  `.claude-plugin/icon.png` (the logo, 600 x 600 pixels; square, 512 to 2048 pixels a side): the directory reads
  it only once, when the plugin is first saved or submitted in the portal, so changing it later changes nothing.
  `displayName` is `mmcif-tools` (without it the portal showed "Mmcif Tools"). The listing's links come from
  `plugin.json`: `homepage` (docs/agents/), `documentationUrl` (docs/), `supportUrl` (the issues),
  `privacyPolicyUrl` and `termsOfServiceUrl` (docs/privacy/, made from the README's sections "Privacy" and
  "Terms of use"); Claude Code ignores these fields. The portal fills in the listing's classification after the
  submission. The directory also checks each new commit of `main`, and
  publishes it only when the version changes.

Next (section 3 of the plan): `--json` for the tools that print reports, documented exit codes, a small Python API,
Bioconda and a BioContainers image, and perhaps an MCP server in a separate package.

## 21. JSON reports, exit status and a Python API (2026-11-30)

- **Exit status.** 0 success; 1 input that cannot be processed (CIFError, refusals) and failed checks
  (`mmcif_validate`, `mmcif_chkensemble`); 2 a mistake on the command line: every `_cli.fail()` (all 42 calls
  reject an option or argument), a tool started without input at a terminal, `mmcif_fetch` with the wrong number of
  arguments, `mmcif-tools` with an unknown one. As argparse and grep do. pdb-tools exits 1 for everything; the
  change is noted in the changelog.
- **`--json`** (`_cli.take_flag`, `_cli.output_json`) on `mmcif_info`, `mmcif_wc`, `mmcif_validate`, `mmcif_gap`,
  `mmcif_chkensemble` and `mmcif_blocks` (list only). Each builds its JSON from the values the text is made of
  (`mmcif_info.describe`, `mmcif_wc.summarize`, `Report.as_dict`, `mmcif_gap.gaps`, `mmcif_chkensemble.differences`);
  the text output is unchanged: the six tools gave the same bytes as before on the 23 test files (184 runs), but for
  the one below. The keys are listed in each `--help`. `--json` is on a second usage line, so the browser page, which
  reads the first, is unchanged. Numbers are numbers (resolution, R factors, counts), missing items null.
- **`mmcif_gap` without coordinates** (`tests/data/text_fields.cif`): a traceback (KeyError 'cartn_x') before; now
  `_atom_site has no Cartn_x column (needed here)`, exit 1. Found by the comparison above.
- **Python API** (`mmciftools/api.py`; `run`, `pipeline`, `report`, `call`, `tools`, `ToolError`, `ToolWarning`,
  loaded on first use from `mmciftools/__init__.py`). Each call runs the tool's `main()` with `sys.argv`, stdin,
  stdout and stderr redirected, as `web/app/runner.py` does in the browser, so it is the command line, byte for byte,
  with no second code path to keep in step. Input: a file in the arguments, or `input` (text, or bytes, gzip or not:
  stdin on the command line is never gzip). Output: text, or a file (`output=`). Warnings on stderr become
  `ToolWarning`. The standard streams are process-wide, so a lock serializes the calls; parallel work goes through
  subprocesses. `tests/test_api.py` checks the results against the commands.

Stress test of these features (2026-11-30; `../mmcif-tools-stress/run_stress_features.py`, the code of 235f90c in
`venv_dev`, reports in `reports_features/`), on the 200 structures of stress test 1: every report tool with and
without `--json` (2,400 runs: same status, JSON parses, values agree with the text); 19 command lines through
`mmciftools.call()` and as commands (3,797 comparisons, 19.1 GB: same status, stdout bytes and stderr; 3 assemblies
over 2 million atoms left out); a 4-tool pipeline through `pipeline()` and through the commands (199 the same bytes,
9A1M stops at `mmcif_reres` in both). 6,996 command runs: none exited with 2; the 38 with 1 are refusals (`mmcif_topdb`
26, `mmcif_assembly` 6, `mmcif_tofasta -seqres` 3, `mmcif_reres` and `mmcif_cat` on 9A1M, which has no auth_seq_id).
No failure; 27 minutes with 4 processes.
