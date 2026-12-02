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
Helpers for tools that select or edit atoms (rows of _atom_site).

Removing or renaming atoms also affects the rows of other categories that
point at them: _atom_site_anisotrop, _struct_conn, and the other tables that
name chains, residues or atoms (_struct_conf, _pdbx_poly_seq_scheme, ...,
listed in _refs.py). The helpers here keep them in step: rows naming
removed atoms or residues are removed, and renamed chains and residues are
renamed.

Those tables normally come before _atom_site, so deciding which rows to drop
needs a first look at the atoms. Tools therefore read their input through a
Source, which can be read more than once (stdin is copied to a temporary
file, kept in memory while small).
"""

import io
import operator
import os
import stat
import tempfile

from mmciftools import _cif, _refs

ATOM_SITE = '_atom_site'
ANISOTROP = '_atom_site_anisotrop'
STRUCT_CONN = '_struct_conn'
NULLS = ('.', '?')


class Fields:
    """Positions of the atom identifiers in an _atom_site loop.

    chain, resnum, resname and atom follow the identifier scheme (auth_* or
    label_*, falling back to the other one when a file lacks a column);
    icode is only used with the auth scheme. Absent columns are None.
    """

    __slots__ = ('loop', 'scheme', 'id', 'group', 'model', 'chain', 'resnum', 'icode',
                 'resname', 'atom', 'altloc', 'element', 'occupancy', 'bfactor')

    def __init__(self, loop, scheme=None):
        self.loop = loop
        self.scheme = scheme = _cif.get_scheme(scheme)

        def pos(name):
            return loop.index(name) if name in loop else None

        def scheme_pos(field):
            try:
                return loop.index(_cif.column(loop, field, scheme))
            except _cif.CIFError:
                return None

        self.id = pos('id')
        self.group = pos('group_PDB')
        self.model = pos('pdbx_PDB_model_num')
        self.chain = scheme_pos('chain')
        self.resnum = scheme_pos('resnum')
        self.icode = pos('pdbx_PDB_ins_code') if scheme == 'auth' else None
        self.resname = scheme_pos('resname')
        self.atom = scheme_pos('atom')
        self.altloc = pos('label_alt_id')
        self.element = pos('type_symbol')
        self.occupancy = pos('occupancy')
        self.bfactor = pos('B_iso_or_equiv')

    _COLUMNS = {'id': 'id', 'group': 'group_PDB', 'model': 'pdbx_PDB_model_num',
                'chain': 'auth_asym_id or label_asym_id', 'resnum': 'auth_seq_id or label_seq_id',
                'icode': 'pdbx_PDB_ins_code', 'resname': 'auth_comp_id or label_comp_id',
                'atom': 'auth_atom_id or label_atom_id', 'altloc': 'label_alt_id', 'element': 'type_symbol',
                'occupancy': 'occupancy', 'bfactor': 'B_iso_or_equiv'}

    def need(self, *names):
        """Raise CIFError unless the loop has the given fields."""
        for name in names:
            if getattr(self, name) is None:
                raise _cif.CIFError('{} has no {} column (needed here)'.format(
                    self.loop.category, self._COLUMNS.get(name, name)), self.loop.lineno)


def getter(*positions):
    """Fast tuple-of-values getter; None positions give None."""
    present = [p for p in positions if p is not None]
    if len(present) == len(positions):
        if len(positions) == 1:
            p = positions[0]
            return lambda values: (values[p],)
        return operator.itemgetter(*positions)
    return lambda values: tuple(None if p is None else values[p] for p in positions)


# Elements known to pdb_element.
ELEMENTS = frozenset((
    'H', 'D', 'HE', 'LI', 'BE', 'B', 'C', 'N', 'O', 'F', 'NE', 'NA', 'MG', 'AL', 'SI', 'P', 'S',
    'CL', 'AR', 'K', 'CA', 'SC', 'TI', 'V', 'CR', 'MN', 'FE', 'CO', 'NI', 'CU', 'ZN', 'GA', 'GE',
    'AS', 'SE', 'BR', 'KR', 'RB', 'SR', 'Y', 'ZR', 'NB', 'MO', 'TC', 'RU', 'RH', 'PD', 'AG', 'CD',
    'IN', 'SN', 'SB', 'TE', 'I', 'XE', 'CS', 'BA', 'LA', 'CE', 'PR', 'ND', 'PM', 'SM', 'EU', 'GD',
    'TB', 'DY', 'HO', 'ER', 'TM', 'YB', 'LU', 'HF', 'TA', 'W', 'RE', 'OS', 'IR', 'PT', 'AU', 'HG',
    'TL', 'PB', 'BI', 'PO', 'AT', 'RN', 'FR', 'RA', 'AC', 'TH', 'PA', 'U', 'NP', 'PU', 'AM', 'CM',
    'BK', 'CF', 'ES', 'FM', 'MD', 'NO', 'LR', 'RF', 'DB', 'SG', 'BH', 'HS', 'MT'))

STANDARD_RESIDUES = frozenset((
    'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET',
    'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL', 'UNK',
    'A', 'C', 'G', 'U', 'I', 'DA', 'DC', 'DG', 'DT', 'DU', 'DI', 'N', 'DN'))

# Two-letter elements recognised at the start of a ligand atom name. CA, NA,
# HG, CD, NE, ... are left out: in ligands they are mostly carbon, nitrogen
# or hydrogen names (e.g. NA-ND of heme are nitrogens).
LIGAND_ELEMENTS = frozenset(('CL', 'BR', 'FE', 'ZN', 'MG', 'MN', 'CU', 'CO', 'NI', 'SE', 'MO',
                             'PT', 'AU', 'AG', 'LI', 'RU', 'RH', 'IR', 'OS', 'GD', 'YB', 'TB'))


def guess_element(name, resname='', hetatm=False):
    """Element of an atom from its name (upper case), or None.

    mmCIF names carry no column alignment, so the rules are:
      1. an atom named like its residue is that element (ZN in ZN, CA in CA)
      2. SE in MSE / SEC is selenium
      3. in ligands (HETATM, not a standard residue) a name starting with a
         two-letter element of LIGAND_ELEMENTS is that element (CL1, FE)
      4. otherwise the first letter of the name, after leading digits
    """
    alpha = name.lstrip('0123456789')
    end = 0
    while end < len(alpha) and alpha[end].isalpha():
        end += 1
    alpha = alpha[:end].upper()
    if not alpha:
        return None
    residue = resname.upper()
    if alpha == residue and alpha in ELEMENTS:
        return alpha
    if residue in ('MSE', 'SEC') and alpha.startswith('SE'):
        return 'SE'
    if hetatm and residue not in STANDARD_RESIDUES and alpha[:2] in LIGAND_ELEMENTS:
        return alpha[:2]
    return alpha[0] if alpha[0] in ELEMENTS else None


def parse_ids(option):
    """'A,B, C' -> ['A', 'B', 'C'] (order kept, blanks dropped)."""
    return [o.strip() for o in option.split(',') if o.strip()]


def as_int(value):
    """int(value), or None for nulls and other non-numbers."""
    try:
        return int(value)
    except ValueError:
        return None


def parse_number(text):
    """A residue number given on the command line (ValueError if invalid)."""
    try:
        return int(text)
    except ValueError:
        raise ValueError('Not a valid number: {!r}'.format(text))


RANGE_HELP = ("Residue range must be in 'a:z:s' where a and z are optional (default to "
              "first residue and last respectively), and s is an optional step value "
              "(to return every s-th residue).")


def parse_range(text):
    """'a:z:s' -> (start, end, step); a missing start/end is -inf/+inf, step 1."""
    parts = text.split(':')
    if len(parts) not in (2, 3):
        raise ValueError(RANGE_HELP)
    start, end = parts[0].strip(), parts[1].strip()
    step = parts[2].strip() if len(parts) == 3 else ''
    start = parse_number(start) if start else float('-inf')
    end = parse_number(end) if end else float('inf')
    step = parse_number(step) if step else 1
    if step < 1:
        raise ValueError('Step value must be a positive number: {!r}'.format(step))
    if start > end:
        raise ValueError('Start ({}) cannot be larger than end ({})'.format(start, end))
    return start, end, step


def residue_numbers(source, scheme=None):
    """Residue numbers in file order, one per residue occurrence (a new
    occurrence starts whenever the chain or residue number changes)."""
    numbers = []
    prev = None
    for ev in _cif.parse(source.lines(), ATOM_SITE):
        if type(ev) is _cif.Row:
            values = ev.values
            key = (values[chain], values[resnum])
            if key != prev:
                prev = key
                num = as_int(values[resnum])
                if num is not None:
                    numbers.append(num)
        elif type(ev) is _cif.Loop:
            fields = Fields(ev, scheme)
            fields.need('chain', 'resnum')
            chain, resnum = fields.chain, fields.resnum
    return numbers


def rereadable(fhandle):
    """True if fhandle can be rewound and read again.

    That is a regular file (plain or gzip) or an in-memory stream. seekable()
    alone is not enough: on Windows a pipe reports itself as seekable, but
    seeking back does not bring its data back.
    """
    try:
        if not fhandle.seekable():
            return False
    except (AttributeError, ValueError):
        return False
    try:
        fd = fhandle.fileno()
    except (AttributeError, OSError, io.UnsupportedOperation):
        return True  # e.g. io.StringIO
    try:
        return stat.S_ISREG(os.fstat(fd).st_mode)
    except OSError:
        return False


class Source:
    """The input of a tool, readable more than once.

    A regular file is re-read in place; anything else (stdin, a pipe) is
    first copied to a temporary file.
    """

    def __init__(self, fhandle):
        if rereadable(fhandle):
            self.fh = fhandle
            self.start = fhandle.tell()
        else:
            spool = tempfile.SpooledTemporaryFile(
                max_size=32 * 1024 * 1024, mode='w+', encoding=_cif.ENCODING,
                errors=_cif.ERRORS, newline='')
            for line in fhandle:
                spool.write(line)
            self.fh = spool
            self.start = 0

    def lines(self):
        """An iterator over the lines, from the beginning."""
        self.fh.seek(self.start)
        return iter(self.fh.readline, '')


def as_source(fhandle):
    return fhandle if isinstance(fhandle, Source) else Source(fhandle)


# ---------------------------------------------------------------------------
# Anisotropic rows, which follow their atom (by id, in the same data block)
# ---------------------------------------------------------------------------

class Later:
    """Stands for events whose fate depends on the atoms of their data block.

    A tool yields Later(decide, *args) instead of an _atom_site_anisotrop
    row (or loop); atoms_first() calls decide(*args) once the tool has read
    the atoms of the block, and writes the events it returns.
    """

    __slots__ = ('decide', 'args')

    def __init__(self, decide, *args):
        self.decide = decide
        self.args = args

    def events(self):
        return self.decide(*self.args)


def atoms_first(events):
    """Yield the events, each Later replaced by the events it decides on.

    A Later that comes after the _atom_site loop of its data block is decided
    at once. mmCIF does not fix the order of the tables, so _atom_site_anisotrop
    may also come before _atom_site: then the events from the first Later on
    are held back until that loop has ended (or the block or the file ends),
    so that the tool has read the atoms when it decides. The order of the
    events is kept.
    """
    held = None
    atoms_read = False  # the _atom_site loop of this data block has ended
    for ev in events:
        etype = type(ev)
        if held is not None:
            if etype is not _cif.DataBlock:
                held.append(ev)
                if etype is _cif.LoopEnd and ev.loop.category.lower() == ATOM_SITE:
                    atoms_read = True
                    yield from _decided(held)
                    held = None
                continue
            yield from _decided(held)  # a block whose atoms never came
            held = None
        if etype is Later:
            if atoms_read:
                yield from ev.events()
            else:
                held = [ev]
            continue
        if etype is _cif.DataBlock:
            atoms_read = False
        elif etype is _cif.LoopEnd and ev.loop.category.lower() == ATOM_SITE:
            atoms_read = True
        yield ev
    if held is not None:
        yield from _decided(held)


def _decided(held):
    for ev in held:
        if type(ev) is Later:
            yield from ev.events()
        else:
            yield ev


def _unless_removed(row, position, removed):
    """The anisotropic row, unless its atom was removed."""
    return () if row.values[position] in removed else (row,)


# ---------------------------------------------------------------------------
# Selecting atoms
# ---------------------------------------------------------------------------

# (_atom_site column, _struct_conn column template) pairs identifying a link
# partner; the columns present in both categories are used.
_LINK_KEYS = [
    ('label_asym_id', 'ptnr{}_label_asym_id'),
    ('label_comp_id', 'ptnr{}_label_comp_id'),
    ('label_seq_id', 'ptnr{}_label_seq_id'),
    ('label_atom_id', 'ptnr{}_label_atom_id'),
    ('auth_asym_id', 'ptnr{}_auth_asym_id'),
    ('auth_seq_id', 'ptnr{}_auth_seq_id'),
    ('pdbx_PDB_ins_code', 'pdbx_ptnr{}_PDB_ins_code'),
]


def _link_columns(atom_loop, conn_loop):
    return [(a, p) for a, p in _LINK_KEYS
            if a in atom_loop and p.format(1) in conn_loop and p.format(2) in conn_loop]


def _partner_getters(conn_loop, columns):
    first = getter(*[conn_loop.index(p.format(1)) for _, p in columns])
    second = getter(*[conn_loop.index(p.format(2)) for _, p in columns])
    return first, second


def filter_atoms(fhandle, make_keep, scheme=None):
    """Yield the events of the input, keeping only the atoms that pass.

    `make_keep(fields)` is called once per _atom_site loop (and once more
    for the first look at the file) with its Fields, and returns a function
    that takes a row's values and says whether to keep the atom; it is
    called on every row in file order, so it may keep state. Rows of
    _atom_site_anisotrop of removed atoms are removed (in each data block,
    before or after _atom_site), and the other tables follow (_refs.Removal):
    rows naming removed atoms, residues, chains or molecules are removed,
    and ranges and lists of chains shrink.
    """
    yield from atoms_first(_filtered(fhandle, make_keep, scheme))


def _filtered(fhandle, make_keep, scheme):
    source = as_source(fhandle)
    removal = _refs.Removal(source, lambda loop: make_keep(Fields(loop, scheme))).view(True)

    removed = set()  # ids of the atoms removed from this data block
    kind = None
    categories = (ATOM_SITE, ANISOTROP) + (removal.categories if removal.active else ())
    for ev in _cif.parse(source.lines(), categories):
        etype = type(ev)
        if etype is _cif.Row:
            if kind == ATOM_SITE:
                if keep(ev.values):
                    yield ev
                elif id_pos is not None:
                    removed.add(ev.values[id_pos])
                continue
            if kind == ANISOTROP:
                if aniso_id is not None:
                    yield Later(_unless_removed, ev, aniso_id, removed)
                    continue
            elif not removal.row(ev):
                continue
            yield ev
            continue
        if etype is _cif.DataBlock:
            removed = set()
        elif etype is _cif.Loop:
            kind = ev.category.lower()
            if kind == ATOM_SITE:
                fields = Fields(ev, scheme)
                keep = make_keep(fields)
                id_pos = fields.id
            elif kind == ANISOTROP:
                aniso_id = ev.index('id') if 'id' in ev else None
        elif etype is _cif.LoopEnd:
            kind = None
        yield ev


def reference_problems(fhandle):
    """Rows of _atom_site_anisotrop and _struct_conn that match no atom.

    Returns a list of messages (empty when the file is consistent):
    anisotropic rows whose atom id is missing or whose chain / residue
    number differ from the atom's, and links whose partner atom is missing.
    Each row is compared with the atoms of its own data block, whatever the
    order of the tables.
    """
    source = as_source(fhandle)
    links = {}  # data block (number of data_ lines before it) -> [_struct_conn loop, its rows]
    block = 0
    for ev in _cif.parse(source.lines(), STRUCT_CONN):
        etype = type(ev)
        if etype is _cif.Row:
            links[block][1].append(ev)
        elif etype is _cif.Loop:
            links[block] = [ev, []]
        elif etype is _cif.DataBlock:
            block += 1

    problems = []
    names = ['auth_asym_id', 'auth_seq_id', 'label_asym_id']
    block = 0
    by_id, present, columns, aniso = {}, set(), None, []
    kind = None
    for ev in _cif.parse(source.lines(), (ATOM_SITE, ANISOTROP)):
        etype = type(ev)
        if etype is _cif.Row and kind == ATOM_SITE:
            if id_pos is not None:
                by_id[ev.values[id_pos]] = where(ev.values)
            if atom_key is not None:
                present.add(atom_key(ev.values))
        elif etype is _cif.Row and kind == ANISOTROP:
            aniso.append(ev)  # checked at the end of the block, when all its atoms are known
        elif etype is _cif.Loop:
            kind = ev.category.lower()
            if kind == ATOM_SITE:
                conn_loop = links.get(block, (None,))[0]
                id_pos = ev.index('id') if 'id' in ev else None
                where = getter(*[ev.index(n) if n in ev else None for n in names])
                columns = _link_columns(ev, conn_loop) if conn_loop is not None else []
                atom_key = getter(*[ev.index(a) for a, _ in columns]) if columns else None
        elif etype is _cif.LoopEnd:
            kind = None
        elif etype is _cif.DataBlock:
            problems += _block_problems(by_id, aniso, links.get(block), columns, present)
            block += 1
            by_id, present, columns, aniso = {}, set(), None, []
    problems += _block_problems(by_id, aniso, links.get(block), columns, present)
    return problems


def _block_problems(by_id, aniso, links, columns, present):
    """The problems of one data block (see reference_problems)."""
    problems = []
    names = ['auth_asym_id', 'auth_seq_id', 'label_asym_id']
    refs = ['pdbx_auth_asym_id', 'pdbx_auth_seq_id', 'pdbx_label_asym_id']
    for ev in aniso:
        atom_id = ev.get('id')
        atom = by_id.get(atom_id)
        if atom is None:
            problems.append('_atom_site_anisotrop {}: no atom with this id'.format(atom_id))
            continue
        for ref, name, value in zip(refs, names, atom):
            if value is not None and ref in ev and ev[ref] != value:
                problems.append('_atom_site_anisotrop {}: {} is {} but the atom has {}'.format(
                    atom_id, ref, ev[ref], value))
    if links is not None and links[1] and columns:
        conn_loop, conns = links
        first, second = _partner_getters(conn_loop, columns)
        for conn in conns:
            for n, partner in ((1, first), (2, second)):
                if partner(conn.values) not in present:
                    problems.append('_struct_conn {}: partner {} matches no atom'.format(
                        conn.get('id'), n))
    return problems


CIF_EXTENSIONS = ('.cif.gz', '.mmcif.gz', '.cif', '.mmcif', '.gz')


def base_name(path, default):
    """Base for output file names: the input file name without its
    extension (in the current directory), or `default` for stdin."""
    if not path or path == '-':
        return default
    name = os.path.basename(path)
    for ext in CIF_EXTENSIONS:
        if name.lower().endswith(ext):
            return name[:-len(ext)]
    return name


def atom_columns(path):
    """Columns of the first _atom_site loop of a file (None if it has none)."""
    with _cif.open_input(path) as fh:
        for ev in _cif.parse(fh, ATOM_SITE):
            if type(ev) is _cif.Loop:
                return ev.columns
    return None


def rename_block(events, suffix):
    """Yield events with `suffix` added to the data block names."""
    for ev in events:
        if type(ev) is _cif.DataBlock:
            name = ev.name + suffix
            ev = _cif.DataBlock(name, 'data_{}\n'.format(name))
        yield ev


def replace_values(fhandle, columns, mapping):
    """Yield the events of the input with values replaced.

    `columns` maps a category to the columns to look at ({'_atom_site':
    ['auth_comp_id', ...]}); a value found in `mapping` is replaced by
    mapping[value]. Columns a file lacks are skipped.
    """
    wanted = {c.lower(): cols for c, cols in columns.items()}
    positions = None
    for ev in _cif.parse(fhandle, tuple(columns)):
        etype = type(ev)
        if etype is _cif.Row:
            for pos in positions:
                old = ev.values[pos]
                if old in mapping:
                    ev[ev.loop.columns[pos]] = mapping[old]
        elif etype is _cif.Loop:
            positions = [ev.index(c) for c in wanted.get(ev.category.lower(), ()) if c in ev]
        yield ev


# ---------------------------------------------------------------------------
# Renaming chains and residues
# ---------------------------------------------------------------------------

def _edited_column(loop, position, field, scheme):
    """The name of the column to edit; CIFError if it belongs to the other
    scheme (Fields falls back to it when a file lacks one): editing author ids
    when label ones were asked for, or the reverse, would be wrong."""
    name = loop.columns[position]
    if not name.lower().startswith(scheme + '_'):
        wanted = {'chain': 'asym_id', 'resnum': 'seq_id'}[field]
        hint = ('; mmcif_label2auth can add author identifiers' if scheme == 'auth'
                else '; use the author identifiers (without --label)')
        raise _cif.CIFError('_atom_site has no {}_{} column, so its {} identifiers cannot be edited{}'.format(
            scheme, wanted, scheme, hint), loop.lineno)
    return name


def rename(fhandle, scheme=None, chain=None, atom_resnum=None, ref_resnum=None, start=None,
           aniso_by_id=False):
    """Yield the events of the input with chains and/or residues renamed.

    chain(old_chain) -> new chain (or None to keep it)
    atom_resnum(fields) -> function(values) -> new residue number (or None);
        called once per _atom_site loop, may keep state between rows
    ref_resnum(chain, resnum, icode, resname) -> new residue number (or
        None), used for _atom_site_anisotrop and _struct_conn rows (with the
        old names; None for a column the category lacks)
    start(fields), if given, is called at each _atom_site loop (e.g. to
        check that the needed columns exist).
    aniso_by_id: update _atom_site_anisotrop rows from their atom (by id, in
        the same data block) rather than with ref_resnum (for files whose
        models differ).
    """
    events = _renamed(fhandle, scheme, chain, atom_resnum, ref_resnum, start, aniso_by_id)
    yield from (atoms_first(events) if aniso_by_id else events)


def _renamed(fhandle, scheme, chain, atom_resnum, ref_resnum, start, aniso_by_id):
    scheme = _cif.get_scheme(scheme)

    def follow(ev, refs, lists):
        """Rename the chains and residues a row of another table names."""
        columns = ev.loop.columns
        values = ev.values  # the values as read: groups may share a column (_struct_ref_seq)
        for c_pos, r_pos, i_pos, n_pos in refs:
            old_chain = values[c_pos[0]] if c_pos else None
            if ref_resnum is not None and r_pos:
                icode = values[i_pos] if i_pos is not None else None
                resname = values[n_pos] if n_pos is not None else None
                for pos in r_pos:  # each column of the number (pdb_seq_num and auth_seq_num)
                    old = values[pos]
                    if old in NULLS:
                        continue
                    num = ref_resnum(old_chain, old, icode, resname)
                    if num is not None and num != old:
                        ev[columns[pos]] = num
            if chain is not None:
                for pos in c_pos:
                    old = values[pos]
                    if old in NULLS:
                        continue
                    new = chain(old)
                    if new is not None and new != old:
                        ev[columns[pos]] = new
        if chain is not None:
            for pos in lists:
                old = ev.values[pos]
                new = _refs.rename_list(old, chain)
                if new != old:
                    ev[columns[pos]] = new
        return (ev,)

    def like_atom(ev, refs, lists, aniso_id, by_id):
        """An anisotropic row takes the names of its atom (or, without one, follows)."""
        names = by_id.get(ev.values[aniso_id])
        if names is None:
            return follow(ev, refs, lists)
        c_pos, r_pos = (refs[0][0], refs[0][1]) if refs else ((), ())
        for positions, new in zip((c_pos, r_pos), names):
            for pos in positions:
                if new is not None and ev.values[pos] != new:
                    ev[ev.loop.columns[pos]] = new
        return (ev,)

    kind = None
    by_id = {} if aniso_by_id else None  # atom id -> (chain, residue number) after the edit, in this data block
    for ev in _cif.parse(fhandle, (ATOM_SITE,) + _refs.CATEGORIES):
        etype = type(ev)
        if etype is _cif.Row:
            if kind == ATOM_SITE:
                values = ev.values
                if new_resnum is not None:
                    num = new_resnum(values)
                    if num is not None and num != values[f_resnum]:
                        ev[resnum_col] = num
                if chain is not None:
                    new = chain(values[f_chain])
                    if new is not None and new != values[f_chain]:
                        ev[chain_col] = new
                if by_id is not None and id_pos is not None:
                    values = ev.values
                    by_id[values[id_pos]] = (values[f_chain] if chain is not None else None,
                                             values[f_resnum] if new_resnum is not None else None)
            elif kind == ANISOTROP and by_id is not None and aniso_id is not None:
                yield Later(like_atom, ev, refs, lists, aniso_id, by_id)
                continue
            elif kind is not None:
                follow(ev, refs, lists)
            yield ev
            continue
        if etype is _cif.DataBlock:
            if by_id is not None:
                by_id = {}
        elif etype is _cif.Loop:
            kind = ev.category.lower()
            if kind == ATOM_SITE:
                fields = Fields(ev, scheme)
                if start is not None:
                    start(fields)
                if chain is not None:
                    fields.need('chain')
                    f_chain = fields.chain
                    chain_col = _edited_column(ev, f_chain, 'chain', scheme)
                new_resnum = None
                if atom_resnum is not None:
                    fields.need('resnum')
                    f_resnum = fields.resnum
                    resnum_col = _edited_column(ev, f_resnum, 'resnum', scheme)
                    new_resnum = atom_resnum(fields)
                id_pos = fields.id
            else:
                refs, lists = _refs.scheme_columns(ev, scheme)
                aniso_id = ev.index('id') if kind == ANISOTROP and 'id' in ev else None
        elif etype is _cif.LoopEnd:
            kind = None
        yield ev
