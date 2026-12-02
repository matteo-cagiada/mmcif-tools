#!/usr/bin/env python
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
Selects alternate locations (_atom_site.label_alt_id) for the entire file.

By default, for each residue the alternate location with the highest
occupancy is kept and the others are removed. With an option (e.g. -A),
location A is kept wherever a residue has it; atoms that have other
locations but no A (e.g. only B and C) are kept as they are. Kept atoms
lose their altloc label ('.'); occupancies are not changed.

The choice is made per residue, so a residue modelled as two different
residue types (e.g. SER/THR) is never mixed. Atoms keep their order, and
rows of _atom_site_anisotrop of removed atoms are removed too. Rows of the
other tables that name a removed conformer (links in _struct_conn,
validation reports, ...) are removed, and those that name a kept one lose
their altloc label, as the atom does. The other tables also follow as with
mmcif_selatom: rows naming atoms or residues that are gone are removed. A
file without a label_alt_id column has no alternate locations and is
written unchanged.

Usage:
    mmcif_selaltloc [-<altloc>] <cif file>

Example:
    mmcif_selaltloc 1abc.cif      # picks locations with highest occupancy
    mmcif_selaltloc -A 1abc.cif   # picks alternate locations labelled 'A'

This program is part of the mmcif-tools suite.
"""

import sys

from mmciftools import _atoms, _cif, _cli, _refs

NULLS = ('.', '?')
LINK_ALTS = ('pdbx_ptnr1_label_alt_id', 'pdbx_ptnr2_label_alt_id')


def check_input(args):
    """Return (file handle, altloc or None, identifier scheme)."""
    fhandle, option, scheme = _cli.parse_args(args, __doc__)
    if option is not None and (not option or len(option.split()) != 1):
        _cli.fail(__doc__, 'Invalid alternate location identifier: {!r}'.format(option))
    return fhandle, option, scheme


def _occupancy(value):
    try:
        return float(value)
    except ValueError:
        return 0.0


def _has_altlocs(source):
    """True if the _atom_site loop has a label_alt_id column."""
    for ev in _cif.parse(source.lines(), _atoms.ATOM_SITE):
        if type(ev) is _cif.Loop:
            return 'label_alt_id' in ev
    return True  # no atoms: let the usual checks report it


def _alt_links(source):
    """(_struct_conn loop, rows) when some link names an alternate location,
    else None."""
    conn_loop, conns = None, []
    for ev in _cif.parse(source.lines(), _atoms.STRUCT_CONN):
        if type(ev) is _cif.Row:
            conns.append(ev)
        elif type(ev) is _cif.Loop:
            conn_loop = ev
    if conn_loop is None or not all(c in conn_loop for c in LINK_ALTS):
        return None
    alts = [conn_loop.index(c) for c in LINK_ALTS]
    if not any(row.values[p] not in NULLS for row in conns for p in alts):
        return None
    return conn_loop, conns


def _link_fates(source, conn_loop, conns, altloc, scheme):
    """{(partner, altloc): True if the atom is kept, False if removed} for
    the link partners that name an alternate location, and the getters of
    the partners of a _struct_conn row."""
    columns = None
    for ev in _cif.parse(source.lines(), _atoms.ATOM_SITE):
        if type(ev) is _cif.Loop:
            columns = _atoms._link_columns(ev, conn_loop)
            break
    if not columns:
        return {}, None
    partners = _atoms._partner_getters(conn_loop, columns)
    wanted = set()
    for row in conns:
        for partner, alt in zip(partners, LINK_ALTS):
            wanted.add((partner(row.values), row[alt]))
    fates = {}

    def make_record(loop):
        key = _atoms.getter(*[loop.index(a) for a, _ in columns])

        def record(values, loc, kept):
            ident = (key(values), loc)
            if ident in wanted:
                fates[ident] = kept
        return record

    for _ in _select(_cif.parse(source.lines(), _atoms.ATOM_SITE), altloc, scheme, make_record):
        pass
    return fates, partners


def run(fhandle, altloc=None, scheme=None):
    """Yield the events of the file with one alternate location kept."""
    source = _atoms.as_source(fhandle)
    if not _has_altlocs(source):  # no label_alt_id column: nothing to select
        for ev in _cif.parse(source.lines(), ()):
            yield ev
        return
    links = _alt_links(source)
    fates, partners = {}, None
    if links is not None:
        fates, partners = _link_fates(source, links[0], links[1], altloc, scheme)
    alt_ids = _refs.AltIds(source)
    removed = _removed(source, altloc, scheme, alt_ids)
    view = _refs.Removal(source, _owner(removed)).view(True) if removed else None
    active = view is not None and view.active
    categories = ((_atoms.ATOM_SITE, _atoms.ANISOTROP, _atoms.STRUCT_CONN) + (view.categories if active else ()) +
                  (alt_ids.categories if alt_ids.fates else ()))
    for ev in _atoms.atoms_first(_select(_cif.parse(source.lines(), categories), altloc, scheme)):
        if type(ev) is _cif.Row:
            category = ev.loop.category.lower()
            if category == _atoms.STRUCT_CONN and partners is not None:
                alts = [ev[alt] for alt in LINK_ALTS]
                kept = [fates.get((partner(ev.values), loc)) for partner, loc in zip(partners, alts)]
                if False in kept:
                    continue  # a link of a removed conformer
                for alt, fate in zip(LINK_ALTS, kept):
                    if fate:
                        ev[alt] = '.'
            elif category not in (_atoms.ATOM_SITE, _atoms.ANISOTROP):
                if not alt_ids.follow(ev):
                    continue  # it names a removed conformer
                if active and not view.row(ev):
                    continue
        yield ev


def _removed(source, altloc, scheme, alt_ids):
    """The values of the atoms the selection removes (and, in alt_ids, the
    fate of each alternate location the other tables name)."""
    removed = set()

    def make_record(loop):
        others = alt_ids.recorder(loop) if alt_ids.wanted else None

        def record(values, loc, kept):
            if kept is False:
                removed.add(values)
            if others is not None:
                others(values, loc, kept)
        return record
    for _ in _select(_cif.parse(source.lines(), _atoms.ATOM_SITE), altloc, scheme, make_record):
        pass
    return removed


def _owner(removed):
    """make_owner for _refs.Removal: True for the atoms kept."""
    def make_owner(loop):
        alt = loop.index('label_alt_id') if 'label_alt_id' in loop else None
        return lambda values: alt is None or values[alt] in NULLS or values not in removed
    return make_owner


def _like_atom(row, aniso_id, aniso_alt, removed, blanked):
    """The anisotropic row, unless its atom was removed; no altloc if the atom has none."""
    atom_id = row.values[aniso_id]
    if atom_id in removed:
        return ()
    if aniso_alt is not None and atom_id in blanked:
        row[row.loop.columns[aniso_alt]] = '.'
    return (row,)


def _select(events, altloc=None, scheme=None, make_record=None):
    """Yield the events with one alternate location kept.

    make_record(atom loop), if given, returns a function called as
    record(values, altloc, kept) for each atom with an alternate location.
    """
    removed, blanked = set(), set()  # ids of the atoms of this data block removed, and given no altloc
    record = None

    def flush(group):
        locs = []
        for row in group:
            loc = row.values[alt]
            if loc not in NULLS and loc not in locs:
                locs.append(loc)
        if not locs:
            return group
        if altloc is None:
            best = {}
            for row in group:
                loc = row.values[alt]
                if loc not in NULLS:
                    occ = _occupancy(row.values[occ_pos]) if occ_pos is not None else 0.0
                    best[loc] = max(best.get(loc, occ), occ)
            chosen = max(locs, key=lambda loc: best[loc])  # first one on ties
        elif altloc in locs:
            chosen = altloc
        else:
            return group
        # Atoms (by name) that have a conformer at the chosen location
        has_chosen = {row.values[name] for row in group if row.values[alt] == chosen}
        out = []
        for row in group:
            loc = row.values[alt]
            if loc in NULLS:
                out.append(row)
                continue
            if loc == chosen:
                kept = True
                row[alt_col] = '.'
                if id_pos is not None:
                    blanked.add(row.values[id_pos])
                out.append(row)
            elif altloc is not None and row.values[name] not in has_chosen:
                kept = None  # e.g. -A and an atom with only B and C: kept as it is
                out.append(row)
            else:
                kept = False
                if id_pos is not None:
                    removed.add(row.values[id_pos])
            if record is not None:  # the link columns do not include the altloc
                record(row.values, loc, kept)
        return out

    kind = None
    group, group_key = [], None
    for ev in events:
        etype = type(ev)
        if etype is _cif.Row and kind == _atoms.ATOM_SITE:
            key = residue(ev.values)
            if key != group_key:
                for row in flush(group):
                    yield row
                group, group_key = [], key
            group.append(ev)
            continue
        if group:
            for row in flush(group):
                yield row
            group, group_key = [], None
        if etype is _cif.Row and kind == _atoms.ANISOTROP and aniso_id is not None:
            yield _atoms.Later(_like_atom, ev, aniso_id, aniso_alt, removed, blanked)
            continue
        if etype is _cif.DataBlock:
            removed, blanked = set(), set()
        elif etype is _cif.Loop:
            kind = ev.category.lower()
            if kind == _atoms.ATOM_SITE:
                fields = _atoms.Fields(ev, scheme)
                fields.need('altloc', 'atom')
                alt, name, occ_pos, id_pos = fields.altloc, fields.atom, fields.occupancy, fields.id
                alt_col = ev.columns[alt]
                residue = _atoms.getter(fields.model, fields.chain, fields.resnum, fields.icode)
                record = make_record(ev) if make_record is not None else None
            elif kind == _atoms.ANISOTROP:
                aniso_id = ev.index('id') if 'id' in ev else None
                aniso_alt = ev.index('pdbx_label_alt_id') if 'pdbx_label_alt_id' in ev else None
        elif etype is _cif.LoopEnd:
            kind = None
        yield ev


def main():
    fhandle, altloc, scheme = check_input(sys.argv[1:])
    _cli.output(run(fhandle, altloc, scheme), fhandle)


if __name__ == '__main__':
    main()
